"""run_cv / run_cce on the batched engine vs the devsim path, and the fallback rules."""

import devsim
import numpy as np
import pytest

from etna.api import simulation as sim
from etna.api.device import DeviceConfig, build_device, device_kwargs
from etna.core.charge_collection import cce_vs_bias
from etna.core.cv_analysis import cv_sweep
from etna.core.devsim_reset import reset_devsim_fully
from etna.core.drift_diffusion import ramp_bias
from etna.core.poisson import extract_depletion_width_numerical

CONFIGS = {
    "default": DeviceConfig(),
    "uniform": DeviceConfig(doping_profile="uniform", N_D=1e15),
    "hot_thin": DeviceConfig(T=350.0, N_A=5e18, epi_thickness_um=8.0, substrate_thickness_um=2.0),
}


@pytest.mark.parametrize("name", CONFIGS)
def test_run_cv_matches_devsim_on_lattice(name):
    cfg = CONFIGS[name]
    res = sim.run_cv(cfg, v_start=0.0, v_stop=-20.0, n_points=9)  # 2.5 V steps
    assert res.metadata["solver"] == "batched"
    assert res.metadata["truncated"] is False
    reset_devsim_fully()
    ref = cv_sweep(build_device(cfg), np.linspace(0.0, -20.0, 9), area=cfg.area_cm2)
    reset_devsim_fully()
    np.testing.assert_allclose(res.metadata["depletion_widths"], ref["depletion_widths"], rtol=1e-10)
    # C = dQ/dV since 2026-10-17 (engine: exact linearisation; devsim: +-1 mV central
    # difference of the hole charge), independent on the two paths: <= 3e-8 measured.
    # Was rtol 1e-10 when both sides were eps*A/W_edge of the same W.
    np.testing.assert_allclose(res.y, ref["capacitance"], rtol=1e-6)
    np.testing.assert_array_equal(res.x, ref["voltages"])


def test_run_cv_is_exact_off_the_devsim_lattice():
    """A-01 guard: the default grid (1.282 V steps) is solved exactly where labelled."""
    cfg = DeviceConfig()
    res = sim.run_cv(cfg)
    reset_devsim_fully()
    info = build_device(cfg)
    for i in (1, 6):
        V = res.x[i]
        ramp_bias(info, -V, contact="cathode", V_step=0.5)
        W = extract_depletion_width_numerical(info)
        assert res.metadata["depletion_widths"][i] == pytest.approx(W, rel=1e-9)
    devsim.delete_device(device=info["device_name"])


@pytest.mark.parametrize("name", CONFIGS)
def test_run_cce_matches_devsim(name):
    cfg = CONFIGS[name]
    res = sim.run_cce(cfg, v_start=-10.0, v_stop=-40.0, n_points=4)
    assert res.metadata["solver"] == "batched"
    kw = device_kwargs(cfg)
    ref = cce_vs_bias(
        np.linspace(-10.0, -40.0, 4), epi_thickness_cm=kw.pop("epi_thickness_cm"), device_kwargs=kw
    )
    assert not ref["truncated"]
    np.testing.assert_allclose(res.y, ref["cce_values"], atol=1e-5)
    assert res.metadata["I_generated"] == pytest.approx(ref["I_generated"], rel=1e-10)


def test_fallback_to_devsim_when_engine_does_not_converge(monkeypatch):
    class _NotConverged:
        converged = np.zeros((2, 1), dtype=bool)

    monkeypatch.setattr(sim, "reverse_sweep", lambda *a, **k: _NotConverged())
    monkeypatch.setattr(sim, "cce_sweep", lambda *a, **k: _NotConverged())
    called = []
    monkeypatch.setattr(sim, "cv_sweep", lambda *a, **k: called.append("cv") or (_ for _ in ()).throw(RuntimeError))
    monkeypatch.setattr(sim, "cce_vs_bias", lambda *a, **k: called.append("cce") or (_ for _ in ()).throw(RuntimeError))
    for facade in (sim.run_cv, sim.run_cce):
        with pytest.raises(RuntimeError):
            facade(DeviceConfig(), n_points=2)
    assert called == ["cv", "cce"]


@pytest.mark.parametrize(
    "cfg, kwargs",
    [
        (DeviceConfig(T=500.0), {}),  # outside the validated T range
        (DeviceConfig(), {"v_start": 0.5}),  # forward bias
        (DeviceConfig(), {"v_stop": -300.0, "n_points": 2}),  # jump too large
        # uniform N_D below the engine's validated N_D_uniform box (1e14-1e16); an
        # unknown doping_profile is now rejected by DeviceConfig itself (C-12)
        (DeviceConfig(doping_profile="uniform", N_D=5e13), {}),
    ],
)
def test_outside_validated_domain_uses_devsim(monkeypatch, cfg, kwargs):
    monkeypatch.setattr(sim, "reverse_sweep", lambda *a, **k: pytest.fail("engine used"))
    monkeypatch.setattr(sim, "cv_sweep", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("devsim")))
    monkeypatch.setattr(sim, "build_device", lambda c: {"device_name": "stub"})
    monkeypatch.setattr(sim.devsim, "delete_device", lambda **k: None)
    monkeypatch.setattr(sim, "reset_devsim_fully", lambda: None)
    with pytest.raises(RuntimeError, match="devsim"):
        sim.run_cv(cfg, **kwargs)


def test_bias_jump_limit_scales_with_temperature():
    grid = np.array([0.0, -90.0])
    assert sim._engine_unsupported_reason(DeviceConfig(T=300.0), grid) is None
    assert "bias jump" in sim._engine_unsupported_reason(DeviceConfig(T=250.0), grid)


# --- batched sweeps: run_cv_batch / run_cce_batch ---------------------------

BATCH = [
    DeviceConfig(),
    DeviceConfig(N_D_junction=4.0e15, N_D_bulk=2e14),
    DeviceConfig(doping_profile="uniform", N_D=1e15),
    DeviceConfig(T=350.0, N_A=5e18),
    DeviceConfig(epi_thickness_um=8.0, substrate_thickness_um=2.0),  # other geometry
]


def test_run_cv_batch_equals_individual_calls():
    batch = sim.run_cv_batch(BATCH, v_stop=-30.0, n_points=7)
    assert len(batch) == len(BATCH)
    for cfg, res in zip(BATCH, batch):
        one = sim.run_cv(cfg, v_stop=-30.0, n_points=7)
        assert res.config is cfg
        assert res.metadata["solver"] == "batched"
        np.testing.assert_allclose(res.y, one.y, rtol=1e-10)
        np.testing.assert_allclose(
            res.metadata["depletion_widths"], one.metadata["depletion_widths"], rtol=1e-10
        )


def test_run_cce_batch_equals_individual_calls():
    batch = sim.run_cce_batch(BATCH, n_points=4)
    for cfg, res in zip(BATCH, batch):
        one = sim.run_cce(cfg, n_points=4)
        # the batch runs Gummel until every device converged: ~tolerance-level difference
        np.testing.assert_allclose(res.y, one.y, atol=1e-6)
        assert res.metadata["I_generated"] == one.metadata["I_generated"]


def test_batch_keeps_input_order_and_mixes_paths():
    hot = DeviceConfig(T=500.0)  # outside the box -> devsim
    out = sim.run_cv_batch([DeviceConfig(), hot, DeviceConfig(N_A=5e18)], n_points=3)
    assert [r.metadata["solver"] for r in out] == ["batched", "devsim", "batched"]
    assert out[1].config is hot


def test_batch_of_nothing_and_2d_rejection():
    assert sim.run_cv_batch([]) == []
    with pytest.raises(NotImplementedError, match="2D"):
        sim.run_cce_batch([DeviceConfig(), DeviceConfig(half_width_um=50.0)])


# --- request validation: wrong sign, non-finite values, wrong types -----------------
# Each case used to return a plausible-looking result (forward-bias "CCE" of 1.0, a
# dark current of -1e6 A, an empty sweep) or fail deep inside numpy / devsim.

_CFG = DeviceConfig()


@pytest.mark.parametrize(
    "call, match",
    [
        (lambda: sim.run_cce(_CFG, v_start=-1.0, v_stop=10.0), "v_stop=10 V is FORWARD"),
        (lambda: sim.run_cce_batch([_CFG], 5.0, -10.0, 4), "v_start=5 V is FORWARD"),
        (lambda: sim.run_dark_current(_CFG, 0.0, 100.0, 5), "pass v_stop=-100"),
        (
            lambda: sim.run_radiation_damage(_CFG, fluences=[1e11], V_bias=40.0),
            "V_bias=40 V is FORWARD",
        ),
        (
            lambda: sim.run_temperature_sweep(_CFG, temperatures=[300.0], voltage=30.0),
            "voltage=30 V is FORWARD",
        ),
        (
            lambda: sim.run_flash_recombination(_CFG, [100.0], V_bias=30.0),
            "V_bias=30 V is FORWARD",
        ),
        (lambda: sim.run_transient(_CFG, [100.0], V_bias=30.0), "V_bias=30 V is FORWARD"),
        (lambda: sim.run_cv(_CFG, 0.0, float("nan"), 5), "v_stop must be a finite bias"),
        (lambda: sim.run_field(_CFG, bias_V=float("nan")), "bias_V must be a finite"),
        (lambda: sim.run_cv(_CFG, 0.0, -30.0, 0), "n_points must be an integer >= 1"),
        (lambda: sim.run_cce(_CFG, n_points=2.5), "n_points must be an integer >= 1"),
        (
            lambda: sim.run_radiation_damage(_CFG, fluences=[-1e12, 1e11]),
            "fluences must be finite and >= 0",
        ),
        (
            lambda: sim.run_flash_recombination(_CFG, [0.0, 100.0]),
            "dose_rates_Gy_s must be finite and > 0",
        ),
        (lambda: sim.run_transient(_CFG, [-5.0]), "dose_rates must be finite and > 0"),
    ],
)
def test_facades_reject_meaningless_requests(monkeypatch, call, match):
    for name in ("build_device", "cce_vs_bias", "cce_vs_fluence", "cv_sweep"):
        monkeypatch.setattr(sim, name, lambda *a, **k: pytest.fail("solver reached"))
    with pytest.raises(ValueError, match=match):
        call()


@pytest.mark.parametrize("bad", [None, {"epi_thickness_um": 10.0}])
@pytest.mark.parametrize(
    "facade", [sim.run_cv, sim.run_cce, sim.run_field, sim.run_dark_current]
)
def test_facades_name_a_wrong_config_type(facade, bad):
    with pytest.raises(TypeError, match="config must be an etna.DeviceConfig"):
        facade(bad)


def test_forward_bias_cv_and_field_warn_but_run(monkeypatch):
    """C-V and field keep the forward point (devsim only) and say so."""
    stub = lambda c, b: sim.SimResult(c, "cv", b, b, {"solver": "devsim"})  # noqa: E731
    monkeypatch.setattr(sim, "_run_cv_devsim", stub)
    with pytest.warns(sim.ForwardBiasWarning, match="for 30 V reverse pass v_stop=-30"):
        res = sim.run_cv(_CFG, 0.0, 30.0, 4)
    assert res.x.max() == 30.0
    assert res.metadata["engine_skipped_reason"] == "forward bias requested"
    with pytest.warns(sim.ForwardBiasWarning, match="bias_V=0.2 V is FORWARD"):
        res = sim.run_field(_CFG, bias_V=0.2)
    assert res.metadata["solver"] == "devsim"


def test_reverse_bias_requests_do_not_warn():
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error", sim.ForwardBiasWarning)
        sim.run_cv(_CFG, 0.0, -5.0, 3)
        sim.run_field(_CFG, bias_V=0.0)


def test_coarse_deep_grid_warns_and_records_why_devsim_ran(monkeypatch):
    """0 -> -400 V in 3 points ran on devsim for minutes without a word."""
    stub = lambda c, b: sim.SimResult(c, "cv", b, b, {"solver": "devsim"})  # noqa: E731
    monkeypatch.setattr(sim, "_run_cv_devsim", stub)
    with pytest.warns(sim.EngineSkippedWarning, match="larger n_points"):
        res = sim.run_cv(_CFG, 0.0, -400.0, 3)
    assert res.metadata["engine_skipped_reason"] == "bias jump above 100 V"
    fine = sim.run_cv(_CFG, 0.0, -30.0, 4)  # on the engine: no such key
    assert fine.metadata["solver"] == "batched"
    assert "engine_skipped_reason" not in fine.metadata
