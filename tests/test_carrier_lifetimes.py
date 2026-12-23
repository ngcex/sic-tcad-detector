"""User SRH lifetimes (DeviceConfig.tau_n_s / tau_p_s, 300 K values): default unchanged,
every supported path honours them, every other path refuses."""

from __future__ import annotations

import numpy as np
import pytest

import etna
from etna import DeviceConfig
from etna.api.device import device_kwargs
from etna.core.sic_material import SiC4H_Parameters

LIB = SiC4H_Parameters()
SHORT = DeviceConfig(tau_p_s=1e-8)
LONG = DeviceConfig(tau_p_s=1e-5)


def _cce0(cfg):
    return etna.run_cce(cfg, 0.0, -30.0, 4).y


def test_default_emits_no_lifetime_keyword():
    kw = device_kwargs(DeviceConfig(), lifetimes=True)
    assert "tau_n_s" not in kw and "tau_p_s" not in kw


def test_explicit_library_values_give_the_default_numbers():
    cfg = DeviceConfig(tau_n_s=LIB.tau_n, tau_p_s=LIB.tau_p)
    np.testing.assert_array_equal(_cce0(cfg), _cce0(DeviceConfig()))


def test_hole_lifetime_drives_low_bias_cce():
    short, lib, long = (_cce0(c)[0] for c in (SHORT, DeviceConfig(), LONG))
    assert short < 0.4 < lib < long


# the ends of the _ENGINE_BOX lifetime ranges, each alone and both together
ENDS = [
    {"tau_p_s": 1e-9},
    {"tau_p_s": 1e-4},
    {"tau_n_s": 1e-10},
    {"tau_n_s": 1e-4},
    {"tau_n_s": 1e-10, "tau_p_s": 1e-9},
    {"tau_n_s": 1e-4, "tau_p_s": 1e-4},
]


@pytest.mark.parametrize("taus", ENDS)
def test_engine_agrees_with_devsim(taus):
    from etna.api.simulation import _run_cce_devsim

    cfg = DeviceConfig(**taus)
    engine = etna.run_cce(cfg, 0.0, -40.0, 5)
    assert engine.metadata["solver"] == "batched"
    np.testing.assert_allclose(engine.y, _run_cce_devsim(cfg, engine.x.copy()).y, rtol=1e-8)
    for run in (
        lambda **kw: etna.run_dark_current(cfg, 0.0, -30.0, 4, **kw),
        lambda **kw: etna.run_flash_recombination(cfg, np.array([1e3, 1e6]), -10.0, **kw),
    ):
        fast, ref = run(), run(solver="devsim")
        assert fast.metadata["solver"] == "batched"
        np.testing.assert_allclose(fast.y, ref.y, rtol=1e-8, atol=0.0)


def test_dark_current_barely_depends_on_the_lifetimes():
    base = etna.run_dark_current(DeviceConfig(), 0.0, -30.0, 4).y[1:]
    for taus in ENDS:
        y = etna.run_dark_current(DeviceConfig(**taus), 0.0, -30.0, 4).y[1:]
        np.testing.assert_allclose(y, base, rtol=1e-2, err_msg=str(taus))


@pytest.mark.parametrize(
    "run",
    [
        lambda **kw: etna.run_cce(etna.schottky_config(1.6, **kw), 0.0, -30.0, 4),
        lambda **kw: etna.run_cce(
            DeviceConfig(incomplete_ionization=True, **kw), 0.0, -30.0, 4
        ),
        lambda **kw: etna.run_cce_tilted_alpha(
            etna.microdosimeter_config(**kw), 0.0, -20.0, 3
        ),
    ],
    ids=["schottky", "incomplete_ionization", "tilted_alpha"],
)
def test_other_cce_paths_use_the_lifetime(run):
    assert run(tau_p_s=1e-9).y[0] < run(tau_p_s=1e-5).y[0] - 1e-3


@pytest.mark.parametrize("half_width_um", [None, 50.0])
def test_build_device_sets_the_devsim_lifetimes(half_width_um):
    import devsim

    from etna.api.device import build_device
    from etna.core.devsim_reset import delete_device_and_mesh

    cfg = DeviceConfig(half_width_um=half_width_um, tau_n_s=2e-9, tau_p_s=1e-8)
    info = build_device(cfg, "lifetime_build")
    name, region = info["device_name"], info["region_name"]
    try:
        for key, want in (("taun", 2e-9), ("taup", 1e-8)):
            got = devsim.get_parameter(device=name, region=region, name=key)
            assert got == pytest.approx(want)
    finally:
        delete_device_and_mesh(name)


def test_batch_keeps_each_device_lifetime():
    batch = etna.run_cce_batch([SHORT, LONG], 0.0, -30.0, 4)
    for res, cfg in zip(batch, (SHORT, LONG)):
        assert res.metadata["solver"] == "batched"
        np.testing.assert_allclose(res.y, _cce0(cfg), rtol=1e-12)


def test_flash_and_temperature_sweep_honour_the_lifetime():
    def flash(cfg):
        return etna.run_flash_recombination(cfg, np.array([1e6]), V_bias=0.0).y

    assert flash(SHORT)[0] < flash(LONG)[0]
    for method in ("hecht", "dd"):
        short, long = (
            etna.run_temperature_sweep(c, np.array([320.0]), -1.0, method).y
            for c in (SHORT, LONG)
        )
        assert short[0] < long[0], method


@pytest.mark.parametrize(
    "call",
    [
        lambda c: etna.run_radiation_damage(c, np.array([1e12])),
        lambda c: etna.run_transient(c, np.array([1e3])),
        lambda c: etna.run_track_cce_let(c, (1.0,)),
    ],
    ids=["damage", "transient", "track"],
)
def test_unsupported_facades_refuse(call):
    with pytest.raises(NotImplementedError, match="lifetime"):
        call(SHORT)


def test_3d_field_refuses():
    from etna.api.field3d import run_field_3d

    with pytest.raises(NotImplementedError, match="lifetime"):
        run_field_3d(SHORT)


@pytest.mark.parametrize("name", ["tau_n_s", "tau_p_s"])
@pytest.mark.parametrize("value", [0.0, -1e-9, float("nan"), "1e-9"])
def test_bad_lifetime_is_refused(name, value):
    with pytest.raises(ValueError, match=name):
        DeviceConfig(**{name: value})


def test_outside_the_cross_checked_range_runs_on_devsim():
    res = etna.run_cce(DeviceConfig(tau_p_s=1.0), 0.0, -30.0, 4)
    assert res.metadata["solver"] == "devsim"
