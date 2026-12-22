"""Opt-in Schottky anode (etna.core.schottky): analytic limits, the batched engine against
the devsim builder (solver parity, not a validation against measurement), the facades
that implement it and the refusal of every other one.
"""

import dataclasses
import io
import uuid

import devsim
import numpy as np
import pytest

import etna
from benchmarks.evaluators import schottky_wkb_current
from etna.api.device import DeviceConfig, build_device, device_kwargs
from etna.core import schottky
from etna.core.batched import (
    alpha_generation,
    cce_sweep,
    make_batch,
    node_positions,
    reverse_sweep,
)
from etna.core.batched.material import EPS, Q, thermal_voltage
from etna.core.charge_collection import cce_vs_bias
from etna.core.cv_analysis import cv_sweep
from etna.core.device import create_sic_device
from etna.core.drift_diffusion import create_dd_device
from etna.core.generation_profiles import ALPHA_RANGE_SIC_CM
from etna.core.sic_material import (
    SiC4H_Parameters,
    effective_dos,
    mobility_caughey_thomas_T,
)

PHI = schottky.BARRIER_NI_VIVONA_EV
EPI, NP = 10e-4, 1e-4
N_D = 1e15
BIASES = np.array([0.0, -1.0, -5.0, -20.0, -100.0])


def _uniform_batch(barrier=PHI, T=300.0):
    x = node_positions(EPI, 0.0, NP)
    pb = make_batch(
        x, 0.0, 1e19, N_D, N_D, 1e-4, T,
        nplus=(EPI, 1e19), buffer=None, schottky_barrier_eV=barrier,
    )  # fmt: skip
    return x, pb


# ---------------------------------------------------------------- analytic limits


def test_contact_values_and_saturation_current_formulas():
    V_t = 1.380649e-23 * 300.0 / 1.602e-19
    N_C = effective_dos(300.0)[0]
    n_s, v_R = schottky.contact(1.2, 300.0)
    assert n_s == pytest.approx(N_C * np.exp(-1.2 / V_t), rel=1e-12)
    assert v_R == pytest.approx(146.0 * 300.0**2 / (1.602e-19 * N_C), rel=1e-12)
    assert 4e6 < v_R < 6e6  # cm/s
    assert schottky.built_in_potential(1.2, 1e15, 300.0) == pytest.approx(
        1.2 - V_t * np.log(N_C / 1e15), rel=1e-12
    )
    # q n_s v_R is the Richardson law A* T^2 exp(-phi_B / V_t)
    assert schottky.saturation_current_density(1.2, 300.0) == pytest.approx(
        146.0 * 300.0**2 * np.exp(-1.2 / V_t), rel=1e-12
    )


def test_barrier_lowering_closed_form():
    E = np.array([0.0, 1.13e5, 1e6])
    expected = np.sqrt(1.602e-19 * E / (4 * np.pi * 9.7 * 8.854e-14))
    np.testing.assert_allclose(schottky.barrier_lowering(E), expected, rtol=1e-12)
    J = schottky.reverse_leakage(PHI, E, 300.0, "image_force")
    # Richardson law over the lowered barrier
    np.testing.assert_allclose(
        J, schottky.saturation_current_density(PHI - expected, 300.0), rtol=1e-10
    )


@pytest.mark.parametrize("model", ["te", "image_force", "tfe"])
def test_reverse_leakage_zero_field_limit(model):
    T = np.array([150.0, 300.0, 600.0])
    np.testing.assert_allclose(
        schottky.reverse_leakage(PHI, 0.0, T, model),
        schottky.saturation_current_density(PHI, T),
        rtol=1e-12,
    )


@pytest.mark.parametrize("model", ["image_force", "tfe"])
def test_reverse_leakage_is_monotonic_in_field_and_temperature(model):
    for T in (150.0, 300.0, 600.0):
        E = np.linspace(0.0, 0.699 * schottky.critical_field(PHI, T), 400)
        assert np.all(np.diff(schottky.reverse_leakage(PHI, E, T, model)) > 0)
    for E in (0.0, 1e5, 5e5):  # inside the tfe domain from 200 K up
        J = schottky.reverse_leakage(PHI, E, np.linspace(200.0, 600.0, 200), model)
        assert np.all(np.diff(J) > 0)


def test_critical_field_published_value():
    """Hatakeyama, arXiv:2611.32146, Fig. 5: 1.475 MV/cm (1.0 eV, 300 K, 0.31 m0)."""
    assert schottky.critical_field(1.0, 300.0) == pytest.approx(1.475e6, rel=1e-3)


@pytest.mark.parametrize("phi", [0.8, PHI, 2.0])
@pytest.mark.parametrize("T", [100.0, 300.0, 450.0, 600.0])
def test_tfe_against_the_numerical_wkb_integral(phi, T):
    """5 % where the closed form is valid; below 1.4 E_0 it is low by at most 11 %."""
    E_0, E_max = schottky.tunnelling_field(T), 0.6999 * schottky.critical_field(phi, T)

    def error(E):
        ref = np.array([schottky_wkb_current(phi, e, T) for e in E])
        return schottky.reverse_leakage(phi, E, T, "tfe") / ref - 1

    assert np.abs(error(np.linspace(1.4 * E_0, E_max, 12))).max() < 0.05
    low = error(E_0 * np.linspace(0.05, 1.4, 12))
    assert -0.11 < low.min() and low.max() < 0


def test_reverse_leakage_refuses_what_it_does_not_model():
    # 2 MV/cm at 300 K is field emission: the closed form would be 20 times too high
    with pytest.raises(ValueError, match="valid up to"):
        schottky.reverse_leakage(PHI, 2e6, 300.0, "tfe")
    for kw in (
        dict(barrier_eV=0.5),
        dict(T=700.0),
        dict(E_surface=-1e5),
        dict(E_surface=np.nan),
        dict(model="fe"),
    ):
        with pytest.raises(ValueError):
            schottky.reverse_leakage(
                **{"barrier_eV": PHI, "E_surface": 1e5, "T": 300.0, "model": "tfe"} | kw
            )


def test_uniform_epi_capacitance_follows_the_mott_schottky_law():
    """1/C^2 = 2 (V_bi + V_R - V_t) / (q eps N_D): slope gives N_D, intercept V_bi - V_t."""
    V = np.linspace(0.0, -5.0, 11)  # W <= 2.6 um: far from the n+
    _, pb = _uniform_batch()
    sw = reverse_sweep(pb, V, 0.0, EPI)
    assert sw.converged.all()
    slope, icpt = np.polyfit(-V, 1.0 / sw.C[:, 0] ** 2, 1)
    assert 2.0 / (Q * EPS * slope) == pytest.approx(N_D, rel=2e-4)
    V_t = thermal_voltage(300.0)
    V_bi = schottky.built_in_potential(PHI, N_D, 300.0)
    assert icpt / slope == pytest.approx(V_bi - V_t, abs=1e-3)
    # the barrier moves the intercept one to one
    _, pb2 = _uniform_batch(barrier=PHI + 0.3)
    sw2 = reverse_sweep(pb2, V, 0.0, EPI)
    slope2, icpt2 = np.polyfit(-V, 1.0 / sw2.C[:, 0] ** 2, 1)
    assert icpt2 / slope2 - icpt / slope == pytest.approx(0.3, abs=1e-4)


def test_uniform_epi_depletion_width_and_surface_field():
    V = np.array([0.0, -2.0, -5.0])
    x, pb = _uniform_batch()
    sw = reverse_sweep(pb, V, 0.0, EPI, keep_psi=True)
    V_t = thermal_voltage(300.0)
    drop = schottky.built_in_potential(PHI, N_D, 300.0) - V - V_t
    # surface field: first integral of Poisson, E_s^2 = 2 q N_D (V_bi + V_R - V_t) / eps
    E_s = (sw.psi[:, 0, 1] - sw.psi[:, 0, 0]) / (x[1] - x[0])
    assert E_s == pytest.approx(np.sqrt(2 * Q * N_D * drop / EPS), rel=1e-3)
    # depletion edge (n / N_D = 0.5): the depletion-approximation width less ~1 Debye length
    W_da = np.sqrt(2 * EPS * drop / (Q * N_D))
    L_D = np.sqrt(EPS * V_t / (Q * N_D))
    assert np.all(np.abs(sw.W[:, 0] - W_da) < 1.5 * L_D)
    assert sw.W[:, 0] == pytest.approx(W_da, rel=0.03)


# ---------------------------------------------------------------- devsim cross-check

_UNIFORM = dict(
    doping_profile="uniform", N_D=N_D, buffer_thickness_cm=None, buffer_end_doping=None
)


def _engine_kwargs(config):
    return device_kwargs(config, schottky=True)


@pytest.mark.parametrize(
    "config",
    [
        etna.schottky_config(PHI),  # default graded stack
        etna.schottky_config(1.7, doping_profile="uniform", N_D=2e14, T=350.0),
        # the corners of the accepted barrier range, at the engine's temperature limits
        etna.schottky_config(schottky.BARRIER_RANGE_EV[0], T=150.0),
        etna.schottky_config(schottky.BARRIER_RANGE_EV[1], T=450.0),
    ],
    ids=["default-stack", "uniform-350K", "0.8eV-150K", "2.0eV-450K"],
)
def test_engine_matches_devsim_cv_potential_and_cce(config):
    from etna.api import simulation as sim

    kw = _engine_kwargs(config)
    pb, x = sim._engine_batch([kw])
    sw = reverse_sweep(pb, BIASES, 0.0, EPI, keep_psi=True)
    assert sw.converged.all()
    name = f"sch_{uuid.uuid4().hex[:6]}"
    info = create_dd_device(device_name=name, **kw)
    try:
        get = lambda key: np.array(
            devsim.get_node_model_values(device=name, region="sic", name=key)
        )
        assert np.array_equal(get("x"), x)
        assert not get("Acceptors").any()
        ref = cv_sweep(info, BIASES)
        assert not ref["truncated"]
        assert sw.W[:, 0] == pytest.approx(ref["depletion_widths"], rel=1e-9, abs=1e-12)
        assert sw.C[:, 0] == pytest.approx(ref["capacitance"], rel=1e-6)
        assert np.max(np.abs(sw.psi[-1, 0] - get("Potential"))) < 1e-10
    finally:
        devsim.delete_device(device=name)
    Vc = np.array([-1.0, -10.0, -40.0])
    G = alpha_generation(x, 0.0, ALPHA_RANGE_SIC_CM, 1e18, epi_end=EPI)
    cce = cce_sweep(pb, Vc, 0.0, G, T=[config.T], N_A=[config.N_A])
    dev_kw = dict(kw)
    ref = cce_vs_bias(
        V_range=Vc,
        epi_thickness_cm=dev_kw.pop("epi_thickness_cm"),
        device_kwargs=dev_kw,
    )
    assert cce.converged.all() and not ref["truncated"]
    assert cce.cce[:, 0] == pytest.approx(ref["cce_values"], abs=1e-8)


def test_builders_refuse_inconsistent_schottky_keywords():
    x = node_positions(EPI, 1e-4, NP)
    with pytest.raises(ValueError, match="junction_pos=0"):
        make_batch(
            x, 1e-4, 1e19, N_D, N_D, 1e-4,
            nplus=(EPI, 1e19), buffer=None, schottky_barrier_eV=PHI,
        )  # fmt: skip
    with pytest.raises(ValueError, match="substrate_thickness_cm=0"):
        create_sic_device(device_name="sch_bad", schottky_barrier_eV=PHI, **_UNIFORM)
    with pytest.raises(NotImplementedError, match="incomplete_ionization"):
        create_sic_device(
            device_name="sch_ii", schottky_barrier_eV=PHI, substrate_thickness_cm=0.0,
            incomplete_ionization=True, **_UNIFORM,
        )  # fmt: skip


# ---------------------------------------------------------------- config and facades


def _schottky(**kw):
    return etna.schottky_config(kw.pop("schottky_barrier_eV", PHI), **kw)


def test_config_contract():
    assert DeviceConfig().anode == "p+" and DeviceConfig().schottky_barrier_eV is None
    c = _schottky()
    assert c.substrate_thickness_um == 0.0
    kw = device_kwargs(c, schottky=True)
    assert kw["schottky_barrier_eV"] == PHI and kw["substrate_thickness_cm"] == 0.0
    assert "schottky_barrier_eV" not in device_kwargs(DeviceConfig())
    with pytest.raises(NotImplementedError, match="anode='schottky'"):
        device_kwargs(c)
    for bad, match in (
        (dict(schottky_barrier_eV=None), "requires schottky_barrier_eV"),
        (dict(schottky_barrier_eV=0.2), "requires schottky_barrier_eV"),
        (dict(anode="Schottky"), "anode must be one of"),
        (dict(anode="p+"), "not used by anode='p\\+'"),
        (dict(substrate_thickness_um=0.3), "set substrate_thickness_um=0"),
        (
            dict(
                nplus_thickness_um=None,
                buffer_thickness_um=None,
                buffer_end_doping=None,
            ),
            "requires the n\\+ layer",
        ),
        (dict(incomplete_ionization=True), "exclusive"),
    ):
        with pytest.raises(ValueError, match=match):
            dataclasses.replace(c, **bad)
    with pytest.raises(ValueError, match="substrate_thickness_um"):
        dataclasses.replace(c, anode="p+", schottky_barrier_eV=None)  # p+ needs a layer
    # a sweep of the p+ thickness on a Schottky device fails instead of doing nothing
    sweep = etna.ParametricSweep(c, "substrate_thickness_um", [0.3, 1.0], etna.run_cv)
    assert all("error" in r.metadata for r in sweep.run())
    from etna.measurements import device_rebuild_code

    code = device_rebuild_code(c)
    assert "anode='schottky'" in code and f"schottky_barrier_eV={PHI}" in code


def test_run_cv_field_cce_on_the_engine_and_on_devsim():
    c = _schottky()
    cv = etna.run_cv(c, 0.0, -50.0, 11)
    assert cv.metadata["solver"] == "batched" and cv.metadata["validated_domain"]
    assert np.all(np.diff(cv.y) < 0)
    # less built-in potential than the p+ junction: narrower at 0 V, same plateau
    ref = etna.run_cv(DeviceConfig(), 0.0, -50.0, 11)
    assert cv.y[0] > 2 * ref.y[0]
    assert cv.y[-1] == pytest.approx(ref.y[-1], rel=5e-3)
    assert [r.y.tolist() for r in etna.run_cv_batch([c], 0.0, -50.0, 11)] == [
        cv.y.tolist()
    ]
    cce = etna.run_cce(c, -1.0, -40.0, 4)
    assert cce.metadata["solver"] == "batched"
    assert np.all(np.diff(cce.y) > 0) and 0.99 < cce.y[-1] <= 1.0
    f = etna.run_field(c, -20.0)
    assert f.metadata["solver"] == "batched"
    assert f.x[0] == 0.0 and f.y[0] > 5e4  # the field peaks at the metal
    assert not (f.mesh.node_values["NetDoping"] < 0).any()  # no p+ layer
    d = etna.run_field(c, -20.0, solver="devsim")
    assert d.metadata["solver"] == "devsim"
    assert d.metadata["potential"] == pytest.approx(f.metadata["potential"], abs=1e-9)
    for key in ("Electrons", "Holes"):
        assert d.mesh.node_values[key] == pytest.approx(
            f.mesh.node_values[key], rel=1e-6, abs=1e-30
        )


def test_dark_current_is_generation_plus_thermionic_emission_diffusion():
    """Low barrier, uniform epi: the emission over the barrier dominates and equals the
    Crowell-Sze value J_sat / (1 + v_R / v_D), below the Richardson saturation current."""
    c = _schottky(schottky_barrier_eV=0.9, doping_profile="uniform", N_D=N_D)
    r = etna.run_dark_current(c, -5.0, -100.0, 6)
    md = r.metadata
    assert md["solver"] == "batched"
    emission = (r.y - (md["I_SRH"] + md["I_TAT"] + md["I_SRV"])) / c.area_cm2
    J_sat = schottky.saturation_current_density(0.9, c.T)
    assert np.all(emission > 0.9 * J_sat) and np.all(emission < J_sat)
    assert np.all(emission > 10 * (r.y / c.area_cm2 - emission))  # it dominates
    assert np.all(np.diff(emission) > 0)  # v_D grows with the surface field
    # v_D = mu V_t / int exp(-(psi - psi_0) / V_t) dx on the solved potential
    V_t = thermal_voltage(c.T)
    mu = mobility_caughey_thomas_T(N_D, c.T, "electron", SiC4H_Parameters())
    v_R = schottky.recombination_velocity(c.T)
    for V, J in zip(r.x, emission):
        f = etna.run_field(c, float(V))
        x, psi = f.x * 1e-4, f.metadata["potential"]
        v_D = mu * V_t / np.trapezoid(np.exp(-(psi - psi[0]) / V_t), x)
        assert J == pytest.approx(J_sat / (1.0 + v_R / v_D), rel=5e-3)
    # the devsim contact (same boundary condition, devsim's own assembly) agrees
    ref = etna.run_dark_current(c, -5.0, -100.0, 6, solver="devsim")
    assert ref.metadata["solver"] == "devsim"
    assert ref.y == pytest.approx(r.y, rel=1e-7)
    # a high barrier leaves the generation current of the epi
    hi = etna.run_dark_current(
        dataclasses.replace(c, schottky_barrier_eV=1.8), -5.0, -100.0, 6
    )
    gen = hi.metadata["I_SRH"] + hi.metadata["I_TAT"] + hi.metadata["I_SRV"]
    assert hi.y == pytest.approx(gen, rel=2e-3)


def test_run_cce_refuses_a_leaky_contact():
    with pytest.raises(ValueError, match="thermionic leakage"):
        etna.run_cce(_schottky(schottky_barrier_eV=0.8), -10.0, -40.0, 3)
    with pytest.raises(ValueError, match="thermionic leakage"):
        etna.run_cce(_schottky(T=450.0), -10.0, -40.0, 3)


def test_fused_carrier_solve_equals_numpy_reference_with_the_thermionic_row():
    from etna.core.batched import transport as tr

    _, pb = _uniform_batch(barrier=0.9)
    res = pb.solve(pb.neutral_guess(0.0, 5.0), V_cathode=5.0)
    assert res.converged.all()
    cb = tr.ContinuityBatch(pb, 1000.0, 100.0, 1e-7, 1e-7)
    assert cb.s_n[0] == Q * schottky.recombination_velocity(300.0)
    psi_T, p_T = res.psi.T.copy(), res.p.T.copy()
    G = np.zeros_like(psi_T)
    denom = 1e-7 * (res.n.T + pb.n_i) + 1e-7 * (p_T + pb.n_i)
    x = cb._solve_carrier(psi_T, p_T, "n", G, denom, cb.n_bc)
    ref = cb._solve_carrier_numpy(psi_T, p_T, "n", G, denom, cb.n_bc)
    np.testing.assert_allclose(x, ref, rtol=1e-12, atol=0.0)
    assert 0.0 < x[0, 0] < cb.n_bc[0, 0]  # below n_s: electrons are drawn out


def test_build_device_is_1d_only_for_schottky():
    info = build_device(_schottky())
    try:
        assert info["schottky_barrier_eV"] == PHI and info["junction_pos"] == 0.0
    finally:
        devsim.delete_device(device=info["device_name"])
    with pytest.raises(NotImplementedError, match="anode='schottky'"):
        build_device(_schottky(half_width_um=50.0))


def _refused():
    """Every public entry point that does not implement the Schottky anode."""
    from etna import export, measurements
    from etna.design import evaluate_configs
    from tests._measurement_synth import cv_csv

    c = _schottky()
    c2 = _schottky(half_width_um=50.0)
    cv = measurements.load_cv_csv(
        io.StringIO(cv_csv([0.0, -5.0, -10.0, -20.0], [3e-10, 8e-11, 4e-11, 3.6e-11]))
    )
    return {
        "run_field 2D": lambda: etna.run_field(c2, -20.0),
        "run_cce_tilted_alpha": lambda: etna.run_cce_tilted_alpha(c),
        "run_radiation_damage": lambda: etna.run_radiation_damage(c),
        "run_temperature_sweep": lambda: etna.run_temperature_sweep(c),
        "run_temperature_sweep dd": lambda: etna.run_temperature_sweep(c, method="dd"),
        "run_flash_recombination": lambda: etna.run_flash_recombination(c),
        "run_flash_pulse_scan": lambda: etna.run_flash_pulse_scan(
            c, doses_per_pulse_Gy=[1.0], pulse_widths_s=[1e-6]
        ),
        "run_transient": lambda: etna.run_transient(c),
        "run_track_event": lambda: etna.run_track_event(c),
        "run_track_cce_let": lambda: etna.run_track_cce_let(c),
        "run_tilted_alpha_track": lambda: etna.run_tilted_alpha_track(c),
        "run_field_3d": lambda: etna.run_field_3d(c),
        "run_breakdown": lambda: etna.run_breakdown(c),
        "run_avalanche": lambda: etna.run_avalanche(c),
        "run_transit_time": lambda: etna.run_transit_time(c),
        "run_uq": lambda: etna.run_uq(c, "cce"),
        "run_design": lambda: etna.run_design(c),
        "evaluate_configs": lambda: evaluate_configs([c]),
        "build_spec": lambda: export.build_spec(c),
        "stack_layers": lambda: export.stack_layers(c),
        "cross_section_svg": lambda: export.cross_section_svg(c),
        "invert_cv": lambda: measurements.invert_cv(cv, c),
    }


@pytest.mark.parametrize("name", sorted(_refused()))
def test_every_other_entry_point_refuses_the_schottky_anode(name):
    with pytest.raises(NotImplementedError, match="anode='schottky'"):
        _refused()[name]()


def test_run_all_reports_the_refusal_per_section():
    report = etna.run_all(_schottky(), sections=("temperature",))
    section = report.get("temperature")
    assert section.status == "error" and "anode='schottky'" in section.reason


# ---------------------------------------------------------------- app pages


def _page(module):
    import importlib

    importlib.import_module(f"app.workflows.{module}").render()


@pytest.mark.parametrize("module", ["cv", "field_map", "cce", "dark_current"])
def test_app_pages_of_the_implemented_facades_run_a_schottky_device(module):
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_function(_page, args=(module,), default_timeout=300)
    at.session_state["device_config"] = _schottky()
    at.run()
    at.button[0].click()
    at.run()
    assert at.exception == [] and [e.value for e in at.error] == []
    results = [v for k, v in at.session_state.filtered_state.items() if "result" in k]
    assert results


@pytest.mark.parametrize(
    "module", ["radiation_damage", "flash", "batch_sweep", "export"]
)
def test_app_pages_of_p_plus_only_facades_stop_on_a_schottky_device(module):
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_function(_page, args=(module,), default_timeout=300)
    at.session_state["device_config"] = _schottky()
    at.run()
    assert at.exception == []
    assert any("models the p+ anode only" in w.value for w in at.warning)
    assert len(at.button) == 0


def test_only_the_implemented_app_pages_opt_in_to_the_schottky_anode():
    """Only the pages of the implemented facades (plus Home, which prints the config,
    and Microdosimetry, which does not use the device) opt in to a Schottky config."""
    import pathlib

    opted_in = {
        path.stem
        for path in pathlib.Path("app/workflows").glob("*.py")
        if "require_config(schottky=True)" in path.read_text()
    }
    assert opted_in == {
        "cv", "cce", "field_map", "dark_current", "home", "microdosimetry",
    }  # fmt: skip


def _schottky_page(name):
    from streamlit.testing.v1 import AppTest

    def page(name):
        import importlib

        importlib.import_module(f"app.workflows.{name}").render()

    at = AppTest.from_function(page, args=(name,), default_timeout=60)
    at.session_state["device_config"] = etna.schottky_config(1.32)
    at.run()
    assert not at.exception
    return at


def test_microdosimetry_page_is_not_blocked_by_the_anode():
    """The spectrum does not use the device stack."""
    at = _schottky_page("microdosimetry")
    assert any(b.label == "Run simulation" for b in at.button)


def test_dark_current_page_says_the_leakage_is_a_lower_bound():
    at = _schottky_page("dark_current")
    assert any("lower bound" in w.value for w in at.warning)
