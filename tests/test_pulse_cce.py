"""Pulse-mode (charge-sensitive readout) CCE: capture rates, the two linear
single-carrier transport problems and the Ramo weighting field."""

from __future__ import annotations

import dataclasses
from types import SimpleNamespace

import numpy as np
import pytest

from etna import DeviceConfig, microdosimeter_config, run_radiation_damage
from etna.core.batched.material import Q, thermal_voltage
from etna.core.batched.poisson import PoissonBatch
from etna.core.batched.transport import ContinuityBatch
from etna.core.charge_collection import _pulse_taus, pulse_cce, weighting_field
from etna.core.physics_models import PhysicsModels
from etna.core.radiation_traps import (
    DEFAULT_TRAP_MODEL,
    capture_availability,
    capture_rates,
    level_table,
    occupancy,
    occupancy_lifetimes,
    trap_fields,
)
from etna.core.sic_material import SiC4H_Parameters, intrinsic_concentration


def _state(T=300.0, N=7):
    """A trap state with a partly filled level population on N nodes."""
    mask = np.ones(N, dtype=bool)
    mask[-1] = False
    fl = trap_fields(
        DEFAULT_TRAP_MODEL, 1e14, mask, T, intrinsic_concentration(T)[0]
    )
    f = occupancy(fl, np.logspace(2, 14, N), np.full(N, 1e6))
    return fl, f, mask


# ------------------------------------------------------------------ capture rates
def test_capture_rates_are_the_occupancy_lifetime_rates():
    fl, f, mask = _state()
    rate_n, rate_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0)
    assert rate_n.shape == rate_p.shape == mask.shape
    tn, tp = occupancy_lifetimes(DEFAULT_TRAP_MODEL, fl, f, mask, 300.0, 1e-6, 1e-6)
    assert tn == 1.0 / (1.0 / 1e-6 + rate_n[mask].mean())
    assert tp == 1.0 / (1.0 / 1e-6 + rate_p[mask].mean())
    zero = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0, integration_time_s=0.0)
    assert np.array_equal(zero[0], rate_n) and np.array_equal(zero[1], rate_p)


def test_capture_rates_drop_levels_that_reemit_within_the_integration_time():
    """Weight exp(-e t_int) per level, e_n = sigma_n v_n n1, e_p = sigma_p v_p p1
    written as r sigma_n v_n p1 (the convention of trap_diagnostics)."""
    fl, f, _ = _state()
    prm = SiC4H_Parameters()
    vn = np.sqrt(3 * 1.380649e-23 * 300.0 / (prm.m_e_dos * 9.1093837e-31)) * 100.0
    rows = level_table(DEFAULT_TRAP_MODEL)
    sn = np.array([r["sigma_n"] for r in rows])[:, None]
    lo, up = capture_availability(fl, f)
    t_int = 1.2e-6
    e_n = sn * vn * fl.n1
    e_p = fl.r * sn * vn * fl.p1
    full_n, full_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0)
    got_n, got_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0, t_int)
    # per-level weights: the weighted sum over the unweighted per-level terms
    sp = np.array([r["sigma_p"] for r in rows])[:, None]
    vp = np.sqrt(3 * 1.380649e-23 * 300.0 / (prm.m_h_dos * 9.1093837e-31)) * 100.0
    want_n = (fl.N_t * sn * vn * lo * np.exp(-e_n * t_int)).sum(axis=0)
    want_p = (fl.N_t * sp * vp * up * np.exp(-e_p * t_int)).sum(axis=0)
    np.testing.assert_allclose(got_n, want_n, rtol=1e-4)
    np.testing.assert_allclose(got_p, want_p, rtol=1e-4)
    assert np.all(got_n <= full_n) and np.all(got_p <= full_p)
    gone_n, gone_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0, 1e200)  # e_p of the upper-half levels is tiny
    assert gone_n.max() == 0.0 and gone_p.max() == 0.0


# ------------------------------------------------------------------ pulse transport
N_I = intrinsic_concentration(300.0)[0]
MU_N, MU_P = 900.0, 120.0
UM = 1e-4


def _neutral_guess(pb):
    return pb.V_t[:, None] * np.arcsinh(pb.netdop / (2 * N_I))


def _diode(V_reverse, N=401, L=10 * UM):
    """p+ (1 um) / n- 1e15 / n+ (1 um) diode, frozen Poisson batch and dark state."""
    x = np.linspace(0.0, L, N)
    donors = np.where(x < UM, 0.0, np.where(x > L - UM, 1e18, 1e15))[None, :]
    acceptors = np.where(x < UM, 1e19, 0.0)[None, :]
    pb = PoissonBatch(x, donors, acceptors, N_I, thermal_voltage(300.0))
    psi = _neutral_guess(pb)
    for V in np.linspace(0.0, V_reverse, 41):
        r = pb.solve(psi, V_cathode=V, tol=1e-10)
        psi = r.psi
    return x, pb, psi


def test_weighting_field_integrates_to_one_and_is_1_over_W_when_depleted():
    x, pb, psi = _diode(200.0)
    E_w, ok = weighting_field(pb, psi, 200.0)
    assert ok.all()
    assert np.sum(E_w[:, 0] * np.diff(x)) == pytest.approx(1.0, abs=1e-8)
    xm = 0.5 * (x[1:] + x[:-1])
    interior = (xm > 2 * UM) & (xm < 8 * UM)
    np.testing.assert_allclose(E_w[interior, 0], 1.0 / (8 * UM), rtol=1e-2)


def test_weighting_field_vanishes_in_the_neutral_epi():
    x, pb, psi = _diode(0.0)
    E_w, _ = weighting_field(pb, psi, 0.0)
    xm = 0.5 * (x[1:] + x[:-1])
    neutral = (xm > 5 * UM) & (xm < 8 * UM)
    assert np.abs(E_w[neutral, 0]).max() < 1e-3 * E_w.max()


def test_pulse_cce_without_trapping_equals_the_dc_cce():
    x, pb, psi = _diode(20.0)
    G = np.where((x > 1.2 * UM) & (x < 6 * UM), 1e15, 0.0)
    cb = ContinuityBatch(pb, MU_N, MU_P, 1e3, 1e3)
    dc = cb.solve(psi, V_cathode=20.0, G=G, tol=1e-10)
    dc_cce = np.abs(dc.J_cathode) / (Q * np.trapezoid(G, x))
    cce, ok = pulse_cce(cb, psi, 20.0, G, 1e3, 1e3)
    assert ok.all()
    assert cce == pytest.approx(dc_cce, abs=1e-4)


@pytest.mark.parametrize("ratio", [0.2, 1.0, 5.0])
def test_pulse_cce_reproduces_hecht_in_a_uniform_field_slab(ratio):
    """Carriers generated at x0 in a slab of uniform field, drift length lambda = mu E
    tau: CCE = (le/L)(1 - e^-((L-x0)/le)) + (lh/L)(1 - e^-(x0/lh))."""
    L, V, N = 10 * UM, 100.0, 4001
    x = np.linspace(0.0, L, N)
    pb = PoissonBatch(
        x, np.full((1, N), 1e2), np.zeros((1, N)), N_I, thermal_voltage(300.0)
    )
    psi = pb.solve(_neutral_guess(pb), V_cathode=V, tol=1e-10).psi
    i0 = 1200
    G = np.zeros(N)
    G[i0] = 1e18
    lam = ratio * L
    E = V / L
    cb = ContinuityBatch(pb, MU_N, MU_P, 1e-9, 1e-9)
    cce, _ = pulse_cce(cb, psi, V, G, lam / (MU_N * E), lam / (MU_P * E))
    x0 = x[i0]
    want = ratio * (1 - np.exp(-(L - x0) / lam)) + ratio * (1 - np.exp(-x0 / lam))
    assert cce[0] == pytest.approx(want, abs=2e-3)


def test_pulse_cce_is_independent_of_the_generation_amplitude():
    x, pb, psi = _diode(20.0)
    G = np.where((x > 1.2 * UM) & (x < 6 * UM), 1.0, 0.0)
    cb = ContinuityBatch(pb, MU_N, MU_P, 1e-9, 1e-9)
    a, _ = pulse_cce(cb, psi, 20.0, 1e12 * G, 1e-9, 1e-8)
    b, _ = pulse_cce(cb, psi, 20.0, 1e18 * G, 1e-9, 1e-8)
    assert 0.0 < a[0] < 1.0
    assert a == pytest.approx(b, rel=1e-10)


# ------------------------------------------------------------------ fluence wiring
def _pulse_kw(**over):
    kw = dict(
        collection="pulse",
        integration_time_s=1.2e-6,
        models=PhysicsModels(high_field_mobility="ishikawa2025"),
    )
    kw.update(over)
    return kw


@pytest.mark.parametrize("name", ["default", "microdosimeter"])
def test_pristine_pulse_cce_matches_dc(name):
    cfg = DeviceConfig() if name == "default" else microdosimeter_config()
    phi = np.array([0.0])
    for V in (0.0, -2.0, -5.0, -10.0, -20.0, -40.0):
        dc = run_radiation_damage(cfg, fluences=phi, V_bias=V)
        pulse = run_radiation_damage(cfg, fluences=phi, V_bias=V, **_pulse_kw())
        assert pulse.y[0] == pytest.approx(dc.y[0], abs=2e-3), V


def test_pulse_mode_after_irradiation_loses_more_than_dc_and_records_itself():
    cfg, phi = DeviceConfig(), np.array([0.0, 1e14])
    kw = dict(fluences=phi, V_bias=-40.0, proton_energy_MeV=62.0)
    dc = run_radiation_damage(cfg, **kw)
    pulse = run_radiation_damage(cfg, **kw, **_pulse_kw())
    long = run_radiation_damage(cfg, **kw, **_pulse_kw(integration_time_s=1.0))
    assert pulse.y[1] < dc.y[1] - 5e-3
    assert long.y[1] >= pulse.y[1]  # longer integration recovers re-emitted charge
    assert dc.metadata["collection"] == "dc"
    assert pulse.metadata["collection"] == "pulse"
    assert pulse.metadata["integration_time_s"] == 1.2e-6
    assert pulse.metadata["physics_models"]["high_field_mobility"]["name"] == "ishikawa2025"


@pytest.mark.parametrize(
    "bad, match",
    [
        (dict(integration_time_s=None), "integration_time_s"),
        (dict(models=None), "high-field"),
        (dict(collection="ac"), "collection"),
    ],
)
def test_pulse_mode_refuses_missing_inputs(bad, match):
    with pytest.raises(ValueError, match=match):
        run_radiation_damage(DeviceConfig(), fluences=np.array([1e13]), **_pulse_kw(**bad))


def test_pulse_mode_needs_charged_traps_and_dc_takes_no_pulse_options():
    phi = np.array([1e13])
    legacy = dataclasses.replace(DeviceConfig(), radiation_traps=False)
    with pytest.raises(ValueError, match="charged-trap"):
        run_radiation_damage(legacy, fluences=phi, **_pulse_kw())
    with pytest.raises(ValueError, match="pulse"):
        run_radiation_damage(DeviceConfig(), fluences=phi, integration_time_s=1e-6)


def test_pulse_losses_on_the_de_napoli_like_diode():
    """Regression guard, NOT a validation (measured 0.070 and 0.225; the model fails the
    Gsponer alpha data, benchmarks EF-GSPONER-PULSE-ALPHA-1E15)."""
    dn = DeviceConfig(epi_thickness_um=20.0, doping_profile="uniform", N_D=1e14)
    r = run_radiation_damage(
        dn, fluences=np.array([0.0, 1.31e14, 7.29e14]), V_bias=-300.0,
        proton_energy_MeV=14.0, particle="neutron", **_pulse_kw(),
    )  # fmt: skip
    assert 1.0 - r.y[1:] / r.y[0] == pytest.approx([0.070, 0.274], abs=2e-3)


def test_baseline_trapping_time_keeps_the_region_type_after_full_donor_removal():
    """Direct donor removal empties the epi of donors at high fluence: the epi is
    still the n-type region (baseline tau_p = 600 ns), not a p-type one (1 ns)."""
    x = np.linspace(0.0, 10 * UM, 11)
    epi = x >= 1 * UM
    zero = np.zeros((1, x.size))
    ref = dict(info={"T": 300.0, "n_i": N_I}, x=x, epi_mask=epi)
    dark = dict(
        donors=zero, acceptors=zero, fluences_neq=np.array([0.0]),
        res=SimpleNamespace(n=zero + 1.0, p=zero + 1.0),
    )  # fmt: skip
    tau_n, tau_p = _pulse_taus(ref, dark, DEFAULT_TRAP_MODEL, 1e-6)
    want = np.where(epi, 6e-7, 1e-9)
    np.testing.assert_allclose(tau_n[:, 0], want)
    np.testing.assert_allclose(tau_p[:, 0], want)
