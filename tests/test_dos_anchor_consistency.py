"""The n_i anchor versus the unanchored N_C, N_V (THEORY 2.2, open item of 2026-10-21).

The solvers use n_i(300 K) = 5.0e-9 cm^-3, while ``effective_dos`` returns the
first-principles N_C, N_V, so n_i^2 = 0.34 N_C N_V exp(-E_g / kT). The question was whether
this factor makes the trap occupancy or the incomplete ionization inconsistent.

Result pinned here: it does not. The anchor is equivalent to an effective gap ~28 meV
above ``bandgap(T)``; every level is referenced to ONE band edge with that band's N_C or
N_V, and the trap module derives p1 from the solver's n_i, so detailed balance holds
exactly. What does depend on the anchor is the hole emission of deep levels (p1), i.e. the
steady-state charge of a depleted region; its size is pinned in the last test.
"""

import numpy as np
import pytest

from etna.core import incomplete_ionization as ii
from etna.core import radiation_traps as rt
from etna.core.sic_material import compute_ni, effective_dos, intrinsic_concentration

T = 300.0
N_I, NC, NV, E_G = intrinsic_concentration(T)
V_T = rt._solver_vt(T)
# first-principles n_i of the same N_C, N_V, E_g with the solvers' kT/q
N_I_RAW = float(np.sqrt(NC * NV) * np.exp(-E_G / (2.0 * V_T)))
MODELS = {"burin_table": rt.DEFAULT_TRAP_MODEL, "auto": rt.resolve_traps("auto")}


def test_anchor_factor_and_effective_gap():
    assert (NC, NV) == effective_dos(T)
    # THEORY 2.2 quotes 0.343 (0.585^2), evaluated with compute_ni's kT (CODATA k_B since
    # the constants unification; it was 0.344 with the old rounded k_B)
    assert (N_I / compute_ni(T)[0]) ** 2 == pytest.approx(0.3425, abs=5e-4)
    # with the solvers' kT/q the same ratio is 0.338
    factor = N_I**2 / (NC * NV * np.exp(-E_G / V_T))
    assert factor == pytest.approx(0.338, abs=1e-3)
    # i.e. the solver's n_i is that of a gap 28 meV above bandgap(T)
    E_g_eff = V_T * np.log(NC * NV / N_I**2)
    assert E_g_eff - E_G == pytest.approx(0.0281, abs=3e-4)


@pytest.mark.parametrize("name", sorted(MODELS))
def test_trap_emission_densities_obey_the_solver_mass_action(name):
    f = rt.trap_fields(MODELS[name], 1e13, np.ones(3, bool), T, N_I)
    np.testing.assert_allclose(f.n1 * f.p1, N_I**2, rtol=1e-12)
    # n1 is referenced to the conduction band with the unanchored N_C
    E = np.array([row["E"] for row in rt.level_table(MODELS[name])])
    np.testing.assert_allclose(f.n1[:, 0], NC * np.exp(-E / V_T), rtol=1e-12)


def test_trap_occupancy_detailed_balance_at_equilibrium():
    """With n p = n_i^2 the SRH occupancy is the Fermi-Dirac one seen from EITHER band,
    whatever the capture ratio r, and the net capture rate vanishes."""
    f = rt.trap_fields(rt.DEFAULT_TRAP_MODEL, 1e13, np.ones(7, bool), T, N_I)
    assert not f.multilevel
    n = np.geomspace(1e-6, 1e16, 7)
    p = N_I**2 / n
    occ = rt.occupancy(f, n, p)
    np.testing.assert_allclose(occ, 1.0 / (1.0 + f.n1 / n), rtol=1e-12)
    np.testing.assert_allclose(occ, f.p1 / (p + f.p1), rtol=1e-12)
    # net electron capture (per unit c_n N_t) relative to the gross rate, where the
    # empty fraction 1 - occ is not lost to rounding
    sel = occ < 0.5
    gross = n * (1.0 - occ) + f.n1 * occ
    net = n * (1.0 - occ) - f.n1 * occ
    assert sel.any() and np.max(np.abs(net[sel]) / gross[sel]) < 1e-9


def test_incomplete_ionization_does_not_see_the_anchor():
    """Donors are referenced to N_C and n, acceptors to N_V and p: the neutral-state
    majority densities and ionized dopants are the same for the anchored and the
    first-principles n_i (only the minority density scales with n_i^2)."""
    fields = ii.ionization_fields(
        np.array([0.0, 1e14, 1e19]), np.array([1e19, 0.0, 0.0]), T
    )
    n_a, p_a, Dp_a, Am_a = ii.neutral_state(fields, N_I)
    n_r, p_r, Dp_r, Am_r = ii.neutral_state(fields, N_I_RAW)
    np.testing.assert_allclose(Dp_a, Dp_r, rtol=1e-9)
    np.testing.assert_allclose(Am_a, Am_r, rtol=1e-9)
    np.testing.assert_allclose(p_a[0], p_r[0], rtol=1e-9)
    np.testing.assert_allclose(n_a[1:], n_r[1:], rtol=1e-9)
    np.testing.assert_allclose(n_a * p_a, N_I**2, rtol=1e-9)
    np.testing.assert_allclose(n_r * p_r, N_I_RAW**2, rtol=1e-9)
    assert 0.02 < Am_a[0] / 1e19 < 0.04  # the p+ is partially ionized: a real test


@pytest.mark.parametrize(
    "name, anchored, raw", [("burin_table", 1.432, 1.189), ("auto", 1.574, 1.526)]
)
def test_depleted_steady_state_charge_sensitivity_to_the_anchor(name, anchored, raw):
    """The one observable that the anchor moves: p1 = n_i^2 / n1 sets the hole emission,
    hence the steady-state occupancy of the deepest level (EH6/7, Ec - 1.6 eV) with
    n = p = 0. Net introduced space charge per neq (cm^-1), anchored versus the
    first-principles n_i: -17 % for the Burin table, -3 % for the default preset. A
    sensitivity to the n_i anchor (an ETNA choice), not an inconsistency."""

    def rate(n_i):
        f = rt.trap_fields(MODELS[name], 1.0, np.array([True]), T, n_i)
        f_dep = rt.occupancy(f, np.zeros(1), np.zeros(1))
        return float((f.N_t * (f.don - f_dep)).sum())

    assert rate(N_I) == pytest.approx(anchored, rel=2e-3)
    assert rate(N_I_RAW) == pytest.approx(raw, rel=2e-3)
