"""Independent first-principles spot checks of the core formulas (2026-12-09 audit).

Every reference below is recomputed in this file from the exact SI constants and the
textbook formula (or is a published table value quoted with its source), not taken
from etna. Tolerances are the size of the known rounding of the constants the solvers
keep (q = 1.602e-19 C, eps_0 = 8.854e-14 F/cm, h = 6.626e-34 J s, m_0 = 9.109e-31 kg:
1.1e-4, 2e-5, 1e-5, 4e-5 relative) or of the stated model approximation.

Measured values at the time of writing are in the comments.
"""

import numpy as np
import pytest

# exact SI 2019 / CODATA 2018
KB = 1.380649e-23  # J/K
QE = 1.602176634e-19  # C
H = 6.62607015e-34  # J s
M0 = 9.1093837015e-31  # kg
EPS0 = 8.8541878128e-14  # F/cm
NA = 6.02214076e23
KB_EV = KB / QE
ME_C2 = 0.51099895  # MeV
MP_C2 = 938.27208816  # MeV
R_E = 2.8179403262e-13  # cm


# ----------------------------------------------------------------- constants
def test_one_boltzmann_constant_everywhere():
    """A single k_B (etna.core.constants) behind every module that used its own."""
    from etna.core import (
        analytical,
        constants,
        dark_current,
        device,
        device2d,
        incomplete_ionization,
        radiation_damage,
        radiation_traps,
    )
    from etna.core.batched import material
    from etna.measurements import _common

    assert constants.K_B_J == KB
    assert constants.K_B_EV == pytest.approx(8.617333262145e-5, rel=1e-12)
    for value in (
        analytical.K_B,
        device.K_B_EV,
        device2d.K_B_EV,
        dark_current._K_B_EV,
        radiation_damage._K_B_EV,
        _common.K_B_EV,
    ):
        assert value == constants.K_B_EV
    for value in (
        device.K_B_J,
        device2d.K_B_J,
        radiation_damage._k_B_J,
        radiation_traps._K_B_J,
    ):
        assert value == constants.K_B_J
    # the eV form is exact: kT = 25.85200 meV at 300 K
    assert constants.K_B_EV * 300.0 == pytest.approx(0.0258519998, rel=1e-9)
    # one thermal voltage in every solver: k_B T / q with the solvers' rounded
    # q = 1.602e-19 C (25.85485 mV, 1.1e-4 above the exact value; THEORY 0.3)
    vt = KB * 300.0 / device.Q
    assert vt == pytest.approx(0.0258548502, rel=1e-9)
    for f in (
        material.thermal_voltage,
        radiation_traps._solver_vt,
        incomplete_ionization._thermal_voltage,
    ):
        assert f(300.0) == pytest.approx(vt, rel=1e-14)


def test_no_other_boltzmann_literal_in_the_package():
    """No module of etna/ defines its own Boltzmann constant any more."""
    import pathlib
    import re

    import etna

    root = pathlib.Path(etna.__file__).parent
    pat = re.compile(r"8\.617\d*e-0?5|1\.3806\d*e-23|1\.38e-23")
    hits = [
        f"{p.relative_to(root)}:{n}"
        for p in sorted(root.rglob("*.py"))
        if p.name != "constants.py"
        for n, line in enumerate(p.read_text().splitlines(), 1)
        if pat.search(line.split("#")[0])
    ]
    assert hits == []


# ----------------------------------------------------------------- material
@pytest.mark.parametrize("T", [250.0, 300.0, 400.0])
def test_effective_dos_and_ni_from_codata(T):
    """N_C,V = 2 (2 pi m kT / h^2)^1.5; n_i(T) / n_i(300) with the Varshni gap."""
    from etna.core.sic_material import (
        SiC4H_Parameters,
        compute_ni,
        intrinsic_concentration,
    )

    def dos(m_rel, T):
        return 2 * (2 * np.pi * m_rel * M0 * KB * T / H**2) ** 1.5 * 1e-6

    def eg(T):
        return 3.2965625 - 6.5e-4 * T**2 / (T + 1300.0)

    def ni(T):
        return np.sqrt(dos(0.77, T) * dos(1.0, T)) * np.exp(-eg(T) / (2 * KB_EV * T))

    n_i, NC, NV, E_g = compute_ni(T)
    # measured: N_C, N_V and n_i -3.1e-5 (rounded h and m_0)
    assert NC == pytest.approx(dos(0.77, T), rel=1e-4)
    assert NV == pytest.approx(dos(1.0, T), rel=1e-4)
    assert E_g == pytest.approx(eg(T), rel=1e-12)
    assert n_i == pytest.approx(ni(T), rel=1e-4)
    # the anchored n_i(T) = 5e-9 * ratio: the rounded h, m_0 cancel
    anchored = intrinsic_concentration(T, SiC4H_Parameters())[0]
    assert anchored == pytest.approx(5.0e-9 * ni(T) / ni(300.0), rel=1e-10)


def test_caughey_thomas_and_lifetime_values():
    from etna.core.sic_material import (
        SiC4H_Parameters,
        mobility_caughey_thomas,
        mobility_caughey_thomas_T,
        srh_lifetime,
    )

    # legacy perpendicular set (Ayalew Table 3.5), by hand: 821.889 / 117.67 cm2/Vs
    assert mobility_caughey_thomas(1e16) == pytest.approx(
        40.0 + 910.0 / (1.0 + (1e16 / 1.94e17) ** 0.61), rel=1e-12
    )
    assert mobility_caughey_thomas(1e16, "hole") == pytest.approx(
        15.9 + 109.1 / (1.0 + (1e16 / 1.76e19) ** 0.34), rel=1e-12
    )
    p = SiC4H_Parameters(mobility="legacy_perp")
    assert mobility_caughey_thomas_T(1e16, 350.0, "electron", p) == pytest.approx(
        40.0 + (950.0 * (350 / 300) ** -2.40 - 40.0) / (1.0 + (1e16 / 1.94e17) ** 0.61),
        rel=1e-12,
    )
    assert srh_lifetime(350.0, "electron") == pytest.approx(1e-9 * (350 / 300) ** 1.72)


# ----------------------------------------------------------------- electrostatics
def test_abrupt_junction_textbook_values():
    """V_bi = (kT/q) ln(N_A N_D / n_i^2), W = sqrt(2 eps V / (q N_D)), E_max = q N_D W / eps."""
    from etna.core import analytical as an

    v_bi = KB_EV * 300.0 * np.log(1e19 * 1e14 / 5e-9**2)  # 2.952634 V
    assert an.built_in_potential(1e19, 1e14, 5e-9, 300.0) == pytest.approx(
        v_bi, rel=1e-12
    )
    W = np.sqrt(2 * 9.7 * EPS0 * (v_bi + 10.0) / (QE * 1e14))  # 11.7842 um
    assert W * 1e4 == pytest.approx(11.784, abs=1e-3)
    # measured +4.5e-5: sqrt of the rounded q and eps_0
    assert an.depletion_width(v_bi, -10.0, 1e14) == pytest.approx(W, rel=1e-4)
    E_max = QE * 1e14 * W / (9.7 * EPS0)  # 2.1983e4 V/cm
    E = an.electric_field_profile(np.array([0.0]), v_bi, -10.0, 1e14)[0]
    assert abs(E) == pytest.approx(E_max, rel=1e-4)
    assert E_max * W / 2 == pytest.approx(
        v_bi + 10.0, rel=1e-12
    )  # area of the triangle


# ----------------------------------------------------------------- Hecht
@pytest.mark.parametrize("mu_tau", [1e-9, 1e-7, 1e-4])
def test_hecht_is_the_depth_average_of_the_single_pair_charge(mu_tau):
    """CCE = (1/d) int_0^d [le/d (1 - e^{-(d-x)/le}) + lh/d (1 - e^{-x/lh})] dx by
    quadrature (Ramo: a carrier drifting dx in a uniform field induces q dx / d)."""
    from etna.core.charge_collection import hecht_cce

    d, V = 10e-4, 40.0
    le, lh = mu_tau * V / d, 0.3 * mu_tau * V / d
    x = np.linspace(0.0, d, 400001)
    q = (le / d) * (1 - np.exp(-(d - x) / le)) + (lh / d) * (1 - np.exp(-x / lh))
    ref = np.trapezoid(q, x) / d
    got = float(hecht_cce(V, d, mu_e=1.0, tau_e=mu_tau, mu_p=0.3, tau_p=mu_tau))
    assert got == pytest.approx(ref, rel=1e-7)
    assert 0.0 < got < 1.0


# ----------------------------------------------------------------- stopping power
def _bethe_mass(E_MeV, Z_over_A, I_eV):
    """Bethe mass stopping power of a proton (MeV cm^2/g), no shell / density terms."""
    g = 1.0 + E_MeV / MP_C2
    b2 = 1.0 - 1.0 / g**2
    K = 4 * np.pi * NA * R_E**2 * ME_C2  # 0.307075 MeV cm^2/mol
    r = ME_C2 / MP_C2
    t_max = 2 * ME_C2 * b2 * g**2 / (1 + 2 * g * r + r**2)
    arg = 2 * ME_C2 * 1e6 * b2 * g**2 * t_max * 1e6 / I_eV**2
    return K * Z_over_A / b2 * (0.5 * np.log(arg) - b2)


@pytest.mark.parametrize("E", [10.0, 62.0, 100.0, 200.0])
def test_tabulated_stopping_powers_vs_bethe(E):
    """NIST tables vs the Bethe formula with the ICRU mean excitation energies
    (water 75 eV, Si 173 eV, amorphous C 81 eV), and the SiC -> water LET ratio."""
    from etna.core import stopping_power as sp

    water = _bethe_mass(E, 10.0 / 18.0153, 75.0)
    w_si = 28.0855 / (28.0855 + 12.011)
    assert sp.SIC_MASS_FRACTION_SI == pytest.approx(w_si, abs=1e-4)
    sic = w_si * _bethe_mass(E, 14 / 28.0855, 173.0) + (1 - w_si) * _bethe_mass(
        E, 6 / 12.011, 81.0
    )
    # measured: water -0.67 / -0.07 / -0.06 / -0.02 %, SiC -1.30 / -0.25 / -0.20 / -0.24 %
    # at 10 / 62 / 100 / 200 MeV (shell corrections, largest at low energy and high Z)
    tol_w, tol_sic = (0.01, 0.015) if E < 30 else (0.002, 0.004)
    assert float(sp.mass_stopping("proton", "water", E)) == pytest.approx(
        water, rel=tol_w
    )
    assert float(sp.sic_mass_stopping("proton", E)) == pytest.approx(sic, rel=tol_sic)
    kt = sp.kappa_table("proton", "water")
    kappa = float(np.interp(np.log(E), np.log(kt["energy_MeV"]), kt["kappa"]))
    # LET ratio water / SiC (linear, rho_SiC 3.21): 0.389 / 0.378 / 0.376 / 0.374, < 1
    assert kappa == pytest.approx(water / (sic * 3.21), rel=0.01)
    assert 0.36 < kappa < 0.40


def test_alpha_charge_and_dose_to_generation():
    from etna.core import stopping_power as sp
    from etna.core.generation_profiles import dose_rate_to_generation
    from etna.core.sic_material import SiC4H_Parameters

    # 1 Gy = 1 J/kg: rho 3.21e-3 kg/cm^3 / (7.8 eV per pair) = 2.5686e15 pairs/cm^3/Gy
    ref = 3.21e-3 / (7.8 * QE)
    assert dose_rate_to_generation(1.0) == pytest.approx(ref, rel=2e-4)  # rounded q
    # a stopped 5.486 MeV alpha: 7.033e5 pairs = 112.69 fC
    pairs = 5.486e6 / SiC4H_Parameters().E_pair_eV
    assert pairs * QE * 1e15 == pytest.approx(112.69, abs=0.01)
    # electron density of SiC: rho N_A (Z_Si + Z_C) / M_SiC
    assert sp.sic_electron_density_cm3() == pytest.approx(
        3.21 * NA * 20 / (28.0855 + 12.011), rel=1e-4
    )


# ----------------------------------------------------------------- avalanche
def test_impact_ionization_coefficients_and_independent_breakdown():
    """Published Chynoweth coefficients, and V_BD of a one-sided abrupt junction from an
    independent McIntyre integration over the triangular field (no solver)."""
    from etna.core.avalanche import breakdown_voltage
    from etna.core.batched.mesh import node_positions
    from etna.core.batched.sweeps import make_batch
    from etna.core.physics_models import IMPACT_IONIZATION, PhysicsModels

    niwa, hata = IMPACT_IONIZATION["niwa2015"], IMPACT_IONIZATION["hatakeyama2004"]
    E = 3.0e6

    def a_n(F):  # Niwa, Suda, Kimoto, IEEE TED 62, 3326 (2015), parallel to c
        return 1.43e5 * np.exp(-((4.93e6 / F) ** 2.37))

    def a_p(F):
        return 3.14e6 * np.exp(-((1.18e7 / F) ** 1.02))

    assert float(niwa.alpha(E, 300.0, "electron")) == pytest.approx(a_n(E), rel=1e-12)
    assert float(niwa.alpha(E, 300.0, "hole")) == pytest.approx(a_p(E), rel=1e-12)
    # Hatakeyama et al., APL 85, 1380 (2004), <0001>: 2939 and 81966 1/cm at 3 MV/cm
    assert float(hata.alpha(E, 300.0, "electron")) == pytest.approx(
        1.76e8 * np.exp(-3.30e7 / E), rel=1e-12
    )
    assert float(hata.alpha(E, 300.0, "hole")) == pytest.approx(
        3.41e8 * np.exp(-2.50e7 / E), rel=1e-12
    )

    N_D, eps = 1e16, 9.7 * EPS0

    def I_n(E_m):
        W = eps * E_m / (QE * N_D)
        x = np.linspace(0.0, W, 20001)
        F = np.maximum(E_m * (1 - x / W), 1.0)
        d = a_n(F) - a_p(F)
        phi = np.concatenate([[0.0], np.cumsum(0.5 * (d[1:] + d[:-1]) * np.diff(x))])
        return np.trapezoid(a_n(F) * np.exp(-phi), x), W

    lo, hi = 1e6, 6e6
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if I_n(mid)[0] < 1.0 else (lo, mid)
    E_c = 0.5 * (lo + hi)
    V_ref = 0.5 * E_c * I_n(E_c)[1]  # 1721 V, E_c 2.53 MV/cm, W 13.6 um

    sub, epi, npl = 0.3e-4, 30e-4, 1e-4
    x = node_positions(epi, sub, npl)
    pb = make_batch(
        x, sub, 1e19, N_D, N_D, 1e-4, 300.0, nplus=(sub + epi, 1e19), buffer=None
    )
    coef = PhysicsModels(impact_ionization="niwa2015").impact_coefficients(300.0)
    bd = breakdown_voltage(pb, coef)
    assert bd.converged[0]
    # measured: solver 1727.3 V / 2.531 MV/cm against 1721.0 V / 2.534 MV/cm here
    # (+0.36 % / -0.11 %: the solver has V_bi and the depletion of the p+ side)
    assert bd.V_BD[0] == pytest.approx(V_ref, rel=0.01)
    assert bd.E_max_V_cm[0] == pytest.approx(E_c, rel=0.01)
    # literature anchor: Konstantinov et al. 1997, E_c = 2.49e6 / (1 - 0.25 log10(N/1e16))
    assert E_c == pytest.approx(2.49e6, rel=0.05)


# ----------------------------------------------------------------- NIEL
def test_niel_normalisation_chain():
    """ASTM E722: D_n(1 MeV) = 95 MeV mb in Si = 2.037e-3 MeV cm^2/g; the three
    conventions differ only by the documented ratios."""
    from etna.core import niel_tables as nt
    from etna.core.radiation_damage import _loglog, hardness_table, niel_ratio_sic_si

    assert nt.NIEL_NEUTRON_1MEV_SI_MEV_CM2_G == pytest.approx(
        95e-27 * NA / 28.0855, rel=1e-12
    )
    assert nt.NIEL_NEUTRON_1MEV_SI_MEV_CM2_G == pytest.approx(2.0370e-3, rel=1e-4)
    # NJOY Si at 1 MeV reproduces the ASTM value (0.998)
    assert nt.NIEL_NEUTRON_1MEV_SI_NJOY_MEV_CM2_G == pytest.approx(
        nt.NIEL_NEUTRON_1MEV_SI_MEV_CM2_G, rel=5e-3
    )
    r_n = nt.R_N_SIC_SI_FISSION
    assert r_n == pytest.approx(1.0687, abs=1e-4)
    for E in (5.6, 62.0, 200.0):
        k_si = _loglog(E, hardness_table("proton", "si-neq"))
        k_dmg = _loglog(E, hardness_table("proton", "sic-damage"))
        k_1mev = _loglog(E, hardness_table("proton", "sic-1mev"))
        assert k_dmg == pytest.approx(k_si * niel_ratio_sic_si(E) / r_n, rel=1e-9)
        assert k_1mev / k_dmg == pytest.approx(
            r_n
            * nt.NIEL_NEUTRON_1MEV_SI_MEV_CM2_G
            / nt.NIEL_NEUTRON_1MEV_SIC_MEV_CM2_G,
            rel=1e-9,
        )
    assert _loglog(62.0, hardness_table("proton", "si-neq")) == pytest.approx(
        1.942, abs=1e-3
    )
    assert _loglog(62.0, hardness_table("proton", "sic-damage")) == pytest.approx(
        1.552, abs=1e-3
    )
    # a fission-like neutron fluence is the same number of "neq" in both conventions
    # (bin-averaged tables; lethargy grid in MeV): Watt-average ratio = r_n / r_n = 1
    from etna.core.neutron_niel import neutron_niel_table

    si = np.array(neutron_niel_table("si"))
    sic = np.array(neutron_niel_table("sic"))
    E, a, b = si[:, 0], 0.988, 2.249
    w = np.exp(-E / a) * np.sinh(np.sqrt(b * E)) * E  # Watt chi(E) dE on a log grid
    m = (E > 1e-3) & (E < 20.0)
    ratio = np.sum(w[m] * sic[m, 1]) / np.sum(w[m] * si[m, 1])
    assert ratio == pytest.approx(r_n, rel=5e-3)


# ----------------------------------------------------------------- dark current
def test_hurkx_field_from_codata():
    """F_Gamma = sqrt(24 m_t (kT)^3) / (q hbar) = 3.688e5 V/cm at 300 K, m_t = 0.25."""
    from etna.core.dark_current import tat_constants
    from etna.core.sic_material import SiC4H_Parameters

    ref = np.sqrt(24 * 0.25 * M0 * (KB * 300.0) ** 3) / (QE * H / (2 * np.pi)) / 100.0
    c = tat_constants(300.0, 5e-9, 3.26, SiC4H_Parameters())
    assert ref == pytest.approx(3.688e5, rel=1e-3)
    assert c["F_gamma"] == pytest.approx(ref, rel=3e-4)  # rounded q, hbar, m_0


@pytest.mark.parametrize("T", [250.0, 300.0, 400.0])
def test_tat_trap_densities_are_those_of_the_trap_module(T):
    """Z1/2 (Ec - 0.67 eV) has ONE n1 / p1: n1 = N_C exp(-(Ec - Et) / V_t), p1 =
    n_i^2 / n1 (Shockley-Read; detailed balance with the device's own n_i), in the
    dark-current model as in etna.core.radiation_traps. Until 2026-12-09 the
    dark-current model used n_i exp(+-(E_g/2 - E_t) / kT) (intrinsic level at midgap):
    n1 x0.71, p1 x1.41 of these."""
    from etna.core.dark_current import tat_constants
    from etna.core.radiation_traps import DEFAULT_TRAP_MODEL, level_table, trap_fields
    from etna.core.sic_material import SiC4H_Parameters, intrinsic_concentration

    p = SiC4H_Parameters()
    n_i, NC, _NV, E_g = intrinsic_concentration(T, p)
    c = tat_constants(T, n_i, E_g, p)
    rows = level_table(DEFAULT_TRAP_MODEL)
    (k,) = [i for i, r in enumerate(rows) if r["E"] == p.E_t == 0.67]
    f = trap_fields(DEFAULT_TRAP_MODEL, 1e12, np.ones(2, dtype=bool), T, n_i)
    assert c["n1_tat"] == pytest.approx(f.n1[k, 0], rel=1e-13)
    assert c["p1_tat"] == pytest.approx(f.p1[k, 0], rel=1e-13)
    # first principles, exact SI constants: N_C exp(-E_t / kT) within the rounding of
    # the solvers' q in V_t (exp(0.67 / kT * 1.1e-4) = 0.3 % at 300 K) and of h, m_0
    n1 = 2 * (2 * np.pi * 0.77 * 9.1093837015e-31 * KB * T / 6.62607015e-34**2) ** 1.5
    n1 *= 1e-6 * np.exp(-0.67 / (KB_EV * T))
    assert c["n1_tat"] == pytest.approx(n1, rel=5e-3)
    assert c["n1_tat"] * c["p1_tat"] == pytest.approx(n_i**2, rel=1e-13)
    # the old midgap form, for the record
    old_n1 = n_i * np.exp((E_g / 2 - 0.67) / (KB_EV * T))
    assert old_n1 / c["n1_tat"] == pytest.approx(0.71, abs=0.01)
