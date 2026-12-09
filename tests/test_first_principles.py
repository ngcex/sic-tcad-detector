"""Independent first-principles spot checks of the core formulas (2026-12-09 audit).

Every reference below is recomputed in this file from the exact SI constants and the
textbook formula (or is a published table value quoted with its source), not taken
from etna. Tolerances are the size of the known rounding of the constants the solvers
keep (q = 1.602e-19 C, eps_0 = 8.854e-14 F/cm, h = 6.626e-34 J s, m_0 = 9.109e-31 kg:
1.1e-4, 2e-5, 1e-5, 4e-5 relative) or of the stated model approximation.

Measured values at the time of writing are in the comments.
"""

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


# ----------------------------------------------------------------- dark current
@pytest.mark.parametrize("T", [250.0, 300.0, 400.0])
def test_tat_trap_densities_are_those_of_the_trap_module(T):
    """Z1/2 (Ec - 0.67 eV) has ONE n1 / p1: n1 = N_C exp(-(Ec - Et) / V_t), p1 =
    n_i^2 / n1 (Shockley-Read; detailed balance with the device's own n_i), in the
    dark-current model as in etna.core.radiation_traps. Until 2026-12-09 the
    dark-current model used n_i exp(+-(E_g/2 - E_t) / kT) (intrinsic level at midgap):
    n1 x0.71, p1 x1.41 of these."""
    import numpy as np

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
