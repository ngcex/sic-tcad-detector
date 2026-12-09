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
