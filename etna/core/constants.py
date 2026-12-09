"""Physical constants shared by every module: one source for the Boltzmann constant.

SI 2019 exact values (CODATA 2018 / 2022, https://physics.nist.gov/cuu/Constants/):
k_B = 1.380649e-23 J/K and e = 1.602176634e-19 C are defining constants, so
k_B / e = 8.617333262...e-5 eV/K is exact too.

Until 2026-12-09 three rounded Boltzmann constants were in use (8.617e-5 eV/K,
1.3806503e-23 J/K [CODATA 1998] and 1.3806e-23 J/K), plus the product
8.617e-5 * 1.602e-19 = 1.38044e-23 J/K in ``compute_ni``: a spread of 1.5e-4.
CHANGELOG "Unreleased" lists every number that moved.

Scope: the Boltzmann constant only. NOT unified here:

- the solvers' elementary charge ``etna.core.device.Q`` = 1.602e-19 C (1.1e-4 below
  the exact value) and ``EPS_0`` = 8.854e-14 F/cm (2e-5 below). The solvers' thermal
  voltage is ``K_B_J * T / Q`` with that rounded Q: 25.85485 mV at 300 K, where the
  exact k_B T / e = ``K_B_EV * T`` is 25.85200 mV (1.1e-4 lower). ``compute_ni``,
  ``analytical.built_in_potential`` and the dark-current model use the exact
  ``K_B_EV``. Making the solvers exact was measured on 2026-12-09: it moves W(0 V) of
  the default device by -2.3e-4 (1.65473 -> 1.65435 um), breaks the "exact" C-V
  calibration identities (W = 1.7 / 9.5 um at 0 / -10 V of the n+ calibration record
  -> 1.69983 / 9.49994 um) and the 18.000 pA dark-current fit (-3.6e-5), i.e. it needs
  a recalibration of the doping presets and of N_t. Left as is, documented
  (docs/THEORY.md 0.3).
"""

K_B_J = 1.380649e-23  # J/K, Boltzmann constant (exact, SI 2019)
Q_E_EXACT = 1.602176634e-19  # C, elementary charge (exact, SI 2019); NOT the solvers' Q
K_B_EV = K_B_J / Q_E_EXACT  # eV/K = 8.617333262145e-5
