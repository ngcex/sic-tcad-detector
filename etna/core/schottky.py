"""Schottky (metal / n- epi) anode: the thermionic-emission contact of both 1D solvers.

OPT-IN alternative to the p+ anode (the default, untouched). The metal sits directly on
the n- epi at x = 0 (no p+ layer). Boundary conditions at the contact node (the standard
drift-diffusion Schottky contact, Crowell-Sze thermionic emission-diffusion):

    psi = V_anode + V_t ln(n_s / n_i),       n_s = N_C exp(-phi_B / V_t)
    J_n = q v_R (n - n_s),                   v_R = A* T^2 / (q N_C)
    p   = n_i^2 / n_s                        (holes: swept into the metal, pinned)

carried by the batched engine (``etna.core.batched``, ``make_batch(schottky_barrier_eV=
...)``) and by the devsim builder (``create_sic_device(schottky_barrier_eV=...)``, the
cross-check reference). The electrostatics depend on phi_B only through the built-in
potential V_bi = phi_B - V_t ln(N_C / N_D) (``built_in_potential``). The reverse current
over the barrier comes out of the drift-diffusion solution: q n_s v_R = A* T^2
exp(-phi_B / V_t) (``saturation_current_density``) reduced by 1 / (1 + v_R / v_D), v_D
the effective diffusion velocity of the depleted layer.

Not modelled by the solvers: image-force barrier lowering, tunnelling (thermionic-field /
field emission, which dominates the measured reverse leakage of 4H-SiC Schottky diodes at
high field), barrier inhomogeneity, interface states and Fermi-level pinning, an
interfacial layer, a finite hole recombination velocity, forward conduction. The first two
only add current, so FOR A GIVEN uniform barrier and A* the solved emission current is a
lower bound of the emission of the contact. It is not a bound for a real contact whose
barrier or effective A* is not known: low-barrier patches raise the leakage, a smaller
effective A* reduces it. Nothing here is validated against a measurement.

Opt-in post-processing (no solver uses it): ``reverse_leakage`` gives the emission current
density of the contact at a solved surface field (``run_field``) with image-force lowering
OR with tunnelling through the triangular barrier. Verified against analytic limits and a
numerical WKB integral, NOT validated; an ideal-contact estimate, not a bound.

Sources (opened): M. Vivona, G. Greco, M. Spera, P. Fiorenza, F. Giannazzo, A. La Magna,
F. Roccaforte, "Ni Schottky barrier on heavily doped phosphorous implanted 4H-SiC",
arXiv:2102.08927 (sec. 3): unannealed Ni on an n-type 4H-SiC epilayer (N_D 1e16 cm^-3),
phi_B = 1.32 eV from a thermionic-emission fit of the forward I-V, "typically ... between
1.3 - 1.6 eV" for Ni on lightly doped epilayers, and A* = 146 A cm^-2 K^-2 "for 4H-SiC"
(their ref. [30], Roccaforte et al. 2003 J. Appl. Phys. 93, 9137, not opened here; their
own Richardson plot gave a much lower effective value, attributed to inhomogeneity).
W. Li, D. Jena, H. G. Xing, "A unified thermionic and thermionic-field emission (TE-TFE)
model for ideal Schottky reverse-bias leakage current", J. Appl. Phys. 131, 015702 (2022),
Eqs. (1), (4), (5) and the image-force lowering. T. Hatakeyama, arXiv:2611.32146 (sec. 3):
the triangular-barrier WKB integral, the critical field F_c and m_tun = 0.31 m0.
"""

from __future__ import annotations

import numpy as np

from etna.core.constants import K_B_J
from etna.core.device import EPS_0, Q
from etna.core.sic_material import SiC4H_Parameters, effective_dos

# A cm^-2 K^-2, effective Richardson constant of n-type 4H-SiC (Vivona et al., above)
RICHARDSON_4H_SIC = 146.0
# eV, unannealed Ni on a 1e16 cm^-3 4H-SiC epilayer, forward I-V TE fit (Vivona et al.,
# above). One contact of one paper: a real barrier depends on metal, surface preparation
# and anneal and must be measured (I-V / C-V) on the device being modelled.
BARRIER_NI_VIVONA_EV = 1.32
# eV, accepted range of DeviceConfig.schottky_barrier_eV: the range over which the two
# solvers were compared (tests/test_schottky.py), not a statement about real contacts
BARRIER_RANGE_EV = (0.8, 2.0)
HBAR = 1.054571817e-34  # J s
M_0 = 9.1093837e-31  # kg
# m0, constant electron tunnelling mass along the c axis in 4H-SiC (Hatakeyama, above; his
# energy-dependent mass falls from 0.32 to 0.22 m0 with depth, not modelled)
TUNNELLING_MASS = 0.31
# "tfe" is refused above this fraction of the critical field F_c, where the saddle point
# reaches the metal Fermi level and field emission takes over. Set by the comparison with
# the numerical WKB integral (tests/test_schottky.py), within 5 % over the box below.
TFE_MAX_FIELD_FRACTION = 0.7
TFE_T_RANGE_K = (100.0, 600.0)


def _thermal_voltage(T):
    return K_B_J * np.asarray(T, dtype=float) / Q  # V, as the solvers (rounded Q)


def _N_C(T):
    return np.vectorize(lambda t: effective_dos(float(t))[0])(T)


def surface_electron_density(barrier_eV, T):
    """n_s = N_C(T) exp(-phi_B / V_t) (cm^-3): electrons in equilibrium with the metal."""
    return _N_C(T) * np.exp(-np.asarray(barrier_eV, dtype=float) / _thermal_voltage(T))


def recombination_velocity(T, richardson=RICHARDSON_4H_SIC):
    """Thermionic recombination velocity v_R = A* T^2 / (q N_C) (cm/s)."""
    return richardson * np.asarray(T, dtype=float) ** 2 / (Q * _N_C(T))


def contact(barrier_eV, T):
    """(n_s, v_R) of the contact, the pair both solvers take (floats for scalar input)."""
    return surface_electron_density(barrier_eV, T), recombination_velocity(T)


def built_in_potential(barrier_eV, N_D, T):
    """V_bi = phi_B - V_t ln(N_C / N_D) (V) of a Schottky contact on a donor density N_D."""
    return _thermal_voltage(T) * np.log(N_D / surface_electron_density(barrier_eV, T))


def saturation_current_density(barrier_eV, T):
    """Thermionic-emission saturation current q n_s v_R = A* T^2 exp(-phi_B / V_t)
    (A/cm^2): the upper limit of the modelled reverse emission current (v_D >> v_R)."""
    return Q * surface_electron_density(barrier_eV, T) * recombination_velocity(T)


def barrier_lowering(E_surface):
    """Image-force lowering sqrt(q E / (4 pi eps)) (V) at the surface field magnitude
    ``E_surface`` (V/cm), with the static permittivity of the solvers."""
    E = np.asarray(E_surface, dtype=float)
    if not np.all(np.isfinite(E) & (E >= 0)):
        raise ValueError("E_surface must be a finite field magnitude >= 0 (V/cm)")
    return np.sqrt(Q * E / (4 * np.pi * SiC4H_Parameters().eps_r * EPS_0))


def tunnelling_field(T):
    """Characteristic field E_0 = 2 sqrt(2 m_t) (k T)^1.5 / (q hbar) (V/cm) of
    thermionic-field emission (Li et al.); 0.24 MV/cm at 300 K."""
    kT = Q * _thermal_voltage(T)
    return 2 * np.sqrt(2 * TUNNELLING_MASS * M_0) * kT**1.5 / (Q * HBAR) / 100


def critical_field(barrier_eV, T):
    """F_c = E_0 sqrt(phi_B / V_t) (V/cm): the thermionic-field / field emission limit."""
    return tunnelling_field(T) * np.sqrt(barrier_eV / _thermal_voltage(T))


def reverse_leakage(barrier_eV, E_surface, T, model="te"):
    """Reverse emission current density (A/cm^2) of an ideal contact at the surface field
    magnitude ``E_surface`` (V/cm). ``barrier_eV`` is the zero-field barrier.

    - "te": ``saturation_current_density``, no field dependence.
    - "image_force": the same over the barrier less ``barrier_lowering``.
    - "tfe": emission over plus tunnelling through the triangular barrier (Li et al., no
      image force), so at low field it can be below "image_force". Do not pass a barrier
      already lowered by the image force: that overestimates the current (Li et al.).

    Against the numerical WKB integral "tfe" is within 5 % from about 1.4 E_0
    (``tunnelling_field``) to 0.7 F_c (``critical_field``). Below, it is low by at most
    11 % and tends to "te" at E = 0. Above, or outside the compared barriers and
    temperatures, it raises ValueError.

    Do not add it to the total of ``run_dark_current``, which already holds the emission.
    """
    E = np.asarray(E_surface, dtype=float)
    lowering = barrier_lowering(E)  # checks E
    J_te = saturation_current_density(barrier_eV, T)
    if model == "te":
        return J_te * np.ones_like(E)
    if model == "image_force":
        return J_te * np.exp(lowering / _thermal_voltage(T))
    if model != "tfe":
        raise ValueError(f"model must be 'te', 'image_force' or 'tfe' (got {model!r})")
    for name, value, (lo, hi) in (
        ("barrier_eV", barrier_eV, BARRIER_RANGE_EV),
        ("T", T, TFE_T_RANGE_K),
    ):
        if not np.all((np.asarray(value) >= lo) & (np.asarray(value) <= hi)):
            raise ValueError(f"model='tfe' requires {name} in [{lo:g}, {hi:g}]")
    E_max = TFE_MAX_FIELD_FRACTION * critical_field(barrier_eV, T)
    if np.any(E > E_max):
        raise ValueError(
            f"model='tfe' is valid up to {np.min(E_max):.3g} V/cm here "
            f"({TFE_MAX_FIELD_FRACTION:g} of the critical field); above it field emission "
            "takes over, which is not modelled"
        )
    from scipy.special import erfc  # lazy: `import etna` must not load scipy

    r = E / tunnelling_field(T)
    below = 2 * np.sqrt(np.pi) * r * np.exp(r**2 / 3) * (1 - erfc(r / 2) / 2)
    return J_te * (1 + below)
