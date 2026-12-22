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

Not modelled: image-force barrier lowering, tunnelling (thermionic-field / field
emission, which dominates the measured reverse leakage of 4H-SiC Schottky diodes at high
field), barrier inhomogeneity, interface states and Fermi-level pinning, an interfacial
layer, a finite hole recombination velocity, forward conduction. The emission current is
therefore a LOWER bound of the leakage of a real contact. Nothing here is validated
against a measurement.

Sources (opened): M. Vivona, G. Greco, M. Spera, P. Fiorenza, F. Giannazzo, A. La Magna,
F. Roccaforte, "Ni Schottky barrier on heavily doped phosphorous implanted 4H-SiC",
arXiv:2102.08927 (sec. 3): unannealed Ni on an n-type 4H-SiC epilayer (N_D 1e16 cm^-3),
phi_B = 1.32 eV from a thermionic-emission fit of the forward I-V, "typically ... between
1.3 - 1.6 eV" for Ni on lightly doped epilayers, and A* = 146 A cm^-2 K^-2 "for 4H-SiC"
(their ref. [30], Roccaforte et al. 2003 J. Appl. Phys. 93, 9137, not opened here; their
own Richardson plot gave a much lower effective value, attributed to inhomogeneity).
"""

from __future__ import annotations

import numpy as np

from etna.core.constants import K_B_J
from etna.core.device import Q
from etna.core.sic_material import effective_dos

# A cm^-2 K^-2, effective Richardson constant of n-type 4H-SiC (Vivona et al., above)
RICHARDSON_4H_SIC = 146.0
# eV, unannealed Ni on a 1e16 cm^-3 4H-SiC epilayer, forward I-V TE fit (Vivona et al.,
# above). One contact of one paper: a real barrier depends on metal, surface preparation
# and anneal and must be measured (I-V / C-V) on the device being modelled.
BARRIER_NI_VIVONA_EV = 1.32
# eV, accepted range of DeviceConfig.schottky_barrier_eV: the range over which the two
# solvers were compared (tests/test_schottky.py), not a statement about real contacts
BARRIER_RANGE_EV = (0.8, 2.0)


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
