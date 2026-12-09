"""Radiation damage physics for 4H-SiC proton irradiation.

Pure-Python module (NO devsim dependency) implementing:
- Defect introduction rates (Z1/2, EH4, EH6/7) linear in fluence
- Carrier lifetime degradation (linear and logarithmic models)
- Carrier removal reducing effective doping
- NIEL hardness factor scaling across proton energies
- High-level compute_damaged_params interface
- Thermal annealing kinetics with per-defect Arrhenius recovery

All units in CGS (cm, cm^-3, eV, s) per project convention.
Defect parameters from Burin et al., arXiv:2407.16710 (2024).

NIEL hardness factors: SR-NIEL proton NIEL (data/niel/, 1-1000 MeV); default
convention "sic-damage" (DEFAULT_NIEL_CONVENTION, since 2026-10-21), the Si-neq table
NIEL_HARDNESS_PROTON_SIC selectable (hardness_table).
The module works with any NIEL table -- values are data, not code.

References:
    - Burin et al., arXiv:2407.16710 (2024): Defect introduction rates,
      trap energy levels, capture cross-sections for Z1/2, EH4, EH6/7
    - SR-NIEL Calculator (sr-niel.org): NIEL values for protons in SiC
"""

from dataclasses import dataclass
import logging

import numpy as np

from etna.core.niel_tables import (
    NIEL_NEUTRON_1MEV_SIC_MEV_CM2_G,
    NIEL_NEUTRON_1MEV_SI_MEV_CM2_G,
    R_N_SIC_SI_FISSION,
    SR_NIEL_PROTON_SI,
    SR_NIEL_PROTON_SIC,
)
from etna.core.sic_material import SiC4H_Parameters

logger = logging.getLogger(__name__)

# Physical constants
from etna.core.constants import K_B_EV as _K_B_EV  # noqa: E402  (eV/K)
from etna.core.constants import K_B_J as _k_B_J  # noqa: E402  (J/K)
_m0_kg = 9.109e-31  # kg, electron rest mass

# Material constants from SiC4H_Parameters (avoid duplicating values)
_sic = SiC4H_Parameters()
_M_E_DOS = _sic.m_e_dos  # 0.77 m0
_M_H_DOS = _sic.m_h_dos  # 1.0 m0


# ---------------------------------------------------------------------------
# NIEL hardness factors for protons (audit C-5 / audit-v7 B-07, 2026-10-20)
#
# DATA: SR-NIEL-7 ver. 11.1 proton NIEL (Hadron + Coulomb, no hadronic scaling,
# Robinson partition), fetched 2026-10-20, raw pages + CSVs + script in data/niel/
# (README there has the provenance and the convention argument). 59 energies,
# 1-1000 MeV, interpolated log-log. Replaces the four 30-150 MeV placeholders
# (0.50 / 0.35 / 0.33 / 0.22).
#
# CONVENTION (Si-neq table, the default until 2026-10-21): kappa(E) = NIEL_p,Si(E) / NIEL_n,Si(1 MeV), with the
# ASTM E722 normalisation 95 MeV mb = 2.037e-3 MeV cm^2/g. This is the convention of
# the 1-MeV-neq fluence the introduction rates below are quoted in: Burin et al.
# (arXiv:2407.16710) fit TRIGA reactor-neutron data labelled in neq (Gsponer et al.,
# arXiv:2310.02047), and the same group converts protons with SILICON NIEL
# (Radmanovac et al., arXiv:2510.11304: 252.7 MeV, k ~ 0.9; SR-NIEL here: 0.8514).
# kappa(62 MeV) = 1.942, kappa(5.6 MeV) = 6.672, kappa(150 MeV) = 1.119.
#
# SiC NORMALISATION: the factor that maps a proton fluence onto the SiC damage of the
# reactor-neutron calibration equals this Si ratio only if the SiC/Si NIEL ratio of the
# protons (r_p: 0.94 at 5.6 MeV, 0.85 at 62 MeV, 0.82 at 150 MeV, niel_ratio_sic_si)
# equals that of the reactor neutrons (r_n). r_n is computed since 2026-10-21 (NJOY
# HEATR on ENDF/B-VIII.0, data/niel/README.md): 1.069 for a fission spectrum, range
# 1.02-1.20 for reactor-like spectra. r_n > r_p, so this Si-neq kappa OVERSTATES the
# SiC damage per proton by r_n / r_p; the "sic-damage" convention (below,
# hardness_table) removes it and is the DEFAULT since 2026-10-21. This reopens the v5 C-5 note that
# "SiC-normalised kappa ~0.3-0.5 is plausible": that note assumed SiC-neq rates, while
# the rate source is Si-neq labelled. The old placeholders were 3.5-5.5x lower.
# Known systematic: measured Si proton hardness factors are 35-50 % below the NIEL
# prediction at 10-25 MeV (arXiv:2408.12410), i.e. at and below the 5.6 MeV default.
# ---------------------------------------------------------------------------

# Proton NIEL (MeV cm^2/g) by energy (MeV), SR-NIEL, E_d = 21 eV
NIEL_PROTON_SI: dict[float, float] = dict(SR_NIEL_PROTON_SI)
NIEL_PROTON_SIC: dict[float, float] = dict(SR_NIEL_PROTON_SIC)

NIEL_HARDNESS_PROTON_SIC: dict[float, float] = {
    E: niel / NIEL_NEUTRON_1MEV_SI_MEV_CM2_G for E, niel in NIEL_PROTON_SI.items()
}
"""Si-neq proton hardness factors (Si-normalised 1-MeV-neq, see the block above) =
``hardness_table("proton", "si-neq")``. The DEFAULT until 2026-10-21; the default is
now "sic-damage" (``DEFAULT_NIEL_CONVENTION``). Name kept for API compatibility."""
NIEL_HARDNESS_PROTON_SI_NEQ = NIEL_HARDNESS_PROTON_SIC


def niel_ratio_sic_si(energy_MeV: float) -> float:
    """SiC/Si proton NIEL ratio r_p(E) (SR-NIEL, both E_d = 21 eV), log-log
    interpolated; 1-1000 MeV, ValueError outside. The SiC analogue of the default
    kappa is kappa(E) * r_p(E) / r_n with the reactor-neutron ratio r_n
    (niel_tables.R_N_SIC_SI_FISSION; hardness_table("proton", "sic-damage"))."""
    return _loglog(energy_MeV, NIEL_PROTON_SIC) / _loglog(energy_MeV, NIEL_PROTON_SI)


# ---------------------------------------------------------------------------
# NIEL conventions (opt-in, 2026-10-21): the SiC neutron normalisation, computed with
# NJOY HEATR on ENDF/B-VIII.0 (data/niel/neutron_*, etna.core.neutron_niel; checks
# and caveats in data/niel/README.md). r_n = SiC/Si NIEL ratio of a Watt fission
# spectrum = R_N_SIC_SI_FISSION (1.069). Conventions (all give "neq per particle"):
#
# "si-neq" (the default until 2026-10-21; selectable): kappa = NIEL_x,Si(E) /
#     NIEL_n,Si(1 MeV, ASTM 95 MeV mb) -- the silicon-NIEL label convention.
# "sic-damage" (DEFAULT since 2026-10-21): kappa = NIEL_x,SiC(E) / (r_n * NIEL_n,Si(1 MeV)) -- the Si-labelled
#     reactor-neq fluence that produces the SAME SiC damage (proton: kappa_Si * r_p/r_n).
#     Assumes the calibration spectrum is fission-like; see README for the spread.
# "sic-1mev": kappa = NIEL_x,SiC(E) / NIEL_n,SiC(1 MeV) -- SiC-native 1-MeV-neq, for
#     introduction rates quoted per SiC 1-MeV-neq (none of the shipped ones are).
# ---------------------------------------------------------------------------
NIEL_CONVENTIONS = ("si-neq", "sic-damage", "sic-1mev")
NIEL_PARTICLES = ("proton", "neutron")

# DEFAULT CONVENTION (maintainer decision 2026-10-21, issue #8): "sic-damage". The
# introduction rates of the shipped trap table (Burin et al. arXiv:2407.16710 Table I,
# footnote b: Hazdra et al., "Point defects in 4H-SiC epilayers introduced by neutron
# irradiation" -- title read on the arXiv page, paper not opened) are NEUTRON-anchored:
# a reactor-neutron fluence has the same kappa in "si-neq" and "sic-damage" (the latter
# is normalised by r_n exactly so), so those per-neq rates carry over unchanged and the
# SiC damage per PROTON drops by r_p(E) / r_n (x0.80 at 62 MeV). Proton-calibrated
# numbers (the Radmanovac-calibrated slow removal of etna.core.trap_presets) are
# per-proton facts and are re-fitted per convention (docs/USAGE.md, "NIEL convention").
# The previous default is selectable: niel_convention="si-neq".
DEFAULT_NIEL_CONVENTION = "sic-damage"


def resolve_niel_convention(convention) -> str:
    """``None`` -> DEFAULT_NIEL_CONVENTION; a name of NIEL_CONVENTIONS as is; anything
    else ValueError (strict)."""
    if convention is None:
        return DEFAULT_NIEL_CONVENTION
    if convention not in NIEL_CONVENTIONS:
        raise ValueError(
            f"convention must be one of {NIEL_CONVENTIONS} (got {convention!r})"
        )
    return convention


_TABLE_CACHE: dict = {}


def hardness_table(particle: str = "proton", convention: str | None = None) -> dict:
    """Hardness factor table {energy MeV: kappa} for ``particle`` and ``convention``
    (None = DEFAULT_NIEL_CONVENTION, "sic-damage" since 2026-10-21).

    proton: SR-NIEL, 1-1000 MeV. neutron: NJOY HEATR / ENDF/B-VIII.0, lethargy
    averages (20 bins/decade) tabulated at the bin centres, ~1e-5-18.9 MeV; resonance
    structure below a few MeV is averaged over each bin. ``("proton", "si-neq")``
    returns NIEL_HARDNESS_PROTON_SIC (the Si-neq table, the pre-2026-10-21 default).
    The same (particle, convention) always returns the same dict object (cached; do
    not mutate it), so callers can tell which convention a table belongs to
    (``table_convention``).
    """
    if particle not in NIEL_PARTICLES:
        raise ValueError(f"particle must be one of {NIEL_PARTICLES} (got {particle!r})")
    convention = resolve_niel_convention(convention)
    key = (particle, convention)
    if key not in _TABLE_CACHE:
        _TABLE_CACHE[key] = _build_hardness_table(particle, convention)
    return _TABLE_CACHE[key]


def table_convention(niel_table) -> str | None:
    """NIEL convention of a table returned by ``hardness_table`` (None = the default
    convention's proton table, as every damage function reads ``niel_table=None``);
    None for a user-built table (unknown convention)."""
    if niel_table is None:
        return DEFAULT_NIEL_CONVENTION
    for p in NIEL_PARTICLES:
        for c in NIEL_CONVENTIONS:
            if (p, c) in _TABLE_CACHE and _TABLE_CACHE[(p, c)] is niel_table:
                return c
    if niel_table is NIEL_HARDNESS_PROTON_SIC:
        return "si-neq"
    return None


def _build_hardness_table(particle: str, convention: str) -> dict:
    if particle == "proton":
        if convention == "si-neq":
            return NIEL_HARDNESS_PROTON_SIC
        sic = NIEL_PROTON_SIC
    else:
        from etna.core.neutron_niel import neutron_niel_table

        if convention == "si-neq":
            return {
                E: v / NIEL_NEUTRON_1MEV_SI_MEV_CM2_G
                for E, v in neutron_niel_table("si")
            }
        sic = dict(neutron_niel_table("sic"))
    if convention == "sic-damage":
        denom = R_N_SIC_SI_FISSION * NIEL_NEUTRON_1MEV_SI_MEV_CM2_G
    else:
        denom = NIEL_NEUTRON_1MEV_SIC_MEV_CM2_G
    return {E: v / denom for E, v in sic.items()}


def _loglog(energy_MeV: float, table: dict) -> float:
    """log-log interpolation of a positive table; ValueError outside its range."""
    energies = np.array(sorted(table), dtype=float)
    values = np.array([table[e] for e in sorted(table)], dtype=float)
    E = float(energy_MeV)
    if not (np.isfinite(E) and energies[0] <= E <= energies[-1]):
        raise ValueError(
            f"energy_MeV={energy_MeV!r} is outside the NIEL table "
            f"[{energies[0]:g}, {energies[-1]:g}] MeV; no extrapolation"
        )
    if np.any(values <= 0):
        return float(np.interp(E, energies, values))
    return float(np.exp(np.interp(np.log(E), np.log(energies), np.log(values))))


@dataclass
class RadiationDamageParams:
    """Radiation damage constants for 4H-SiC.

    All introduction rates in cm^-1 (concentration per unit fluence).
    All capture cross-sections in cm^2.
    All energy levels in eV (below Ec unless noted).

    Reference energy: 1 MeV neutron equivalent (neq).
    Scale to proton energies via NIEL hardness factors.

    Source: Burin et al., arXiv:2407.16710 (2024), Table I.
    """

    # --- Z1/2 center (carbon vacancy) ---
    eta_Z12: float = 5.0  # cm^-1, introduction rate
    E_Z12: float = 0.67  # eV below Ec
    sigma_n_Z12: float = 2e-14  # cm^2, electron capture cross-section
    sigma_p_Z12: float = 3.5e-14  # cm^2, hole capture cross-section
    type_Z12: str = "acceptor"

    # --- EH6/7 center ---
    eta_EH67: float = 1.6  # cm^-1, introduction rate
    E_EH67: float = 1.60  # eV below Ec
    # AUDIT C-4 (v5, 2026-06): Burin et al. (arXiv:2407.16710) Table I lists
    # sigma_e(EH6/7) = 9e-12 cm^2 -- this code faithfully transcribed it (the v4
    # "transcription error" hypothesis was REFUTED: Table I really prints 9e-12,
    # and that paper notes its cross-sections deviate widely across the
    # literature). However 9e-12 implies a ~17 nm capture radius (unphysical for
    # a point defect) and would dominate ~92% of electron K_tau. Replaced with an
    # order-of-magnitude primary-DLTS-consistent estimate (~1.4e-14, plausible
    # range 1e-15..5e-14), consistent with this defect's own sigma_p=3.8e-14 and
    # the neighboring Z1/2 (2e-14) / EH4 (5e-13) electron cross-sections. Absolute
    # tau_n-vs-fluence (electron side) remains uncertain to ~1 order of magnitude.
    # UPDATE 2026-10-21 (issue #5, primary sources opened, lab/radiation_traps/notes/
    # MECHANISMS.md): 1.4e-14 has NO primary source. Paired with E = 1.60 eV in this
    # code's emission convention it emits 4-15x slower than the measured EH6/7 DLTS
    # peaks / LDLTS rates (Hazdra et al. SSP 242 (2016) 421: Ec-1.64, 3e-13; Danno &
    # Kimoto JAP 100 (2006) 113728; Alfieri & Kimoto APL 102 (2013) 152108); 9e-12
    # emits 40-160x too fast and its cited source (Knezevic et al. Materials 16 (2023)
    # 3347) has no EH6/7 value. The emission-consistent value at 1.60 eV is ~1e-13
    # (6e-14..2e-13), used by etna.core.trap_presets. No directly measured (capture)
    # sigma_n was found. Kept here unchanged: it enters K_tau (legacy CCE) only, where
    # a filled EH6/7 does not capture electrons at all (occupancy-weighted lifetimes,
    # RadiationTrapModel.lifetimes="occupancy").
    sigma_n_EH67: float = (
        1.4e-14  # cm^2, electron capture cross-section [order-of-mag; see AUDIT C-4]
    )
    sigma_p_EH67: float = 3.8e-14  # cm^2, hole capture cross-section
    type_EH67: str = "donor"

    # --- EH4 center ---
    eta_EH4: float = 2.4  # cm^-1, introduction rate
    E_EH4: float = 1.03  # eV below Ec
    sigma_n_EH4: float = 5e-13  # cm^2, electron capture cross-section
    sigma_p_EH4: float = 5e-14  # cm^2, hole capture cross-section
    type_EH4: str = "acceptor"

    # --- Carrier removal ---
    eta_removal: float = 5.0  # cm^-1, effective carrier removal rate

    # --- Provenance ---
    source: str = "Burin et al., arXiv:2407.16710 (2024)"
    reference_particle: str = "1 MeV neutron equivalent"

    def __post_init__(self):
        """Validate that all physical parameters are positive."""
        for name in ("eta_Z12", "eta_EH67", "eta_EH4", "eta_removal"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive, got {getattr(self, name)}")
        for name in (
            "sigma_n_Z12",
            "sigma_p_Z12",
            "sigma_n_EH67",
            "sigma_p_EH67",
            "sigma_n_EH4",
            "sigma_p_EH4",
        ):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive, got {getattr(self, name)}")


@dataclass
class AnnealingParams:
    """Thermal annealing kinetics parameters for each defect type in 4H-SiC.

    Each defect has an activation energy (E_a) for thermally-driven recovery
    and an attempt frequency (nu_0). The recovery fraction follows first-order
    Arrhenius kinetics: f = 1 - exp(-nu_0 * t * exp(-E_a / (k_B * T))).

    Activation energies are calibrated so that:
    - Z1/2 is thermally stable below ~1000C on hour timescales (E_a=4.5 eV)
    - EH6/7 is stable below ~1200C (E_a=3.2 eV)
    - EH4 anneals significantly at ~400-600C (E_a=1.8 eV)

    See 17-RESEARCH.md open question 4 for Z1/2 calibration rationale:
    lower E_a values (e.g., 3.5 eV) give unwanted annealing at 1000C.

    Confidence: Z1/2 E_a HIGH (calibrated to stability data); EH4, EH6/7
    E_a MEDIUM-LOW (estimated from thermal stability observations, not
    directly measured via isothermal Arrhenius analysis).

    Source: Estimated from thermal stability observations in literature.
        Z1/2 migration barrier 3.7-4.2 eV (PRB 86, 075205), effective
        E_a raised to 4.5 eV for recombination kinetics. EH4 ~1.8 eV
        from 400-600C annealing onset. EH6/7 ~3.2 eV from 1200C stability.
        nu_0 = 1e13 Hz (standard solid-state Debye frequency).
    """

    # Z1/2: Carbon vacancy -- extremely thermally stable
    E_a_Z12: float = 4.5  # eV, activation energy for annealing
    nu_0_Z12: float = 1e13  # Hz, attempt frequency

    # EH6/7: Also very stable (related to carbon vacancy configurations)
    E_a_EH67: float = 3.2  # eV
    nu_0_EH67: float = 1e13  # Hz

    # EH4: Moderate stability, anneals at ~400-600C
    E_a_EH4: float = 1.8  # eV
    nu_0_EH4: float = 1e13  # Hz

    # Provenance
    source: str = (
        "Estimated from thermal stability observations. "
        "Z1/2: PRB 86, 075205 (migration barrier ~3.7-4.2 eV, "
        "effective E_a=4.5 eV for recombination kinetics). "
        "EH4/EH6/7: stability onset temperatures. "
        "nu_0=1e13 Hz (standard Debye frequency). "
        "Confidence: Z1/2 HIGH, EH4/EH6/7 MEDIUM-LOW."
    )

    def __post_init__(self):
        """Validate that all physical parameters are positive."""
        for name in ("E_a_Z12", "E_a_EH67", "E_a_EH4"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive, got {getattr(self, name)}")
        for name in ("nu_0_Z12", "nu_0_EH67", "nu_0_EH4"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive, got {getattr(self, name)}")


# ---------------------------------------------------------------------------
# Pure functions -- all stateless, taking explicit parameters
# ---------------------------------------------------------------------------


def defect_concentration(eta: float, fluence: float) -> float:
    """Compute defect concentration from introduction rate and fluence.

    N_defect = eta * Phi [cm^-3].

    Parameters
    ----------
    eta : float
        Introduction rate (cm^-1).
    fluence : float
        Fluence (neq/cm^2).

    Returns
    -------
    float
        Defect concentration (cm^-3).
    """
    return eta * fluence


def defect_concentrations(params: RadiationDamageParams, fluence_neq: float) -> dict:
    """Compute defect concentrations for all three defect types.

    Parameters
    ----------
    params : RadiationDamageParams
        Damage constants (introduction rates in cm^-1).
    fluence_neq : float
        Fluence in 1-MeV neutron equivalent (neq/cm^2).

    Returns
    -------
    dict
        Keys: N_Z12, N_EH67, N_EH4 (cm^-3).
    """
    return {
        "N_Z12": defect_concentration(params.eta_Z12, fluence_neq),
        "N_EH67": defect_concentration(params.eta_EH67, fluence_neq),
        "N_EH4": defect_concentration(params.eta_EH4, fluence_neq),
    }


def degraded_lifetime(
    tau_0: float,
    K_tau: float,
    fluence: float,
    model: str = "linear",
    alpha: float = 0.8,
) -> float:
    """Compute radiation-degraded carrier lifetime.

    Parameters
    ----------
    tau_0 : float
        Pristine (pre-irradiation) lifetime (s).
    K_tau : float
        Lifetime damage constant (cm^2/s).
    fluence : float
        Fluence (neq/cm^2).
    model : str
        "linear" or "logarithmic".
    alpha : float
        Exponent for logarithmic model (default 0.8, empirical).

    Returns
    -------
    float
        Degraded lifetime (s). Always >= 1e-15.

    Raises
    ------
    ValueError
        If model is not "linear" or "logarithmic".

    Notes
    -----
    Linear model: 1/tau = 1/tau_0 + K_tau * Phi
    Logarithmic model: tau = tau_0 / (1 + K_tau * tau_0 * Phi)^alpha
        More gradual saturation at high fluence.
    """
    if model == "linear":
        inv_tau = 1.0 / tau_0 + K_tau * fluence
        return max(1.0 / inv_tau, 1e-15)
    elif model == "logarithmic":
        factor = (1.0 + K_tau * tau_0 * fluence) ** alpha
        return max(tau_0 / factor, 1e-15)
    else:
        raise ValueError(
            f"Unknown lifetime model '{model}'. Use 'linear' or 'logarithmic'."
        )


def effective_doping(N_D: float, eta: float, fluence: float) -> float:
    """Compute effective doping after carrier removal.

    N_eff = max(N_D - eta * Phi, 0) [cm^-3].
    Floor at zero prevents unphysical negative doping.

    Parameters
    ----------
    N_D : float
        Original donor concentration (cm^-3).
    eta : float
        Carrier removal rate (cm^-1).
    fluence : float
        Fluence (neq/cm^2).

    Returns
    -------
    float
        Effective doping (cm^-3), >= 0.
    """
    return max(N_D - eta * fluence, 0.0)


def apply_carrier_removal(
    N_D_profile: np.ndarray, eta_removal: float, fluence_neq: float, floor: float = 0.0
) -> np.ndarray:
    """Apply carrier removal position-dependently to doping profile.

    N_D_damaged(x) = max(N_D(x) - eta * Phi, floor)

    Parameters
    ----------
    N_D_profile : array
        Original donor concentration at each node (cm^-3).
    eta_removal : float
        Carrier removal rate (cm^-1).
    fluence_neq : float
        Fluence in 1 MeV neutron equivalent (neq/cm^2).
    floor : float
        Minimum N_D value (cm^-3). Default 0.

    Returns
    -------
    np.ndarray
        Damaged doping profile (cm^-3).
    """
    removal = eta_removal * fluence_neq
    result = np.maximum(N_D_profile - removal, floor)

    # Warn if any position approaches compensation
    if np.any(result < 1e10):
        logger.warning(
            "Effective doping below 1e10 cm^-3 at %d position(s) -- "
            "approaching full compensation. Fluence_neq=%.2e",
            int(np.sum(result < 1e10)),
            fluence_neq,
        )

    return result


def compute_K_tau(
    params: RadiationDamageParams, carrier: str = "electron", T: float = 300.0
) -> float:
    """Compute lifetime damage constant from defect capture cross-sections.

    K_tau = sum_i (eta_i * sigma_i * v_th)

    Units: [cm^-1 * cm^2 * cm/s] = [cm^2/s]
    So 1/tau = 1/tau_0 + K_tau * Phi has units [1/s] = [1/s] + [cm^2/s * 1/cm^2].

    Parameters
    ----------
    params : RadiationDamageParams
        Defect parameters.
    carrier : str
        "electron" or "hole".
    T : float
        Temperature (K). Default 300.

    Returns
    -------
    float
        K_tau (cm^2/s).

    Raises
    ------
    ValueError
        If carrier is not "electron" or "hole".
    """
    if carrier == "electron":
        m_eff = _M_E_DOS * _m0_kg
        v_th = np.sqrt(3 * _k_B_J * T / m_eff) * 100  # m/s -> cm/s
        K_tau = (
            params.eta_Z12 * params.sigma_n_Z12 * v_th
            + params.eta_EH67 * params.sigma_n_EH67 * v_th
            + params.eta_EH4 * params.sigma_n_EH4 * v_th
        )
    elif carrier == "hole":
        m_eff = _M_H_DOS * _m0_kg
        v_th = np.sqrt(3 * _k_B_J * T / m_eff) * 100  # m/s -> cm/s
        K_tau = (
            params.eta_Z12 * params.sigma_p_Z12 * v_th
            + params.eta_EH67 * params.sigma_p_EH67 * v_th
            + params.eta_EH4 * params.sigma_p_EH4 * v_th
        )
    else:
        raise ValueError(f"carrier must be 'electron' or 'hole', got '{carrier}'")
    return K_tau


def get_hardness_factor(energy_MeV: float, niel_table: dict | None = None) -> float:
    """Get NIEL hardness factor for a given proton energy.

    Log-log interpolation between table entries (NIEL is close to a power law in E).
    Outside the table a ValueError is raised: no extrapolation and no silent edge
    clamping (audit-v7 B-07; before 2026-10-20 the default 30-150 MeV placeholder table
    returned kappa(30 MeV) for the 5.6 MeV API default). The default table covers
    1-1000 MeV (SR-NIEL, data/niel/), so 5.6 MeV is inside it.

    Parameters
    ----------
    energy_MeV : float
        Proton energy (MeV).
    niel_table : dict, optional
        Mapping energy (MeV) -> hardness factor. Defaults to the proton table of
        DEFAULT_NIEL_CONVENTION ("sic-damage" since 2026-10-21; the previous default,
        NIEL_HARDNESS_PROTON_SIC = hardness_table("proton", "si-neq"), is selectable).

    Returns
    -------
    float
        Hardness factor (dimensionless).

    Raises
    ------
    ValueError
        ``energy_MeV`` outside the table range (or not finite).
    """
    if niel_table is None:
        niel_table = hardness_table("proton", DEFAULT_NIEL_CONVENTION)
    return _loglog(energy_MeV, niel_table)


def scale_to_proton_energy(
    damage_constant: float, energy_MeV: float, niel_table: dict | None = None
) -> float:
    """Scale a 1-MeV-neq damage constant to a specific proton energy.

    scaled = damage_constant * kappa(energy)

    Parameters
    ----------
    damage_constant : float
        Damage constant calibrated to 1 MeV neutron equivalent.
    energy_MeV : float
        Proton energy (MeV).
    niel_table : dict, optional
        Custom NIEL table. Defaults to the DEFAULT_NIEL_CONVENTION proton table.

    Returns
    -------
    float
        Scaled damage constant.
    """
    kappa = get_hardness_factor(energy_MeV, niel_table)
    return damage_constant * kappa


def compute_phi_crit(
    N_D_profile: np.ndarray,
    eta_removal: float = 5.0,
    energy_MeV: float = 62.0,
    niel_table: dict | None = None,
) -> dict:
    """Compute critical fluence for full carrier compensation.

    Phi_crit is the proton fluence at which the minimum doping position
    reaches full compensation (N_eff = 0). Beyond Phi_crit, the device
    cannot sustain a depletion region and the solver will diverge.

    Phi_crit_neq = min(N_D where N_D > 0) / eta_removal
    Phi_crit_proton = Phi_crit_neq / kappa(energy)

    Parameters
    ----------
    N_D_profile : np.ndarray
        Donor concentration profile (cm^-3). Only positive values are
        considered (p-side zeros are ignored).
    eta_removal : float
        Carrier removal rate (cm^-1). Default 5.0.
    energy_MeV : float
        Proton energy (MeV). Default 62.0.
    niel_table : dict, optional
        Custom NIEL hardness table. Defaults to the DEFAULT_NIEL_CONVENTION proton table.

    Returns
    -------
    dict
        Keys:
        - phi_crit_proton : float, critical proton fluence (protons/cm^2)
        - phi_crit_neq : float, critical 1-MeV-neq fluence (neq/cm^2)
        - N_D_min : float, minimum positive doping in profile (cm^-3)
        - kappa : float, NIEL hardness factor used

    Raises
    ------
    ValueError
        If N_D_profile has no positive values.
    """
    positive_mask = N_D_profile > 0
    if not np.any(positive_mask):
        raise ValueError("N_D_profile has no positive values; cannot compute Phi_crit")

    N_D_min = float(np.min(N_D_profile[positive_mask]))
    kappa = get_hardness_factor(energy_MeV, niel_table)

    phi_crit_neq = N_D_min / eta_removal
    phi_crit_proton = phi_crit_neq / kappa

    logger.info(
        "Phi_crit: %.3e protons/cm^2 (%.3e neq/cm^2) at %g MeV "
        "(N_D_min=%.3e, eta=%.1f, kappa=%.3f)",
        phi_crit_proton,
        phi_crit_neq,
        energy_MeV,
        N_D_min,
        eta_removal,
        kappa,
    )

    return {
        "phi_crit_proton": phi_crit_proton,
        "phi_crit_neq": phi_crit_neq,
        "N_D_min": N_D_min,
        "kappa": kappa,
    }


def annealing_fraction(
    T: float,
    t: float,
    E_a: float,
    nu_0: float = 1e13,
) -> float:
    """Compute fraction of defects removed by thermal annealing.

    First-order Arrhenius kinetics:
        N(t) = N_0 * exp(-k * t)
        k = nu_0 * exp(-E_a / (k_B * T))
        f = 1 - N(t)/N_0 = 1 - exp(-k * t)

    Parameters
    ----------
    T : float
        Annealing temperature (K). Must be > 0.
    t : float
        Annealing time (s). Returns 0.0 if t <= 0.
    E_a : float
        Activation energy (eV).
    nu_0 : float
        Attempt frequency (Hz). Default 1e13 (Debye frequency).

    Returns
    -------
    float
        Recovery fraction in [0, 1]. 0 = no recovery, 1 = full recovery.
    """
    if t <= 0:
        return 0.0
    rate = nu_0 * np.exp(-E_a / (_K_B_EV * T))
    exponent = rate * t
    # Clip to avoid overflow in exp for very large exponents
    if exponent > 700:
        return 1.0
    return float(1.0 - np.exp(-exponent))


def defect_recovery_fractions(
    T_anneal: float,
    t_anneal: float,
    anneal_params: AnnealingParams | None = None,
) -> dict:
    """Compute recovery fraction for each defect type at given thermal treatment.

    Parameters
    ----------
    T_anneal : float
        Annealing temperature (K).
    t_anneal : float
        Annealing time (s).
    anneal_params : AnnealingParams, optional
        Per-defect activation energies and attempt frequencies.
        Defaults to AnnealingParams().

    Returns
    -------
    dict
        Keys: f_Z12, f_EH67, f_EH4 -- each in [0, 1].
    """
    if anneal_params is None:
        anneal_params = AnnealingParams()
    return {
        "f_Z12": annealing_fraction(
            T_anneal, t_anneal, anneal_params.E_a_Z12, anneal_params.nu_0_Z12
        ),
        "f_EH67": annealing_fraction(
            T_anneal, t_anneal, anneal_params.E_a_EH67, anneal_params.nu_0_EH67
        ),
        "f_EH4": annealing_fraction(
            T_anneal, t_anneal, anneal_params.E_a_EH4, anneal_params.nu_0_EH4
        ),
    }


def compute_damaged_params(
    pristine_tau_n: float,
    pristine_tau_p: float,
    N_D_profile: np.ndarray,
    fluence: float,
    energy_MeV: float = 62.0,
    damage_params: RadiationDamageParams | None = None,
    lifetime_model: str = "linear",
    T: float = 300.0,
    carrier_removal: bool = True,
    niel_table: dict | None = None,
) -> dict:
    """Compute all radiation-degraded device parameters for a given fluence.

    CRITICAL: Short-circuits at fluence <= 0 -- returns pristine values
    with NO arithmetic operations (regression safety per Pitfall 1).

    Parameters
    ----------
    pristine_tau_n : float
        Pre-irradiation electron lifetime (s).
    pristine_tau_p : float
        Pre-irradiation hole lifetime (s).
    N_D_profile : np.ndarray
        Original donor concentration profile (cm^-3).
    fluence : float
        Proton fluence (protons/cm^2).
    energy_MeV : float
        Proton energy (MeV). Default 62.0.
    damage_params : RadiationDamageParams, optional
        Damage constants. Defaults to RadiationDamageParams().
    lifetime_model : str
        "linear" or "logarithmic". Default "linear".
    T : float
        Temperature (K). Default 300.
    carrier_removal : bool
        True (default): N_D_profile is the donor-removed profile. False: N_D_profile is
        returned unchanged (the opt-in charged-trap model, etna.core.radiation_traps,
        where removal emerges from the trap charge and must not be applied twice).
    niel_table : dict, optional
        Hardness table {E: kappa} (``hardness_table(particle, convention)``); None =
        the proton table of DEFAULT_NIEL_CONVENTION ("sic-damage" since 2026-10-21).

    Returns
    -------
    dict
        Keys: tau_n, tau_p, N_D_profile, N_Z12, N_EH67, N_EH4,
        fluence, fluence_neq, energy_MeV, lifetime_model.
    """
    # Short-circuit: zero or negative fluence returns pristine values unchanged
    if fluence <= 0:
        return {
            "tau_n": pristine_tau_n,
            "tau_p": pristine_tau_p,
            "N_D_profile": N_D_profile,
            "N_Z12": 0.0,
            "N_EH67": 0.0,
            "N_EH4": 0.0,
            "fluence": 0.0,
            "fluence_neq": 0.0,
            "energy_MeV": energy_MeV,
            "lifetime_model": lifetime_model,
        }

    if damage_params is None:
        damage_params = RadiationDamageParams()

    # Convert the particle fluence to 1-MeV-neq equivalent (niel_table: see
    # hardness_table; None = the proton table of DEFAULT_NIEL_CONVENTION, sic-damage)
    kappa = get_hardness_factor(energy_MeV, niel_table)
    fluence_neq = fluence * kappa

    # Lifetime degradation
    K_tau_n = compute_K_tau(damage_params, carrier="electron", T=T)
    K_tau_p = compute_K_tau(damage_params, carrier="hole", T=T)
    tau_n = degraded_lifetime(
        pristine_tau_n, K_tau_n, fluence_neq, model=lifetime_model
    )
    tau_p = degraded_lifetime(
        pristine_tau_p, K_tau_p, fluence_neq, model=lifetime_model
    )

    # Carrier removal (position-dependent); off for the charged-trap model
    N_D_damaged = (
        apply_carrier_removal(N_D_profile, damage_params.eta_removal, fluence_neq)
        if carrier_removal
        else N_D_profile
    )

    # Defect concentrations
    defects = defect_concentrations(damage_params, fluence_neq)

    return {
        "tau_n": tau_n,
        "tau_p": tau_p,
        "N_D_profile": N_D_damaged,
        "N_Z12": defects["N_Z12"],
        "N_EH67": defects["N_EH67"],
        "N_EH4": defects["N_EH4"],
        "fluence": fluence,
        "fluence_neq": fluence_neq,
        "energy_MeV": energy_MeV,
        "lifetime_model": lifetime_model,
    }


def compute_annealed_params(
    pristine_tau_n: float,
    pristine_tau_p: float,
    N_D_profile: np.ndarray,
    fluence: float,
    energy_MeV: float = 62.0,
    T_anneal: float | None = None,
    t_anneal: float | None = None,
    damage_params: RadiationDamageParams | None = None,
    anneal_params: AnnealingParams | None = None,
    lifetime_model: str = "linear",
    T_device: float = 300.0,
    niel_table: dict | None = None,
) -> dict:
    """Compute device parameters after irradiation + thermal annealing.

    Composes radiation damage with per-defect thermal recovery:
    1. Compute irradiated state via compute_damaged_params
    2. Apply per-defect Arrhenius recovery fractions
    3. Recompute lifetimes from reduced defect concentrations (not interpolation)
    4. Scale carrier removal recovery by Z1/2 fraction (Z1/2-dominated)

    If T_anneal or t_anneal is None, returns compute_damaged_params output
    unchanged (no annealing = pass-through).

    Parameters
    ----------
    pristine_tau_n : float
        Pre-irradiation electron lifetime (s).
    pristine_tau_p : float
        Pre-irradiation hole lifetime (s).
    N_D_profile : np.ndarray
        Original donor concentration profile (cm^-3).
    fluence : float
        Proton fluence (protons/cm^2).
    energy_MeV : float
        Proton energy (MeV). Default 62.0.
    T_anneal : float, optional
        Annealing temperature (K). None = no annealing.
    t_anneal : float, optional
        Annealing time (s). None = no annealing.
    damage_params : RadiationDamageParams, optional
        Radiation damage constants. Defaults to RadiationDamageParams().
    anneal_params : AnnealingParams, optional
        Annealing kinetics parameters. Defaults to AnnealingParams().
    lifetime_model : str
        "linear" or "logarithmic". Default "linear".
    T_device : float
        Device operating temperature (K) for v_th in K_tau. Default 300.

    Returns
    -------
    dict
        Same keys as compute_damaged_params plus: f_Z12, f_EH67, f_EH4,
        T_anneal, t_anneal. Defect concentrations and lifetimes reflect
        post-anneal recovery.
    """
    # Pass-through: no annealing if T_anneal or t_anneal not specified
    if T_anneal is None or t_anneal is None:
        return compute_damaged_params(
            pristine_tau_n,
            pristine_tau_p,
            N_D_profile,
            fluence,
            energy_MeV,
            damage_params,
            lifetime_model,
            T_device,
            niel_table=niel_table,
        )

    if damage_params is None:
        damage_params = RadiationDamageParams()

    # Step 1: Get irradiated state
    damaged = compute_damaged_params(
        pristine_tau_n,
        pristine_tau_p,
        N_D_profile,
        fluence,
        energy_MeV,
        damage_params,
        lifetime_model,
        T_device,
        niel_table=niel_table,
    )

    # Short-circuit: zero fluence means nothing to anneal
    if fluence <= 0:
        damaged["f_Z12"] = 0.0
        damaged["f_EH67"] = 0.0
        damaged["f_EH4"] = 0.0
        damaged["T_anneal"] = T_anneal
        damaged["t_anneal"] = t_anneal
        return damaged

    # Step 2: Per-defect recovery fractions
    fractions = defect_recovery_fractions(T_anneal, t_anneal, anneal_params)
    f_Z12 = fractions["f_Z12"]
    f_EH67 = fractions["f_EH67"]
    f_EH4 = fractions["f_EH4"]

    # Step 3: Reduce defect concentrations
    N_Z12_annealed = damaged["N_Z12"] * (1.0 - f_Z12)
    N_EH67_annealed = damaged["N_EH67"] * (1.0 - f_EH67)
    N_EH4_annealed = damaged["N_EH4"] * (1.0 - f_EH4)

    # Step 4: Recompute lifetimes from annealed defect concentrations
    # CRITICAL: Do NOT interpolate between pristine and damaged lifetimes
    # (Pitfall 5 from RESEARCH.md). Instead, recompute K_tau from reduced etas.
    # We compute K_tau directly rather than using dataclasses.replace on
    # RadiationDamageParams, because full recovery (f=1.0) would produce
    # eta=0 which fails RadiationDamageParams validation.
    eta_Z12_eff = damage_params.eta_Z12 * (1.0 - f_Z12)
    eta_EH67_eff = damage_params.eta_EH67 * (1.0 - f_EH67)
    eta_EH4_eff = damage_params.eta_EH4 * (1.0 - f_EH4)

    # Electron K_tau
    m_eff_e = _M_E_DOS * _m0_kg
    v_th_e = np.sqrt(3 * _k_B_J * T_device / m_eff_e) * 100  # cm/s
    K_tau_n = (
        eta_Z12_eff * damage_params.sigma_n_Z12 * v_th_e
        + eta_EH67_eff * damage_params.sigma_n_EH67 * v_th_e
        + eta_EH4_eff * damage_params.sigma_n_EH4 * v_th_e
    )

    # Hole K_tau
    m_eff_h = _M_H_DOS * _m0_kg
    v_th_h = np.sqrt(3 * _k_B_J * T_device / m_eff_h) * 100  # cm/s
    K_tau_p = (
        eta_Z12_eff * damage_params.sigma_p_Z12 * v_th_h
        + eta_EH67_eff * damage_params.sigma_p_EH67 * v_th_h
        + eta_EH4_eff * damage_params.sigma_p_EH4 * v_th_h
    )

    fluence_neq = damaged["fluence_neq"]
    tau_n_annealed = degraded_lifetime(
        pristine_tau_n, K_tau_n, fluence_neq, model=lifetime_model
    )
    tau_p_annealed = degraded_lifetime(
        pristine_tau_p, K_tau_p, fluence_neq, model=lifetime_model
    )

    # Step 5: Carrier removal recovery -- Z1/2-dominated
    # Scale eta_removal by (1 - f_Z12) since carrier removal tracks Z1/2
    eta_removal_annealed = damage_params.eta_removal * (1.0 - f_Z12)
    N_D_annealed = apply_carrier_removal(N_D_profile, eta_removal_annealed, fluence_neq)

    return {
        "tau_n": tau_n_annealed,
        "tau_p": tau_p_annealed,
        "N_D_profile": N_D_annealed,
        "N_Z12": N_Z12_annealed,
        "N_EH67": N_EH67_annealed,
        "N_EH4": N_EH4_annealed,
        "fluence": fluence,
        "fluence_neq": fluence_neq,
        "energy_MeV": energy_MeV,
        "lifetime_model": lifetime_model,
        "f_Z12": f_Z12,
        "f_EH67": f_EH67,
        "f_EH4": f_EH4,
        "T_anneal": T_anneal,
        "t_anneal": t_anneal,
    }


# ---------------------------------------------------------------------------
# Multi-defect parametric optimization functions (Phase 18)
# ---------------------------------------------------------------------------


def make_single_defect_params(
    three_defect_params: RadiationDamageParams | None = None,
    T: float = 300.0,
) -> RadiationDamageParams:
    """Construct a single-defect RadiationDamageParams with K_tau identical to three-defect.

    Collapses the three-defect model (Z1/2, EH6/7, EH4) into an effective
    single defect by computing effective cross-sections such that
    K_tau(single) == K_tau(three-defect) for both electrons and holes.

    The single defect uses eta_eff = sum(eta_i) and derives sigma_eff from
    K_tau / (eta_eff * v_th). The EH6/7 and EH4 slots are set to near-zero
    (1e-10) to satisfy RadiationDamageParams validation while being negligible.

    Parameters
    ----------
    three_defect_params : RadiationDamageParams, optional
        Source three-defect parameters. Default: RadiationDamageParams().
    T : float
        Temperature (K) for thermal velocity. Default 300.

    Returns
    -------
    RadiationDamageParams
        Single-defect model with K_tau matching the three-defect input.
    """
    if three_defect_params is None:
        three_defect_params = RadiationDamageParams()

    eta_eff = (
        three_defect_params.eta_Z12
        + three_defect_params.eta_EH67
        + three_defect_params.eta_EH4
    )

    K_tau_n = compute_K_tau(three_defect_params, carrier="electron", T=T)
    K_tau_p = compute_K_tau(three_defect_params, carrier="hole", T=T)

    # Thermal velocities
    m_eff_e = _M_E_DOS * _m0_kg
    v_th_e = np.sqrt(3 * _k_B_J * T / m_eff_e) * 100  # cm/s

    m_eff_h = _M_H_DOS * _m0_kg
    v_th_h = np.sqrt(3 * _k_B_J * T / m_eff_h) * 100  # cm/s

    sigma_n_eff = K_tau_n / (eta_eff * v_th_e)
    sigma_p_eff = K_tau_p / (eta_eff * v_th_h)

    return RadiationDamageParams(
        eta_Z12=eta_eff,
        E_Z12=0.67,
        sigma_n_Z12=sigma_n_eff,
        sigma_p_Z12=sigma_p_eff,
        eta_EH67=1e-10,
        sigma_n_EH67=1e-20,
        sigma_p_EH67=1e-20,
        eta_EH4=1e-10,
        sigma_n_EH4=1e-20,
        sigma_p_EH4=1e-20,
        eta_removal=three_defect_params.eta_removal,
    )


def cce_uncertainty_envelope(
    fluence_range,
    V_bias=-40.0,
    scale_low=0.5,
    scale_high=2.0,
    epi_thickness_cm=10e-4,
    energy_MeV=62.0,
    damage_params=None,
):
    """Compute min/max CCE bounds from per-defect eta scatter.

    Generates all 8 combinations of (scale_low, scale_high) for each of
    (eta_Z12, eta_EH67, eta_EH4) and computes CCE for each combination.
    Returns element-wise min and max across all combinations, plus the
    nominal (unscaled) CCE.

    Parameters
    ----------
    fluence_range : array_like
        Array of proton fluences (protons/cm^2).
    V_bias : float
        Fixed reverse bias voltage (V, negative). Default -40.
    scale_low : float
        Lower scaling factor for etas. Default 0.5.
    scale_high : float
        Upper scaling factor for etas. Default 2.0.
    epi_thickness_cm : float
        Epitaxial layer thickness (cm). Default 10 um.
    energy_MeV : float
        Proton energy (MeV). Default 62.0.
    damage_params : RadiationDamageParams, optional
        Baseline damage parameters. Default: RadiationDamageParams().

    Returns
    -------
    dict
        Keys: cce_min, cce_max, cce_nominal (numpy arrays), fluences.
    """
    import itertools

    from etna.core.charge_collection import _cce_vs_fluence_multi

    if damage_params is None:
        damage_params = RadiationDamageParams()

    fluence_range = np.asarray(fluence_range, dtype=float)

    # Nominal (unscaled) set first, then all 8 low/high combinations for the 3
    # defects; all 9 * len(fluence_range) points go through one cce_vs_fluence
    # batch (one reference device, one batched engine solve).
    param_sets = [damage_params]
    for scales in itertools.product([scale_low, scale_high], repeat=3):
        s_Z12, s_EH67, s_EH4 = scales
        scaled_params = RadiationDamageParams(
            eta_Z12=damage_params.eta_Z12 * s_Z12,
            E_Z12=damage_params.E_Z12,
            sigma_n_Z12=damage_params.sigma_n_Z12,
            sigma_p_Z12=damage_params.sigma_p_Z12,
            eta_EH67=damage_params.eta_EH67 * s_EH67,
            E_EH67=damage_params.E_EH67,
            sigma_n_EH67=damage_params.sigma_n_EH67,
            sigma_p_EH67=damage_params.sigma_p_EH67,
            eta_EH4=damage_params.eta_EH4 * s_EH4,
            E_EH4=damage_params.E_EH4,
            sigma_n_EH4=damage_params.sigma_n_EH4,
            sigma_p_EH4=damage_params.sigma_p_EH4,
            # Carrier removal tracks Z1/2
            eta_removal=damage_params.eta_removal * s_Z12,
        )
        param_sets.append(scaled_params)

    results = _cce_vs_fluence_multi(
        fluence_range,
        param_sets,
        V_bias=V_bias,
        epi_thickness_cm=epi_thickness_cm,
        energy_MeV=energy_MeV,
    )
    all_cce = np.array([r["cce_values"] for r in results])
    cce_nominal = all_cce[0]

    return {
        "cce_min": np.min(all_cce, axis=0),
        "cce_max": np.max(all_cce, axis=0),
        "cce_nominal": cce_nominal,
        "fluences": fluence_range,
    }


def radiation_hardness_sweep(
    epi_thicknesses,
    N_D_bulks,
    V_biases,
    target_fluence,
    energy_MeV=62.0,
    damage_params=None,
):
    """Sweep device geometry parameters and rank by CCE retention.

    Iterates over all combinations of epi thickness, bulk doping, and bias
    voltage. For each combination, computes CCE at pristine and target
    fluence, returning a DataFrame sorted by CCE retention (damaged/pristine).

    Parameters
    ----------
    epi_thicknesses : array_like
        Epitaxial layer thicknesses (cm).
    N_D_bulks : array_like
        Bulk doping concentrations (cm^-3).
    V_biases : array_like
        Reverse bias voltages (V, negative).
    target_fluence : float
        Proton fluence at which to evaluate damage (protons/cm^2).
    energy_MeV : float
        Proton energy (MeV). Default 62.0.
    damage_params : RadiationDamageParams, optional
        Damage parameters. Default: RadiationDamageParams().

    Returns
    -------
    pandas.DataFrame
        Columns: epi_um, N_D_bulk, V_bias, CCE_pristine, CCE_damaged,
        CCE_retention. Sorted by CCE_retention descending.
    """
    import itertools

    import pandas as pd

    from etna.core.charge_collection import cce_vs_fluence

    records = []
    for epi, nd, vb in itertools.product(epi_thicknesses, N_D_bulks, V_biases):
        try:
            result = cce_vs_fluence(
                fluence_range=np.array([0.0, target_fluence]),
                V_bias=vb,
                epi_thickness_cm=epi,
                N_D_bulk=nd,
                energy_MeV=energy_MeV,
                damage_params=damage_params,
            )
            cce_pristine = result["cce_values"][0]
            cce_damaged = result["cce_values"][1]
            cce_retention = cce_damaged / cce_pristine if cce_pristine > 0 else np.nan
        except Exception as e:
            logger.warning(
                "radiation_hardness_sweep: failed for epi=%.1e, N_D=%.1e, V=%.1f: %s",
                epi,
                nd,
                vb,
                e,
            )
            cce_pristine = np.nan
            cce_damaged = np.nan
            cce_retention = np.nan

        records.append(
            {
                "epi_um": epi * 1e4,
                "N_D_bulk": nd,
                "V_bias": vb,
                "CCE_pristine": cce_pristine,
                "CCE_damaged": cce_damaged,
                "CCE_retention": cce_retention,
            }
        )

    return (
        pd.DataFrame(records)
        .sort_values("CCE_retention", ascending=False)
        .reset_index(drop=True)
    )
