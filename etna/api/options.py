"""Selectable scenarios of the app: ``label -> (value, note)``.

Unless a note says otherwise every value is an ASSUMED typical scenario, not a
measurement of any setup. The first entry of each list is the current default.
"""

from __future__ import annotations

CUSTOM = "Custom…"
_ASSUMED = "assumed typical scenario, not a measurement"

# value: (dose per pulse in Gy, pulse width in s); None = continuous beam
FLASH_BEAMS = {
    "UHDR electron linac, mid: 1 Gy in 2 µs": ((1.0, 2e-6), _ASSUMED),
    "UHDR electron linac, low: 0.1 Gy in 2 µs": ((0.1, 2e-6), _ASSUMED),
    "UHDR electron linac, high: 10 Gy in 4 µs": ((10.0, 4e-6), _ASSUMED),
    "Conventional linac: 1 mGy in 4 µs": ((1e-3, 4e-6), _ASSUMED),
    "Continuous beam (cyclotron protons, e.g. 62 MeV)": (
        None,
        "no pulse: only the dose-rate sweep, no external circuit (RF microbunches "
        "are not a pulse for this model)",
    ),
}

# resistance crossed by the pulse current: a bias resistor upstream of the capacitor
# at the detector is not in this path
SERIES_RESISTANCE_OHM = {
    "0 Ω (ideal)": (0.0, "no series resistance"),
    "50 Ω (matched coax or scope input)": (50.0, "standard input impedance"),
    "1 kΩ": (1e3, _ASSUMED),
    "10 kΩ": (1e4, _ASSUMED),
    "100 kΩ": (1e5, _ASSUMED),
    "1 MΩ": (1e6, _ASSUMED),
}

BIAS_CAPACITANCE_F = {
    "Ideal source": (None, "no droop of the supply"),
    "1 nF": (1e-9, _ASSUMED),
    "10 nF": (1e-8, _ASSUMED),
    "100 nF": (1e-7, _ASSUMED),
    "1 µF": (1e-6, _ASSUMED),
}

# value: (width, thickness) in µm
MICRO_SV_UM = {
    "DESIGN-2: 100 × 10 µm": ((100.0, 10.0), "the current default geometry"),
    "150 × 10 µm": ((150.0, 10.0), "the default before 2026-10-20"),
}

MICRO_ENC_ELECTRONS = {
    "0 e⁻ (ideal)": (0.0, "no electronic noise"),
    "300 e⁻ rms": (300.0, _ASSUMED),
    "1000 e⁻ rms": (1000.0, _ASSUMED),
    "3000 e⁻ rms": (3000.0, _ASSUMED),
}

MICRO_THRESHOLD_KEV = {
    "0 keV (none)": (0.0, "every event is kept"),
    "10 keV": (10.0, _ASSUMED),
    "30 keV": (30.0, _ASSUMED),
    "100 keV": (100.0, _ASSUMED),
}

MICRO_FANO = {
    "Off": (None, "no Fano fluctuation"),
    "0.1": (0.1, "assumed SiC-like value"),
}

# proton kinetic energy of the SiC -> water conversion (NIST Bragg table); None = off
TISSUE_PROTON_MEV = {
    "Off (y in SiC)": (None, "no conversion"),
    "Water, 1 MeV protons": (1.0, "NIST PSTAR, SiC by Bragg additivity"),
    "Water, 10 MeV protons": (10.0, "NIST PSTAR, SiC by Bragg additivity"),
    "Water, 62 MeV protons": (62.0, "NIST PSTAR, SiC by Bragg additivity"),
    "Water, 150 MeV protons": (150.0, "NIST PSTAR, SiC by Bragg additivity"),
}
