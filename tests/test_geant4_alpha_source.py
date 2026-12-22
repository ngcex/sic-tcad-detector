"""scripts/geant4_alpha_source.py: air gap against NIST ASTAR, energy balance, CSV files.

Skipped without the ``geant4`` extra or its datasets, as test_geant4_microdosimeter.py.
"""

import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
HAS_DATA = "GEANT4_DATA_DIR" in os.environ or (Path.home() / ".geant4_pybind").is_dir()

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("geant4_pybind") is None or not HAS_DATA,
    reason="needs --extra geant4 and the Geant4 datasets (docs/USAGE.md, section 6)",
)


def run(prefix, *options):
    """(summary by nuclide, energy balance ratio, spectrum, depth-dose) of one run."""
    script = str(ROOT / "scripts" / "geant4_alpha_source.py")
    proc = subprocess.run(
        [sys.executable, script, "--output-prefix", str(prefix), *options],
        cwd=ROOT,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    rows = re.findall(
        r"^(\d+\w+): (\d+) of (\d+) .* mean ([\d.]+) MeV, most probable ([\d.]+) MeV",
        proc.stdout,
        re.M,
    )
    summary = {r[0]: [float(v) for v in r[1:]] for r in rows}
    balance = float(re.search(r"out/in = ([\d.]+)", proc.stdout)[1])
    spectrum = pd.read_csv(f"{prefix}_spectrum.csv")
    depth = pd.read_csv(f"{prefix}_depth_dose.csv")
    assert list(spectrum.columns) == ["nuclide", "energy_MeV", "counts"]
    assert list(depth.columns) == ["nuclide", "z_um", "dEdz_keV_per_um"]
    return summary, balance, spectrum, depth


def test_am241_through_8mm_air(tmp_path):
    summary, balance, spectrum, depth = run(tmp_path / "am", "--events", "500")
    arrived, emitted, mean, _ = summary["241Am"]
    assert arrived == emitted == spectrum["counts"].sum() == 500
    assert mean == pytest.approx(4.765, abs=0.03)  # NIST ASTAR (docs/VV_REPORT.md)
    assert balance == pytest.approx(1.0, abs=1e-3)
    # The epi stops the alphas: the depth-dose holds the energy that arrives.
    dz = depth["z_um"].diff().median()
    assert depth["dEdz_keV_per_um"].sum() * dz == pytest.approx(mean * 1e3, rel=2e-3)


def test_mixed_source_through_a_full_stack(tmp_path):
    """Every layer option, an extended source, one row set per nuclide."""
    summary, balance, _, depth = run(
        *(tmp_path / "mix", "--source", "mixed", "--events", "600"),
        *("--foil", "G4_Au:0.5", "--metal", "G4_Ti:0.05", "G4_Al:0.1"),
        *("--passivation", "Si3N4:0.1", "G4_SILICON_DIOXIDE:0.05", "--p-plus-um", "1"),
        *("--source-diameter-mm", "8", "--detector-width-mm", "3"),
    )
    assert balance == pytest.approx(1.0, abs=1e-3)
    assert [summary[n][1] for n in ("239Pu", "241Am", "244Cm")] == [200, 200, 200]
    means = [summary[n][2] for n in ("239Pu", "241Am", "244Cm")]
    assert means == sorted(means)
    assert 3.5 < means[1] < 4.5  # below the 4.765 MeV of the bare 8 mm of air
    # z starts at the SiC surface: the p+ layer is in the depth-dose, not in the energy
    # that arrives at the epi.
    dose = depth[depth["nuclide"] == "241Am"]
    dz = np.median(np.diff(dose["z_um"]))
    in_epi = dose[dose["z_um"] > 1.0]["dEdz_keV_per_um"].sum() * dz
    assert in_epi == pytest.approx(means[1] * 1e3, rel=5e-3)


@pytest.mark.parametrize("metal", ["G4_Al", "G4_W"])
def test_gaggl_source_most_probable_energy(tmp_path, metal):
    """arXiv:2210.08570 section 2.4: 3.83 MeV from their GATE simulation. The 235 nm
    Ti/Al/Ti/W stack is printed without its split: all Al and all W bound it."""
    summary, *_ = run(
        *(tmp_path / "gaggl", "--events", "1000", "--gap-mm", "8.5"),
        *("--foil", "G4_Au:1.4", "--metal", f"{metal}:0.235"),
        *("--passivation", "Si3N4:0.1", "G4_SILICON_DIOXIDE:0.05"),
        *("--source-diameter-mm", "8", "--detector-width-mm", "3"),
    )
    assert summary["241Am"][3] == pytest.approx(3.83, abs=0.10)
