"""scripts/geant4_dosimeter_response.py: SiC/water dose ratio against stopping powers.

Skipped without the ``geant4`` extra or its datasets, like test_geant4_microdosimeter.py.
"""

import csv
import subprocess
import sys

import pytest

from etna.core.stopping_power import mass_stopping, residual_energy_MeV
from tests.test_geant4_microdosimeter import ROOT, pytestmark  # noqa: F401 (skip mark)


def run_script(out, *args):
    script = ROOT / "scripts" / "geant4_dosimeter_response.py"
    proc = subprocess.run(
        [sys.executable, str(script), *args, "--output", str(out)],
        cwd=ROOT,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    with open(out, newline="") as f:
        return [
            {k: float(v) if v else None for k, v in r.items()}
            for r in csv.DictReader(f)
        ]


def test_proton_doses_against_stopping_powers(tmp_path):
    args = ["--hadronic", "none", "--energy-MeV", "62", "150", "--events", "2000"]
    rows = run_script(tmp_path / "p.csv", *args)
    assert [r["energy_MeV"] for r in rows] == [62.0, 150.0]
    for r in rows:
        # One primary per cm2 gives 1 x S/rho: checks the dose normalisation, not only
        # the ratio, and that the second energy is really the one simulated.
        local = residual_energy_MeV("proton", "water", r["energy_MeV"], 1.0)
        for material in ("sic", "water"):
            stopping = float(mass_stopping("proton", material, local))
            dose, se = r[f"dose_{material}"], r[f"se_{material}"]
            assert 0 < se < 0.03 * dose
            assert abs(dose - stopping) < 4 * se + 0.02 * stopping
        assert r["ratio"] == pytest.approx(r["dose_sic"] / r["dose_water"], rel=1e-4)
        assert r["stopping_ratio"] == pytest.approx(0.825, abs=0.01)


def test_electrons_have_no_etna_reference(tmp_path):
    args = ["--particle", "e-", "--energy-MeV", "9", "--hadronic", "none"]
    (row,) = run_script(
        tmp_path / "e.csv", *args, "--depth-mm", "20", "--events", "300"
    )
    assert row["stopping_ratio"] is None
    assert row["ratio"] == pytest.approx(0.85, abs=5 * row["se_ratio"])
    assert row["se_ratio"] < 0.15
