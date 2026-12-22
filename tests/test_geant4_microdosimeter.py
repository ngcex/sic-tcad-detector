"""scripts/geant4_microdosimeter.py against NIST and the facade that reads its CSV.

Skipped without the ``geant4`` extra or its datasets: importing geant4_pybind without them
asks to download 1.7 GB. The script runs in a subprocess (one Geant4 run per process).
"""

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from etna import DeviceConfig, run_microdosimetry
from etna.core.stopping_power import linear_stopping, residual_energy_MeV

ROOT = Path(__file__).resolve().parents[1]
HAS_DATA = "GEANT4_DATA_DIR" in os.environ or (Path.home() / ".geant4_pybind").is_dir()

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("geant4_pybind") is None or not HAS_DATA,
    reason="needs --extra geant4 and the Geant4 datasets (docs/USAGE.md, section 6)",
)


def run_script(out, *args):
    """CSV of one run of the script."""
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "geant4_microdosimeter.py")]
        + [*args, "--output", str(out)],
        cwd=ROOT,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    return pd.read_csv(out)


def test_bare_sv_deposit_against_nist_and_facade(tmp_path):
    out = tmp_path / "events.csv"
    n, thickness_um = 3000, 10.0
    steps = run_script(out, "--events", str(n), "--surround-um", "0")
    assert list(steps.columns) == ["event_id", "x", "y", "z", "edep"]
    assert steps[["x", "y"]].abs().to_numpy().max() <= 50e-4
    assert steps["z"].between(0.0, thickness_um * 1e-4).all()
    assert steps["event_id"].nunique() == n  # every proton crosses the SV

    # Delta rays carry 7 % of the loss out of a bare SV. A ratio of 1 means that the
    # production cut is back at Geant4's mm-scale default (no delta rays).
    mean = steps["edep"].sum() / n
    loss = float(linear_stopping("proton", "sic", 62.0)) * 1e3 * thickness_um * 1e-4
    assert 0.89 < mean / loss < 0.96

    meta = run_microdosimetry(DeviceConfig(), out).metadata
    assert meta["y_F"] * meta["l_bar_um"] == pytest.approx(mean, rel=0.01)


def test_upstream_water_slows_the_beam(tmp_path):
    """62 MeV protons after 25 mm of water: NIST energy loss at the residual energy."""
    n, thickness_um, water_mm = 1500, 10.0, 25.0
    args = ["--events", str(n), "--water-mm", str(water_mm), "--sv-width-um", "5000"]
    steps = run_script(tmp_path / "events.csv", *args, "--energy-sigma-MeV", "0.3")
    assert steps["z"].between(0.0, thickness_um * 1e-4).all()  # no hit in the water
    eps = steps.groupby("event_id")["edep"].sum()
    # Nuclear events, delta rays and the edges are out of the central part.
    centre = eps[(eps > 0.5 * eps.median()) & (eps < 2 * eps.median())]
    assert len(centre) > 0.7 * n

    residual = residual_energy_MeV("proton", "water", 62.0, water_mm / 10)
    loss = float(linear_stopping("proton", "sic", residual)) * thickness_um * 0.1
    assert centre.mean() == pytest.approx(loss, rel=0.05)
    assert centre.mean() > 1.8 * 27.8  # loss of the 62 MeV beam without water
