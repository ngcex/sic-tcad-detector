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
from etna.core.stopping_power import linear_stopping

ROOT = Path(__file__).resolve().parents[1]
HAS_DATA = "GEANT4_DATA_DIR" in os.environ or (Path.home() / ".geant4_pybind").is_dir()

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("geant4_pybind") is None or not HAS_DATA,
    reason="needs --extra geant4 and the Geant4 datasets (docs/USAGE.md, section 6)",
)


def test_bare_sv_deposit_against_nist_and_facade(tmp_path):
    out = tmp_path / "events.csv"
    n, thickness_um = 3000, 10.0
    args = ["--events", str(n), "--surround-um", "0", "--output", str(out)]
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "geant4_microdosimeter.py"), *args],
        cwd=ROOT,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]

    steps = pd.read_csv(out)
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
