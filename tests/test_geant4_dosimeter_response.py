"""scripts/geant4_dosimeter_response.py: SiC/water dose ratio against stopping powers.

Skipped without the ``geant4`` extra or its datasets, like test_geant4_microdosimeter.py.
"""

import csv
import math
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


LAYERS = ["--window-mm", "1", "--substrate-um", "350", "--holder-mm", "1"]
PROTON = ["--hadronic", "none", "--energy-MeV", "62", "--events", "2000"]


def test_package_layers_score_their_energy_and_leave_the_water_run_alone(tmp_path):
    (bare,) = run_script(tmp_path / "bare.csv", *PROTON)
    zero = [v if v.startswith("--") else "0" for v in LAYERS]
    run_script(tmp_path / "zero.csv", *PROTON, *zero)
    assert (tmp_path / "zero.csv").read_bytes() == (tmp_path / "bare.csv").read_bytes()

    (row,) = run_script(tmp_path / "layers.csv", *PROTON, *LAYERS)
    # The reference is water everywhere, not a water slab inside the package.
    se = math.hypot(row["se_water"], bare["se_water"])
    assert abs(row["dose_water"] - bare["dose_water"]) < 4 * se
    # Energy left by the beam in each layer over that in the 10 um of SiC: S rho t.
    local = residual_energy_MeV("proton", "water", 62.0, 1.0)
    slab = float(mass_stopping("proton", "sic", local)) * 3.21 * 10
    water = float(mass_stopping("proton", "water", local))
    assert row["substrate_per_slab"] == pytest.approx(35, rel=0.05)
    # Epoxy and Al: S/rho within 5 % and 25 % of water.
    assert row["window_per_slab"] == pytest.approx(water * 1.2 * 1000 / slab, rel=0.1)
    assert row["holder_per_slab"] == pytest.approx(
        0.8 * water * 2.7 * 1000 / slab, rel=0.1
    )


def test_spectrum_of_one_line_is_that_energy(tmp_path):
    spectrum = tmp_path / "s.csv"
    spectrum.write_text("energy_MeV,weight\n62,2\n150,0\n")
    args = ["--hadronic", "none", "--events", "2000"]
    (row,) = run_script(tmp_path / "s_out.csv", *args, "--spectrum", str(spectrum))
    local = residual_energy_MeV("proton", "water", 62.0, 1.0)
    stopping = float(mass_stopping("proton", "sic", local))
    assert row["energy_MeV"] == 62.0
    assert row["stopping_ratio"] is None
    assert abs(row["dose_sic"] - stopping) < 4 * row["se_sic"] + 0.02 * stopping


def test_spectrum_mixes_its_lines(tmp_path):
    spectrum = tmp_path / "s.csv"
    spectrum.write_text("energy_MeV,weight\n62,1\n150,3\n")
    args = ["--hadronic", "none", "--events", "4000"]
    (row,) = run_script(tmp_path / "s_out.csv", *args, "--spectrum", str(spectrum))
    expected = sum(
        w * float(mass_stopping("proton", "sic", residual_energy_MeV("proton", "water", e, 1.0)))
        for e, w in ((62.0, 0.25), (150.0, 0.75))
    )  # fmt: skip
    assert row["energy_MeV"] == 128.0
    assert abs(row["dose_sic"] - expected) < 4 * row["se_sic"] + 0.02 * expected


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["--window-mm", "2", "--depth-mm", "2"], "--window-mm"),
        (["--holder-mm", "-1"], ">= 0"),
        (["--holder-mm", "290", "--depth-mm", "50"], "300 mm"),
        (["--spectrum", "x.csv", "--energy-MeV", "6"], "not allowed"),
    ],
)
def test_bad_package_arguments_are_refused(tmp_path, args, message):
    script = ROOT / "scripts" / "geant4_dosimeter_response.py"
    out = tmp_path / "x.csv"
    proc = subprocess.run(
        [sys.executable, str(script), *args, "--output", str(out)],
        cwd=ROOT, stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=300,
    )  # fmt: skip
    assert proc.returncode == 2
    assert message in proc.stderr
    assert not out.exists()
