"""Fast data-pipeline test for the run_microdosimetry facade (LIB-06, bucket-c).

run_microdosimetry is the only bucket-c facade — a pure data pipeline that
loads MC events, aggregates per-event collected energy, and computes an
ICRU-36 lineal energy spectrum. It touches NO devsim, so this test runs the
facade end-to-end against the committed synthetic fixture
(data/synthetic_mc_events.csv) and asserts the SimResult contract.

The CSV path is resolved relative to the repo root via
Path(__file__).parent.parent so the test is CWD-independent (it does not
assume pytest was invoked from the repo root).
"""

from pathlib import Path

import numpy as np
import pytest

from etna import DeviceConfig, run_microdosimetry
from etna.api.results import SimResult

# CWD-independent path to the committed synthetic MC-events fixture.
MC_CSV_PATH = Path(__file__).parent.parent / "data" / "synthetic_mc_events.csv"


def test_run_microdosimetry_data_pipeline():
    """run_microdosimetry produces a valid y*d(y) SimResult from the fixture."""
    assert MC_CSV_PATH.exists(), f"fixture missing: {MC_CSV_PATH}"

    result = run_microdosimetry(
        DeviceConfig(),
        mc_csv_path=str(MC_CSV_PATH),
        sv_thickness_um=10,
        sv_width_um=150,
    )

    # Output type and sim_type.
    assert isinstance(result, SimResult)
    assert result.sim_type == "microdosimetry"

    # Output shape: x (bin centers) and y (y*d(y)) are equal-length, non-empty.
    x = np.asarray(result.x, dtype=float)
    y = np.asarray(result.y, dtype=float)
    assert len(x) == len(y)
    assert len(x) > 0

    # All values finite (no NaN/inf in the spectrum).
    assert np.all(np.isfinite(x))
    assert np.all(np.isfinite(y))

    # metadata carries the microdosimetric means; Jensen's inequality
    # requires y_D >= y_F for a well-formed lineal energy spectrum.
    assert "y_F" in result.metadata
    assert "y_D" in result.metadata
    assert result.metadata["y_D"] >= result.metadata["y_F"]


def test_in_memory_stream_gives_the_same_spectrum_as_the_path():
    """audit C-17: a file-like object is accepted (the app passes io.BytesIO)."""
    import io

    by_path = run_microdosimetry(DeviceConfig(), mc_csv_path=str(MC_CSV_PATH))
    by_stream = run_microdosimetry(
        DeviceConfig(), mc_csv_path=io.BytesIO(MC_CSV_PATH.read_bytes())
    )
    assert by_stream.metadata["y_F"] == by_path.metadata["y_F"]
    assert by_stream.metadata["y_D"] == by_path.metadata["y_D"]
    np.testing.assert_array_equal(by_stream.y, by_path.y)


@pytest.mark.parametrize(
    "csv, kwargs, match",
    [
        (
            b"event_id,x,y,z,edep\n0,0,0,0,100\n",
            {"sv_thickness_um": 0.0},
            "sv_thickness_um",
        ),
        (
            b"event_id,x,y,z,edep\n0,0,0,0,100\n",
            {"sv_width_um": float("nan")},
            "sv_width_um",
        ),
        (b"event_id,x,y,z,edep\n", {}, "no events"),
        (b"event_id,x,y,z,edep\n0,0,0,0,100\n1,0,0,0,-5\n", {}, "negative"),
        (b"event_id,x,y,z,edep\n0,0,0,0,0\n1,0,0,0,0\n", {}, "deposits any energy"),
    ],
)
def test_meaningless_inputs_raise_instead_of_silent_spectrum(csv, kwargs, match):
    """audit C-09: no more y_F = 0 / nan 'successful' results."""
    import io

    with pytest.raises(ValueError, match=match):
        run_microdosimetry(DeviceConfig(), mc_csv_path=io.BytesIO(csv), **kwargs)


def test_finite_sv_cauchy_chord_length_uses_the_width():
    """audit-v7 D-15 follow-up: the facade's l_bar is Cauchy's 4V/S for the finite box
    (square footprint by default), so sv_width_um now changes l_bar and y. Fails on the
    old behaviour (slab l_bar = 2 t = 20 um for every width)."""
    from etna.core.microdosimetry import mean_chord_length

    default = run_microdosimetry(DeviceConfig(), mc_csv_path=str(MC_CSV_PATH))
    wide = run_microdosimetry(
        DeviceConfig(), mc_csv_path=str(MC_CSV_PATH), sv_width_um=150.0
    )
    slab = run_microdosimetry(
        DeviceConfig(), mc_csv_path=str(MC_CSV_PATH), chord_model="slab"
    )
    # DESIGN-2 SV 100 x 100 x 10 um: 4 * 1e5 / (2 * (1e3 + 1e4 + 1e3)) = 16.667 um
    assert default.metadata["l_bar_um"] == pytest.approx(100.0 / 6.0, rel=1e-12)
    assert default.metadata["l_bar_um"] == mean_chord_length(10.0, 100.0, 100.0)
    assert wide.metadata["l_bar_um"] == pytest.approx(9e5 / 51e3, rel=1e-12)
    assert slab.metadata["l_bar_um"] == 20.0
    # y = epsilon / l_bar: the means scale by 2t / l_bar = 1.2 against the slab value
    # (to the log-bin resolution of lineal_energy_spectrum)
    assert default.metadata["y_F"] == pytest.approx(1.2 * slab.metadata["y_F"], rel=2e-3)
    assert default.metadata["y_F"] > 1.1 * slab.metadata["y_F"]
    # an explicit depth enters too (rectangular footprint)
    rect = run_microdosimetry(
        DeviceConfig(), mc_csv_path=str(MC_CSV_PATH), sv_depth_um=200.0
    )
    assert rect.metadata["l_bar_um"] == mean_chord_length(10.0, 100.0, 200.0)
    assert rect.metadata["l_bar_um"] != default.metadata["l_bar_um"]
    with pytest.raises(ValueError, match="chord_model"):
        run_microdosimetry(DeviceConfig(), mc_csv_path=str(MC_CSV_PATH), chord_model="x")


# ------------------------------------------------------- opt-in detector response
def _events(n=4000, seed=1):
    rng = np.random.default_rng(seed)
    e = rng.uniform(20.0, 200.0, n)
    rows = "".join(f"{i},0,0,0,{v!r}\n" for i, v in enumerate(e.tolist()))
    return e, "event_id,x,y,z,edep\n" + rows


def _run(csv, **kw):
    import io

    return run_microdosimetry(DeviceConfig(), mc_csv_path=io.StringIO(csv), **kw)


def test_constant_cce_and_kappa_scale_the_means():
    _, csv = _events()
    base = _run(csv)
    for kw, factor in (
        (dict(cce_interp=lambda let: 0.5), 0.5),
        (dict(kappa_constant=0.4), 0.4),
    ):
        got = _run(csv, **kw)
        assert got.metadata["y_F"] == pytest.approx(factor * base.metadata["y_F"], rel=1e-3)
        assert got.metadata["y_D"] == pytest.approx(factor * base.metadata["y_D"], rel=1e-3)
    assert "response" not in base.metadata
    assert _run(csv, kappa_constant=0.4).metadata["response"]["kappa_constant"] == 0.4


def test_threshold_removes_exactly_the_events_below_it():
    e, csv = _events()
    got = _run(csv, threshold_keV=50.0)
    assert got.metadata["n_events"] == int(np.sum(e > 50.0))
    assert got.metadata["response"]["n_below_threshold"] == int(np.sum(e <= 50.0))


def test_electronic_noise_has_the_requested_width():
    n = 20000
    csv = "event_id,x,y,z,edep\n" + "".join(f"{i},0,0,0,100.0\n" for i in range(n))
    base = _run(csv)
    enc = 500.0  # e- rms -> 3.9 keV
    got = _run(csv, enc_electrons=enc, seed=3)
    sigma = enc * 7.8e-3
    l_bar = base.metadata["l_bar_um"]
    # y_D / y_F = 1 + (sigma / mean)^2 for the noisy delta line (binning ~1e-4)
    ratio = got.metadata["y_D"] / got.metadata["y_F"] - base.metadata["y_D"] / base.metadata["y_F"]
    assert got.metadata["y_F"] == pytest.approx(100.0 / l_bar, rel=2e-2)
    assert ratio == pytest.approx((sigma / 100.0) ** 2, abs=5e-4)


def test_particle_energy_without_a_kappa_source_is_refused():
    _, csv = _events(10)
    with pytest.raises(ValueError, match="kappa"):
        _run(csv, particle_energy_MeV=62.0)


# ------------------------------------------------- normal chord, standard errors
def test_normal_chord_is_the_thickness():
    """A beam along the thickness: l_bar = t, whatever the footprint."""
    _, csv = _events()
    slab = _run(csv, chord_model="slab")
    got = _run(csv, chord_model="normal", sv_width_um=100.0, sv_depth_um=250.0)
    assert got.metadata["l_bar_um"] == 10.0
    assert got.metadata["chord_model"] == "normal"
    # twice the slab value (l_bar = 2 t), to the log-bin resolution
    assert got.metadata["y_F"] == pytest.approx(2 * slab.metadata["y_F"], rel=2e-3)


def test_standard_errors_are_those_of_the_event_moments():
    from etna.core.mc_response import lineal_moments

    e, csv = _events()
    md = _run(csv, chord_model="normal").metadata
    want = lineal_moments(e, 10.0)
    assert md["se_y_F"] == pytest.approx(want["se_y_F"], rel=1e-9)
    assert md["se_y_D"] == pytest.approx(want["se_y_D"], rel=1e-9)
    # they follow the events of the spectrum: response, threshold and kappa included
    cut = _run(csv, chord_model="normal", threshold_keV=50.0, kappa_constant=0.4).metadata
    want = lineal_moments(0.4 * e[e > 50.0], 10.0)
    assert cut["se_y_D"] == pytest.approx(want["se_y_D"], rel=1e-9)


def test_rare_high_energy_events_are_counted_with_their_share_of_y_D():
    e = np.r_[np.full(998, 20.0), 2000.0, 3000.0, 0.0]
    csv = "event_id,x,y,z,edep\n" + "".join(f"{i},0,0,0,{v}\n" for i, v in enumerate(e))
    md = _run(csv).metadata
    assert md["n_high_y"] == 2  # y > 10 y_F, i.e. above 250 keV
    assert md["high_y_share_of_y_D"] == pytest.approx(1.3e7 / np.sum(e**2), rel=1e-9)
    _, uniform = _events()
    md = _run(uniform).metadata
    assert (md["n_high_y"], md["high_y_share_of_y_D"]) == (0, 0.0)


def test_events_outside_the_bins_do_not_enter_the_standard_errors():
    csv = "event_id,x,y,z,edep\n0,0,0,0,100\n1,0,0,0,100\n2,0,0,0,1e9\n"
    md = _run(csv).metadata
    assert md["n_out_of_range"] == 1
    assert md["se_y_F"] == 0.0 and md["n_high_y"] == 0
