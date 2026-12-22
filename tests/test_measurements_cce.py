"""Measured CCE(V): loader, comparison with run_cce. Data are SYNTHETIC (from the model)."""

from __future__ import annotations

import numpy as np
import pytest

import etna
import etna.measurements as M
from etna import DeviceConfig
from tests._measurement_synth import SYNTH_NOTE, g

SIGMA = 0.005
# not the default device: the comparison must simulate the one it is given
CFG = DeviceConfig(
    epi_thickness_um=12.0, N_D_junction=4e14, N_D_bulk=3e14, T=300.0, area_cm2=0.01
)


def cce_csv(V, cce, meta=(), header="V_V,CCE_fraction", sign=1.0):
    lines = [SYNTH_NOTE, *meta, header]
    lines += [f"{g(sign * v)},{g(c)}" for v, c in zip(V, cce)]
    return "\n".join(lines) + "\n"


def model(V, cfg=CFG):
    """run_cce at exactly the biases V (uniform grid 0 .. min V)."""
    n = int(round(-min(V))) + 1
    r = etna.run_cce(cfg, v_start=0.0, v_stop=float(min(V)), n_points=n)
    return np.interp(-np.asarray(V), -r.x, r.y)


def _issues(text):
    with pytest.raises(M.MeasurementFileError) as e:
        M.load_cce_csv(text)
    return e.value.issues


V = -np.arange(1.0, 31.0)


def test_round_trip_noiseless_and_device_dependence():
    data = M.load_cce_csv(cce_csv(V, model(V)))
    cmp = M.compare_cce(data, CFG)
    assert cmp.exact_grid and cmp.n_points == len(V)
    assert cmp.rms_cce < 1e-5
    assert cmp.config == CFG
    assert M.compare_cce(data, DeviceConfig()).rms_cce > 100 * cmp.rms_cce + 1e-5


def test_round_trip_rms_within_injected_noise():
    noise = np.random.default_rng(12345).normal(0.0, SIGMA, len(V))
    text = cce_csv(V, model(V) + noise)
    cmp = M.compare_cce(M.load_cce_csv(text), CFG)
    assert cmp.rms_cce <= np.sqrt(np.mean(noise**2)) + 1e-6


def test_sigma_column_gives_chi2_and_json():
    c = model(V)
    text = SYNTH_NOTE + "\nV_V,CCE_fraction,sigma_CCE_fraction\n"
    text += "".join(f"{g(v)},{g(y)},0.005\n" for v, y in zip(V, c))
    cmp = M.compare_cce(M.load_cce_csv(text), CFG)
    assert cmp.chi2 is not None and cmp.chi2 < 1e-3
    d = cmp.to_dict()
    assert d["kind"] == "etna.measurements.cce_comparison"
    assert d["data"]["kind"] == "CCE" and d["model"]["config_hash"]
    assert "rms_cce" in cmp.to_json()
    assert any("18.4" in x and "epi" in x for x in cmp.limits)


def test_off_grid_biases_are_interpolated():
    v = np.array([-3.3, -7.77, -20.1, -29.9])
    truth = etna.run_cce(CFG, v_start=0.0, v_stop=-29.9, n_points=300)
    cmp = M.compare_cce(
        M.load_cce_csv(cce_csv(v, np.interp(-v, -truth.x, truth.y))), CFG
    )
    assert not cmp.exact_grid
    assert cmp.rms_cce < 1e-3
    assert any("interpolated" in n for n in cmp.notes)


def test_file_temperature_does_not_replace_the_device():
    data = M.load_cce_csv(cce_csv(V, model(V), meta=["# temperature_k: 320"]))
    cmp = M.compare_cce(data, CFG)
    assert cmp.config == CFG
    assert any("320" in n and "300" in n for n in cmp.notes)


def test_reverse_positive_convention():
    text = cce_csv(V, model(V), meta=["# bias_convention: reverse_positive"], sign=-1)
    assert np.allclose(M.load_cce_csv(text).V, V)


@pytest.mark.parametrize(
    "text",
    [
        cce_csv([-5, -10], [97.0, 99.5]),
        cce_csv([-5, -10], [97.0, 99.5], header="V_V,CCE_percent"),
        cce_csv([-5, -10], [97.0, 99.5], header="V_V,CCE_%"),
        "V_V,CCE_fraction\n-5,97%\n",
    ],
)
def test_percent_file_is_refused_with_a_clear_message(text):
    msgs = _issues(text)
    assert any("percent" in m and "divide by 100" in m for m in msgs), msgs


@pytest.mark.parametrize(
    "text, expected",
    [
        ("V_V,CCE_fraction\n10,0.9\n20,0.95\n", "forward bias"),
        ("V_V,CCE_fraction\n-10,0.9\n-10,0.95\n", "line 3, column 'V_V'"),
        ("V_V,CCE_fraction\n-10,-0.1\n", "line 2, column 'CCE_fraction'"),
        ("V_V,CCE_fraction\n0,0.9\n", "reverse bias"),
        ("V_V,CCE_fraction,sigma_CCE_fraction\n-1,0.9,-1\n", "must be >= 0"),
    ],
)
def test_file_problems(text, expected):
    msgs = _issues(text)
    assert any(expected in m for m in msgs), msgs


def test_slightly_above_one_is_warned_not_refused():
    with pytest.warns(M.MeasurementPlausibilityWarning):
        data = M.load_cce_csv("V_V,CCE_fraction\n-10,1.04\n-20,0.99\n")
    assert M.plausibility_report(data)


def test_2d_config_is_refused():
    data = M.load_cce_csv("V_V,CCE_fraction\n-10,0.9\n")
    with pytest.raises(ValueError, match="1D"):
        M.compare_cce(data, DeviceConfig(half_width_um=50.0))
