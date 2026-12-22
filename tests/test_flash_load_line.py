"""FLASH external circuit: the quasi-static load line of the detector with a series
resistance and a finite bias capacitor (magnitudes of the reverse bias)."""

from __future__ import annotations

import devsim
import numpy as np
import pytest

import etna.core.flash_recombination as FR
from etna import DeviceConfig, run_flash_recombination

V = np.linspace(0.0, 30.0, 31)
FLAT = np.ones_like(V)
V0 = 40.0
LINEAR = V / V0
T = np.linspace(0.0, 1e-6, 201)
I0 = np.full_like(T, 1e-3)


def test_ideal_source_gives_the_static_cce():
    r = FR.flash_load_line(V, LINEAR, I0, T, 30.0)
    assert r["cce_pulse"] == pytest.approx(30.0 / V0, rel=1e-12)
    assert r["V_min"] == pytest.approx(30.0, rel=1e-12) and not r["collapsed"]


def test_series_resistance_drops_the_bias_by_R_I():
    r = FR.flash_load_line(V, FLAT, I0, T, 30.0, R_series=1e3)
    assert r["V_min"] == pytest.approx(30.0 - 1e3 * 1e-3, rel=1e-10)
    assert r["Q_collected_C"] == pytest.approx(1e-3 * 1e-6, rel=1e-10)


def test_capacitor_droops_by_Q_over_C():
    C = 1e-9
    r = FR.flash_load_line(V, FLAT, I0, T, 30.0, C_bias=C)
    assert 30.0 - r["V_min"] == pytest.approx(1e-9 / C, rel=1e-6)


def test_linear_cce_with_series_resistance_has_the_closed_form():
    R = 5e3
    r = FR.flash_load_line(V, LINEAR, I0, T, 30.0, R_series=R)
    assert r["V_min"] == pytest.approx(30.0 / (1 + R * 1e-3 / V0), rel=1e-8)


def test_linear_cce_on_a_capacitor_discharges_exponentially():
    C = 1e-10
    r = FR.flash_load_line(V, LINEAR, I0, T, 30.0, C_bias=C)
    assert r["V_min"] == pytest.approx(30.0 * np.exp(-1e-3 * T[-1] / (C * V0)), rel=1e-3)


def test_a_drop_beyond_the_bias_is_flagged_and_not_extrapolated():
    r = FR.flash_load_line(V, FLAT, I0, T, 30.0, R_series=1e5)
    assert r["collapsed"] and np.isnan(r["cce_pulse"])


def test_facade_pulse_circuit():
    cfg, rate = DeviceConfig(), np.array([100.0])
    base = run_flash_recombination(cfg, rate)
    pulse = dict(dose_per_pulse_Gy=1.0, pulse_width_s=2e-6)
    ideal = run_flash_recombination(cfg, rate, **pulse)
    assert np.array_equal(ideal.y, base.y) and "pulse" not in base.metadata
    p = ideal.metadata["pulse"]
    static = run_flash_recombination(cfg, np.array([1.0 / 2e-6])).y[0]
    assert p["cce_pulse"] == pytest.approx(static, abs=1e-9)
    small = run_flash_recombination(cfg, rate, series_resistance_ohm=50.0, **pulse)
    assert small.metadata["pulse"]["cce_pulse"] == pytest.approx(static, abs=2e-3)
    assert small.metadata["pulse"]["V_min"] < 30.0
    big = run_flash_recombination(cfg, rate, series_resistance_ohm=1e6, **pulse)
    assert big.metadata["pulse"]["collapsed"]


@pytest.mark.parametrize(
    "kw",
    [
        dict(dose_per_pulse_Gy=1.0),
        dict(series_resistance_ohm=50.0),
        dict(dose_per_pulse_Gy=1.0, pulse_width_s=1e-6, series_resistance_ohm=-1.0),
    ],
)
def test_facade_refuses_incomplete_or_negative_circuits(kw):
    with pytest.raises(ValueError):
        run_flash_recombination(DeviceConfig(), np.array([100.0]), **kw)


def test_devsim_convergence_failure_is_a_nan_point(monkeypatch):
    def fail(*a, **k):
        raise devsim.error("Convergence failure!")

    monkeypatch.setattr(FR, "solve_with_continuation", fail)
    r = FR.cce_vs_dose_rate([100.0], solver="devsim")
    assert np.isnan(r["cce_values"][0])
