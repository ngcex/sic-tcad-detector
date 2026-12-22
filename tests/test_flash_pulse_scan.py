"""run_flash_pulse_scan: all R x C combinations on one CCE(V) solve per dose rate."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

import etna
import etna.api.simulation as SIM
from etna import DeviceConfig, run_flash_recombination

PULSES = [(1.0, 1e-6), (0.1, 2e-6)]
R = [0.0, 1000.0]
C = [None, 1e-9]


def _scan(**kw):
    args = dict(
        doses_per_pulse_Gy=[d for d, _ in PULSES],
        pulse_widths_s=[w for _, w in PULSES],
        series_resistances_ohm=R,
        bias_capacitances_F=C,
    )
    args.update(kw)
    return etna.run_flash_pulse_scan(DeviceConfig(), **args)


def test_rows_equal_the_single_run_exactly():
    rows = _scan()
    combos = list(itertools.product(PULSES, R, C))
    assert len(rows) == len(combos)
    for row, ((d, w), r, c) in zip(rows, combos):
        one = run_flash_recombination(
            DeviceConfig(),
            np.array([100.0]),
            dose_per_pulse_Gy=d,
            pulse_width_s=w,
            series_resistance_ohm=r,
            bias_capacitance_F=c,
        ).metadata["pulse"]
        for k, v in one.items():  # NaN (collapsed pulse) equals NaN
            assert row[k] == v or (v != v and row[k] != row[k]), k
        assert row["dose_rate_Gy_s"] == d / w
        assert row["solved"] and row["quasi_static"]


def test_cce_solved_once_per_distinct_dose_rate(monkeypatch):
    calls = []

    def fake(rates, **kw):
        calls.append(rates[0])
        return {"cce_values": np.array([0.999])}

    monkeypatch.setattr(SIM, "cce_vs_dose_rate", fake)
    # two pulses with the same rate, one with another
    _scan(doses_per_pulse_Gy=[1.0, 2.0, 1.0], pulse_widths_s=[1e-6, 2e-6, 2e-6])
    assert len(calls) == 2 * 13


def test_unsolved_rate_is_a_marked_row(monkeypatch):
    def fake(rates, **kw):
        return {"cce_values": np.array([np.nan if rates[0] > 5e5 else 0.999])}

    monkeypatch.setattr(SIM, "cce_vs_dose_rate", fake)
    rows = _scan(series_resistances_ohm=[0.0], bias_capacitances_F=[None])
    assert [r["solved"] for r in rows] == [False, True]
    assert np.isnan(rows[0]["Q_collected_C"]) and not rows[0]["collapsed"]
    assert np.isfinite(rows[1]["Q_collected_C"])


def test_flags():
    rows = _scan(
        doses_per_pulse_Gy=[1.0, 2.0],
        pulse_widths_s=[1e-6, 2e-6],
        series_resistances_ohm=[2000.0, 1e6],
        bias_capacitances_F=[None],
    )
    assert rows[0]["collapsed"] and rows[0]["quasi_static"]
    assert not rows[1]["quasi_static"]  # 1 Mohm x ~34 pF >> 2 us


@pytest.mark.parametrize(
    "kw",
    [
        {"doses_per_pulse_Gy": [1.0]},  # lengths differ
        {"doses_per_pulse_Gy": [0.0, 1.0]},
        {"series_resistances_ohm": [-1.0]},
        {"bias_capacitances_F": [0.0]},
        {"V_bias": 30.0},
    ],
)
def test_refuses_bad_input(kw):
    with pytest.raises(ValueError):
        _scan(**kw)


def test_pinned_charge():
    p = run_flash_recombination(
        DeviceConfig(),
        np.array([100.0]),
        dose_per_pulse_Gy=1.0,
        pulse_width_s=1e-6,
        series_resistance_ohm=50.0,
    ).metadata["pulse"]
    assert p["Q_collected_C"] == pytest.approx(16.46e-9, rel=1e-3)


def test_single_run_flags_a_circuit_slower_than_the_pulse():
    """R C_diode (10 kohm x ~34 pF) above 10 % of a 2 us pulse: load line invalid."""

    def pulse(R):
        return etna.run_flash_recombination(
            DeviceConfig(), dose_per_pulse_Gy=1e-3, pulse_width_s=2e-6,
            series_resistance_ohm=R,
        ).metadata["pulse"]  # fmt: skip

    assert pulse(1e3)["quasi_static"] is True
    assert pulse(1e4)["quasi_static"] is False
