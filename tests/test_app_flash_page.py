"""FLASH page and the scenario option lists."""

from __future__ import annotations

import numpy as np
import pytest

import etna
from etna import DeviceConfig, SimResult
from etna.api import options as O
from streamlit.testing.v1 import AppTest


def test_option_defaults_come_first_and_values_are_valid():
    first = lambda d: next(iter(d.values()))[0]  # noqa: E731
    assert first(O.SERIES_RESISTANCE_OHM) == 0.0
    assert first(O.BIAS_CAPACITANCE_F) is None
    assert first(O.MICRO_SV_UM) == (100.0, 10.0)
    assert first(O.MICRO_ENC_ELECTRONS) == 0.0
    assert first(O.MICRO_THRESHOLD_KEV) == 0.0
    assert first(O.MICRO_FANO) is None
    assert first(O.TISSUE_PROTON_MEV) is None
    pulses = [v for v, _ in O.FLASH_BEAMS.values() if v is not None]
    assert pulses and all(d > 0 and w > 0 for d, w in pulses)
    assert any(v is None for v, _ in O.FLASH_BEAMS.values())
    assert all(v >= 0 for v, _ in O.SERIES_RESISTANCE_OHM.values())
    assert all(v is None or v > 0 for v, _ in O.BIAS_CAPACITANCE_F.values())


def _page():
    from app.workflows.flash import render

    render()


@pytest.fixture
def calls(monkeypatch):
    seen = {}

    def run(cfg, *a, **kw):
        seen["run"] = kw
        md = {}
        if "dose_per_pulse_Gy" in kw:
            md["pulse"] = dict(
                Q_collected_C=1e-9, cce_pulse=0.9, V_min=10.0, I_peak_A=1e-3,
                collapsed=False, quasi_static=kw["series_resistance_ohm"] < 5e3,
            )  # fmt: skip
        return SimResult(
            config=cfg,
            sim_type="flash",
            x=np.array([20.0, 230.0]),
            y=np.array([0.99, 0.99]),
            metadata=md,
        )

    def scan(cfg, **kw):
        seen["scan"] = kw
        return [{"series_resistance_ohm": 0.0, "solved": True}]

    monkeypatch.setattr(etna, "run_flash_recombination", run)
    monkeypatch.setattr(etna, "run_flash_pulse_scan", scan)
    return seen


def _at():
    at = AppTest.from_function(_page)
    at.session_state["device_config"] = DeviceConfig()
    at.run()
    assert at.exception == []
    return at


def _run(at):
    at.button(key="flash_run").click()
    at.run()
    assert at.exception == []


def _label(options, value):
    return next(k for k, (v, _) in options.items() if v == value)


def test_selected_values_reach_the_facade(calls):
    at = _at()
    at.selectbox(key="flash_beam").set_value(_label(O.FLASH_BEAMS, (1.0, 2e-6)))
    at.selectbox(key="flash_R").set_value(_label(O.SERIES_RESISTANCE_OHM, 1e3))
    at.selectbox(key="flash_C").set_value(_label(O.BIAS_CAPACITANCE_F, 1e-9))
    at.run()
    _run(at)
    assert calls["run"] == dict(
        V_bias=-30.0,
        dose_per_pulse_Gy=1.0,
        pulse_width_s=2e-6,
        series_resistance_ohm=1e3,
        bias_capacitance_F=1e-9,
    )


def test_continuous_beam_passes_no_pulse_arguments(calls):
    at = _at()
    at.selectbox(key="flash_beam").set_value(_label(O.FLASH_BEAMS, None))
    at.run()
    _run(at)
    assert calls["run"] == dict(V_bias=-30.0)


def test_custom_values_override_the_presets(calls):
    at = _at()
    for key in ("flash_beam", "flash_R", "flash_C"):
        at.selectbox(key=key).set_value(O.CUSTOM)
    at.run()
    at.number_input(key="flash_beam_dose").set_value(0.5)
    at.number_input(key="flash_beam_width_us").set_value(3.0)
    at.number_input(key="flash_R_custom").set_value(220.0)
    at.number_input(key="flash_C_custom").set_value(4.7)
    at.run()
    _run(at)
    kw = calls["run"]
    assert kw["dose_per_pulse_Gy"] == 0.5
    assert kw["pulse_width_s"] == pytest.approx(3e-6)
    assert kw["series_resistance_ohm"] == 220.0
    assert kw["bias_capacitance_F"] == pytest.approx(4.7e-9)


def test_comparison_uses_all_pulsed_scenarios(calls):
    at = _at()
    at.button(key="flash_compare").click()
    at.run()
    assert at.exception == []
    kw = calls["scan"]
    pulses = [v for v, _ in O.FLASH_BEAMS.values() if v is not None]
    assert list(zip(kw["doses_per_pulse_Gy"], kw["pulse_widths_s"])) == pulses
    assert kw["series_resistances_ohm"] == [
        v for v, _ in O.SERIES_RESISTANCE_OHM.values()
    ]
    assert kw["bias_capacitances_F"] == [v for v, _ in O.BIAS_CAPACITANCE_F.values()]


def test_real_page_renders_and_runs():
    at = _at()
    _run(at)
    assert at.session_state["flash_result"].metadata["pulse"]["Q_collected_C"] > 0
    at.button(key="flash_compare").click()
    at.run()
    assert at.exception == [] and at.error == []
    assert len(at.dataframe) == 1


def test_dose_rates_are_not_read_as_biases():
    """The flash x axis is Gy/s; the cross-check depth applies to V_bias."""
    from app.components.page_utils import cross_check_text

    def result(V_bias):
        return SimResult(
            config=DeviceConfig(),
            sim_type="flash",
            x=np.array([20.0, 230.0]),
            y=np.array([0.99, 0.99]),
            metadata={"V_bias": V_bias, "cross_checked_to_V": 50.0},
        )

    assert cross_check_text(result(-30.0)) == ""
    assert "beyond |V| = 50 V" in cross_check_text(result(-60.0))


@pytest.mark.parametrize("R, warned", [(0.0, False), (1e4, True)])
def test_single_run_warns_when_the_load_line_does_not_apply(R, warned):
    at = _at()
    at.selectbox(key="flash_R").set_value(_label(O.SERIES_RESISTANCE_OHM, R))
    at.run()
    _run(at)
    assert any("not quasi-static" in w.value for w in at.warning) is warned


def test_not_validated_note_reports_the_comparison_that_exists():
    from app.workflows.flash import NOT_VALIDATED

    assert "NOT VALIDATED" in NOT_VALIDATED
    assert "Milluzzo" in NOT_VALIDATED and "two of three" in NOT_VALIDATED
