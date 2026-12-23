"""Sidebar device file, profile upload and the Measurements 'Use in simulator' buttons."""

from __future__ import annotations

import dataclasses
import json

import numpy as np
from streamlit.testing.v1 import AppTest

import etna.measurements as M
from etna import DeviceConfig, device_to_json
from tests._measurement_synth import sims_csv
from tests.test_app_measurements_page import TIMEOUT, _app, _button, _cv_bytes, _uploader

TABLE = [[0.0, 5e14], [5.0, 2e14], [10.0, 3e14]]


def _side():
    from app.components.device_sidebar import render_device_sidebar

    render_device_sidebar()


def _sidebar():
    at = AppTest.from_function(_side, default_timeout=TIMEOUT)
    at.run()
    return at


def _upload(at, key, name, data):
    _uploader(at, key).set_value((name, data, "application/json"))
    at.run()
    assert at.exception == []


def _profile(table=TABLE):
    return json.dumps({"schema": "etna.donor_table/1", "donor_table": table}).encode()


def _errors(at):
    return " ".join(e.value for e in at.sidebar.error)


def _warnings(at):
    return " ".join(w.value for w in at.sidebar.warning)


def test_nothing_loaded_is_the_default_and_offers_the_save():
    at = _sidebar()
    assert at.session_state["device_config"] == DeviceConfig()
    assert any(
        d.proto.label == "Save device file" for d in at.sidebar.get("download_button")
    )


def test_loaded_device_replaces_the_widgets_until_removed():
    cfg = DeviceConfig(T=320.0, N_t=2e12, area_cm2=1e-2)
    at = _sidebar()
    _upload(at, "cfg_device_file", "mine.json", device_to_json(cfg).encode())
    assert at.session_state["device_config"] == cfg
    assert len(at.sidebar.number_input) == 0
    assert any("mine.json" in i.value for i in at.sidebar.info)
    assert "not calibrated" in " ".join(c.value for c in at.sidebar.caption)
    at.sidebar.button(key="cfg_device_remove").click()
    at.run()
    assert at.session_state["device_config"] == DeviceConfig()
    assert len(at.sidebar.number_input) > 0


def test_bad_device_file_stops_and_keeps_the_sidebar_edits():
    at = _sidebar()
    at.sidebar.number_input(key="cfg_T").set_value(320.0)
    _upload(at, "cfg_device_file", "bad.json", b"\x00not json")
    assert "device_config" not in at.session_state
    assert "bad.json" in _errors(at)
    _uploader(at, "cfg_device_file").set_value(None)
    at.run()
    assert at.exception == []
    assert at.session_state["device_config"] == DeviceConfig(T=320.0)


def test_uploaded_profile_replaces_only_the_doping():
    at = _sidebar()
    at.sidebar.number_input(key="cfg_T").set_value(320.0)
    _upload(at, "cfg_profile_file", "p.json", _profile())
    cfg = at.session_state["device_config"]
    assert cfg == dataclasses.replace(
        DeviceConfig(T=320.0),
        donor_table=tuple(map(tuple, TABLE)),
        buffer_thickness_um=None,
        buffer_end_doping=None,
        N_D_junction=5e14,
        N_D_bulk=2e14,
    )
    assert "not calibrated" in " ".join(c.value for c in at.sidebar.caption)


def test_uploaded_profile_wins_over_a_preset_and_says_so():
    at = _sidebar()
    at.sidebar.checkbox(key="cfg_nplus_cal_on").check()
    _upload(at, "cfg_profile_file", "p.json", _profile())
    assert at.session_state["device_config"].donor_table == tuple(map(tuple, TABLE))
    assert "overrides" in _warnings(at)


def test_profile_shorter_than_the_epi_or_bad_stops_the_run():
    at = _sidebar()
    _upload(at, "cfg_profile_file", "p.json", _profile([[0.0, 5e14], [2.0, 2e14]]))
    assert "device_config" not in at.session_state
    assert "cover the epi" in _errors(at)
    _upload(at, "cfg_profile_file", "p.json", b"nonsense")
    assert "device_config" not in at.session_state
    assert "p.json" in _errors(at)


def test_cv_inversion_can_be_used_in_the_simulator(monkeypatch):
    real = M.invert_cv
    monkeypatch.setattr(M, "invert_cv", lambda d, c, **kw: real(d, c, max_nfev=4, **kw))
    at = _app(DeviceConfig())
    at.run()
    _uploader(at, "meas_cv_file").set_value(("cv.csv", _cv_bytes(), "text/csv"))
    at.run()
    _button(at, "meas_cv_invert").click()
    at.run()
    _button(at, "meas_cv_use").click()
    at.run()
    assert at.exception == []
    loaded = at.session_state["device_loaded"]["config"]
    assert loaded == at.session_state["meas_cv_inv"].config


def test_sims_table_can_be_used_in_the_simulator():
    cfg = DeviceConfig()
    depth = np.arange(0.0, 11.0, 0.02)
    N = M.model_donor_profile(cfg, depth - 0.3)
    N = np.where(depth < 0.3, N.max(), N)
    raw = sims_csv(depth, N, meta=["# junction_depth_um: 0.3"]).encode()
    at = _app(cfg)
    at.run()
    _uploader(at, "meas_sims_file").set_value(("s.csv", raw, "text/csv"))
    at.run()
    _button(at, "meas_sims_run").click()
    at.run()
    _button(at, "meas_sims_use").click()
    at.run()
    assert at.exception == []
    want = at.session_state["meas_sims_tab"].to_device_config(cfg)
    assert at.session_state["device_loaded"]["config"] == want


def _side_and_page():
    from app.components.device_sidebar import render_device_sidebar
    from app.workflows.measurements import render

    render_device_sidebar()
    render()


def test_using_a_result_does_not_flag_it_as_stale():
    cfg = DeviceConfig()
    depth = np.arange(0.0, 11.0, 0.02)
    N = M.model_donor_profile(cfg, depth - 0.3)
    N = np.where(depth < 0.3, N.max(), N)
    raw = sims_csv(depth, N, meta=["# junction_depth_um: 0.3"]).encode()
    at = AppTest.from_function(_side_and_page, default_timeout=TIMEOUT)
    at.run()
    _uploader(at, "meas_sims_file").set_value(("s.csv", raw, "text/csv"))
    at.run()
    _button(at, "meas_sims_run").click()
    at.run()
    _button(at, "meas_sims_use").click()
    at.run()
    assert at.exception == []
    assert any("SIMS" in i.value for i in at.sidebar.info)
    assert not any("run it again" in w.value for w in at.warning)


def test_loading_the_default_device_does_not_call_it_uncalibrated():
    at = _sidebar()
    _upload(at, "cfg_device_file", "d.json", device_to_json(DeviceConfig()).encode())
    assert "not calibrated" not in " ".join(c.value for c in at.sidebar.caption)


def test_own_lifetimes_are_opt_in():
    at = _sidebar()
    assert at.session_state["device_config"].tau_p_s is None
    at.sidebar.checkbox(key="cfg_lifetimes_on").check()
    at.run()
    assert at.session_state["device_config"] == DeviceConfig(tau_n_s=1e-9, tau_p_s=6e-7)
    at.sidebar.number_input(key="cfg_tau_p_us").set_value(0.01)
    at.run()
    assert at.session_state["device_config"].tau_p_s == 1e-8
    assert "not calibrated" in " ".join(c.value for c in at.sidebar.caption)
