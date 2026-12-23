"""Device file (etna.device/1): exact round trip and refusal of what it cannot represent."""

from __future__ import annotations

import json

import pytest

import etna
from etna import DeviceConfig, device_from_json, device_to_json

DEVICES = {
    "default": DeviceConfig,
    "legacy": etna.legacy_config,
    "nplus": etna.nplus_calibrated_config,
    "tabulated": etna.measured_cv_tabulated_config,
    "schottky": lambda: etna.schottky_config(1.6),
    "micro": etna.microdosimeter_config,
    "2d": lambda: DeviceConfig(half_width_um=50.0, T=320.0),
    "uniform": lambda: DeviceConfig(doping_profile="uniform", N_D=1e14),
    "lifetimes": lambda: DeviceConfig(tau_n_s=2e-9, tau_p_s=1e-6),
}


@pytest.mark.parametrize("name", DEVICES)
def test_round_trip(name):
    cfg = DEVICES[name]()
    loaded, missing = device_from_json(device_to_json(cfg).encode())
    assert loaded == cfg
    assert missing == []


def _record(**changes):
    rec = json.loads(device_to_json(DeviceConfig()))
    rec["config"].update(changes)
    return rec


def test_missing_field_takes_the_default_and_is_named():
    rec = _record()
    del rec["config"]["mobility"]
    loaded, missing = device_from_json(json.dumps(rec))
    assert loaded == DeviceConfig()
    assert missing == ["mobility"]


@pytest.mark.parametrize(
    "src, match",
    [
        (b"\xff\x00not json", "not a JSON"),
        ("[1, 2]", "etna.device/1"),
        ('{"schema": "etna.donor_table/1"}', "etna.device/1"),
        ('{"schema": "etna.device/1"}', "config"),
        (json.dumps(_record(tau_p=1e-6)), "tau_p"),
        (json.dumps(_record(area_cm2=-1.0)), "area_cm2"),
        (json.dumps(_record(T=None)), "invalid device"),
    ],
)
def test_bad_files_are_refused(src, match):
    with pytest.raises(ValueError, match=match):
        device_from_json(src)


def test_custom_model_object_is_not_saved():
    from etna.core.incomplete_ionization import IonizationModel

    cfg = DeviceConfig(incomplete_ionization=IonizationModel())
    with pytest.raises(ValueError, match="incomplete_ionization"):
        device_to_json(cfg)
