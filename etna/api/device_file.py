"""Device file (schema ``etna.device/1``): a ``DeviceConfig`` saved as JSON and read back.

Every field is written, so a file keeps its device when a default changes later. A field
absent from the file (written by an older version) takes the current default and is
reported to the caller. Custom model objects (``IonizationModel``,
``RadiationTrapModel``) are refused, not dropped.
"""

from __future__ import annotations

import json
from dataclasses import asdict, fields, is_dataclass

from etna._version import __version__
from etna.api.device import DeviceConfig

SCHEMA = "etna.device/1"


def device_to_json(config: DeviceConfig) -> str:
    """The ``etna.device/1`` JSON text of ``config``."""
    for f in fields(config):
        if is_dataclass(getattr(config, f.name)):
            raise ValueError(
                f"{f.name} is a custom model object: a device file cannot hold it "
                "(use True / False or a preset name)"
            )
    return json.dumps(
        {"schema": SCHEMA, "etna_version": __version__, "config": asdict(config)},
        indent=1,
    )


def device_from_json(src: "str | bytes") -> "tuple[DeviceConfig, list[str]]":
    """``(config, missing)`` from device-file text; ``missing`` names the fields the file
    does not carry (they took the current default). ValueError on anything else."""
    try:
        rec = json.loads(src)
    except (UnicodeDecodeError, json.JSONDecodeError) as e:
        raise ValueError(f"not a JSON file ({e})") from None
    if not isinstance(rec, dict) or rec.get("schema") != SCHEMA:
        raise ValueError(f"not an {SCHEMA} device file")
    values = rec.get("config")
    if not isinstance(values, dict):
        raise ValueError("the device file has no 'config' object")
    names = [f.name for f in fields(DeviceConfig)]
    unknown = sorted(set(values) - set(names))
    if unknown:
        raise ValueError(
            f"unknown field(s) {', '.join(unknown)} (file written by a newer version?)"
        )
    try:
        config = DeviceConfig(**values)
    except TypeError as e:  # e.g. null where a number is needed
        raise ValueError(f"invalid device ({e})") from None
    return config, [n for n in names if n not in values]
