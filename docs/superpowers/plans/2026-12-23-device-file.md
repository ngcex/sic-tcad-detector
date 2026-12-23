# Device file Implementation Plan

**Goal:** save/load a device and use a user doping profile from the app.
**Spec:** docs/superpowers/specs/2026-12-23-device-file-design.md
**Constraints:** defaults numerically unchanged; no new dependency; uv; TDD.

## Task 1: `etna/api/device_file.py`
`device_to_json(config) -> str`, `device_from_json(src: str | bytes) -> (DeviceConfig,
list[str] missing fields)`, schema `etna.device/1`; unknown field, wrong schema or custom
model object -> ValueError. Export from `etna`. Tests: tests/test_device_file.py
(round trip for every preset and a 2D device; each error).

## Task 2: sidebar (`app/components/device_sidebar.py`)
Download button; device uploader -> session key `device_loaded`, summary + Remove; profile
uploader overlaying doping fields after presets. Tests: tests/test_app_device_file.py.

## Task 3: "Use in simulator" (`app/workflows/measurements.py`)
C-V inversion loads `inv.config`; SIMS loads `tab.to_device_config(cfg)`.

## Task 4: docs/USAGE.md, CHANGELOG.md, test counts; full suite, ruff, browser check.

## Review Focus
- bad / non-JSON / binary file: error, no config, removable
- profile shorter than the epi: validation message
- preset checkbox plus uploaded profile: profile wins, warned
- loaded 2D or Schottky device on 1D-only pages: existing guards apply
- Remove: sidebar returns to the widget defaults
