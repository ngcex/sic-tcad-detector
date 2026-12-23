"""Every sidebar-device page renders with own carrier lifetimes, and the pages that do
not implement them say so instead of raising."""

from __future__ import annotations

import importlib

import pytest
from streamlit.testing.v1 import AppTest

from etna import DeviceConfig

SUPPORTED = (
    "home cv cce field_map dark_current flash microdosimetry measurements run_all "
    "figures batch_sweep export mc_deposition"
).split()
REFUSING = "radiation_damage trap_kinetics track breakdown".split()


def _page(module):
    import importlib

    importlib.import_module(f"app.workflows.{module}").render()


def _render(module):
    importlib.import_module(f"app.workflows.{module}")
    at = AppTest.from_function(_page, args=(module,), default_timeout=180)
    at.session_state["device_config"] = DeviceConfig(tau_p_s=1e-8)
    at.run()
    assert at.exception == []
    return " ".join(w.value for w in at.warning)


@pytest.mark.parametrize("module", SUPPORTED)
def test_supported_page_renders(module):
    assert "carrier lifetimes" not in _render(module)


@pytest.mark.parametrize("module", REFUSING)
def test_unsupported_page_says_so(module):
    assert "Untick 'Own carrier lifetimes'" in _render(module)
