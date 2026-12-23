"""User SRH lifetimes (DeviceConfig.tau_n_s / tau_p_s, 300 K values): default unchanged,
every supported path honours them, every other path refuses."""

from __future__ import annotations

import numpy as np
import pytest

import etna
from etna import DeviceConfig
from etna.api.device import device_kwargs
from etna.core.sic_material import SiC4H_Parameters

LIB = SiC4H_Parameters()
SHORT = DeviceConfig(tau_p_s=1e-8)
LONG = DeviceConfig(tau_p_s=1e-5)


def _cce0(cfg):
    return etna.run_cce(cfg, 0.0, -30.0, 4).y


def test_default_emits_no_lifetime_keyword():
    kw = device_kwargs(DeviceConfig(), lifetimes=True)
    assert "tau_n_s" not in kw and "tau_p_s" not in kw


def test_explicit_library_values_give_the_default_numbers():
    cfg = DeviceConfig(tau_n_s=LIB.tau_n, tau_p_s=LIB.tau_p)
    np.testing.assert_array_equal(_cce0(cfg), _cce0(DeviceConfig()))


def test_hole_lifetime_drives_low_bias_cce():
    short, lib, long = (_cce0(c)[0] for c in (SHORT, DeviceConfig(), LONG))
    assert short < 0.4 < lib < long


@pytest.mark.parametrize(
    "taus",
    [{"tau_p_s": 1e-9}, {"tau_p_s": 1e-4}, {"tau_n_s": 1e-10}, {"tau_n_s": 1e-4}],
)
def test_engine_agrees_with_devsim_cce(taus):
    from etna.api.simulation import _run_cce_devsim

    cfg = DeviceConfig(**taus)
    engine = etna.run_cce(cfg, 0.0, -30.0, 4)
    assert engine.metadata["solver"] == "batched"
    ref = _run_cce_devsim(cfg, engine.x.copy())
    np.testing.assert_allclose(engine.y, ref.y, rtol=1e-4)


@pytest.mark.parametrize("tau_p", [1e-8, 1e-5])
def test_engine_agrees_with_devsim_dark_current(tau_p):
    cfg = DeviceConfig(tau_p_s=tau_p)
    engine = etna.run_dark_current(cfg, 0.0, -30.0, 4, solver="engine")
    ref = etna.run_dark_current(cfg, 0.0, -30.0, 4, solver="devsim")
    base = etna.run_dark_current(DeviceConfig(), 0.0, -30.0, 4)
    np.testing.assert_allclose(engine.y[1:], ref.y[1:], rtol=1e-6)
    # reaches the solver, but the current is set by the N_t fit: a small shift only
    assert not np.allclose(engine.y[1:], base.y[1:], rtol=1e-6, atol=0.0)
    np.testing.assert_allclose(engine.y[1:], base.y[1:], rtol=1e-2)


def test_batch_keeps_each_device_lifetime():
    batch = etna.run_cce_batch([SHORT, LONG], 0.0, -30.0, 4)
    for res, cfg in zip(batch, (SHORT, LONG)):
        assert res.metadata["solver"] == "batched"
        np.testing.assert_allclose(res.y, _cce0(cfg), rtol=1e-12)


def test_flash_and_temperature_sweep_honour_the_lifetime():
    def flash(cfg):
        return etna.run_flash_recombination(cfg, np.array([1e6]), V_bias=0.0).y

    assert flash(SHORT)[0] < flash(LONG)[0]
    for method in ("hecht", "dd"):
        short, long = (
            etna.run_temperature_sweep(c, np.array([320.0]), -1.0, method).y
            for c in (SHORT, LONG)
        )
        assert short[0] < long[0], method


@pytest.mark.parametrize(
    "call",
    [
        lambda c: etna.run_radiation_damage(c, np.array([1e12])),
        lambda c: etna.run_transient(c, np.array([1e3])),
        lambda c: etna.run_track_cce_let(c, (1.0,)),
    ],
    ids=["damage", "transient", "track"],
)
def test_unsupported_facades_refuse(call):
    with pytest.raises(NotImplementedError, match="lifetime"):
        call(SHORT)


def test_3d_field_refuses():
    from etna.api.field3d import run_field_3d

    with pytest.raises(NotImplementedError, match="lifetime"):
        run_field_3d(SHORT)


@pytest.mark.parametrize("name", ["tau_n_s", "tau_p_s"])
@pytest.mark.parametrize("value", [0.0, -1e-9, float("nan"), "1e-9"])
def test_bad_lifetime_is_refused(name, value):
    with pytest.raises(ValueError, match=name):
        DeviceConfig(**{name: value})


def test_outside_the_cross_checked_range_runs_on_devsim():
    res = etna.run_cce(DeviceConfig(tau_p_s=1.0), 0.0, -30.0, 4)
    assert res.metadata["solver"] == "devsim"
