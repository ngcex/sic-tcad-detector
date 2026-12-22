"""cv_at_fluence(radiation_traps=...): the C-V on the charged-trap damage model that the
CCE sweeps use; the default stays the legacy scalar donor removal."""

from __future__ import annotations

import numpy as np
import pytest

from etna.core.cv_analysis import cv_at_fluence
from etna.core.trap_kinetics import neff_from_cv

UNIFORM = dict(doping_profile="uniform", N_D=1e15)
V = np.linspace(-2.0, -20.0, 10)


def _cv(fluence, **kw):
    return cv_at_fluence(
        fluence, V, epi_thickness_cm=30e-4, device_kwargs=dict(UNIFORM), **kw
    )


def test_trap_path_without_fluence_reproduces_the_pristine_capacitance():
    legacy, traps = _cv(0.0), _cv(0.0, radiation_traps=True)
    np.testing.assert_allclose(
        traps["capacitance"], legacy["capacitance"], rtol=1e-3
    )
    assert traps["solver"] == "batched+traps"
    assert set(legacy) <= set(traps)


def test_trap_path_lowers_the_apparent_doping_with_fluence():
    def neff(r):
        return np.median(neff_from_cv(r["voltages"], r["capacitance"]))

    fresh, damaged = _cv(0.0, radiation_traps="auto"), _cv(5e13, radiation_traps="auto")
    assert neff(damaged) < 0.8 * neff(fresh)


@pytest.mark.parametrize(
    "kw, match",
    [(dict(solver="devsim"), "batched"), (dict(damage_params=object()), "damage_params")],
)
def test_trap_path_refuses_options_it_would_ignore(kw, match):
    with pytest.raises(ValueError, match=match):
        _cv(1e12, radiation_traps=True, **kw)
