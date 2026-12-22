"""Pulse-mode (charge-sensitive readout) CCE: capture rates, the two linear
single-carrier transport problems and the Ramo weighting field."""

from __future__ import annotations

import numpy as np

from etna.core.radiation_traps import (
    DEFAULT_TRAP_MODEL,
    capture_availability,
    capture_rates,
    level_table,
    occupancy,
    occupancy_lifetimes,
    trap_fields,
)
from etna.core.sic_material import SiC4H_Parameters, intrinsic_concentration


def _state(T=300.0, N=7):
    """A trap state with a partly filled level population on N nodes."""
    mask = np.ones(N, dtype=bool)
    mask[-1] = False
    fl = trap_fields(
        DEFAULT_TRAP_MODEL, 1e14, mask, T, intrinsic_concentration(T)[0]
    )
    f = occupancy(fl, np.logspace(2, 14, N), np.full(N, 1e6))
    return fl, f, mask


# ------------------------------------------------------------------ capture rates
def test_capture_rates_are_the_occupancy_lifetime_rates():
    fl, f, mask = _state()
    rate_n, rate_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0)
    assert rate_n.shape == rate_p.shape == mask.shape
    tn, tp = occupancy_lifetimes(DEFAULT_TRAP_MODEL, fl, f, mask, 300.0, 1e-6, 1e-6)
    assert tn == 1.0 / (1.0 / 1e-6 + rate_n[mask].mean())
    assert tp == 1.0 / (1.0 / 1e-6 + rate_p[mask].mean())
    zero = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0, integration_time_s=0.0)
    assert np.array_equal(zero[0], rate_n) and np.array_equal(zero[1], rate_p)


def test_capture_rates_drop_levels_that_reemit_within_the_integration_time():
    """Weight exp(-e t_int) per level, e_n = sigma_n v_n n1, e_p = sigma_p v_p p1
    written as r sigma_n v_n p1 (the convention of trap_diagnostics)."""
    fl, f, _ = _state()
    prm = SiC4H_Parameters()
    vn = np.sqrt(3 * 1.380649e-23 * 300.0 / (prm.m_e_dos * 9.1093837e-31)) * 100.0
    rows = level_table(DEFAULT_TRAP_MODEL)
    sn = np.array([r["sigma_n"] for r in rows])[:, None]
    lo, up = capture_availability(fl, f)
    t_int = 1.2e-6
    e_n = sn * vn * fl.n1
    e_p = fl.r * sn * vn * fl.p1
    full_n, full_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0)
    got_n, got_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0, t_int)
    # per-level weights: the weighted sum over the unweighted per-level terms
    sp = np.array([r["sigma_p"] for r in rows])[:, None]
    vp = np.sqrt(3 * 1.380649e-23 * 300.0 / (prm.m_h_dos * 9.1093837e-31)) * 100.0
    want_n = (fl.N_t * sn * vn * lo * np.exp(-e_n * t_int)).sum(axis=0)
    want_p = (fl.N_t * sp * vp * up * np.exp(-e_p * t_int)).sum(axis=0)
    np.testing.assert_allclose(got_n, want_n, rtol=1e-4)
    np.testing.assert_allclose(got_p, want_p, rtol=1e-4)
    assert np.all(got_n <= full_n) and np.all(got_p <= full_p)
    gone_n, gone_p = capture_rates(DEFAULT_TRAP_MODEL, fl, f, 300.0, 1e200)  # e_p of the upper-half levels is tiny
    assert gone_n.max() == 0.0 and gone_p.max() == 0.0
