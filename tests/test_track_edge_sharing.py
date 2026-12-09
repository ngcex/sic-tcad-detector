"""The excess assembly evaluates its edge functions once per edge and takes the
x-only factors of ``bern_diff`` from a table (``kernels.edge_bernoulli`` /
``bern_static`` / ``reverse_slots``). Both are exact rewrites: every value the kernel
reads must equal, bit for bit, the per-side evaluation B(D), B(-D), bern_diff(D0, d),
bern_diff(-D0, -d) it replaced."""

import numpy as np

from etna import DeviceConfig
from etna.core.track.kernels import bern, bern_diff, edge_bernoulli
from etna.core.track.phd import MESH_TINY, build_track_device
from etna.core.track.solver import dark_state


def test_shared_edge_functions_equal_the_per_side_evaluation_bit_for_bit():
    dev = build_track_device(DeviceConfig(), mesh=MESH_TINY)
    x, _, s = dark_state(dev, 10.0)
    nb, rev, dref, Vt = s.nb, s.rev, s.dref, dev.V_t
    # every edge has its twin slot: the sharing is active, not the fallback
    assert np.array_equal(rev >= 0, nb >= 0)
    kk, ss = np.nonzero(nb >= 0)
    assert np.array_equal(nb[nb[kk, ss], rev[kk, ss]], kk)
    assert np.array_equal(dref[nb[kk, ss], rev[kk, ss]], -dref[kk, ss])
    # both signs of zero and nonzero drops occur (radial edges of the dark state: 0)
    assert np.any(dref[kk, ss] == 0.0) and np.any(dref[kk, ss] != 0.0)

    rng = np.random.default_rng(7)
    checked = 0
    # potential changes from round-off size to many V_t: all branches of bern_diff
    for scale in (0.0, 1e-9, 1e-5, 1e-3, 0.02, 0.3, 5.0):
        xs = x.copy()
        xs[0::3] = scale * rng.standard_normal(s.N)
        ew = np.full(dref.shape + (4,), np.nan)
        edge_bernoulli(xs, nb, dref, s.bstat, rev, Vt, ew)
        for k, sl in zip(kk, ss):
            l = nb[k, sl]
            D0 = dref[k, sl]
            dd = (xs[3 * k] - xs[3 * l]) / Vt
            D = D0 + dd
            want = (bern(D), bern(-D), bern_diff(D0, dd), bern_diff(-D0, -dd))
            if l < k:  # as assemble_excess reads it: the twin slot, pairs swapped
                r = rev[k, sl]
                got = (ew[l, r, 1], ew[l, r, 0], ew[l, r, 3], ew[l, r, 2])
                assert np.all(np.isnan(ew[k, sl]))  # never computed on this side
            else:
                got = tuple(ew[k, sl])
            assert got == want, (scale, k, sl, got, want)
            checked += 1
    assert checked > 1000


def test_reverse_slots_fall_back_when_the_twin_is_missing():
    """A one-sided neighbour list (no twin slot) keeps the per-side evaluation."""
    from etna.core.track.kernels import bern_static, reverse_slots

    nb = np.array([[1, -1], [-1, -1]], dtype=np.int64)  # 0 lists 1, 1 lists nobody
    dref = np.array([[0.7, 0.0], [0.0, 0.0]])
    rev = np.empty(nb.shape, dtype=np.int64)
    reverse_slots(nb, dref, rev)
    assert np.all(rev == -1)
    # an asymmetric dark drop is not a twin either
    nb = np.array([[1, -1], [0, -1]], dtype=np.int64)
    dref = np.array([[0.7, 0.0], [-0.6, 0.0]])
    reverse_slots(nb, dref, rev)
    assert np.all(rev == -1)
    bst = np.empty(dref.shape + (8,))
    bern_static(dref, bst)
    x = np.array([0.01, 0.0, 0.0, -0.02, 0.0, 0.0])
    ew = np.full(dref.shape + (4,), np.nan)
    edge_bernoulli(x, nb, dref, bst, rev, 0.025, ew)
    for k, l in ((0, 1), (1, 0)):
        D0, dd = dref[k, 0], (x[3 * k] - x[3 * l]) / 0.025
        assert tuple(ew[k, 0]) == (
            bern(D0 + dd),
            bern(-(D0 + dd)),
            bern_diff(D0, dd),
            bern_diff(-D0, -dd),
        )


def test_vectorised_block_pattern_equals_the_reference_loops():
    """TrackSystem._setup_pattern builds the block-CSR pattern with array operations;
    it must equal the plain loops (kept as the fallback of repeated neighbours)."""
    from etna.core.track.solver import TrackSystem

    keys = ("brow_ptr", "bpos", "bdiag", "indptr", "indices")
    dev = build_track_device(DeviceConfig(), mesh=MESH_TINY)
    s = TrackSystem(dev)
    got = {k: getattr(s, k).copy() for k in keys}
    nnz = s.nnz
    s._setup_pattern_loops(s.nb)
    for k in keys:
        assert (
            np.array_equal(got[k], getattr(s, k))
            and got[k].dtype == getattr(s, k).dtype
        )
    assert nnz == s.nnz == 9 * s.brow_ptr[-1]
    # a neighbour listed twice is handed to the loops (same arrays as calling them)
    nb = s.nb.copy()
    k = int(np.nonzero((nb >= 0).sum(axis=1) == nb.shape[1])[0][0])
    nb[k, 1] = nb[k, 0]
    s._setup_pattern(nb, s.geo)
    got = {key: getattr(s, key).copy() for key in keys}
    s._setup_pattern_loops(nb)
    for key in keys:
        assert np.array_equal(got[key], getattr(s, key))
    assert s.bpos[k, 1] == -1  # the loops' own convention for the repeated slot
