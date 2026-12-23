"""Public entry points of the 2D engine: eligibility check and the lateral CCE scan.

``lateral_cce_scan_2d`` reproduces ``create_2d_dd_device`` + ``cce_lateral_scan``
(same mesh, doping, contacts, generation stripe, edge-flux contact current and
box-rule I_generated) without building a devsim device with equations.

Outcomes:
* a result dict (engine solved the config);
* ``Engine2DFallback``: the engine declines (outside the validated envelope, or a
  loop did not converge) -- the caller should run devsim;
* ``Engine2DOutsideValidity``: outside model validity, where devsim's coupled Newton
  is known not to converge (cathode-cell field above FIELD_NAN_MIN; e.g. its ramp stops
  at 54.5-56.5 V for N_D_bulk 5e13-8.5e13 on the 10 um epi, 26.5-27 V on the 5 um epi).
  The caller should record the same failure (NaN row) devsim would.

What the wall is (and is not): it is NOT physical punch-through. Real reach-through of
the depletion to the end of the epi happens at V_fd (~4.1 / 10.5 / 35 V for 5 / 10 /
20 um epi) and devsim keeps converging 15-45 V beyond it. The modelled cathode is an
ohmic Dirichlet contact placed directly on the n- epi (no n+ substrate, see
etna/core/device.py and device2d.py), so once the depletion reaches it the field on the
last mesh cell grows with bias, and devsim stops converging when that contact-cell field
reaches ~4.7e4 V/cm. Results there are outside the validity of the model (a real device
has an n+ substrate that absorbs the field), not a property of the detector.

With the optional n+ layer (nplus_thickness_cm, ENGINE2D_NPLUS_BOX) the cathode sits on
the n+, the wall does not exist (devsim converges to >= 150 V), the field rule is not
applied and Engine2DOutsideValidity is never raised; the bias range is the
parity-checked ENGINE2D_NPLUS_BOX["V_bias"].
"""

from __future__ import annotations

import math

import numpy as np

from etna.core.charge_collection_2d import _ALPHA_RANGE_CM, in_mesh_generation_fraction
from etna.core.device import DEFAULT_N_A
from etna.core.device2d import (
    _L_TRANSITION_DEFAULT,
    _N_D_BULK_DEFAULT,
    _N_D_JUNCTION_DEFAULT,
    _BUFFER_END_DOPING_DEFAULT,
    _BUFFER_THICKNESS_DEFAULT_CM,
    _NPLUS_DEFAULT_CM,
    _SUBSTRATE_DEFAULT_CM,
)
from etna.core.generation_profiles import alpha_depth_shape

from .device import Device2D, EngineNotConverged
from .grid import NotLaterallyUniform, grid_from_devsim

# Validated envelope (parity vs devsim: tests/test_engine2d.py, lab/solver2d/notes/LOG.md).
# p+ anode thickness and the graded doping (N_D_junction, L_transition): parity grid on the
# recalibrated stack, lab/solver2d/bench/stack2d_parity.py (LOG.md "stack box"); the same
# ranges as ENGINE2D_DARK_BOX. A None keyword means create_sic_2d_device's default.
ENGINE2D_BOX = {
    "half_width_um": (25.0, 150.0),
    # parity grid: lab/solver2d/notes/LOG.md "box widening"; 20 -> 30 um (2026-10-18):
    # dark psi <= 3.1e-13 V and lateral CCE <= 3.3e-14 vs devsim at 22/25/30 um, hw 25-150,
    # 20-100 V, default stack (with/without the graded transition), N_D_bulk 2e13 and the
    # legacy no-n+ stack (lab/engine_box/bench/epi30_parity2d.py, lab/engine_box/notes/LOG.md)
    "epi_thickness_cm": (5e-4, 30e-4),
    # N_D_bulk lower bound 5e13 -> 2e13 (2026-10-18, measured-C-V preset 3.4e13):
    # lab/buffer_profile/bench/buffer_parity2d.py, dark psi + lateral CCE vs devsim with
    # the n+ layer, with and without the graded transition (lab/buffer_profile/notes/LOG.md).
    "N_D_bulk": (2e13, 5e14),
    "V_bias": (5.0, 80.0),
    "n_lateral_points": (2, 50),
    "substrate_thickness_cm": (0.3e-4, 1e-4),
    "N_D_junction": (1e15, 1e16),
    "L_transition": (0.3e-4, 3e-4),
}
# Device keywords the engine accepts with one value only (create_sic_2d_device defaults).
_FIXED_KWARGS = {
    "doping_profile": "graded",
    "N_A": DEFAULT_N_A,
    "T": 300,
    "N_D": None,
}
# create_sic_2d_device defaults of the boxed device keywords (used when a keyword is None).
_BOXED_DEFAULTS = {
    "substrate_thickness_cm": _SUBSTRATE_DEFAULT_CM,
    "N_D_junction": _N_D_JUNCTION_DEFAULT,
    "L_transition": _L_TRANSITION_DEFAULT,
}
# Optional n+ layer under the epi (create_sic_2d_device nplus_thickness_cm / N_D_nplus /
# nplus_generation). Parity vs devsim with n+ (dark psi/n/p, W, lateral CCE):
# lab/solver2d/bench/nplus2d_parity.py and the _sweep_one auto-vs-devsim grid
# nplus2d_sweep_parity.py (lab/solver2d/notes/LOG.md "2D engine with n+"). With n+
# the cathode sits on the n+ and devsim has no contact-cell wall (>= 150 V measured),
# so the field rule (FIELD_ENGINE_MAX / FIELD_NAN_MIN) does not apply; the bias range
# is the parity-checked one instead.
ENGINE2D_NPLUS_BOX = {
    "nplus_thickness_cm": (1e-4, 5e-4),
    "N_D_nplus": (1e18, 1e19),
    "V_bias": (5.0, 100.0),
}
_NPLUS_KEYS = ("nplus_thickness_cm", "N_D_nplus", "nplus_generation")
# Optional graded n-/n+ transition (create_sic_2d_device buffer_thickness_cm /
# buffer_end_doping; the engine reads the doping rows devsim evaluated, so the profile
# itself needs no engine code). Parity vs devsim: lab/buffer_profile/bench/buffer_parity2d.py
# (dark psi, W, lateral CCE; measured-C-V preset and the box corners), tests/test_measured_cv_preset.py.
ENGINE2D_BUFFER_BOX = {
    "buffer_thickness_cm": (0.5e-4, 2.5e-4),
    "buffer_end_doping": (1e16, 1e19),
}
# Optional TABULATED epi profile (create_sic_2d_device donor_table; the engine reads the
# doping rows devsim evaluated, so only the eligibility box is needed). The box bounds the
# table's N_D range (its minimum and maximum); the parametric N_D_junction / N_D_bulk /
# L_transition boxes do not apply (the builder ignores those keywords with a table) and a
# graded transition is excluded by the builder. Parity vs devsim: lab/tabulated_profile/
# bench/table_parity2d.py (dark psi, lateral CCE; the 19-knot measured-C-V table and the
# table scaled by -0.3 / +0.3 dex, hw 25, 20-100 V), tests/test_measured_cv_tabulated.py.
ENGINE2D_TABLE_BOX = {"donor_table_N_D": (5e12, 5e16)}
# Relative tolerance of the box bounds: a value given in um and converted to cm (e.g.
# L_transition_um=3.0 -> 3.0 * 1e-4 = 3.0000000000000003e-4) must not fall outside a
# bound it equals.
_BOX_RTOL = 1e-9


# CCE above 1 + this is flagged with a RuntimeWarning (still clipped to 1)
CCE_CLIP_TOL = 1e-6


def _in_box(value, lo, hi):
    """lo <= value <= hi up to _BOX_RTOL (False for None / non-finite values)."""
    if value is None or not np.isfinite(value):
        return False
    return lo * (1.0 - _BOX_RTOL) <= value <= hi * (1.0 + _BOX_RTOL)


def _nplus_reason(device_kwargs, allow_generation=True):
    """(reason or None, has_nplus) for the n+ keywords in ``device_kwargs`` (popped).

    A missing ``nplus_thickness_cm`` means create_sic_2d_device's default (the default
    stack's n+ layer), an explicit None means no n+ (legacy geometry).
    """
    t = device_kwargs.pop("nplus_thickness_cm", _NPLUS_DEFAULT_CM)
    nd = device_kwargs.pop("N_D_nplus", None)
    gen = device_kwargs.pop("nplus_generation", False)
    if t is None:  # no n+ layer: N_D_nplus / nplus_generation have no effect in devsim
        return None, False
    if gen not in (True, False):
        return f"nplus_generation={gen!r} (bool expected)", True
    if gen and not allow_generation:
        return "nplus_generation has no meaning for the dark state", True
    if nd is None:
        from etna.core.device import DEFAULT_N_D_NPLUS

        nd = DEFAULT_N_D_NPLUS
    for name, value in (("nplus_thickness_cm", t), ("N_D_nplus", nd)):
        lo, hi = ENGINE2D_NPLUS_BOX[name]
        if not _in_box(value, lo, hi):
            return f"{name}={value} outside [{lo:g}, {hi:g}] (n+ parity box)", True
    return None, True


def _table_reason(device_kwargs, epi_thickness_cm):
    """(reason or None, has_table) for a ``donor_table`` keyword in ``device_kwargs``
    (popped): the table must be valid for this epi (``donor_table_spec``) and its N_D
    range inside ENGINE2D_TABLE_BOX."""
    from etna.core.device import donor_table_spec

    table = device_kwargs.pop("donor_table", None)
    if table is None:
        return None, False
    try:
        spec = donor_table_spec(epi_thickness_cm, table)
    except ValueError as e:
        return f"donor_table: {e}", True
    lo, hi = ENGINE2D_TABLE_BOX["donor_table_N_D"]
    n_min, n_max = 10.0 ** np.min(spec[1]), 10.0 ** np.max(spec[1])
    if not (_in_box(n_min, lo, hi) and _in_box(n_max, lo, hi)):
        return (
            f"donor_table N_D range [{n_min:g}, {n_max:g}] outside [{lo:g}, {hi:g}] "
            "(table parity box)"
        ), True
    return None, True


def _buffer_reason(device_kwargs, epi_thickness_cm, has_table=False):
    """Reason (or None) for the graded n-/n+ transition keywords in ``device_kwargs``
    (popped). An absent keyword means create_sic_2d_device's default (the default
    stack's transition); both explicitly None = abrupt epi end (no transition). With a
    tabulated profile the builder drops the default transition (and refuses an explicit
    one), so the default values count as none."""
    t = device_kwargs.pop("buffer_thickness_cm", _BUFFER_THICKNESS_DEFAULT_CM)
    nd = device_kwargs.pop("buffer_end_doping", _BUFFER_END_DOPING_DEFAULT)
    if has_table and (
        (t is None and nd is None)
        or (t == _BUFFER_THICKNESS_DEFAULT_CM and nd == _BUFFER_END_DOPING_DEFAULT)
    ):
        return None
    if has_table:
        return "donor_table and a graded n-/n+ transition are exclusive"
    if t is None and nd is None:
        return None
    if t is None or nd is None:
        return "buffer_thickness_cm and buffer_end_doping must be given together"
    for name, value in (("buffer_thickness_cm", t), ("buffer_end_doping", nd)):
        lo, hi = ENGINE2D_BUFFER_BOX[name]
        if not _in_box(value, lo, hi):
            return f"{name}={value} outside [{lo:g}, {hi:g}] (buffer parity box)"
    if not t < epi_thickness_cm:
        return f"buffer_thickness_cm={t} not below epi_thickness_cm={epi_thickness_cm}"
    return None


# Model-validity indicator: dark field on the last cell before the cathode (V/cm). The
# cathode is an ohmic contact on the n- epi (no n+ substrate), so this field grows with bias
# after reach-through; devsim stops converging at a fixed value of it (not a physical limit).
# devsim's 2D ramp (0.5 V steps from a converged bias, hw=25; lab/solver2d/notes/LOG.md)
# last converged / first failed at, per (epi um, N_D_bulk):
#   (5, 5e13) 4.632e4 / 4.732e4    (5, 8.5e13) 4.585e4 / 4.685e4    (5, 5e14) 4.821e4 / 4.921e4
#   (7.5, 5e13) 4.670e4 / 4.736e4  (7.5, 5e14) 4.661e4 / 4.728e4
#   (10, 5e13) 4.745e4 / 4.795e4   (10, 8.5e13) 4.627e4 / 4.677e4
# and reached 80 V without failing at (15, 5e13) 4.476e4, (20, 5e13) 2.95e4, (20, 8.5e13) 2.31e4,
# (10, 5e14) 3.20e4. Every failure is above 4.685e4 and every converged point below 4.83e4,
# for every epi. Off device2d's old doping (stack2d_parity.py wall, hw 25, epi 10 um):
#   p+ 0.3 um, 2.974271e15 / 6.335936e13 / L 0.987 um: 55.0 V 4.666e4 / 55.5 V 4.716e4
#   p+ 1 um,   2.93e15 / 8.82e13 / L 0.987 um:          56.0 V 4.549e4 / 56.5 V 4.598e4
# (the last failure is below 4.685e4 but still above FIELD_ENGINE_MAX: devsim decides there,
# the rule holds). Below FIELD_ENGINE_MAX the engine answers; above FIELD_NAN_MIN it reports
# devsim's failure; in between devsim decides (its adaptive create_2d_dd_device ramp can fail
# below the 0.5 V-step wall, e.g. epi 5 um, 5e14, 37 V).
FIELD_ENGINE_MAX = 4.45e4
FIELD_NAN_MIN = 5.0e4


class Engine2DFallback(RuntimeError):
    """The engine declines this config; run devsim."""


class Engine2DOutsideValidity(RuntimeError):
    """Outside model validity: cathode contact on the n- epi (device built without the
    optional n+ layer), devsim
    does not converge here; report a failed (NaN) config. Not a physical limit."""


# Backward-compatible alias (the old name; the wall is not physical punch-through).
Engine2DPunchThrough = Engine2DOutsideValidity


def engine2d_unsupported_reason(
    half_width_um,
    V_bias,
    epi_thickness_cm=10e-4,
    N_D_bulk=None,
    n_lateral_points=10,
    **device_kwargs,
):
    """Why the 2D engine cannot serve this config (None = it can), from the arguments alone.

    Lateral uniformity is additionally asserted on the built mesh in
    ``lateral_cce_scan_2d`` (raises Engine2DFallback if it does not hold).
    An n+ layer (``nplus_thickness_cm`` not None) must lie in ENGINE2D_NPLUS_BOX and
    then the bias range is ENGINE2D_NPLUS_BOX["V_bias"] instead of ENGINE2D_BOX's.
    """
    device_kwargs = dict(device_kwargs)
    # opt-in carrier-dependent ionization (A-02): solved by the engine (Device2D reads
    # the builder's model; parity tests/test_incomplete_ionization_engines.py)
    device_kwargs.pop("incomplete_ionization", None)
    # low-field mobility set: Device2D reads the builder's params (info["params"])
    device_kwargs.pop("mobility", None)
    np_reason, has_nplus = _nplus_reason(device_kwargs)
    if np_reason is not None:
        return np_reason
    tab_reason, has_table = _table_reason(device_kwargs, epi_thickness_cm)
    if tab_reason is not None:
        return tab_reason
    buf_reason = _buffer_reason(device_kwargs, epi_thickness_cm, has_table)
    if buf_reason is not None:
        return buf_reason
    boxed = dict(_BOXED_DEFAULTS)
    for key, value in device_kwargs.items():
        if key in _BOXED_DEFAULTS:
            if value is not None:  # None means "use the default"
                boxed[key] = value
            continue
        if key not in _FIXED_KWARGS:
            return f"unsupported device keyword {key}"
        ref = _FIXED_KWARGS[key]
        if value is None:
            continue
        if ref is None or value != ref:
            return f"{key}={value!r} (engine validated only for {ref!r})"
    nd = _N_D_BULK_DEFAULT if N_D_bulk is None else N_D_bulk
    vals = dict(
        half_width_um=half_width_um,
        epi_thickness_cm=epi_thickness_cm,
        N_D_bulk=nd,
        V_bias=V_bias,
        n_lateral_points=n_lateral_points,
        **boxed,
    )
    if (
        has_table
    ):  # the table defines the profile: its box replaces these (ENGINE2D_TABLE_BOX)
        for key in ("N_D_bulk", "N_D_junction", "L_transition"):
            vals.pop(key)
    for name, value in vals.items():
        lo, hi = (
            ENGINE2D_NPLUS_BOX if has_nplus and name == "V_bias" else ENGINE2D_BOX
        )[name]
        if not _in_box(value, lo, hi):
            return f"{name}={value} outside [{lo:g}, {hi:g}]"
    if not has_table and nd >= boxed["N_D_junction"]:
        return "N_D_bulk >= N_D_junction"
    return None


def _generation(dev, x_pos, gen_rate, sigma):
    """Stripe G (k order) as cce_lateral_scan: zero in the p+, and beyond the epi end
    when an n+ layer exists unless nplus_generation (confine_generation_to_epi)."""
    g = dev.grid
    info = dev.info
    yj = g.ys - dev.junction
    sh = alpha_depth_shape(np.clip(yj, 0.0, None), alpha_range_cm=_ALPHA_RANGE_CM)
    sh = sh / sh.max() if sh.max() > 0 else sh
    row = gen_rate * sh
    row[yj < 0] = 0.0
    if info.get("nplus_thickness_cm") is not None and not info.get(
        "nplus_generation", False
    ):
        row[g.ys > info["epi_end"] + 1e-12] = 0.0
    # contact rows (anode y = 0, cathode y = max) carry no injected generation
    # (Dirichlet rows), as alpha_stripe_generation(zero_on_contacts=True) and the
    # injected-generation normalisation of compute_cce_2d (since 2026-10-18)
    row[0] = 0.0
    row[-1] = 0.0
    lat = np.exp(-0.5 * ((g.xs - x_pos) / sigma) ** 2)
    return (row[:, None] * lat[None, :]).ravel()


def _uniform_epi_generation(dev, gen_rate):
    """Uniform G = gen_rate below the junction (k order), as compare_cce_2d_vs_1d: zero
    in the p+, beyond the epi end with an n+ layer unless nplus_generation
    (confine_generation_to_epi), and on the contact rows (not injected)."""
    g = dev.grid
    info = dev.info
    row = np.where(g.ys >= dev.junction, float(gen_rate), 0.0)
    if info.get("nplus_thickness_cm") is not None and not info.get(
        "nplus_generation", False
    ):
        row[g.ys > info["epi_end"] + 1e-12] = 0.0
    row[0] = 0.0
    row[-1] = 0.0
    return np.repeat(row, g.nx)


def lateral_cce_scan_2d(
    half_width_um,
    V_bias,
    epi_thickness_cm=10e-4,
    N_D_bulk=None,
    n_lateral_points=10,
    gen_rate=1e18,
    stripe_sigma_cm=2e-4,
    full_area=False,
    **device_kwargs,
):
    """Engine equivalent of create_2d_dd_device(...) + cce_lateral_scan(..., n_points).

    Returns dict: x_positions_cm, x_positions_um, cce_values (relative to in-epi
    generation), edge_to_center_ratio, in_mesh_generation_fraction,
    q_collected_over_deposited (as cce_lateral_scan), device_info (resolved exactly as create_sic_2d_device: N_A_ionized, N_D_junction,
    N_D_bulk, L_transition, n_i, epi_thickness_cm, ...), cathode_field,
    gummel_iterations. Raises Engine2DFallback / Engine2DOutsideValidity (module doc).

    ``full_area=True`` adds ``cce_full_area``: the CCE of a uniform ``gen_rate`` over
    the whole epi width (the 2D half of ``compare_cce_2d_vs_1d``: G = gen_rate below the
    junction, confined to the epi, contact rows not injected, clipped to [0, 1]).
    """
    reason = engine2d_unsupported_reason(
        half_width_um,
        V_bias,
        epi_thickness_cm,
        N_D_bulk,
        n_lateral_points,
        **device_kwargs,
    )
    if reason is not None:
        raise Engine2DFallback(reason)
    kw = dict(
        device_kwargs, half_width_um=half_width_um, epi_thickness_cm=epi_thickness_cm
    )
    if N_D_bulk is not None:
        kw["N_D_bulk"] = N_D_bulk
    try:
        grid, info = grid_from_devsim(**kw)
    except NotLaterallyUniform as e:
        raise Engine2DFallback(f"device is not laterally uniform: {e}") from e
    dev = Device2D(grid, info)
    has_nplus = info.get("nplus_thickness_cm") is not None
    try:
        if has_nplus:
            # cathode on the n+: no contact-cell wall, the field rule does not apply
            # (the last cell is inside the n+); bias range = ENGINE2D_NPLUS_BOX.
            field = dev.dark(float(V_bias), stop_field=None)
        else:
            field = dev.dark(float(V_bias), stop_field=FIELD_NAN_MIN)
        if not has_nplus and field > FIELD_NAN_MIN:
            raise Engine2DOutsideValidity(
                f"outside model validity: cathode contact on the n- epi (legacy model, no n+ layer), "
                f"cathode-cell field {field:.3g} V/cm; devsim does not converge here (~4.7e4)"
            )
        if not has_nplus and field > FIELD_ENGINE_MAX:
            raise Engine2DFallback(
                f"near devsim's non-convergence wall (cathode contact on the n- epi, "
                f"cathode-cell field {field:.3g} V/cm)"
            )
        dev.factor_continuity()
        x_positions = np.linspace(0, info["half_width_cm"], n_lateral_points)
        vol = grid.volume
        raw = np.zeros(n_lateral_points)
        Gs = [_generation(dev, xp, gen_rate, stripe_sigma_cm) for xp in x_positions]
        if full_area:
            Gs.append(_uniform_epi_generation(dev, gen_rate))
        # the stripes are independent solves on one dark state: solved in parallel,
        # each with the arithmetic of a single illuminated_current call
        Is = dev.illuminated_currents(np.array(Gs)) if Gs else np.empty(0)
        for m in range(n_lateral_points):
            G, I = Gs[m], Is[m]
            I_gen = float(
                np.sum(vol * G)
            )  # box rule over injected nodes, as compute_cce_2d
            raw[m] = abs(I) / I_gen if I_gen > 0 else 0.0
        cce = np.clip(raw, 0.0, 1.0)
        cce_full = raw_full = None
        if full_area:
            G, I = Gs[-1], Is[-1]
            I_gen = float(np.sum(vol * G))
            raw_full = abs(I) / I_gen if I_gen > 0 else 0.0
            cce_full = float(np.clip(raw_full, 0.0, 1.0))
    except EngineNotConverged as e:
        raise Engine2DFallback(str(e)) from e
    # depth over which pairs are generated, as cce_lateral_scan: the epi, plus the n+
    # layer only if it generates (nplus_generation)
    gen_depth = info["epi_thickness_cm"]
    if has_nplus and info.get("nplus_generation"):
        gen_depth += info["nplus_thickness_cm"]
    f_in = in_mesh_generation_fraction(gen_depth, alpha_range_cm=_ALPHA_RANGE_CM)
    # values above 1 are clipped (compute_cce_2d convention) but flagged: a CCE > 1 is
    # the signature of a current-extraction or conservation error
    clipped = raw > 1.0
    worst = max([float(raw.max(initial=0.0))] + ([raw_full] if full_area else []))
    if worst > 1.0 + CCE_CLIP_TOL:
        import warnings

        warnings.warn(
            f"engine2d CCE above 1 (max {worst:.6g}), clipped to 1: a current-"
            "extraction or conservation error ('cce_raw', 'cce_clipped')",
            RuntimeWarning,
            stacklevel=2,
        )
    out = {
        "x_positions_cm": x_positions,
        "x_positions_um": x_positions * 1e4,
        "cce_values": cce,
        "edge_to_center_ratio": float(cce[-1] / cce[0]) if cce[0] > 0 else 0.0,
        "in_mesh_generation_fraction": f_in,
        "q_collected_over_deposited": cce * f_in,
        "device_info": info,
        "cathode_field": field,
        "gummel_iterations": list(dev.gummel_iterations),
        "cce_raw": raw,
        "cce_clipped": clipped,
    }
    if full_area:
        out["cce_full_area"] = cce_full
        out["cce_full_area_raw"] = raw_full
    return out


# Dark-state (field map) envelope. The dark solve is the quasi-Fermi Poisson only (no
# continuity, no mobility); doping parameters may vary inside the 1D engine's validated
# graded box. Parity vs devsim run_field: tests/test_api_field_engine.py.
ENGINE2D_DARK_BOX = {
    "half_width_um": (25.0, 150.0),
    "epi_thickness_cm": (5e-4, 30e-4),  # 30 um: see ENGINE2D_BOX
    "N_D_bulk": (2e13, 5e14),  # lower bound: see ENGINE2D_BOX
    "N_D_junction": (1e15, 1e16),
    "L_transition": (0.3e-4, 3e-4),
    "substrate_thickness_cm": (0.3e-4, 1e-4),  # p+ anode (stack2d_parity.py)
    "V_cathode": (5.0, 80.0),
}
_DARK_FIXED = {
    "doping_profile": "graded",
    "N_A": DEFAULT_N_A,
    "T": 300,
    "N_D": None,
}
# n+ layer: ENGINE2D_NPLUS_BOX (thickness, N_D_nplus) and V_cathode up to its V_bias limit.


def engine2d_dark_unsupported_reason(half_width_um, V_cathode, **device_kwargs):
    """Why ``dark_state_2d`` cannot serve this device/bias (None = it can)."""
    vals = dict(half_width_um=half_width_um, V_cathode=V_cathode)
    device_kwargs = dict(device_kwargs)
    device_kwargs.pop("incomplete_ionization", None)  # solved by the engine (A-02)
    device_kwargs.pop("mobility", None)  # Device2D reads the builder's params
    device_kwargs.pop("tau_n_s", None)  # idem (they do not enter the potential)
    device_kwargs.pop("tau_p_s", None)
    np_reason, has_nplus = _nplus_reason(device_kwargs, allow_generation=False)
    if np_reason is not None:
        return np_reason
    epi = device_kwargs.get("epi_thickness_cm", 10e-4)
    tab_reason, has_table = _table_reason(device_kwargs, epi)
    if tab_reason is not None:
        return tab_reason
    buf_reason = _buffer_reason(device_kwargs, epi, has_table)
    if buf_reason is not None:
        return buf_reason
    if has_table:  # the table's box replaces the parametric doping boxes
        for key in ("N_D_bulk", "N_D_junction", "L_transition"):
            device_kwargs.pop(key, None)
    for key, value in device_kwargs.items():
        if key in _DARK_FIXED:
            ref = _DARK_FIXED[key]
            same = (
                value is None and ref is None
                if value is None or ref is None
                else (
                    value == ref
                    if isinstance(ref, str) or isinstance(value, str)
                    else math.isclose(value, ref, rel_tol=1e-9)
                )
            )
            if not same:
                return f"{key}={value!r} (engine validated only for {ref!r})"
        elif key in ENGINE2D_DARK_BOX:
            vals[key] = value
        else:
            return f"unsupported device keyword {key}"
    for name, value in vals.items():
        lo, hi = ENGINE2D_DARK_BOX[name]
        if has_nplus and name == "V_cathode":
            lo, hi = ENGINE2D_NPLUS_BOX["V_bias"]
        if not _in_box(value, lo, hi):
            return f"{name}={value} outside [{lo:g}, {hi:g}]"
    if vals.get("N_D_bulk", 0.0) >= vals.get("N_D_junction", np.inf):
        return "N_D_bulk >= N_D_junction"
    return None


def dark_state_2d(half_width_um, V_cathode, **device_kwargs):
    """Engine equivalent of create_sic_2d_device + Poisson/DD setup + ramp of the cathode
    to ``V_cathode`` (V, positive = reverse bias), dark.

    Returns node arrays in devsim's node order of the same device (so they line up with
    the devsim path one to one): x, y (cm), NetDoping (cm^-3), Potential (V), plus
    ``device_info`` (mesh-only create_sic_2d_device dict) and ``cathode_field`` (V/cm).
    Raises Engine2DFallback when ineligible, not laterally uniform, not converged, or
    beyond FIELD_ENGINE_MAX (devsim's ramp decides near its non-convergence wall, which
    is a model-validity limit of the contact-on-epi cathode, not physical punch-through).
    """
    reason = engine2d_dark_unsupported_reason(half_width_um, V_cathode, **device_kwargs)
    if reason is not None:
        raise Engine2DFallback(reason)
    try:
        grid, info = grid_from_devsim(half_width_um=half_width_um, **device_kwargs)
    except NotLaterallyUniform as e:
        raise Engine2DFallback(f"device is not laterally uniform: {e}") from e
    dev = Device2D(grid, info)
    has_nplus = info.get("nplus_thickness_cm") is not None
    try:
        # with n+ the cathode-cell field rule does not apply (no contact-cell wall)
        field = dev.dark(
            float(V_cathode), stop_field=None if has_nplus else FIELD_ENGINE_MAX
        )
    except EngineNotConverged as e:
        raise Engine2DFallback(str(e)) from e
    if not has_nplus and field > FIELD_ENGINE_MAX:
        raise Engine2DFallback(
            f"near devsim's non-convergence wall (cathode contact on the n- epi, "
            f"cathode-cell field {field:.3g} V/cm)"
        )
    X = np.tile(grid.xs, grid.ny)
    Y = np.repeat(grid.ys, grid.nx)
    return {
        "x": grid.to_devsim(X),
        "y": grid.to_devsim(Y),
        "NetDoping": grid.to_devsim(np.repeat(dev.D, grid.nx)),
        "Potential": grid.to_devsim(dev.u * dev.Vt),
        # Carrier densities (cm^-3) of the engine dark state (Device2D.dark: Newton
        # Poisson with the quasi-Fermi levels of the 1D column ramp, contact rows at
        # their ohmic values). Read-out only, for the mesh export.
        "Electrons": grid.to_devsim(np.asarray(dev.n, dtype=float)),
        "Holes": grid.to_devsim(np.asarray(dev.p, dtype=float)),
        "device_info": info,
        "cathode_field": field,
    }
