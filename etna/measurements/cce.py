"""Measured CCE vs reverse bias: loader and comparison with ``etna.run_cce``.

File (template ``data/measurements/templates/cce_template.csv``; columns and units in
``data/measurements/README.md``)::

    # temperature_k: <T>               (recorded; the model runs at config.T)
    # bias_convention: reverse_negative   (default; reverse_positive flips the sign)
    V_V,CCE_fraction,sigma_CCE_fraction

CCE is a fraction (1 = full collection); percent values are refused. Bias is stored in
the ETNA convention (reverse bias NEGATIVE); forward bias is refused.

``compare_cce(data, config)`` runs ``etna.run_cce`` on the device given, on a grid
0 .. min(V) (exactly at the measured biases when they lie on a uniform grid from 0 V,
otherwise linear interpolation). Nothing is fitted or renormalised: the source is the
one ``run_cce`` models (``CCE_SOURCE``, or ``cce_source(E, dead_layer)`` when the energy
arriving at the SiC surface is given), and a measurement normalised differently is not
comparable (``CCE_LIMITS``).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from etna.core.generation_profiles import ALPHA_RANGE_SIC_CM
from etna.measurements._common import data_provenance, dumps, model_provenance
from etna.measurements._csv import Column, MeasurementFileError, parse_table, read_text
from etna.measurements.cv import BIAS_CONVENTIONS, _on_data, bias_grid

CCE_COLUMNS: "dict[str, Column]" = {
    "V_V": Column("V_V", "V", 1.0, "V", "V"),
    "CCE_fraction": Column("CCE_fraction", "CCE", 1.0, "fraction", "fraction"),
    "sigma_CCE_fraction": Column(
        "sigma_CCE_fraction", "sCCE", 1.0, "fraction", "fraction"
    ),
}
CCE_META = {
    "temperature_k": float,
    "bias_convention": str,
    "sample": str,
    "device": str,
    "operator": str,
    "date": str,
    "instrument": str,
    "source": str,
    "notes": str,
}
PERCENT_HINT = (
    "CCE must be a fraction (0 .. 1) in column 'CCE_fraction'; this file looks like it "
    "is in percent: divide by 100"
)
MODEL_STEP_V = 0.25  # model grid step when the data are not on a uniform grid
MAX_GRID_POINTS = 801

CCE_SOURCE = (
    "Model source: Am-241 alpha (5.486 MeV), Bragg profile of "
    f"{ALPHA_RANGE_SIC_CM * 1e4:.2f} um range in SiC at normal incidence, starting at "
    "the p+/n- junction (no air, contact or p+ energy loss), generation confined to the "
    "n- epi; CCE is relative to the charge generated in the epi."
)
_MODEL_LIMITS = (
    "Steady-state 1D drift-diffusion with temperature-dependent default SRH lifetimes: "
    "no lifetime is fitted; no track plasma recombination, ballistic deficit or 2D edges.",
    "The model CCE is not validated against a measured CCE(V) curve.",
)
CCE_LIMITS = (
    CCE_SOURCE,
    f"The range ({ALPHA_RANGE_SIC_CM * 1e4:.2f} um) exceeds a thin epi: a measured CCE "
    "normalised to the full alpha energy is not comparable with this CCE relative to "
    "the epi charge.",
    "Tilted or in-air sources, collimation and dead layers are not modelled here.",
    *_MODEL_LIMITS,
)
# run_cce metadata that describe a source given by its arriving energy
_SOURCE_KEYS = ("alpha_energy_MeV", "dead_layer_um", "epi_energy_MeV")


def cce_source(alpha_energy_MeV=None, dead_layer_um=0.0) -> str:
    """The model source of ``compare_cce`` with these arguments, in words."""
    if alpha_energy_MeV is None:
        return CCE_SOURCE
    return (
        f"Model source: alphas arriving at the SiC surface with {alpha_energy_MeV:g} MeV "
        f"at normal incidence, NIST Bragg profile, through a {dead_layer_um:g} um "
        "SiC-equivalent dead layer and the p+ of the device; generation confined to the "
        "n- epi; CCE is relative to the charge generated in the epi."
    )


def _limits(alpha_energy_MeV, dead_layer_um) -> tuple:
    if alpha_energy_MeV is None:
        return CCE_LIMITS
    return (
        cce_source(alpha_energy_MeV, dead_layer_um),
        "A measured CCE normalised to the arriving energy is not comparable: the energy "
        "lost in the dead layer and p+, or beyond a thin epi, is not in this CCE.",
        "One energy and normal incidence: the energy spread of the source and tilted "
        "tracks are not modelled here.",
        *_MODEL_LIMITS,
    )


@dataclass
class CCEData:
    """A validated measured CCE(V) curve (ETNA sign convention, fraction)."""

    V: np.ndarray  # V, <= 0; sorted from 0 towards deeper reverse bias
    cce: np.ndarray
    sigma_cce: "np.ndarray | None"
    T_K: "float | None"
    source: str
    sha256: str
    meta: dict = field(default_factory=dict)
    comments: list = field(default_factory=list)
    input_columns: dict = field(default_factory=dict)

    def provenance(self) -> dict:
        md = dict(self.meta)
        md.update(T_K=self.T_K, columns=self.input_columns)
        return data_provenance(self.source, self.sha256, "CCE", md)


def load_cce_csv(src) -> CCEData:
    """Load and validate a measured CCE(V) CSV (path, bytes, file-like or text).

    Raises ``MeasurementFileError`` listing every problem with its file line and column.
    """
    text, source = read_text(src)
    try:
        raw = parse_table(
            text,
            source,
            CCE_COLUMNS,
            required=[("V",), ("CCE",)],
            meta_keys=CCE_META,
            kind="CCE",
            complete_if_present=("sCCE",),
        )
    except MeasurementFileError as e:
        if any("%" in i or "percent" in i.lower() for i in e.issues):
            raise MeasurementFileError(e.source, e.issues + [PERCENT_HINT]) from None
        raise
    cols, names, issues = raw.columns, raw.column_names, []
    lines = np.asarray(raw.lines)
    V = np.asarray(cols["V"], dtype=float)
    cce = np.asarray(cols["CCE"], dtype=float)
    for q in ("CCE", "sCCE"):
        for ln, v in zip(lines, cols.get(q, [])):
            if v < 0:
                issues.append(
                    f"line {ln}, column '{names[q]}': must be >= 0 (got {v:g})"
                )
    conv = raw.meta.get("bias_convention", "reverse_negative").strip().lower()
    if conv not in BIAS_CONVENTIONS:
        issues.append(
            f"metadata bias_convention must be one of {BIAS_CONVENTIONS} (got {conv!r})"
        )
    elif conv == "reverse_positive":
        V = -V
    order = np.argsort(-V, kind="stable")
    for k in np.where(np.diff(V[order]) == 0)[0]:
        issues.append(
            f"line {lines[order][k + 1]}, column '{names['V']}': bias "
            f"{V[order][k + 1]:g} V repeats line {lines[order][k]}"
        )
    if conv in BIAS_CONVENTIONS:
        if np.any(V > 0):
            issues.append(
                f"column '{names['V']}': {int(np.sum(V > 0))} row(s) with forward bias "
                f"in the {conv} convention (CCE is reverse bias only); if reverse bias "
                "is positive in this file add '# bias_convention: reverse_positive'"
            )
        elif not np.any(V < 0):
            issues.append(
                f"column '{names['V']}': at least one reverse bias point (V < 0) is needed"
            )
    T = raw.meta.get("temperature_k")
    if T is not None and not T > 0:
        issues.append(f"temperature must be > 0 K (got {T:g})")

    from etna.measurements.plausibility import check_cce, emit

    plaus_err, plaus_warn = check_cce(cce, names["CCE"])
    issues += plaus_err
    if issues:
        raise MeasurementFileError(source, issues)
    emit(source, plaus_warn)
    return CCEData(
        V=V[order],
        cce=cce[order],
        sigma_cce=(
            np.asarray(cols["sCCE"], dtype=float)[order]
            if "sCCE" in cols and not np.isnan(cols["sCCE"]).all()
            else None
        ),
        T_K=T,
        source=source,
        sha256=raw.sha256,
        meta=dict(raw.meta),
        comments=raw.comments,
        input_columns=dict(names),
    )


@dataclass
class CCEComparison:
    """Measured vs model CCE on the measured biases."""

    V: np.ndarray
    cce_data: np.ndarray
    cce_model: np.ndarray
    sigma_cce: "np.ndarray | None"
    rms_cce: float
    max_abs_cce: float
    chi2: "float | None"
    n_points: int
    exact_grid: bool
    config: object
    model_metadata: dict
    data_provenance: dict
    model_provenance: dict
    notes: list = field(default_factory=list)
    limits: tuple = CCE_LIMITS

    @property
    def resid_cce(self):
        return self.cce_data - self.cce_model

    def to_dict(self) -> dict:
        return {
            "kind": "etna.measurements.cce_comparison",
            "summary": {
                "n_points": self.n_points,
                "rms_cce": self.rms_cce,
                "max_abs_cce": self.max_abs_cce,
                "chi2": self.chi2,
                "model_on_data_grid": self.exact_grid,
            },
            "V": self.V,
            "cce_data": self.cce_data,
            "cce_model": self.cce_model,
            "sigma_cce": self.sigma_cce,
            "resid_cce": self.resid_cce,
            "notes": self.notes,
            "limits": list(self.limits),
            "data": self.data_provenance,
            "model": self.model_provenance,
        }

    def to_json(self) -> str:
        return dumps(self.to_dict())


def compare_cce(
    data: CCEData,
    config,
    alpha_energy_MeV: "float | None" = None,
    dead_layer_um: float = 0.0,
) -> CCEComparison:
    """``etna.run_cce`` of ``config`` (as given, at ``config.T``) on the measured biases.

    ``alpha_energy_MeV`` (arriving at the SiC surface) and ``dead_layer_um``: the source,
    as in ``run_cce``; None = its default source.
    """
    import etna

    if config.half_width_um is not None:
        raise ValueError(
            "CCE comparison is 1D only (config.half_width_um must be None)"
        )
    V = data.V
    n, exact = bias_grid(V, MODEL_STEP_V)
    if n > MAX_GRID_POINTS:
        n, exact = MAX_GRID_POINTS, False
    r = etna.run_cce(
        config,
        v_start=0.0,
        v_stop=float(V.min()),
        n_points=n,
        alpha_energy_MeV=alpha_energy_MeV,
        dead_layer_um=dead_layer_um,
    )
    md = r.metadata
    x = np.asarray(r.x, float)
    notes = []
    keep = np.ones(len(V), bool)
    if md.get("truncated") or len(x) < n:
        reached = float(x.min()) if len(x) else 0.0
        keep = V >= reached - 1e-9
        notes.append(
            f"model sweep stopped at {reached:g} V (truncated); {int((~keep).sum())} "
            "deeper point(s) not compared"
        )
    if not keep.any():
        raise RuntimeError("the model reached none of the measured reverse biases")
    V, y = V[keep], data.cce[keep]
    model = _on_data(x, r.y, V)
    sigma = None if data.sigma_cce is None else data.sigma_cce[keep]
    res = y - model
    chi2 = None
    if sigma is not None and np.all(sigma > 0):
        chi2 = float(np.sum((res / sigma) ** 2))
    elif sigma is not None:
        notes.append("some sigma are zero: chi2 not computed")
    if data.T_K is not None and data.T_K != config.T:
        notes.append(
            f"file temperature {data.T_K:g} K differs from the device {config.T:g} K; "
            "the model runs at the device temperature (change it in the device to match)"
        )
    cc = md.get("cross_checked_to_V")
    if cc is not None and np.any(-V > cc):
        notes.append(
            f"{int(np.sum(-V > cc))} point(s) beyond cross_checked_to_V = {cc:g} V "
            "(engine not cross-checked against devsim there)"
        )
    if md.get("validated_domain") is False:
        notes.append(f"config outside the validated domain: {md.get('domain_note')}")
    if not exact:
        notes.append(
            f"data not on a uniform grid from 0 V: model solved every "
            f"{-data.V.min() / (n - 1):.3g} V and interpolated linearly"
        )
    return CCEComparison(
        V=V,
        cce_data=y,
        cce_model=model,
        sigma_cce=sigma,
        rms_cce=float(np.sqrt(np.mean(res**2))),
        max_abs_cce=float(np.max(np.abs(res))),
        chi2=chi2,
        n_points=int(len(V)),
        exact_grid=exact,
        config=config,
        model_metadata={
            k: md.get(k)
            for k in (
                "solver",
                "cross_checked_to_V",
                "reach_through_V",
                "validated_domain",
            )
        },
        data_provenance=data.provenance(),
        model_provenance={
            **model_provenance(config, str(md.get("solver", ""))),
            **{k: md[k] for k in _SOURCE_KEYS if k in md},
        },
        notes=notes,
        limits=_limits(alpha_energy_MeV, dead_layer_um),
    )
