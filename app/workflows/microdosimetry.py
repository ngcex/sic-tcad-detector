"""Microdosimetry page: upload -> in-memory stream -> Run -> cache -> render -> download.

All Streamlit calls live inside render() -- no module-level side effects --
so this module can be imported for st.Page registration (app/main.py) and
exercised headlessly via AppTest.from_function(render) in tests
(tests/test_app_microdosimetry_page.py). etna.run_microdosimetry is
referenced as a MODULE ATTRIBUTE (not `from etna import
run_microdosimetry`) so tests can intercept it via
monkeypatch.setattr(etna, "run_microdosimetry", fake) -- the seam
proven in tests/test_app_run_mockability.py (39-01).

This is the app's only file-upload surface. run_microdosimetry accepts a
path or a file-like object, so the uploaded bytes are passed as an
``io.BytesIO`` stream: nothing touches the disk and no path (user-supplied or
not) is involved. The uploaded content is pure data: load_mc_events_csv
parses it via pd.read_csv only (no eval, no pickle), and
st.file_uploader(type=["csv"]) restricts the accepted extension (client-side;
the upload size is capped by server.maxUploadSize in .streamlit/config.toml).
A run that fails clears the cached spectrum, and a cached spectrum computed
with a different file or sensitive volume is flagged as stale.

Unlike radiation_damage.py, this page has NO 1D-only dimensionality guard
(run_microdosimetry is a config-independent pure pipeline that touches no
devsim), NO NaN-tolerance handling (no partial-convergence failure mode),
and NO NIEL-normalisation banner (that is radiation-damage-specific). The
y_F/y_D readout uses a plain st.caption line rather than metric tiles
(plain caption, no metric tiles).
"""

from __future__ import annotations

import hashlib
import io
import math

import pandas as pd
import streamlit as st

import etna
from app.components.page_utils import (
    about,
    choice,
    require_config,
    show_error,
    show_stale_warning,
)
from app.components.results import build_microdosimetry_figure, to_csv_bytes
from etna.api import options as O
from etna.core.microdosimetry import compute_kappa_table


def _apply_sv_preset() -> None:
    picked = st.session_state["micro_sv_preset"]
    if picked != O.CUSTOM:
        width, thickness = O.MICRO_SV_UM[picked][0]
        st.session_state["micro_sv_w"] = width
        st.session_state["micro_sv_t"] = thickness


def _sv_edited() -> None:
    st.session_state["micro_sv_preset"] = O.CUSTOM


def _response() -> dict:
    """The opt-in ``run_microdosimetry`` keywords that differ from the defaults."""
    enc = choice(
        "Electronic noise (ENC)", O.MICRO_ENC_ELECTRONS, "micro_enc",
        "ENC (e⁻ rms)", value=500.0, min_value=0.0,
    )  # fmt: skip
    threshold = choice(
        "Trigger threshold", O.MICRO_THRESHOLD_KEV, "micro_thr",
        "Threshold (keV)", value=20.0, min_value=0.0,
    )  # fmt: skip
    st.caption("A realistic threshold is a few times the noise; set both.")
    fano = choice(
        "Fano factor", O.MICRO_FANO, "micro_fano",
        value=0.1, min_value=0.01, max_value=1.0,
    )  # fmt: skip
    energy = choice(
        "Tissue conversion", O.TISSUE_PROTON_MEV, "micro_tissue",
        "Proton energy (MeV)", value=62.0, min_value=0.1,
    )  # fmt: skip
    kw = {}
    if enc:
        kw["enc_electrons"] = enc
    if threshold:
        kw["threshold_keV"] = threshold
    if fano is not None:
        kw["fano"] = fano
    if energy is not None:
        kw["kappa_table"] = compute_kappa_table(source="bragg")
        kw["particle_energy_MeV"] = energy
    return kw


def _with_se(md: dict, key: str) -> str:
    """The mean ± its standard error; the mean alone without one (a single event)."""
    se = md.get(f"se_{key}", math.nan)
    return f"{md[key]:.2f}" + ("" if math.isnan(se) else f" ± {se:.2g}")


def render() -> None:
    st.title("Microdosimetry")
    st.caption(
        "Lineal-energy spectrum y·d(y) of Monte Carlo energy depositions in a "
        "sensitive volume (SV), with the frequency- and dose-mean y_F and y_D."
    )
    about(
        "- **Model:** per-event energy ε (keV, steps summed per event_id) divided by "
        "the SV mean chord length l̄: y = ε / l̄ (ICRU 36). No device physics: the "
        "sidebar device does not enter, and full charge collection is assumed "
        "(geometry-only).\n"
        "- **Mean chord:** 'cauchy' (default) l̄ = 4V/S of the finite box "
        "width × thickness × depth (depth = width); 'slab' the infinite-slab limit "
        "2 × thickness, both for isotropic irradiation; 'normal' l̄ = thickness, for a "
        "beam along the thickness (the Geant4 files of "
        "scripts/geant4_microdosimeter.py).\n"
        "- **Uncertainty:** ± is the standard error over the events of the spectrum. "
        "It covers the event statistics only, not the physics of the Monte Carlo.\n"
        "- **y is in SiC:** no tissue conversion is applied. The SiC → water "
        "lineal-energy factor is the LET ratio κ = L_water / L_SiC (NIST PSTAR, SiC by "
        "Bragg additivity; "
        "protons: 0.43 at 1 MeV, 0.39 at 10 MeV, 0.375 at 150 MeV; "
        "etna.core.microdosimetry.compute_kappa_table(source='bragg')), so y_water "
        "≈ 0.38-0.43 × y_SiC."
    )

    cfg = require_config(schottky=True)  # the device stack does not enter

    uploaded = st.file_uploader("Upload MC events CSV", type=["csv"], key="micro_csv")
    st.caption(
        "CSV columns: event_id, x, y, z, edep — positions in cm, energy "
        "deposit in keV. One row per MC step; steps are summed per event_id."
    )
    st.selectbox(
        "Sensitive-volume preset",
        [*O.MICRO_SV_UM, O.CUSTOM],
        key="micro_sv_preset",
        on_change=_apply_sv_preset,
    )
    st.session_state.setdefault("micro_sv_t", 10.0)
    st.session_state.setdefault("micro_sv_w", 100.0)
    sv_thickness = st.number_input(
        "Sensitive-volume thickness (µm)",
        min_value=0.1,
        key="micro_sv_t",
        on_change=_sv_edited,
        help="Depth of the SV along the beam (the depleted epi for the microdosimeter).",
    )
    sv_width = st.number_input(
        "Sensitive-volume width (µm)",
        min_value=0.1,
        key="micro_sv_w",
        on_change=_sv_edited,
        help=(
            "Enters the mean chord length: Cauchy's l̄ = 4V/S of the finite box "
            "width × thickness × depth, with depth = width here (square footprint; "
            "run_microdosimetry takes a separate sv_depth_um); 'slab' and 'normal' do "
            "not use it. 100 µm (DESIGN-2's SV) "
            "× 10 µm gives l̄ = 16.67 µm (slab limit 2 × thickness = 20 µm)."
        ),
    )
    chord_model = st.selectbox(
        "Mean chord model",
        ["cauchy", "slab", "normal"],
        index=0,
        key="micro_chord",
        help="cauchy: l̄ = 4V/S of the finite box (default). slab: l̄ = 2 × thickness "
        "(the infinite-slab limit, the value used before 2026-10-20). Both assume "
        "isotropic irradiation. normal: l̄ = thickness, a beam along the thickness.",
    )
    with st.expander("Detector response (opt-in)"):
        response = _response()
    st.caption(
        "The spectrum depends only on the uploaded events and the page inputs "
        "above, not on the sidebar device settings."
    )

    # page inputs the cached spectrum depends on (it ignores the sidebar config)
    inputs = {
        # content hash: a different file with the same name and size is a new input
        "uploaded file": (
            None
            if uploaded is None
            else f"{uploaded.name} ({uploaded.size} B, sha256 "
            f"{hashlib.sha256(uploaded.getvalue()).hexdigest()[:16]})"
        ),
        "sensitive-volume thickness": float(sv_thickness),
        "sensitive-volume width": float(sv_width),
        "mean chord model": chord_model,
        "electronic noise": response.get("enc_electrons", 0.0),
        "threshold": response.get("threshold_keV", 0.0),
        "Fano factor": response.get("fano"),
        "tissue conversion": response.get("particle_energy_MeV"),
    }
    geometry = dict(
        sv_thickness_um=sv_thickness, sv_width_um=sv_width, chord_model=chord_model
    )
    if st.button("Run simulation", key="micro_run"):
        if uploaded is None:
            st.warning("Upload an MC events CSV to run.")
            st.stop()
        try:
            with st.spinner("Computing the lineal-energy spectrum..."):
                # in-memory stream of the upload: no temp file, no path at all
                st.session_state["microdosimetry_result"] = etna.run_microdosimetry(
                    cfg,
                    mc_csv_path=io.BytesIO(uploaded.getvalue()),
                    **geometry,
                    **response,
                )
            st.session_state["microdosimetry_inputs"] = inputs
        except (ValueError, KeyError) as e:
            # malformed / empty / negative-edep CSV -> ValueError or KeyError
            st.session_state.pop("microdosimetry_result", None)
            st.error(f"Could not use the uploaded CSV: {e}")
        except Exception as e:
            st.session_state.pop("microdosimetry_result", None)
            show_error(e)

    result = st.session_state.get("microdosimetry_result")
    if result is not None:
        show_stale_warning(
            None, None, st.session_state.get("microdosimetry_inputs"), inputs
        )
        st.plotly_chart(build_microdosimetry_figure(result))
        md = result.metadata
        l_bar = md.get("l_bar_um")
        st.caption(
            f"y_F = {_with_se(md, 'y_F')} keV/µm    "
            f"y_D = {_with_se(md, 'y_D')} keV/µm "
            + (
                "(water)"
                if "particle_energy_MeV" in md.get("response", {})
                else "(in SiC)"
            )
            + ("" if l_bar is None else f"    l̄ = {float(l_bar):.2f} µm")
        )
        if "n_high_y" in md:
            st.caption(
                f"{md['n_high_y']} event(s) above 10 × y_F, carrying "
                f"{100 * md['high_y_share_of_y_D']:.0f} % of y_D. When a handful of "
                "events dominates y_D, its standard error is itself unreliable: it is "
                "estimated from those few events, and a file that by chance has none "
                "gives a low y_D with a small error. Compare files with different seeds."
            )
        st.download_button(
            "Download CSV",
            data=to_csv_bytes(result),
            file_name="microdosimetry_result.csv",
            mime="text/csv",
        )

    with st.expander("Compare noise and threshold"):
        _compare(cfg, uploaded, geometry, response, inputs)


def _compare(cfg, uploaded, geometry, response, inputs) -> None:
    """y_F / y_D for every ENC x threshold scenario; the other settings as above."""
    if st.button("Run comparison", key="micro_compare"):
        if uploaded is None:
            st.warning("Upload an MC events CSV to run.")
            return
        rows = []
        for enc, _ in O.MICRO_ENC_ELECTRONS.values():
            for threshold, _ in O.MICRO_THRESHOLD_KEV.values():
                row = {"enc_electrons": enc, "threshold_keV": threshold}
                try:
                    md = etna.run_microdosimetry(
                        cfg,
                        mc_csv_path=io.BytesIO(uploaded.getvalue()),
                        **geometry,
                        **{**response, "enc_electrons": enc, "threshold_keV": threshold},
                    ).metadata
                except (ValueError, KeyError) as e:  # e.g. every event below threshold
                    rows.append({**row, "error": str(e)})
                    continue
                below = md.get("response", {}).get("n_below_threshold", 0)
                rows.append(
                    {**row, "y_F": md["y_F"], "y_D": md["y_D"],
                     "n_below_threshold": below}
                )  # fmt: skip
        st.session_state["microdosimetry_scan"] = (inputs, rows)

    if "microdosimetry_scan" not in st.session_state:
        return
    used, rows = st.session_state["microdosimetry_scan"]
    # the noise and threshold selectors do not enter the table
    skip = ("electronic noise", "threshold")
    show_stale_warning(
        None, None, used, {k: v for k, v in inputs.items() if k not in skip}
    )
    df = pd.DataFrame(rows)
    st.dataframe(df, hide_index=True)
    st.download_button(
        "Download table",
        data=df.to_csv(index=False).encode(),
        file_name="microdosimetry_comparison.csv",
        mime="text/csv",
    )
