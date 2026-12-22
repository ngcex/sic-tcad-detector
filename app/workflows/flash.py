"""FLASH page: CCE vs dose rate and, for pulsed beams, the external circuit.

The beam, resistance and capacitor are picked from the assumed scenarios of
etna.api.options (or typed in); "Compare combinations" tabulates all of them.
The facades are called as module attributes so tests can intercept them.
"""

from __future__ import annotations

import pandas as pd
import streamlit as st

import etna
from app.components.page_utils import (
    about,
    choice,
    require_config,
    show_error,
    show_result_notes,
    show_stale_warning,
)
from app.components.results import build_result_figure, to_csv_bytes
from etna.api import options as O

NOT_VALIDATED = (
    "NOT VALIDATED: against the charge per pulse of Milluzzo et al. 2024 two of three "
    "criteria fail (docs/VV_REPORT.md). The option values are assumed scenarios, not "
    "your setup."
)


def _beam():
    """(dose per pulse in Gy, width in s) of the selected beam; None = continuous."""
    picked = st.selectbox("Beam", [*O.FLASH_BEAMS, O.CUSTOM], key="flash_beam")
    if picked != O.CUSTOM:
        value, note = O.FLASH_BEAMS[picked]
        st.caption(note)
        return value
    dose = st.number_input(
        "Dose per pulse (Gy)", value=1.0, min_value=1e-6, format="%g",
        key="flash_beam_dose",
    )  # fmt: skip
    width_us = st.number_input(
        "Pulse width (µs)", value=2.0, min_value=1e-3, format="%g",
        key="flash_beam_width_us",
    )  # fmt: skip
    return dose, width_us * 1e-6


def render() -> None:
    st.title("FLASH")
    st.caption(NOT_VALIDATED)
    about(
        "- **Sweep:** steady-state CCE vs dose rate (SRH + Auger). Any variation with "
        "dose rate is a numerical sensitivity bound: no plasma or high-injection "
        "physics.\n"
        "- **External circuit (pulsed beams):** quasi-static load line "
        "I = I_gen CCE(V_d), V_d = V_bias − R·I − ∫I dt / C, rectangular pulse, "
        "capacitor recharged between pulses. Generation follows the dose (uniform over "
        "the epi), so the particle species does not enter.\n"
        "- **Device:** area, epi and doping come from the sidebar."
    )
    cfg = require_config()

    bias = st.number_input(
        "Reverse bias |V| (V)", value=30.0, min_value=0.1, key="flash_bias"
    )
    pulse = _beam()
    circuit = {}
    if pulse is not None:
        st.caption(
            "R is the resistance crossed by the pulse current (detector, capacitor, "
            "readout). A bias resistor upstream of the capacitor at the detector does "
            "not count; with no capacitor there, it does."
        )
        R = choice(
            "Series resistance", O.SERIES_RESISTANCE_OHM, "flash_R",
            "Series resistance (Ω)", value=0.0, min_value=0.0,
        )  # fmt: skip
        C = choice(
            "Supply capacitor", O.BIAS_CAPACITANCE_F, "flash_C",
            "Supply capacitor (nF)", value=1.0, min_value=1e-3, scale=1e-9,
        )  # fmt: skip
        circuit = dict(
            dose_per_pulse_Gy=pulse[0],
            pulse_width_s=pulse[1],
            series_resistance_ohm=R,
            bias_capacitance_F=C,
        )

    inputs = {"bias": bias, "beam": pulse, **circuit}
    if st.button("Run simulation", key="flash_run"):
        try:
            with st.spinner("Solving..."):
                st.session_state["flash_result"] = etna.run_flash_recombination(
                    cfg, V_bias=-bias, **circuit
                )
            st.session_state["flash_inputs"] = inputs
        except Exception as e:
            st.session_state.pop("flash_result", None)
            show_error(e)

    result = st.session_state.get("flash_result")
    if result is not None:
        show_stale_warning(
            result.config, cfg, st.session_state.get("flash_inputs"), inputs
        )
        p = result.metadata.get("pulse")
        if p is not None and p["collapsed"]:
            st.error(
                "The bias across the diode collapses during the pulse: the charge is "
                "not computed."
            )
        elif p is not None:
            st.caption(
                f"Per pulse: Q = {p['Q_collected_C'] * 1e9:.4g} nC    "
                f"CCE = {p['cce_pulse']:.5f}    lowest diode bias = "
                f"{p['V_min']:.3g} V    peak current = {p['I_peak_A'] * 1e3:.3g} mA"
            )
        st.plotly_chart(build_result_figure(result, title="FLASH CCE vs dose rate"))
        if p is not None and not p["quasi_static"]:
            st.warning(
                "R times the diode capacitance is not short against the pulse: the "
                "model is not quasi-static here, so the per-pulse result is not "
                "meaningful."
            )
        show_result_notes(result)
        st.download_button(
            "Download CSV",
            data=to_csv_bytes(result),
            file_name="flash_result.csv",
            mime="text/csv",
        )

    with st.expander("Compare combinations"):
        _compare(cfg, bias)


def _compare(cfg, bias) -> None:
    pulsed = {k: v for k, (v, _) in O.FLASH_BEAMS.items() if v is not None}
    lists = {}
    for label, options, key in (
        ("Beams", O.FLASH_BEAMS, "flash_cmp_beams"),
        ("Series resistances", O.SERIES_RESISTANCE_OHM, "flash_cmp_R"),
        ("Supply capacitors", O.BIAS_CAPACITANCE_F, "flash_cmp_C"),
    ):
        names = list(pulsed if options is O.FLASH_BEAMS else options)
        picked = st.multiselect(label, names, default=names, key=key)
        lists[key] = [options[k][0] for k in picked]
    inputs = {"bias": bias, **lists}
    if st.button("Run comparison", key="flash_compare"):
        beams = lists["flash_cmp_beams"]
        try:
            with st.spinner("Solving..."):
                rows = etna.run_flash_pulse_scan(
                    cfg,
                    doses_per_pulse_Gy=[d for d, _ in beams],
                    pulse_widths_s=[w for _, w in beams],
                    series_resistances_ohm=lists["flash_cmp_R"],
                    bias_capacitances_F=lists["flash_cmp_C"],
                    V_bias=-bias,
                )
            st.session_state["flash_scan"] = (cfg, inputs, rows)
        except Exception as e:
            st.session_state.pop("flash_scan", None)
            show_error(e)

    if "flash_scan" not in st.session_state:
        return
    used_cfg, used_inputs, rows = st.session_state["flash_scan"]
    show_stale_warning(used_cfg, cfg, used_inputs, inputs)
    df = pd.DataFrame(rows)
    small = ("pulse_width_s", "bias_capacitance_F", "Q_collected_C")
    st.dataframe(
        df,
        hide_index=True,
        column_config={k: st.column_config.NumberColumn(format="%.3g") for k in small},
    )
    st.caption(
        "collapsed: the diode bias falls to zero (no charge computed). solved = false: "
        "CCE(V) failed at that dose rate. quasi_static = false: R times the diode "
        "capacitance is not short against the pulse, so the row is not meaningful. "
        + NOT_VALIDATED
    )
    st.download_button(
        "Download table",
        data=df.to_csv(index=False).encode(),
        file_name="flash_comparison.csv",
        mime="text/csv",
    )
