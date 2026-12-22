"""st.navigation entry script: ETNA — SiC TCAD Simulator.

Run with: streamlit run app/main.py

Wires the device-config sidebar (renders on every page, before pg.run(),
so device_config persists across navigation per UI-07) and registers
Home + the workflow pages (18 st.Page entries) via callable-based st.Page.
"""

import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import streamlit as st

from app.components.device_sidebar import render_device_sidebar
from app.workflows.home import render as render_home
from app.workflows.cv import render as render_cv
from app.workflows.cce import render as render_cce
from app.workflows.field_map import render as render_field_map
from app.workflows.radiation_damage import render as render_radiation_damage
from app.workflows.dark_current import render as render_dark_current
from app.workflows.flash import render as render_flash
from app.workflows.microdosimetry import render as render_microdosimetry
from app.workflows.batch_sweep import render as render_batch_sweep
from app.workflows.run_all import render as render_run_all
from app.workflows.export import render as render_export
from app.workflows.figures import render as render_figures
from app.workflows.measurements import render as render_measurements
from app.workflows.breakdown import render as render_breakdown
from app.workflows.mc_deposition import render as render_mc_deposition
from app.workflows.track import render as render_track
from app.workflows.trap_kinetics import render as render_trap_kinetics
from app.workflows.structures2d import render as render_structures2d

st.set_page_config(
    page_title="ETNA — SiC TCAD Simulator",
    page_icon=":material/memory:",
    layout="wide",
    initial_sidebar_state="expanded",
)

# Runs on EVERY page (called before pg.run()) — writes st.session_state["device_config"]
# so the config survives navigation (UI-02 "on any page", UI-07 persistence).
render_device_sidebar()

# Keep this list easy to append to.
# Explicit url_path= is required: every page module exposes a function named
# `render`, so Streamlit's filename/callable-name URL-pathname inference would
# otherwise collide across all 8 pages.
pages = [
    st.Page(
        render_home, title="Home", icon=":material/home:", url_path="home", default=True
    ),
    st.Page(
        render_figures,
        title="Simulate → Figures",
        icon=":material/insights:",
        url_path="figures",
    ),
    st.Page(
        render_run_all,
        title="Run All",
        icon=":material/play_circle:",
        url_path="run-all",
    ),
    st.Page(
        render_cv, title="C-V Analysis", icon=":material/show_chart:", url_path="cv"
    ),
    st.Page(
        render_cce,
        title="Charge Collection (CCE)",
        icon=":material/bolt:",
        url_path="cce",
    ),
    st.Page(
        render_field_map, title="Field Map", icon=":material/map:", url_path="field-map"
    ),
    st.Page(
        render_radiation_damage,
        title="Radiation Damage",
        icon=":material/warning:",
        url_path="radiation-damage",
    ),
    st.Page(render_flash, title="FLASH", icon=":material/flare:", url_path="flash"),
    st.Page(
        render_dark_current,
        title="Dark Current",
        icon=":material/dark_mode:",
        url_path="dark-current",
    ),
    st.Page(
        render_microdosimetry,
        title="Microdosimetry",
        icon=":material/scatter_plot:",
        url_path="microdosimetry",
    ),
    st.Page(
        render_batch_sweep,
        title="Batch Sweep",
        icon=":material/stacked_line_chart:",
        url_path="batch-sweep",
    ),
    st.Page(
        render_export, title="Export", icon=":material/download:", url_path="export"
    ),
    st.Page(
        render_measurements,
        title="Measurements",
        icon=":material/lab_profile:",
        url_path="measurements",
    ),
    # opt-in model library pages (app/components/pubfig.py helpers)
    st.Page(
        render_breakdown,
        title="Breakdown & Avalanche",
        icon=":material/electric_bolt:",
        url_path="breakdown",
    ),
    st.Page(
        render_mc_deposition,
        title="Monte Carlo Deposition",
        icon=":material/grain:",
        url_path="mc-deposition",
    ),
    st.Page(
        render_track,
        title="Track Engine",
        icon=":material/timeline:",
        url_path="track",
    ),
    st.Page(
        render_trap_kinetics,
        title="Trap Kinetics & Calibration",
        icon=":material/tune:",
        url_path="trap-kinetics",
    ),
    st.Page(
        render_structures2d,
        title="2D Structures (fv2d)",
        icon=":material/grid_on:",
        url_path="structures-2d",
    ),
]

pg = st.navigation(pages)
pg.run()
