from __future__ import annotations

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent / "src"))

import streamlit as st
from flowlab import CavityConfig, simulate
from flowlab.plotting import make_summary_figure

st.set_page_config(page_title="FlowLab CFD", page_icon="🌊", layout="wide")
st.title("FlowLab | 2D Lid-Driven Cavity")
st.caption("An educational finite-difference experiment for incompressible flow.")

with st.sidebar:
    st.header("Simulation settings")
    n = st.select_slider("Grid points per direction", options=[21, 31, 41, 51, 61], value=31)
    reynolds = st.select_slider("Reynolds number", options=[25, 50, 100, 150, 200], value=100)
    steps = st.slider("Time steps", min_value=100, max_value=3000, value=1000, step=100)
    pressure_iterations = st.slider("Pressure iterations per step", 20, 150, 80, 10)
    run = st.button("Run simulation", type="primary")

st.markdown("""
The top boundary moves to the right. The remaining walls are stationary.
The resulting circulation is a standard introductory CFD test case.
""")

if run:
    with st.spinner("Running the numerical solver..."):
        cfg = CavityConfig(n=n, reynolds=float(reynolds),
                           pressure_iterations=pressure_iterations)
        state = simulate(cfg, steps=steps)
        fig = make_summary_figure(state)

    a, b, c = st.columns(3)
    a.metric("Simulated time", f"{state.time:.4f}")
    b.metric("Last Δt", f"{state.dt_last:.2e}")
    c.metric("Divergence RMS", f"{state.divergence_l2:.2e}")
    st.pyplot(fig, use_container_width=True)
    st.info("Interpret results cautiously: this is an educational baseline, not a validated engineering solver.")
else:
    st.info("Choose settings in the sidebar and click **Run simulation**.")
