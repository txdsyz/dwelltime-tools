import os, sys
import streamlit as st

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from models.cm_multitrace import computeCM_multitrace, traces_for_count

#st.set_page_config(page_title="CM Two-State Markov — Analytical Model", layout="centered")

st.title("CM Two-State Markov Process: Analytical Model")
st.caption("Continuous Mode: each molecule is observed without interruption until the dye "
           "photobleaches. The data set consists of M traces whose lengths are exponentially "
           "distributed (mean L); in each trace the first and last dwells are discarded and "
           "the dwells of all traces are pooled.")
st.divider()

col1, col2 = st.columns(2)
with col1:
    tau_a = st.number_input(r"$\tau_a$ (s)", min_value=1e-9, value=1.0, format="%.4f")
    f0 = st.number_input(r"Sampling frequency $f_0$ (Hz)", min_value=1e-9, value=10.0, format="%.4f")
with col2:
    tau_b = st.number_input(r"$\tau_b$ (s)", min_value=1e-9, value=2.0, format="%.4f")
    L_pts = st.number_input("Mean trace length L (sampling points)", min_value=1.0, value=500.0,
                            format="%.1f", help="Mean number of points per trace before photobleaching.")

st.caption(f"L = {L_pts / f0:.4g} s at $f_0$ = {f0:g} Hz")

st.write("")
st.markdown("**Experiment scale — choose ONE input:**")
mode = st.radio(
    "input mode",
    ["Number of traces M", "Dwell A average count"],
    horizontal=True,
    label_visibility="collapsed",
)

if mode == "Number of traces M":
    M_tr = float(st.number_input("Number of traces M", min_value=1, value=100, step=10,
                                 help="Traces per data set; the dwells of all traces are pooled."))
else:
    countA = st.number_input("Dwell A average count (all traces together)", min_value=1e-9,
                             value=1000.0, format="%.4f")
    M_tr = None

st.write("")
if st.button("▶  Calculate", type="primary", use_container_width=True):
    try:
        if M_tr is None:
            M_tr = traces_for_count(countA, tau_a, tau_b, f0, L_pts)

        Rebias, Rerr, Bias_a, Bias_b, Std_a, Std_b, nA, nB = \
            computeCM_multitrace(tau_a, tau_b, f0, L_pts, M_tr)

        st.divider()
        m1, m2 = st.columns(2)
        m1.metric("Accuracy: relative bias $b_r$", f"{Rebias:.4f} %",
                  help="|bias(τa)|/τa + |bias(τb)|/τb")
        m2.metric("Precision: relative uncertainty $\\sigma_r$", f"{Rerr:.4f} %",
                  help="1.96·(SD(τa)/τa + SD(τb)/τb), half-width of the 95 % confidence interval")

        st.divider()
        c1, c2 = st.columns(2)
        with c1:
            st.markdown(r"$\tau_a$")
            st.write(f"Bias (s): `{Bias_a:.4e}`")
            st.write(f"Standard deviation (s): `{Std_a:.4e}`")
        with c2:
            st.markdown(r"$\tau_b$")
            st.write(f"Bias (s): `{Bias_b:.4e}`")
            st.write(f"Standard deviation (s): `{Std_b:.4e}`")

        st.divider()
        st.write(f"Dwell A average count: `{nA:.1f}`")
        st.write(f"Dwell B average count: `{nB:.1f}`")
        st.caption(f"Number of traces M = {M_tr:,.1f}   |   total sampling points = {M_tr * L_pts:,.0f}")
    except Exception as e:
        st.error(f"Error: {e}")
