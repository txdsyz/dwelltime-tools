import os, sys
import streamlit as st

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from models.dm_kernel import computeDM, dwell_counts_per_window

#st.set_page_config(page_title="DM Two-State Markov — Uncertainty Analysis", layout="centered")

st.title("DM Two-State Markov Process: Analytical Model")
st.caption("DyeCycling Mode: in each trace, bright windows of mean length T_on alternate with "
           "dark periods of mean length T_off (both exponentially distributed). Dwells interrupted "
           "by a dark period are discarded; the dwells of all M traces are pooled.")
st.divider()


def Npts_from_countA(countA, tau_a, tau_b, T_on, T_off, f0):
    """Total sampling points (dark included) giving the requested mean number of complete A dwells."""
    Na, _ = dwell_counts_per_window(tau_a, tau_b, T_on)
    M = countA / Na
    return M * (T_on + T_off) * f0


#  UI
col1, col2 = st.columns(2)
with col1:
    tau_a = st.number_input(r"$\tau_a$ (s)", min_value=1e-9, value=1.0, format="%.4f")
    T_on_pts = st.number_input(r"$T_{on}$ (sampling points)", min_value=1e-9, value=500.0, format="%.2f",
                               help="Mean length of a bright window, in sampling points.")
    f0 = st.number_input(r"Sampling frequency $f_0$ (Hz)", min_value=1e-9, value=10.0, format="%.4f")
with col2:
    tau_b = st.number_input(r"$\tau_b$ (s)", min_value=1e-9, value=2.0, format="%.4f")
    T_off_pts = st.number_input(r"$T_{off}$ (sampling points)", min_value=1e-9, value=5.0, format="%.2f",
                                help="Mean length of a dark period, in sampling points.")

T_on, T_off = T_on_pts / f0, T_off_pts / f0
st.caption(f"$T_{{on}}$ = {T_on:.4g} s,  $T_{{off}}$ = {T_off:.4g} s at $f_0$ = {f0:g} Hz")

st.write("")
st.markdown("**Experiment scale — choose ONE input:**")
mode = st.radio(
    "input mode",
    ["Number of traces M", "Dwell A average count"],
    horizontal=True,
    label_visibility="collapsed",
)

if mode == "Number of traces M":
    c3, c4 = st.columns(2)
    with c3:
        M_tr = st.number_input("Number of traces M", min_value=1, value=10, step=1,
                               help="Traces per data set; the dwells of all traces are pooled.")
    with c4:
        N_tr = st.number_input("Points per trace (dark periods included)", min_value=1,
                               value=3000, step=500)
    N_pts = float(M_tr) * float(N_tr)
else:
    countA = st.number_input("Dwell A average count (all traces together)", min_value=1e-9,
                             value=2180.0, format="%.4f")
    N_pts = None

st.write("")
if st.button("▶  Calculate", type="primary", use_container_width=True):
    try:
        if N_pts is None:
            N_pts_use = Npts_from_countA(countA, tau_a, tau_b, T_on, T_off, f0)
        else:
            N_pts_use = N_pts

        Rebias, Rerr, Bias_a, Bias_b, Std_a, Std_b, M, Na, Nb = \
            computeDM(tau_a, tau_b, T_on, T_off, f0, N_pts_use)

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
        st.write(f"Dwell A average count: `{Na * M:.1f}`")
        st.write(f"Dwell B average count: `{Nb * M:.1f}`")
        st.caption(f"Total sampling points (all traces) = {N_pts_use:,.0f}   |   bright windows ≈ {M:,.1f}")

    except Exception as e:
        st.error(f"Error: {e}")
