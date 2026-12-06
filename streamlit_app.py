import streamlit as st

st.set_page_config(page_title="Dwell-time analysis tools", layout="centered")

st.title("Accuracy and precision limits of dwell-time analysis")
st.caption("Two-state and three-state Markov kinetics, "
           "Continuous Mode and DyeCycling Mode")
st.divider()

st.markdown("""
Pick a tool from the sidebar.

Every tool describes a realistic data set of **M traces** (molecules) whose
dwells are pooled, and reports **accuracy** as the relative bias $b_r$ and
**precision** as the relative uncertainty $\\sigma_r$ (half-width of the 95 %
confidence interval).

**Analytical models**: closed-form results, instant.

- *CM model*: traces observed continuously until photobleaching
- *DM model*: alternating bright and dark windows (lengths in sampling points)

**Simulations**: trajectories are generated and re-analysed, so these take
from seconds to minutes. *Number of simulations* is the number of independent
data sets used to compute bias and uncertainty.

- *CM / DM simulation*: two-state
- *CM / DM 3-state simulation*: three-state, symmetric branching (p = 0.5)
""")
