# Dwell-time analysis tools

▶ Open the interactive app: https://dwelltime-tools-qcs4x4cth3izy5pu6waqd7.streamlit.app/
&nbsp;·&nbsp; no installation required

Tools for quantifying the accuracy and precision of kinetic rates inferred by
dwell-time analysis of two-state and three-state Markov processes, in
Continuous Mode (CM) and DyeCycling Mode (DM).

- **Accuracy** is reported as the relative bias, b_r = |bias(τ_a)|/τ_a + |bias(τ_b)|/τ_b (%).
- **Precision** is reported as the relative uncertainty, σ_r = 1.96·(SD(τ_a)/τ_a + SD(τ_b)/τ_b) (%),
  the half-width of the 95 % confidence interval.

All tools describe a realistic data set: **M traces** (molecules) are recorded
and the dwells of all traces are pooled.

The hosted app sleeps when idle and takes a moment to wake up; it also has
memory and time limits, so the simulation tools are better run locally.

## Web app

**Analytical models**: closed-form results, instant.

| Page | Data set |
|---|---|
| CM model | M traces observed continuously until photobleaching; trace lengths exponentially distributed with mean L points; the first and last dwell of each trace are discarded |
| DM model | M traces; in each trace bright windows (mean T_on points) alternate with dark periods (mean T_off points); dwells interrupted by a dark period are discarded; the number of points per trace includes the dark periods |

**Simulations**: trajectories are generated, sampled, decoded with
`hmmtrain`/`hmmviterbi`-equivalent routines and cut into dwells. Each
simulation produces one complete data set of M traces; bias and uncertainty
are computed over the chosen number of simulations.

| Page | Data set |
|---|---|
| CM simulation | two-state, M traces terminated by photobleaching |
| DM simulation | two-state, M traces with bright/dark windows |
| CM 3-state simulation | three-state, symmetric branching (p = 0.5), M traces terminated by photobleaching |
| DM 3-state simulation | three-state, symmetric branching (p = 0.5), M traces with bright/dark windows |

## Analytical models as Python functions

The models behind the web pages are plain Python functions in `models/`,
so they can be used in scripts without the web interface.

| File | Model |
|---|---|
| `models/cm_multitrace.py` | **CM, multiple traces** (realistic experiment, used by the web app): M traces of exponentially distributed length (mean L points), dwells pooled. `computeCM_multitrace(tau_a, tau_b, f0, L_pts, M_traces)` |
| `models/cm_single_trace.py` | **CM, single trace**: one uninterrupted trace of fixed length T. `computeMarkov(tau_a, tau_b, f0, T)` |
| `models/dm_kernel.py` | **DM**: bright/dark windows. `computeDM(tau_a, tau_b, T_on, T_off, f0, N_pts)` with T_on, T_off in seconds and N_pts the total number of points of all traces, dark periods included |

Example:

```python
from models.cm_multitrace import computeCM_multitrace
from models.cm_single_trace import computeMarkov
from models.dm_kernel import computeDM

# 100 traces, mean 500 points each, f0 = 10 Hz
b_r, sigma_r, *_ = computeCM_multitrace(1.0, 2.0, 10.0, 500, 100)

# one trace of 1000 s
b_r, sigma_r, *_ = computeMarkov(1.0, 2.0, 10.0, 1000.0)

# DM: T_on = 500 points, T_off = 5 points, 10 traces x 3000 points
f0 = 10.0
b_r, sigma_r, *_ = computeDM(1.0, 2.0, 500 / f0, 5 / f0, f0, 10 * 3000)
```

A single trace is the idealised limit of one very long recording. In a real
experiment every trace ends by photobleaching, so many shorter traces are
pooled; each trace end truncates a dwell, which is what the multi-trace model
accounts for.

## Run locally

```
pip install -r requirements.txt
streamlit run streamlit_app.py
```

Requires Python 3.9 or newer.

## MATLAB versions

The `Matlab_GUI` folder holds the original MATLAB GUIs.

| File | Purpose |
|---|---|
| `CM_GUI.m`, `DM_GUI.m` | analytical models, two-state (`CM_GUI` is the single-trace model) |
| `CM_simulation_GUI.m`, `DM_Simulation_GUI.m` | simulations, two-state |
| `ThreeState_CM_GUI.m`, `ThreeState_DM_GUI.m` | simulations, three-state |

Run a GUI by typing its name in the MATLAB command window, e.g. `DM_GUI`.

## Notes

- The three-state models assume that every state splits its exit rate equally
  between the two other states. This satisfies detailed balance and gives all
  three states the same event rate.
- In DyeCycling Mode, dwells that touch a dark period are discarded. Under this
  rule the length of T_off does not bias the estimate (memoryless property); it
  only lowers the fraction of bright time, T_on/(T_on + T_off).
- In the CM simulations, traces shorter than 20 samples are skipped.
- The simulation pages report the number of dwells actually recovered by the
  decoder, which is smaller than the expected number of true dwells. The
  difference is the missed-event effect these tools are meant to quantify.

## License

MIT
