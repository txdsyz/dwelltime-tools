#%%
import streamlit as st
import numpy as np
from scipy.stats import norm

#st.set_page_config(page_title="CM Three-State Markov — Simulation Analysis", layout="centered")

st.title("CM Three-State Markov Process: Simulation")
st.caption("Monte Carlo simulation of M traces terminated by photobleaching; the dwells of all traces are pooled.")
st.caption("simulation-based")
st.divider()


def hmmgenerate(L, TRANS, EMIS, rng):
    L = int(L)
    trc = np.cumsum(TRANS, axis=1)
    emc = np.cumsum(EMIS, axis=1)
    states = np.zeros(L, dtype=np.int64)
    seq = np.zeros(L, dtype=np.int64)
    r1 = rng.random(L)
    r2 = rng.random(L)
    cur = 0                                   # starts in state 1
    for i in range(L):
        st = int(np.searchsorted(trc[cur], r1[i], side='right'))
        if st >= trc.shape[1]:
            st = trc.shape[1] - 1
        em = int(np.searchsorted(emc[st], r2[i], side='right'))
        if em >= emc.shape[1]:
            em = emc.shape[1] - 1
        states[i] = st + 1
        seq[i] = em + 1
        cur = st
    return seq, states


def _forward_backward(seq0, tr, e):
    numStates = tr.shape[0]
    L = len(seq0)
    fs = np.zeros((numStates, L + 1))
    fs[0, 0] = 1.0                             # assume we start in state 1
    s = np.ones(L + 1)
    for t in range(1, L + 1):
        fs[:, t] = e[:, seq0[t - 1]] * (fs[:, t - 1] @ tr)
        s[t] = fs[:, t].sum()
        if s[t] > 0:
            fs[:, t] /= s[t]
    bs = np.ones((numStates, L + 1))
    for t in range(L - 1, -1, -1):
        if s[t + 1] > 0:
            bs[:, t] = (tr @ (bs[:, t + 1] * e[:, seq0[t]])) / s[t + 1]
    return fs, bs, s


def hmmtrain(seq, guessTR, guessE, maxiter=500, tol=1e-6):
    seq0 = np.asarray(seq, dtype=np.int64) - 1
    tr = np.array(guessTR, dtype=float)
    e = np.array(guessE, dtype=float)
    numStates, numEmissions = e.shape
    L = len(seq0)
    loglik = 1.0
    for _ in range(int(maxiter)):
        oldLL, oldTR, oldE = loglik, tr.copy(), e.copy()
        fs, bs, s = _forward_backward(seq0, tr, e)
        loglik = np.sum(np.log(s[1:][s[1:] > 0]))

        # expected transition counts
        pseudoTR = np.zeros_like(tr)
        for t in range(L - 1):
            pseudoTR += (fs[:, t + 1][:, None] * tr
                         * (e[:, seq0[t + 1]] * bs[:, t + 2])[None, :]) / s[t + 2]
        # expected emission counts
        gamma = fs[:, 1:] * bs[:, 1:]
        pseudoE = np.zeros_like(e)
        for k in range(numEmissions):
            pos = (seq0 == k)
            if pos.any():
                pseudoE[:, k] = gamma[:, pos].sum(axis=1)

        rs = pseudoTR.sum(axis=1); rs[rs == 0] = 1.0
        tr = pseudoTR / rs[:, None]
        rs = pseudoE.sum(axis=1); rs[rs == 0] = 1.0
        e = pseudoE / rs[:, None]

        if (abs(loglik - oldLL) / (1 + abs(oldLL)) < tol
                and np.abs(tr - oldTR).max() / numStates < tol
                and np.abs(e - oldE).max() / numEmissions < tol):
            break
    return tr, e


def hmmviterbi(seq, tr, e):
    seq0 = np.asarray(seq, dtype=np.int64) - 1
    numStates = tr.shape[0]
    L = len(seq0)
    if L == 0:
        return np.zeros(0, dtype=np.int64)
    with np.errstate(divide='ignore'):
        logTR = np.log(tr)
        logE = np.log(e)
    pTR = np.zeros((numStates, L), dtype=np.int64)
    v = np.full(numStates, -np.inf)
    v[0] = 0.0                                 # start in state 1
    for t in range(L):
        cand = v[:, None] + logTR              # (from, to)
        best = np.argmax(cand, axis=0)
        pTR[:, t] = best
        v = logE[:, seq0[t]] + cand[best, np.arange(numStates)]
    path = np.zeros(L, dtype=np.int64)
    path[L - 1] = int(np.argmax(v))
    for t in range(L - 2, -1, -1):
        path[t] = pTR[path[t + 1], t + 1]
    return path + 1



# 3-State Simulation Core
def calcStats(Tau_data, tau_true, z_alpha):
    if Tau_data.size == 0:
        return np.nan, np.nan, np.nan, np.nan
    tau_mean = np.mean(Tau_data)
    std_val = np.std(Tau_data, ddof=1) if Tau_data.size > 1 else 0.0
    bias = tau_mean - tau_true
    Restd = z_alpha * std_val / tau_true * 100
    Rebi = bias / tau_true * 100
    return bias, std_val, Rebi, Restd


def ifempty(val, default):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return default
    return val


def run3StateSim(tau_a0, tau_b0, tau_c0, L, M_tr, f0, n_sim, rng, minPts=20, progress=None):
    """Multi-trace CM simulation (as Three_state_CM_30k_srv.m).

    Each data set has M_tr traces whose lengths are exponentially distributed
    with mean L (s, photobleaching). Per trace: sample, decode (hmmtrain +
    hmmviterbi), drop the first (truncated) dwell and the last (unfinished)
    segment. Dwells of all traces are pooled: one mean per simulation.
    Traces shorter than minPts samples are skipped.
    """
    from scipy.linalg import expm

    alpha = 0.05
    z_alpha = -norm.ppf(alpha / 2)
    dt = 1e-1
    sigma0 = 0
    dtt = 1 / f0
    Ra = int(np.fix(dtt / dt))

    sta_num = 10
    sta_level = (np.arange(1, sta_num + 1)) * ((2 - 0) / sta_num)
    pro = 0.5      # symmetric exit split

    a0 = 1 / tau_a0; a1 = a0 * pro
    b0 = 1 / tau_b0; b1 = b0 * pro
    c0 = 1 / tau_c0; c1 = c0 * pro

    Q = np.array([[-a0, a1, a0 - a1],
                  [b1, -b0, b0 - b1],
                  [c1, c0 - c1, -c0]])
    TRANS = expm(Q * dt)
    EMIS = np.eye(3)

    A_GUESS = np.full((3, 3), 1 / 3)
    B_GUESS = np.array([[1, 0, 0], [1, 0, 0], [1, 0, 0],
                        [0, 1, 0], [0, 1, 0], [0, 1, 0], [0, 1, 0],
                        [0, 0, 1], [0, 0, 1], [0, 0, 1]], dtype=float).T

    Tau_a = np.full(n_sim, np.nan); Tau_b = np.full(n_sim, np.nan); Tau_c = np.full(n_sim, np.nan)
    cnt = np.zeros((n_sim, 3))

    for k in range(n_sim):
        if progress is not None:
            progress(k, n_sim)
        Ea, Eb, Ec = [], [], []
        for _tr in range(M_tr):
            Lon = rng.exponential(L)                    # photobleaching-limited length (s)
            N = int(round(Lon / dt))
            NN = N // Ra
            if NN < minPts:
                continue
            _, states = hmmgenerate(N, TRANS, EMIS, rng)
            states = np.concatenate([states[1:], [states[-1]]])
            RawI = states - 1 + (rng.normal(0, sigma0, N) if sigma0 > 0 else 0)
            Sa_RawI = RawI[np.arange(NN) * Ra]
            seq = np.argmin(np.abs(Sa_RawI[:, None] - sta_level[None, :]), axis=1) + 1

            A_EST, B_EST = hmmtrain(seq, A_GUESS, B_GUESS)
            STATES = hmmviterbi(seq, A_EST, B_EST) - 1   # 0 = A, 1 = B, 2 = C

            sw = np.nonzero(np.diff(STATES) != 0)[0] + 1
            swpt = np.concatenate([[0], sw])
            if swpt.size < 3:                           # <= 1 complete dwell
                continue
            stmark = STATES[sw]
            Events = np.diff(swpt) * dtt
            Events = Events[1:]                         # first dwell truncated by trace start
            stmark = stmark[:-1]                        # last segment unfinished
            Ea.append(Events[stmark == 0]); Eb.append(Events[stmark == 1]); Ec.append(Events[stmark == 2])

        for j, (E, arr) in enumerate(((Ea, Tau_a), (Eb, Tau_b), (Ec, Tau_c))):
            x = np.concatenate(E) if E else np.array([])
            cnt[k, j] = x.size
            if x.size:
                arr[k] = np.mean(x)

    Na, Nb, Nc = cnt.mean(axis=0)
    Tau_a = Tau_a[np.isfinite(Tau_a)]; Tau_b = Tau_b[np.isfinite(Tau_b)]; Tau_c = Tau_c[np.isfinite(Tau_c)]

    biasa, stda, Rebia, Restda = calcStats(Tau_a, tau_a0, z_alpha)
    biasb, stdb, Rebib, Restdb = calcStats(Tau_b, tau_b0, z_alpha)
    biasc, stdc, Rebic, Restdc = calcStats(Tau_c, tau_c0, z_alpha)

    Restd_total = np.nansum([Restda, Restdb, Restdc])
    Rebi_total = np.nansum([abs(Rebia), abs(Rebib), abs(Rebic)])

    return (Rebi_total, Restd_total, biasa, biasb, biasc,
            stda, stdb, stdc, Na, Nb, Nc)



# UI

col1, col2 = st.columns(2)
with col1:
    tau_a0 = st.number_input(r"$\tau_a$ (s)", min_value=1e-9, value=10.0, format="%.4f")
    tau_c0 = st.number_input(r"$\tau_c$ (s)", min_value=1e-9, value=2.0, format="%.4f")
    L = st.number_input("Mean trace length L (s)", min_value=1e-9, value=500.0, format="%.4f",
                        help="Trace lengths are exponentially distributed (photobleaching).")
    n_sim = st.number_input("Number of simulations", min_value=2, value=10, step=5,
                            help="Independent repetitions of the whole data set; "
                                 "bias and uncertainty are computed over these repetitions.")
with col2:
    tau_b0 = st.number_input(r"$\tau_b$ (s)", min_value=1e-9, value=5.0, format="%.4f")
    f0 = st.number_input(r"Sampling frequency $f_0$ (Hz)", min_value=1e-9, value=1.0, format="%.4f")

st.write("")
st.markdown("**Experiment scale — choose ONE input:**")
mode = st.radio(
    "input mode",
    ["Number of traces M", "Dwell count"],
    horizontal=True,
    label_visibility="collapsed",
)

tau_sum = tau_a0 + tau_b0 + tau_c0

if mode == "Number of traces M":
    M_tr = int(st.number_input("Number of traces M", min_value=1, value=10, step=1,
                               help="Traces per data set; the dwells of all traces are pooled."))
else:
    count_in = st.number_input("Expected dwell average count (all traces together)", min_value=1e-9,
                               value=10 * 500.0 / tau_sum, format="%.4f")
    M_tr = max(1, int(round(count_in * tau_sum / L)))
    st.caption(f"Expected (true) number of dwells per state summed over all traces "
               f"(same for A, B and C because p = 0.5). This corresponds to M = {M_tr} traces. "
               "The counts reported below are the dwells actually recovered, which are fewer.")

st.write("")
if st.button("▶  Calculate", type="primary", use_container_width=True):
    try:
        bar = st.progress(0.0, text="Running...")

        def _prog(k, tot):
            bar.progress(k / tot, text=f"simulation {k + 1} / {tot}")

        rng = np.random.default_rng()
        (Rebias, Rerr, BiasA, BiasB, BiasC,
         StdA, StdB, StdC, Na, Nb, Nc) = run3StateSim(
            tau_a0, tau_b0, tau_c0, L, M_tr, f0, int(n_sim), rng, progress=_prog)
        bar.empty()

        st.divider()
        m1, m2 = st.columns(2)
        m1.metric("Accuracy: relative bias $b_r$", f"{Rebias:.4f} %")
        m2.metric("Precision: relative uncertainty $\\sigma_r$", f"{Rerr:.4f} %")

        st.divider()
        c1, c2, c3 = st.columns(3)
        for col, lab, bias, sd in ((c1, r"$\tau_a$", BiasA, StdA),
                                   (c2, r"$\tau_b$", BiasB, StdB),
                                   (c3, r"$\tau_c$", BiasC, StdC)):
            with col:
                st.markdown(lab)
                st.write(f"Bias (s): `{bias:.6e}`")
                st.write(f"Standard deviation (s): `{sd:.6e}`")

        st.divider()
        st.write(f"Dwell A average count : `{Na:.1f}`")
        st.write(f"Dwell B average count : `{Nb:.1f}`")
        st.write(f"Dwell C average count : `{Nc:.1f}`")

    except Exception as ex:
        st.error(f"Error: {ex}")
