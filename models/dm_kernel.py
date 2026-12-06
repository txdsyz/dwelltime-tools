"""Analytical DyeCycling-mode (DM) error kernel shared by the CM and DM model pages.

Python port of ``computeDM_PB`` (MATLAB, used for the figures of the paper).
Compared with the original DM_GUI kernel it contains two fixes:

* the window-length integration grid scales with T_on
  (``T_on * logspace(-4, log10(20), Step+1)``) instead of a fixed 0.01-1000 s grid;
* the truncated grid is normalised by ``sum(Ifactor)``.

The multi-trace Continuous Mode (CM) is the special case
T_on = L/f0 (mean trace length), T_off = 0, N_pts = N_traces * L:
traces of exponentially distributed length (photobleaching), dwells pooled.

All times are in seconds; N_pts is the total number of sampling points
(dark time included).
"""
import numpy as np
from scipy.special import expi
from scipy.stats import norm


def expint(x):
    x = np.asarray(x, dtype=float)
    return -expi(-x)


def Porb1(tau, delta_t):
    return 1 + tau / delta_t * (np.exp(-delta_t / tau) - 1)


def Phit(tau, delta_t):
    return tau / delta_t * (1 - np.exp(-delta_t / tau))


def missN(tau, delta_t, cover=0.9):
    y = int(np.log(1 - cover) / np.log(1 + tau / delta_t * (np.exp(-delta_t / tau) - 1))) - 1
    return 0 if y < 0 else y


def bM(tau, delta_t):
    tau = np.asarray(tau, dtype=float)
    A = np.exp(-delta_t / tau)
    return delta_t * (A + 1) / (1 - A) - 2 * tau


def VarM(tau, delta_t):
    tau = np.asarray(tau, dtype=float)
    A = np.exp(-delta_t / tau)
    return delta_t**2 * A / (6 * tau / delta_t * (1 - A))


def _I1a(tau, T):
    I1a = (2 * T / tau * np.exp(T / tau) * (expint(T / tau) - expint(2 * T / tau)) +
           np.exp(-T / tau) - 1)
    I1a[~np.isfinite(I1a)] = 1.0
    return I1a


def bT(tau, T):
    tau, T = np.broadcast_arrays(np.asarray(tau, dtype=float), np.asarray(T, dtype=float))
    tau = tau.copy(); T = T.copy()
    with np.errstate(all='ignore'):
        y = (2 * T**2 / tau * np.exp(T / tau) * (expint(2 * T / tau) - expint(T / tau)) +
             (T - tau) * (2 - np.exp(-T / tau)) + tau)
        bad = ~np.isfinite(y)
        if np.any(bad):
            tb, Tb = tau[bad], T[bad]
            y[bad] = np.exp(-Tb / tb) * (tb / 2 + tb**2 / (2 * Tb)) - 4 * tb**2 / Tb + tb   # bT fix: + t_bad
        y = y / _I1a(tau, T) - tau
    return y


def VarT(tau, T):
    tau, T = np.broadcast_arrays(np.asarray(tau, dtype=float), np.asarray(T, dtype=float))
    tau = tau.copy(); T = T.copy()
    with np.errstate(all='ignore'):
        y = ((-2 * T**2 / tau * np.exp(T / tau) * (expint(2 * T / tau) - expint(T / tau)) * (T + 2 * tau) +
              (np.exp(-T / tau) - 1) * (T**2 + 2 * T * tau) - T**2 + tau**2) -
             (2 * T**2 / tau * np.exp(T / tau) * (expint(2 * T / tau) - expint(T / tau)) +
              (T - tau) * (2 - np.exp(-T / tau)))**2)
        bad = ~np.isfinite(y)
        if np.any(bad):
            y[bad] = tau[bad]**2
        y = y / _I1a(tau, T)
    return y


def _TA_TB(tau_a, tau_b, T):
    A = tau_a / (tau_a + tau_b)
    B = tau_b / (tau_a + tau_b)
    E = np.exp(-T * (tau_a + tau_b) / (tau_a * tau_b))
    P1 = A * (A + B * E);  P2 = A * (B - B * E)
    P3 = B * (A - A * E);  P4 = B * (B + A * E)
    TA = (2 * P1 + 1.5 * P2 + 1.5 * P3 + P4) * (tau_a + tau_b)
    TB = (2 * P4 + 1.5 * P2 + 1.5 * P3 + P1) * (tau_a + tau_b)
    return TA, TB


def dwell_counts_per_window(tau_a, tau_b, T_on, T=np.inf):
    """Mean number of A and B dwells per bright window (Na, Nb)."""
    TA, TB = _TA_TB(tau_a, tau_b, T)
    Na = (TA + T_on) / (tau_a + tau_b) * np.exp(-TA / T_on)
    Nb = (TB + T_on) / (tau_a + tau_b) * np.exp(-TB / T_on)
    return Na, Nb


def computeDM(tau_a, tau_b, T_on, T_off, f0, N_pts):
    """Return Rebias_total, Rerr_total, Bias_a, Bias_b, Std_a, Std_b, M, Na, Nb.

    Rebias_total = |b_a|/tau_a + |b_b|/tau_b  (%, relative bias b_r)
    Rerr_total   = z*(std_a/tau_a + std_b/tau_b) (%, relative uncertainty sigma_r, 95 %)
    M = number of bright windows (or traces).
    """
    z_alpha = -norm.ppf(0.05 / 2)
    delta_t = 1.0 / f0
    T = N_pts / f0
    cover = 0.9

    M = max(1.0, T / (T_on + T_off))
    Step = 500

    TA, TB = _TA_TB(tau_a, tau_b, T)

    # grid scales with T_on and is normalised below
    x_edges = T_on * np.logspace(-4, np.log10(20), Step + 1)
    x = x_edges[:Step]; dx = np.diff(x_edges)

    Na = (TA + T_on) / (tau_a + tau_b) * np.exp(-TA / T_on)
    Nb = (TB + T_on) / (tau_a + tau_b) * np.exp(-TB / T_on)
    Ifactor = np.exp(-x / T_on) / T_on * dx
    I0 = np.sum(Ifactor)

    def side(tau_x, tau_other, Nx):
        MissN = missN(tau_other, delta_t, cover)
        phit = Phit(tau_other, delta_t)

        Bias = phit * (bM(tau_x, delta_t) + bT(tau_x, x))
        MSE = phit * (VarM(tau_x, delta_t) + VarT(tau_x, x) + (bM(tau_x, delta_t) + bT(tau_x, x))**2)

        if MissN > 0:
            k_vec = np.arange(1, MissN + 1).reshape(-1, 1)
            tau_k = (k_vec + 1) * tau_x
            TAU_mat, X_mat = np.meshgrid(tau_k.ravel(), x, indexing='ij')
            PORB_mat = np.tile(Porb1(tau_other, delta_t)**k_vec, (1, Step))
            BM_mat = np.tile(bM(tau_k, delta_t), (1, Step))
            K_mat = np.tile(k_vec, (1, Step))
            BT_mat = bT(TAU_mat, X_mat)
            VT_mat = VarT(TAU_mat, X_mat)
            bias_n = PORB_mat * phit * (BM_mat + BT_mat + K_mat * tau_x)
            MSE_n = PORB_mat * phit * (VarM(TAU_mat, delta_t) + VT_mat + (BM_mat + BT_mat)**2 +
                                       2 * K_mat * tau_x * (BM_mat + BT_mat) + (K_mat * tau_x)**2)
            Bias = Bias + np.sum(bias_n, axis=0)
            MSE = MSE + np.sum(MSE_n, axis=0)

        if MissN != 0:
            tau_last = (MissN + 2) * tau_x
            PORB_last = Porb1(tau_other, delta_t)**(MissN + 1)
            BM_last = bM(tau_last, delta_t)
            bt_last = bT(tau_last, x)
            Bias = Bias + PORB_last * (BM_last + bt_last + (MissN + 1) * tau_x)
            MSE = MSE + PORB_last * (VarM(tau_last, delta_t) + VarT(tau_last, x) + (BM_last + bt_last)**2 +
                                     2 * (MissN + 1) * tau_x * (BM_last + bt_last) + ((MissN + 1) * tau_x)**2)

        temp1 = (MSE - Bias**2) / Nx
        IVT = np.sum(temp1 * Ifactor) / I0
        IBT = np.sum(Bias * Ifactor) / I0
        return IVT, IBT

    IVTa, IBTa = side(tau_a, tau_b, Na)
    IVTb, IBTb = side(tau_b, tau_a, Nb)

    Bias_a, Bias_b = IBTa, IBTb
    Std_a = np.sqrt(max(0.0, IVTa / M))
    Std_b = np.sqrt(max(0.0, IVTb / M))

    Rerr_total = z_alpha * Std_a / tau_a * 100 + z_alpha * Std_b / tau_b * 100
    Rebias_total = abs(Bias_a) / tau_a * 100 + abs(Bias_b) / tau_b * 100
    return Rebias_total, Rerr_total, Bias_a, Bias_b, Std_a, Std_b, M, Na, Nb
