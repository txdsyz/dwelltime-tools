"""Analytical error model, Continuous Mode, multiple traces.

A real experiment records many molecules: M traces whose lengths are
exponentially distributed with mean L sampling points (photobleaching).
In every trace the first and last (truncated) dwells are discarded; the
dwells of all traces are pooled. Bias and variance are averaged over the
trace-length distribution.

    from models.cm_multitrace import computeCM_multitrace
    b_r, sigma_r, bias_a, bias_b, sd_a, sd_b, n_a, n_b = computeCM_multitrace(
        tau_a, tau_b, f0, L_pts, M_traces)

tau in seconds, f0 in Hz, L_pts in sampling points.
"""
from .dm_kernel import computeDM, dwell_counts_per_window


def computeCM_multitrace(tau_a, tau_b, f0, L_pts, M_traces):
    """Return b_r (%), sigma_r (%), bias_a, bias_b, sd_a, sd_b (s), and the mean
    numbers of complete A and B dwells in the whole data set."""
    L = L_pts / f0
    # exponentially distributed trace lengths, no gaps between traces' dwells
    Rb, Re, ba, bb, sa, sb, M, Na, Nb = computeDM(tau_a, tau_b, L, 0.0, f0, M_traces * L_pts)
    return Rb, Re, ba, bb, sa, sb, Na * M, Nb * M


def traces_for_count(count_a, tau_a, tau_b, f0, L_pts):
    """Number of traces needed for a mean of count_a complete A dwells."""
    Na, _ = dwell_counts_per_window(tau_a, tau_b, L_pts / f0)
    return count_a / Na
