"""Simultaneous intervals in Online Appendix B.5."""

from itertools import product
from math import log

import numpy as np
from bounds import comparable
from scipy.optimize import brentq
from scipy.special import rel_entr
from scipy.stats import beta, binom, hypergeom


def binomial_intervals(s, n):
    tail = 0.05 / (2 * len(n))
    lo = np.where(s == 0, 0, beta.ppf(tail, s, n - s + 1))
    hi = np.where(s == n, 1, beta.ppf(1 - tail, s + 1, n - s))
    return lo, hi


def enlargement(counts):
    """Total variation between arm and roster weights. Last axes are blocks, arms."""
    by_arm = counts / counts.sum(axis=-2, keepdims=True)
    overall = counts.sum(axis=-1, keepdims=True) / counts.sum(axis=(-2, -1), keepdims=True)
    return 0.5 * np.abs(by_arm - overall).sum(axis=-2)


def australia_weights(n, prior, low):
    # A single free count (low income and prior giver) determines each 2 x 2 table.
    choices = [range(max(0, a + b - size), min(a, b) + 1) for a, b, size in zip(prior, low, n)]
    both = np.array(list(product(*choices)))
    blocks = np.stack([both, low - both, prior - both, n - low - prior + both], axis=1)
    return enlargement(blocks).max(axis=0)


def assignment_intervals(s, n, unknown, tv):
    tail = 0.05 / (2 * len(n))

    def limit(x, size, boundary):
        rate = x / size
        if rate == boundary:
            return rate

        def residual(p):
            divergence = rel_entr(rate, p) + rel_entr(1 - rate, 1 - p)
            return size * divergence - log(1 / tail)

        return brentq(residual, min(boundary, rate), max(boundary, rate))

    low = np.array([limit(x, size, 0) for x, size in zip(s, n)])
    high = np.array([limit(x, size, 1) for x, size in zip(s + unknown, n)])
    return np.maximum(low - tv, s / n.sum()), np.minimum(
        high + tv, 1 - (n - s - unknown) / n.sum()
    )


def canada_intervals(s, n, missing):
    tail = 0.05 / (2 * len(n))
    total = n.sum()
    counts = np.arange(total + 1)
    intervals = []
    for x, size, r in zip(s, n, missing):
        valid = (hypergeom.sf(x - 1, total, counts, size) >= tail) & (
            hypergeom.cdf(x + r, total, counts, size) >= tail
        )
        endpoints = counts[valid][[0, -1]]
        intervals.append(endpoints / total)
    return np.array(intervals).T


def scotland_sign_test(grid, s, n, missing):
    """Worst one-sided paired sign test for every ordered comparison."""
    assert np.all(n == n[0])
    p_values = []
    for i, j in zip(*np.where(comparable(grid))):
        # Lower-arm failures and higher-arm successes maximize the p-value
        # among completions for each fixed pairing.
        a, b = s[i], s[j] + missing[j]
        both = np.arange(max(0, a + b - n[i]), min(a, b) + 1)
        plus, minus = a - both, b - both
        p_values.append(binom.sf(plus - 1, plus + minus, 0.5).max())
    return len(p_values), min(1.0, len(p_values) * min(p_values))


def cluster_intervals(rates, reports, k, sum_squared):
    tail = 0.05 / (2 * len(k))
    radius = np.sqrt(0.5 * k * log(1 / tail) * sum_squared) / reports
    return np.maximum(0.0, rates - radius), np.minimum(1.0, rates + radius)
