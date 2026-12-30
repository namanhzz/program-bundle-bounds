"""Sharp endpoints and feasibility checks for binary potential outcomes."""

from functools import lru_cache
from itertools import product

import numpy as np
from scipy.optimize import linprog


def solve(cost, **constraints):
    solution = linprog(cost, method="highs", **constraints)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.fun


@lru_cache(None)
def response_types(shape):
    """All binary response vectors in lexicographic arm order on a small grid."""
    grid = np.array(list(product(*(range(k) for k in shape))))
    if len(grid) > 16:
        raise ValueError("Use the compact program on larger designs.")
    tables = (np.arange(2 ** len(grid))[:, None] >> np.arange(len(grid))) & 1
    depends = []
    violates = np.zeros(len(tables), dtype=bool)
    for i in range(len(shape)):
        step = np.eye(len(shape), dtype=int)[i]
        a, b = np.where((grid[:, None] + step == grid[None, :]).all(2))
        depends.append((tables[:, a] != tables[:, b]).any(1))
        violates |= (tables[:, a] > tables[:, b]).any(1)
    interaction = (np.sum(depends, axis=0) >= 2).astype(float)
    return tables, interaction, violates


def endpoints(shape, lo, hi=None, cap=1.0, select=None):
    """Project arm intervals onto the interaction share. Set cap=0 for monotonicity."""
    tables, cost, bad = response_types(tuple(shape))
    if select is not None:
        tables = tables[:, select]
    if cap == 0:
        tables, cost = tables[~bad], cost[~bad]
    lo = np.asarray(lo)
    hi = lo if hi is None else np.asarray(hi)
    if len(lo) != tables.shape[1] or np.any(lo > hi) or not 0 <= cap <= 1:
        raise ValueError("Check the rate intervals, grid and cap.")
    A = np.vstack((tables.T, -tables.T))
    b = np.r_[hi, -lo]
    if 0 < cap < 1:
        A = np.vstack((A, bad))
        b = np.r_[b, cap]
    constraints = {"A_ub": A, "b_ub": b, "A_eq": np.ones((1, len(cost))), "b_eq": [1]}
    return np.array([s * solve(s * cost, **constraints) for s in (1, -1)])


def lower(grid, rates):
    """Maximize the mass on one-coordinate rules, including both constants."""
    rules = np.array(
        [np.array(f)[axis] for axis in grid.T for f in product((0, 1), repeat=int(axis.max()) + 1)]
    ).T
    rules = np.unique(rules, axis=1)
    optimum = solve(
        -np.ones(rules.shape[1]), A_ub=np.vstack((rules, 1 - rules)), b_ub=np.r_[rates, 1 - rates]
    )
    return max(0.0, 1 + optimum)


def upper(grid, rates, shape):
    """Distance to the closest one-coordinate response, capped at one."""
    if len(grid) < np.prod(shape):
        return 1.0  # A missing cell can break any one-coordinate rule.
    distances = []
    for axis in grid.T:
        distances.append(
            sum(min(rates[axis == t].sum(), (1 - rates[axis == t]).sum()) for t in np.unique(axis))
        )
    return min(1.0, *distances)


def comparable(grid):
    return (grid[:, None, :] <= grid[None, :, :]).all(2) & ~np.eye(len(grid), dtype=bool)


def minimum_cap(grid, lo, hi=None):
    """Return the largest forced drop and a pair attaining it."""
    if hi is None:
        hi = lo
    falls = np.where(comparable(grid), lo[:, None] - hi[None, :], -np.inf)
    i, j = np.unravel_index(falls.argmax(), falls.shape)
    return max(0.0, falls[i, j]), i, j


def binary_floor(a, b, c, d):
    """Duarte (2026a, Theorem 4). Fractions retain exact arithmetic."""
    m = (a - b - c + d) / 2
    plus = min(a, 1 - b, 1 - c, d)
    minus = min(1 - a, b, c, 1 - d)
    return m, plus, minus, max(abs(m), 2 * m - plus, -2 * m - minus)
