"""Regenerate the numerical exhibits from aggregate counts and design inputs."""

import csv
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import numpy as np
from bounds import binary_floor, comparable, endpoints, lower, minimum_cap, upper
from inference import (
    assignment_intervals,
    australia_weights,
    binomial_intervals,
    canada_intervals,
    cluster_intervals,
    enlargement,
    scotland_sign_test,
)

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
DATA = ROOT / "data"


def read(name):
    with (DATA / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def columns(rows, keys):
    return np.array([[int(row[k]) for k in keys.split()] for row in rows])


def write(name, header, rows):
    with (OUT / (name + ".csv")).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def percent(arr):
    return np.round(100 * np.asarray(arr), 8).tolist()


def proposition2():
    """Compare nine separate binary bounds with the joint six- and nine-cell programs."""
    data = read("proposition2")
    grid = columns(data, "row column") - 1
    rates = np.array([Fraction(row["success_rate"]) for row in data]).reshape(3, 3)
    contrast = columns(data, "contrast").reshape(3, 3)
    assert not contrast.sum(0).any() and not contrast.sum(1).any()
    subgrids = []
    for (i, j), (k, last) in product(combinations(range(3), 2), repeat=2):
        cells = rates[np.ix_([i, j], [k, last])].ravel()
        m, qp, qm, floor = binary_floor(*cells)
        lp = endpoints((2, 2), cells.astype(float))[0]
        np.testing.assert_allclose(float(floor), lp, atol=1e-10)
        subgrids.append(
            [
                i + 1,
                j + 1,
                k + 1,
                last + 1,
                *map(float, cells),
                float(m),
                float(qp),
                float(qm),
                float(100 * floor),
                round(100 * lp, 8),
            ]
        )
    assert sorted(row[-2] for row in subgrids) == [0] * 3 + [15] * 6
    write(
        "subgrids",
        "row1 row2 col1 col2 p00 p01 p10 p11 m q_plus q_minus theorem4_pct lp_pct",
        subgrids,
    )
    certificate = (rates * contrast).sum() / contrast.clip(min=0).sum()
    assert certificate == Fraction(1, 5)
    joint = []
    for keep in (contrast.ravel() != 0, np.ones(9, dtype=bool)):
        values = rates.ravel()[keep].astype(float)
        lp = endpoints((3, 3), values, select=keep)[0]
        compact = lower(grid[keep], values)
        np.testing.assert_allclose([lp, compact], float(certificate))
        joint.append([keep.sum(), *percent([float(certificate), lp, compact])])
    write("joint", "cells contrast_pct response_lp_pct compact_lp_pct", joint)
    print("Proposition 2: six rectangles at 15%, three at zero. Both joint bounds are 20%.")


def cap_row(name, grid, lo, hi=None):
    value, i, j = minimum_cap(grid, lo, hi)
    codes = ["".join(map(str, x)) for x in grid]
    return [name, round(100 * value, 8), codes[i], codes[j]]


def trials():
    """Table 1, the projections in B.5, and minimum caps in C.3."""
    study_rows, projections, floors, intervals = {}, {}, [], []
    binary_rates = {}
    data = read("trials")
    for name in ("Kenya", "Australia", "Scotland", "Canada"):
        records = [r for r in data if r["study"] == name]
        grid = columns(records, "x1 x2")
        shape = tuple(grid.max(0) + 1)
        assert list(map(tuple, grid)) == list(product(*(range(k) for k in shape)))
        s, observed, n = columns(records, "successes recorded assigned").T
        missing = n - observed
        assert np.all((0 <= s) & (s <= observed) & (observed <= n))
        lo = hi = s / observed
        methods = {}
        if name == "Canada":
            assert missing.sum() == 22
            floors.append(cap_row("Canada recorded", grid, lo))
            lo, hi = s / n, (s + missing) / n
            methods[name] = canada_intervals(s, n, missing)
        else:
            tv = 0.0
            if name == "Kenya":
                counts = columns(read("kenya_fields"), "n00 n01 n10 n11 fields")
                fields = np.repeat(counts[:, :4], counts[:, 4], axis=0)
                assert len(fields) == 36 and np.array_equal(fields.sum(0), n)
                tv = enlargement(fields)
                np.testing.assert_allclose(tv, [7 / 32, 7 / 30, 289 / 1320, 19 / 75])
            if name == "Australia":
                margins = read("australia_margins")
                assert np.array_equal(columns(margins, "x1 x2"), grid)
                prior, low, left = columns(margins, "prior_givers lower_income departures").T
                tv = australia_weights(n, prior, low)
                assert left.sum() == 27
                methods["Australia binomial"] = binomial_intervals(s, n)
                methods["Australia departures"] = assignment_intervals(s, n, left, tv)
            if name == "Scotland":
                assert missing.sum() == 266
                test = scotland_sign_test(grid, s, n, missing)
                assert test == (22, 1.0)
                write("scotland_sign_test", "ordered_comparisons adjusted_p", [test])
            methods[name] = assignment_intervals(s, n, missing, tv)
        values = percent(endpoints(shape, lo, hi))
        if minimum_cap(grid, lo, hi)[0] > 0:
            floors.append(cap_row(name, grid, lo, hi))
            values += [None, None]
        else:
            binary_rates[name] = lo
            values += percent(endpoints(shape, lo, hi, cap=0))
        study_rows[name] = values
        for method, (a, b) in methods.items():
            intervals.extend([method, *arm, *percent([x, y])] for arm, x, y in zip(grid, a, b))
            projections[method] = percent(
                [*endpoints(shape, a, b), *endpoints(shape, a, b, cap=0)]
            )
    return study_rows, projections, floors, binary_rates, intervals


def bangladesh(study_rows, projections, floors, intervals):
    records = read("bangladesh")
    grid = columns(records, "water sanitation handwashing nutrition")
    cases, reports, k = columns(records, "cases reports clusters_per_block").T
    rates = 1 - cases / reports
    floors.append(cap_row("Bangladesh", grid, rates))
    omissions = []
    for j in range(-1, len(grid)):
        keep = np.arange(len(grid)) != j
        omit = "none" if j == -1 else "".join(map(str, grid[j]))
        value = lower(grid[keep], rates[keep])
        omissions.append([omit, round(100 * value, 8)])
    np.testing.assert_array_equal(
        np.round([x[1] for x in omissions], 4),
        [1.3104, 0.0507, 1.1366, 0.9159, 0.9159, 0.9159, 1.3104, 1.1366],
    )
    write("table_b3", "omitted lower_pct", omissions)
    study_rows["Bangladesh"] = [omissions[0][1], 100 * upper(grid, rates, (2,) * 4), None, None]
    blocks, sum_sq = columns(read("bangladesh_design"), "blocks sum_squared_block_maxima")[0]
    assert blocks == 90 and sum(k) == 8
    a, b = cluster_intervals(rates, reports, k, sum_sq)
    # With no interval restrictions, constant failure and success only at the top
    # attain the endpoints under either model.
    assert (a == 0).all() and (b == 1).all()
    projections["Bangladesh"] = percent([a[0], b[-1], a[0], b[-1]])
    intervals.extend(["Bangladesh", *arm, *percent([x, y])] for arm, x, y in zip(grid, a, b))


def matching_letters(floors):
    records = read("matching_letters")
    ratios = ["1", "2", "3"]
    ceilings = ["25000", "50000", "100000", "unstated"]
    examples = ["1.50", "1.25", "1.00"]
    grid = np.array(
        [
            [
                ratios.index(r["ratio"]),
                ceilings.index(r["ceiling_usd"]),
                examples.index(r["example_multiplier"]),
            ]
            for r in records
        ]
    )
    s, n = columns(records, "donations letters").T
    assert (s.sum(), n.sum()) == (736, 33396)
    all_rates = s / n
    full = percent([lower(grid, all_rates), upper(grid, all_rates, (3, 4, 3))])
    assert np.round(full, 2).tolist() == [1.41, 79.34]
    keep = grid[:, 1] < 3
    grid, s, n = grid[keep], s[keep], n[keep]
    assert (s.sum(), n.sum()) == (551, 25045)
    rates = s / n
    reversals = comparable(grid) & (rates[:, None] > rates[None, :])
    assert reversals.sum() == 92
    floors.append(cap_row("Matching letters", grid, rates))
    a, b = binomial_intervals(s, n)
    assert a.max() <= 0.02 <= b.min()
    # All arms at 2% give a feasible monotone law of constants. For the monotone
    # upper bound, set the two extremes to their outer limits and all others to 2%.
    low, high = (grid == 0).all(1), (grid == 2).all(1)
    width = b[high].item() - a[low].item()
    edge = ((grid > 0).sum(1) <= 1) | ((grid < 2).sum(1) <= 1)
    out = []
    for design in (np.ones(27, dtype=bool), edge, low | high):
        g, v = grid[design], rates[design]
        # The upper limits themselves attain a 100% unrestricted upper endpoint.
        u = upper(g, b[design], (3,) * 3)
        assert u == 1
        out.append([design.sum(), *percent([lower(g, v), upper(g, v, (3,) * 3), 0, u, 0, width])])
    assert np.round(out, 2).tolist() == [
        [27, 1.41, 59.40, 0, 100, 0, 4.01],
        [14, 0.70, 100, 0, 100, 0, 4.01],
        [2, 0, 100, 0, 100, 0, 4.01],
    ]
    write("table_b2", "arms lo_pct hi_pct ci_lo_pct ci_hi_pct mono_ci_lo_pct mono_ci_hi_pct", out)
    write("matching_all", "arms lo_pct hi_pct", [[36, *full]])
    print("Matching letters: 36 arms, 27 numeric ceilings, 92 order reversals.")


def sensitivity(binary_rates):
    caps = [0, 0.1, 0.25, 0.5, 1, 2, 2.5, 5, 10, 20, 50, 100]
    results = {}
    for cap in caps:
        row = []
        for name in ("Australia", "Kenya"):
            y = binary_rates[name]
            a, b, c, d = y
            loss = abs(a - b - c + d)
            q = cap / 100
            high = d - a - c + b + 2 * q
            high = (
                min(high, d + q, sum(y)) if name == "Australia" else min(high, a + b + 2 - c - d)
            )
            values = endpoints((2, 2), y, cap=q)
            np.testing.assert_allclose(values, [max(loss - q, loss / 2), high], atol=1e-10)
            row.append(values)
        results[cap] = 100 * np.array(row)
    # The reference table is only used after fitting all 48 endpoints.
    reference = np.loadtxt(DATA / "table_c1_reference.csv", delimiter=",", skiprows=1)
    rows = [[t, *v.ravel().round(8)] for t, v in results.items()]
    np.testing.assert_allclose(np.round(rows, 2), reference)
    write("table_c1", "cap_pct australia_lo australia_hi kenya_lo kenya_hi", rows)
    return {k: v.round(2) for k, v in results.items()}
