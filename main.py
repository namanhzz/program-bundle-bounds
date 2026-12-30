"""Run the complete aggregate replication and check the reported rounding."""

import figures
import numpy as np
import replicate as r


def check_rows(results, reference, decimals):
    assert set(results) == set(reference)
    for name, expected in reference.items():
        rounded = [None if x is None else round(float(x), decimals) for x in results[name]]
        assert rounded == expected, (name, rounded, expected)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that numerical checks are enabled.")
    r.OUT.mkdir(exist_ok=True)
    r.proposition2()
    studies, projections, caps, rates, intervals = r.trials()
    r.bangladesh(studies, projections, caps, intervals)
    r.matching_letters(caps)
    check_rows(
        studies,
        {
            "Kenya": [4.3, 82.1, 8.6, 33.1],
            "Australia": [0.7, 9.5, 1.3, 2.0],
            "Scotland": [2.3, 100.0, None, None],
            "Bangladesh": [1.3, 100.0, None, None],
            "Canada": [0.7, 100.0, None, None],
        },
        1,
    )
    check_rows(
        projections,
        {
            "Kenya": [0, 100, 0, 94.17],
            "Australia": [0, 28.24, 0, 8.82],
            "Scotland": [0, 100, 0, 6.37],
            "Bangladesh": [0, 100, 0, 100],
            "Canada": [0, 100, 0, 16.12],
            "Australia binomial": [0, 17.48, 0, 5.82],
            "Australia departures": [0, 34.27, 0, 9.66],
        },
        2,
    )
    check_rows(
        {name: [x] for name, x, _, _ in caps},
        {
            "Scotland": [2.7508],
            "Bangladesh": [0.4366],
            "Matching letters": [1.4058],
            "Canada": [0.1333],
            "Canada recorded": [2.5408],
        },
        4,
    )
    header = "study unrestricted_lo unrestricted_hi monotone_lo monotone_hi"
    r.write("table_1", header, [[k, *v] for k, v in studies.items()])
    r.write("table_b4", header, [[k, *v] for k, v in projections.items()])
    r.write("table_c2", "study minimum_cap_pct from_bundle to_bundle", caps)
    r.write(
        "arm_intervals",
        "method x1 x2 x3 x4 lo_pct hi_pct",
        [row[:3] + ["", ""] + row[3:] if len(row) == 5 else row for row in intervals],
    )
    data = r.sensitivity(rates)
    design = np.asarray(figures.example())
    r.write(
        "figure_1",
        "arms rates_a_lo rates_a_hi rates_b_lo rates_b_hi",
        [[n, *x.ravel()] for n, x in zip([2, 10, 16], design)],
    )
    figures.sensitivity(data)
    print("All numerical checks passed. See results/ for tables and figures.")


if __name__ == "__main__":
    main()
