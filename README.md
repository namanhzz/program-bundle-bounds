# Which arms bound individual responses to program bundles?

Replication data and code for the paper by Nam Anh Le, National Economics University.

[The nine binary subgrids](results/subgrids.csv) give six lower bounds of 15% and three of zero. [The joint calculation](results/joint.csv) gives 20% both for the six signed cells and for all nine. This is the example in Proposition 2.

## Reproduce the results

From the repository root, use a Python 3.12–3.14 environment. The reference run used Python 3.14.5.

```sh
python -m pip install -r requirements.txt
python main.py
```

The second command works offline. It recomputes the tables, checks the published rounding and draws both figures. The CSV files in [results](results) are reference outputs that the script overwrites on each run. It also writes `results/Figure_1.pdf` and `results/Figure_2.pdf`. No additional downloads, original study records or TeX installation are required.

## From the paper to the files

| Exhibit | Calculation | Output |
|---|---|---|
| Proposition 2 and Appendix A.5 | Exact arithmetic for [Duarte (2026a), Theorem 4](https://arxiv.org/pdf/2405.09797v4#page=19) and separate linear programs over 16 binary response types. The joint programs use 512 types and the one-coordinate formulation. | [Subgrids](results/subgrids.csv), [joint bounds](results/joint.csv) |
| Figure 1 and B.1 | Enumerate all 65,536 four-component response tables and retain the 168 monotone ones. Compare the two rate vectors under three designs. | [Figure 1 endpoints](results/figure_1.csv) |
| Table 1 | Sharp bounds for five trials. Empty monotone cells indicate an infeasible order at the reported rates or intervals. | [Table 1](results/table_1.csv) |
| B.1 and B.2 tables | Matching letters, with and without the unstated ceiling, and simultaneous projections for the 27 numeric-ceiling arms. | [All 36 arms](results/matching_all.csv), [three designs](results/table_b2.csv) |
| Table B.3 | Omit each observed Bangladesh arm in turn. | [Omissions](results/table_b3.csv) |
| Table B.4 and B.5 text | Seven simultaneous 95% projections, with an additional worst-case paired sign test for the Scottish trial. | [Projections](results/table_b4.csv), [arm intervals](results/arm_intervals.csv), [sign test](results/scotland_sign_test.csv) |
| Figure 2 and Table C.1 | Vary the allowed nonmonotone share at fixed trial rates. Compare 48 fitted endpoints with closed forms and the printed table. | [Sensitivity](results/table_c1.csv) |
| Table C.2 | Largest forced rate drop between comparable arms. | [Minimum caps](results/table_c2.csv) |

Bounds, arm intervals and caps are in percent. In the subgrid file the four rates, signed half-contrast and two minima are proportions. Rows and columns of the example are numbered from 1. Treatment levels in the trials start at 0. Read bundle identifiers as text to preserve initial zeros.

[Data sources and treatment coding](data/README.md) describe what the aggregate inputs can support. The programs start from arm counts and design summaries. They do not estimate treatment assignments, reconstruct individual responses or certify the original study records.

## Code

- [main.py](main.py) runs the replication and compares estimates with the Letter and supplement.
- [bounds.py](bounds.py) constructs the response types, solves the linear programs and computes closed-form bounds.
- [inference.py](inference.py) builds arm intervals under the specified sampling and assignment assumptions.
- [replicate.py](replicate.py) reads the inputs and computes the numerical exhibits.
- [figures.py](figures.py) draws the vector figures. Figure 2 uses the fitted bounds rounded to two decimals.
