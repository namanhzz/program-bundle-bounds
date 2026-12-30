"""Vector figures for the Letter. Run through main.py."""

import itertools as it
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import linprog

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent / "results"
plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "font.size": 9.5,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.55,
        "axes.edgecolor": "0.28",
        "xtick.color": "0.18",
        "ytick.color": "0.18",
        "text.color": "0.10",
        "axes.labelcolor": "0.10",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.major.size": 2.8,
        "ytick.major.size": 0,
    }
)
ink = "0.12"
secondary = "0.32"


def grid(ax, axis):
    ax.spines["left"].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color="0.89", lw=0.45)


def save(f, n):
    f.savefig(here / f"Figure_{n}.pdf", metadata={"CreationDate": None, "Creator": "Matplotlib"})
    plt.close(f)


def interval(ax, y, a, b, color=ink, marker="|", style="-", face="white"):
    ax.plot(
        [a, b],
        [y, y],
        color=color,
        ls=style,
        lw=0.95,
        marker=marker,
        markersize=3.6,
        clip_on=False,
        markeredgewidth=0.8,
        markerfacecolor=face,
    )


def example():
    x = np.array(list(it.product([0, 1], repeat=4)))
    s = x.sum(axis=1)
    edges = np.where((x[:, None, :] <= x[None, :, :]).all(2) & (s[:, None] + 1 == s[None, :]))
    tables = (np.arange(65536)[:, None] >> np.arange(16)) & 1
    F = tables[(tables[:, edges[0]] <= tables[:, edges[1]]).all(1)]
    assert len(F) == 168
    multi = ~((F[:, 0] == F[:, -1]) | np.any(np.all(F[:, None, :] == x.T, axis=2), axis=1))
    A = 0.1 + 0.4 * x[:, 0] + 0.1 * x[:, 1:].sum(axis=1)
    B = A - 0.1 * (s == 2)

    def limits(select, m):
        M = np.vstack([np.ones(len(F)), F[:, select].T])
        vals = []
        for sign in [1, -1]:
            res = linprog(
                sign * multi.astype(float), A_eq=M, b_eq=np.r_[1.0, m[select]], method="highs"
            )
            assert res.success and np.allclose(M @ res.x, np.r_[1.0, m[select]])
            vals.append(round(100 * sign * res.fun, 6))
        return vals

    bounds = [
        [limits(select, m) for m in [A, B]] for select in [(s == 0) | (s == 4), s != 2, s >= 0]
    ]
    assert bounds == [[[0, 70], [0, 70]], [[0, 60], [0, 60]], [[0, 60], [40, 60]]]
    print("Figure 1, monotone response tables:", len(F), "bounds (%):", bounds)
    fig = plt.figure(figsize=(6.46, 2.18))
    left = fig.add_axes([0.047, 0.235, 0.345, 0.53])
    right = fig.add_axes([0.601, 0.235, 0.370, 0.53])
    fig.text(0.047, 0.904, "(a) Arm selection", weight="semibold", fontsize=10)
    fig.text(0.477, 0.904, "(b) Sharp bounds by design", weight="semibold", fontsize=10)
    for active in range(5):
        count = np.count_nonzero(s == active)
        left.plot(
            np.repeat(active, count),
            np.arange(count) + 0.5,
            linestyle="none",
            marker="s",
            markersize=3.8,
            markeredgecolor=ink,
            markerfacecolor=ink if active != 2 else "white",
            markeredgewidth=0.7,
        )
    left.set(
        xlim=(-0.5, 4.5), ylim=(0, 6.3), xticks=range(5), yticks=[], xlabel="Active components"
    )
    left.spines["left"].set_visible(False)
    arm_key = [
        Line2D(
            [], [], linestyle="none", marker="s", color=ink, mfc=face, ms=3.8, mew=0.7, label=label
        )
        for label, face in [("Retained", ink), ("Omitted", "white")]
    ]
    left.legend(
        handles=arm_key,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        frameon=False,
        fontsize=8.8,
        handlelength=0.8,
        handletextpad=0.45,
    )
    grid(right, "x")
    for i, row in enumerate(bounds):
        interval(right, 2 - i + 0.15, *row[0], marker="o", face=ink)
        interval(right, 2 - i - 0.15, *row[1], color=secondary, marker="s", style="--")
    right.set(
        yticks=[2, 1, 0],
        yticklabels=["2 extremes", "10 retained", "All 16"],
        ylim=(-0.5, 2.5),
        xlim=(-1, 71),
        xticks=np.arange(0, 71, 10),
        xlabel="Interaction share (%)",
    )
    rate_key = [
        Line2D(
            [],
            [],
            color=color,
            linestyle=style,
            marker=marker,
            mfc=face,
            ms=3.6,
            mew=0.8,
            lw=0.95,
            label=label,
        )
        for label, color, style, marker, face in [
            ("Rates A", ink, "-", "o", ink),
            ("Rates B", secondary, "--", "s", "white"),
        ]
    ]
    right.legend(
        handles=rate_key,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        frameon=False,
        fontsize=8.8,
        handlelength=2.0,
        handletextpad=0.55,
    )
    save(fig, 1)

    return bounds


def sensitivity(data):
    caps = [0, 0.5, 1, 2, 5]
    vals = np.array([data[t] for t in caps])
    assert np.all(np.diff(vals[:, :, 0], axis=0) <= 0) and np.all(
        np.diff(vals[:, :, 1], axis=0) >= 0
    )
    print("Figure 2, caps (%):", caps, "bounds (%):", vals.tolist())
    fig = plt.figure(figsize=(6.46, 2.08))
    for j, (name, ticks) in enumerate(
        [("(a) Australia", np.arange(0, 11, 2)), ("(b) Kenya", np.arange(0, 51, 10))]
    ):
        ax = fig.add_axes([0.097 + j * 0.487, 0.25, 0.385, 0.555])
        grid(ax, "x")
        for i, t in enumerate(caps):
            interval(ax, 4 - i, *data[t][j])
        ax.set(
            yticks=range(4, -1, -1),
            yticklabels=[f"{t:g}%" for t in caps],
            ylim=(-0.45, 4.45),
            xticks=ticks,
            xlim=(0, ticks[-1]),
            xlabel="Interaction share (%)",
        )
        ax.tick_params(axis="y", pad=5)
        fig.text(0.097 + j * 0.487, 0.88, name, weight="semibold", fontsize=10)
        fig.text(0.087 + j * 0.487, 0.828, "Cap", ha="right", fontsize=8.8)
    save(fig, 2)
