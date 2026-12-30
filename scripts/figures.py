"""Discrete intervals only. No interpolation between certified knots."""

import csv
from fractions import Fraction
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np

root = Path(__file__).resolve().parents[1]
ink, light, blue, orange, green = "#172F44", "#4A6377", "#165C9C", "#AB4319", "#007865"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": light,
        "xtick.color": light,
        "ytick.color": light,
        "axes.edgecolor": "#BAC8D3",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 15,
        "axes.labelpad": 9,
        "axes.titlesize": 13,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.major.pad": 8,
        "ytick.major.pad": 8,
    }
)


def read(model, name):
    with (root / model / (model + "_" + name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def canvas(n, title, sub):
    fig = plt.figure(figsize=(12, 6.4), facecolor="white")
    fig.text(
        0.055,
        0.917,
        f"{n:02}    /    SIMPLE CUBIC LATTICE",
        color=green,
        weight="bold",
        fontsize=10,
    )
    fig.text(0.055, 0.846, title, fontsize=20, weight="bold")
    fig.text(0.055, 0.792, sub, color=light, fontsize=11.5)
    return fig


def panel(fig, box, title, axis="y"):
    ax = fig.add_axes(box)
    ax.set_title(title)
    ax.grid(axis=axis, color="#DEE6ED", linewidth=0.8)
    ax.set_axisbelow(True)
    return ax


def save(fig, name, note):
    fig.text(0.055, 0.046, note, fontsize=10, color=light)
    fig.savefig(root / "figures" / name, dpi=180, metadata={"Software": "Matplotlib"})
    plt.close(fig)


def points(ax, x, lo, hi, color):
    # A single short tick remains visible when the endpoints coincide on screen.
    ax.vlines(x, lo, hi, color, linewidth=2.4)
    ax.scatter(x, lo, marker="_", s=45, c=color, linewidths=2.2)
    ax.scatter(x, hi, marker="_", s=45, c=color, linewidths=2.2)


def horizontal(ax, y, lo, hi, color):
    ax.hlines(y, lo, hi, color, linewidth=3)
    ax.scatter([lo, hi], [y, y], s=64, c=color, marker="|", linewidths=2.2)


def pressure(fig, model, offsets):
    ax = panel(fig, [0.626, 0.23, 0.333, 0.465], "Pressure at certified knots", "x")
    data = read(model, "free_energy")
    prefix = "" if model == "ising3d" else "f_"
    labels = []
    for i, (r, base) in enumerate(zip(data, offsets, strict=True)):
        lo, hi = [float(r[prefix + s]) for s in ("lower", "upper")]
        j = float(Fraction(r["J"]))
        labels.append("0.2216546" if r.get("point") == "Jstar" else f"{j:.2f}")
        if model == "potts3d" and j == 1:
            lo = max(lo, 3.002472)
        horizontal(ax, 3 - i, 1000 * (lo - base), 1000 * (hi - base), green)
    ax.set_yticks(range(3, -1, -1), labels)
    ax.set_ylim(-0.5, 3.5)
    ax.axvline(0, color=orange, ls=(0, (3, 3)), lw=1.2, zorder=0)
    ax.set_xlabel("1,000 × (pressure minus strip reference)")
    ax.text(0, 1.015, "J", transform=ax.transAxes, ha="right", color=light, fontsize=9)
    ax.text(
        0.5,
        -0.27,
        "Zero = rounded strip estimate (uncertified)",
        transform=ax.transAxes,
        ha="center",
        color=orange,
        fontsize=10,
    )


def main():
    data = read("ising3d", "nn_summary")
    star = next(r for r in data if r["point"] == "Jstar")
    assert Fraction(star["exact"]) == Fraction(1108273, 5000000)
    fig = canvas(
        1,
        "Ising correlations and published widths",
        "Direct couplings on the left. The comparisons use digitized figures and the matched points only.",
    )
    ax = panel(fig, [0.095, 0.225, 0.354, 0.47], "Nearest-neighbor correlation")
    for r in data:
        if r["parameter"] == "J":
            if r["point"] in ("J22", "Jstar"):
                # Keep these neighboring intervals distinct at their actual x values.
                ax.vlines(
                    float(Fraction(r["exact"])),
                    float(r["lower"]),
                    float(r["upper"]),
                    orange if r == star else blue,
                    linewidth=1.18,
                )
                continue
            points(
                ax,
                float(Fraction(r["exact"])),
                float(r["lower"]),
                float(r["upper"]),
                blue,
            )
    ax.set(
        xlabel="Ising coupling  J",
        ylabel="Certified interval for C",
        ylim=(0.10, 1),
        xlim=(0.13, 0.41),
    )
    ax.set_xticks([0.14, 0.20, 0.25, 0.30, 0.35, 0.40])
    ax.text(
        0.04,
        0.91,
        "J* = 0.2216546",
        transform=ax.transAxes,
        color=orange,
        weight="bold",
    )
    for param, y, title in [
        ("J", 0.505, "Cho et al.   /   27 of 27 digitized points"),
        ("K", 0.205, "Li and Zhou   /   17 of 25 digitized points"),
    ]:
        a = panel(fig, [0.575, y, 0.38, 0.18], title)
        rows = [r for r in data if r["parameter"] == param and r["figure_lower"]]
        a.set_yscale("log")
        a.scatter(
            [float(Fraction(r["exact"])) for r in rows],
            [
                (float(r["figure_upper"]) - float(r["figure_lower"]))
                / float(r["width"])
                for r in rows
            ],
            s=24,
            c=green,
        )
        a.set_ylim(0.75, 50000)
        a.yaxis.set_major_locator(FixedLocator([1, 100, 10000]))
        a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}×"))
        a.set_ylabel("Width ratio")
        a.text(1.03, -0.18, param, transform=a.transAxes, weight="bold")
        a.set_xticks(
            np.arange(0.15, 0.401, 0.05)
            if param == "J"
            else np.arange(0.55, 0.951, 0.10)
        )
    save(
        fig,
        "fig1_ising.png",
        "Ratio = drawn width / certified width. Raw ratios omit display allowances. At J = 0.40 the width comparison is a display tie.",
    )

    fig = canvas(
        2,
        "Ising observables at the near-critical reference",
        "J* = 1108273/5000000 = 0.2216546. The transition estimate is 0.221654626(5).",
    )
    ax = panel(fig, [0.155, 0.23, 0.301, 0.465], "Certified correlations at J*", "x")
    hirows = [r for r in read("ising3d", "higher_correlators") if r["point"] == "Jstar"]
    by_key = {r["target"]: r for r in [star] + hirows}
    for y, k in enumerate(["plaq", "diag", "nnn", "nn"]):
        r = by_key[k]
        horizontal(ax, y, float(r["lower"]), float(r["upper"]), blue)
    ax.set_yticks(
        range(4), ["Plaquette", "Body diagonal", "Face diagonal", "Nearest pair"]
    )
    ax.set_ylim(-0.5, 3.5)
    ax.set_xlabel("Moment")
    pressure(fig, "ising3d", [0.760386, 0.780789, 0.822322, 0.934571])
    save(
        fig,
        "fig2_ising_reference.png",
        "Each green bar uses its own 5 × 5 strip reference. The pressure upper endpoint is lower than the strip estimate at 0.20 and J*.",
    )

    fig = canvas(
        3,
        "Three-state Potts correlations and pressure",
        "The bond weight is exp(J δ). Bars show individual couplings only. No continuity across the transition is assumed.",
    )
    ax = panel(fig, [0.092, 0.23, 0.37, 0.465], "Nearest-neighbor character")
    rows = read("potts3d", "summary")
    points(
        ax, *[[float(r[k]) for r in rows] for k in ("J", "m_lower", "m_upper")], blue
    )
    ax.set(
        xlabel="Potts coupling  J",
        ylabel="Certified interval for m",
        xlim=(0, 1.045),
        ylim=(-0.04, 1.05),
    )
    ax.set_xticks([0.05, 0.2, 0.4, 0.6, 0.8, 1])
    pressure(fig, "potts3d", [1.312390, 1.698264, 1.779616, 3.005276])
    save(
        fig,
        "fig3_potts.png",
        "All four 4 × 4 strip estimates improve on the Darboux uppers. At J = 1 the bar includes the elementary lower improvement to 3.002472.",
    )


if __name__ == "__main__":
    main()
