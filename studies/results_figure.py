"""Render docs/assets/results.png: certified ambiguity of theta_0 vs sensors and noise.

Reads studies/results/summary.csv (exact rationals from replayed certificates) and
plots each certified lower bound rounded DOWN, so the figure never overstates a bound.
"""

import csv
import math
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED = "#1f2328", "#59636e"


def main(out=ROOT / "docs" / "assets" / "results.png"):
    with open(ROOT / "studies" / "results" / "summary.csv", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    sensors = sorted({int(r["sensors"]) for r in rows})
    eps = sorted({Fraction(r["epsilon"]) for r in rows}, reverse=True)
    grid = [[0] * len(eps) for _ in sensors]
    for r in rows:
        i, j = sensors.index(int(r["sensors"])), eps.index(Fraction(r["epsilon"]))
        grid[i][j] = math.floor(Fraction(r["lower"]))
    cmap = LinearSegmentedColormap.from_list("tw", ["#2f81f7", "#f6f8fa", "#f0663f"])
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12})
    fig, ax = plt.subplots(figsize=(8.2, 4.4), dpi=160)
    ax.imshow(grid, cmap=cmap, vmin=0, vmax=1000, aspect="auto")
    for i in range(len(sensors)):
        for j in range(len(eps)):
            v = grid[i][j]
            ax.text(j, i, f"≥ {v}", ha="center", va="center", fontsize=14,
                    color="white" if v > 850 or v < 150 else INK, fontweight="bold")
    ax.set_xticks(range(len(eps)),
                  [f"$10^{{{round(math.log10(float(e)))}}}$" for e in eps], color=MUTED)
    ax.set_yticks(range(len(sensors)), [f"{m} sensors" for m in sensors], color=MUTED)
    ax.set_xlabel(r"noise bound $\varepsilon$", color=MUTED)
    ax.set_title(r"Certified ambiguity of $\theta_0$ (prior width 1000)", loc="left",
                 color=INK, fontsize=14)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.tick_params(length=0)
    fig.text(0.01, -0.02, "Each cell: two exact-certified twins this far apart in θ₀ (a lower "
             "bound). Red: the data cannot narrow θ₀ at all.\nBlue: the search found only "
             "closer twins. These cells are lower bounds only; see the two-sided result "
             "(101.69 <= D <= 125.02 at 17 sensors, 1e-5).", color=MUTED, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
