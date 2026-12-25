"""Figure of the worked example: u' = -theta u, u(0) = 1, data 0.5 at t = 1 and 0.16 at t = 2.

Run: PYTHONPATH=.:studies python studies/figure_example.py
Writes studies/results/figure_example.pdf and .png.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from figure_style import WIDTH

OUT = Path(__file__).resolve().parents[1] / "studies/results/figure_example"


def main():
    theta = np.linspace(0.55, 1.05, 600)
    x = np.exp(-theta)
    first, second = 0.5 - x, x ** 2 - 0.16          # the signed misses that decide
    best = (np.sqrt(3.64) - 1) / 2
    weight = 1 / (1 + 2 * best)                     # of the second datum
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH, 0.44 * WIDTH))
    for ax in (a, b):
        ax.plot(theta, first, color="#0072B2", label="$0.5-u(1)$")
        ax.plot(theta, second, color="#D55E00", ls="--", label="$u(2)-0.16$")
        ax.set_xlabel(r"$\theta$")
    a.set(xlim=(0.6, 1.0), ylim=(0, 0.12))
    b.set(xlim=(0.78, 0.8), ylim=(0.042, 0.05), xticks=(0.78, 0.79, 0.8))
    lo, hi = -np.log(np.sqrt(0.22)), -np.log(0.44)
    a.axhline(0.06, color="black", lw=0.8)
    a.axvspan(lo, hi, color="0.85", zorder=0)
    a.plot([0.76, 0.82], [0.004, 0.004], "ko", ms=4, clip_on=False)
    a.set_title("a  bound 0.06", loc="left")
    b.axhline(0.045, color="black", lw=0.8)
    b.plot(theta, (1 - weight) * first + weight * second, color="black", lw=2,
           label="weighted sum")
    b.set_title("b  bound 0.045, enlarged", loc="left")
    a.set_ylabel("miss")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.legend(*b.get_legend_handles_labels(), frameon=False, loc="upper center", ncols=3)
    for kind in ("pdf", "png"):
        fig.savefig(OUT.with_suffix("." + kind), dpi=200)
    print("feasible", lo, hi, "best", best, 0.5 - best, "weights", 1 - weight, weight)


if __name__ == "__main__":
    main()
