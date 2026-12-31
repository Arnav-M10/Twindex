"""Figure: boxes needed near a best fit, for one datum, constant weights and affine weights.

Run: PYTHONPATH=.:studies python studies/figure_counts.py
Reads results/single_counts.json (rows with free cuts, "slab") and box_counts.json (cuts of
release 0.18.2); writes studies/results/figure_counts.pdf and .png.
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from figure_style import WIDTH

RESULTS = Path(__file__).resolve().parent / "results"
OUT = RESULTS / "figure_counts"
PANELS = (("sir", "a  SIR"), ("sir_i0", "b  free $I(0)$"), ("sibr", "c  stage in bed"))
STYLES = (("one datum", "#D55E00", "o", ":"), ("constant weights", "#0072B2", "s", "--"),
          ("affine weights", "black", "^", "-"))


def counts():
    """{(model, test): [(s, boxes)]} of the finished proofs."""
    out = {}
    for r in json.loads((RESULTS / "single_counts.json").read_text()):
        if "s" in r and r["proved"] and "slab" in r:
            out.setdefault((r["model"], "one datum"), {})[r["s"]] = r["boxes"]
    for r in json.loads((RESULTS / "box_counts.json").read_text()):
        if r.get("cuts") == "0.18.2" and r["proved"]:
            out.setdefault((r["model"], r["test"] + " weights"), {})[r["s"]] = r["boxes"]
    return {key: sorted(rows.items(), reverse=True) for key, rows in out.items()}


def main():
    data = counts()
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 0.4 * WIDTH), sharey=True)
    for ax, (model, title) in zip(axes, PANELS, strict=True):
        for test, colour, mark, line in STYLES:
            rows = data[model, test]
            print(model, test, rows)
            ax.plot(*zip(*rows, strict=True), color=colour, marker=mark, ls=line, ms=3.5, lw=1.1,
                    label=test)
        ax.set(xscale="log", yscale="log", xlim=(3e-1, 3e-9), ylim=(15, 3000),
               xticks=(1e-2, 1e-4, 1e-6, 1e-8))
        ax.minorticks_off()
        ax.set_xlabel("$s$")
        ax.set_title(title, loc="left")
    axes[0].set_ylabel("excluded boxes")
    fig.tight_layout(rect=(0, 0, 1, 0.91), w_pad=0.6)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper center", ncols=3)
    for kind in ("pdf", "png"):
        fig.savefig(OUT.with_suffix("." + kind), dpi=200)


if __name__ == "__main__":
    main()
