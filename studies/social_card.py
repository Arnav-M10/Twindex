"""Render docs/assets/social-preview.png (1280x640), the GitHub social preview card."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from twindex.certificate import load_certificate  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BG, INK, MUTED, BLUE, ORANGE = "#0d1117", "#f0f6fc", "#9198a1", "#2f81f7", "#f0663f"


def main(out=ROOT / "docs" / "assets" / "social-preview.png"):
    cert = load_certificate(ROOT / "examples" / "theta500_pair.json")
    prob, (w1, w2) = cert.problem, cert.witnesses
    xs = np.linspace(0, 1, 400)

    def val(p):
        return np.polynomial.polynomial.polyval(xs, [float(c) for c in p.coeffs])

    fig = plt.figure(figsize=(12.8, 6.4), dpi=100, facecolor=BG)
    fig.text(0.06, 0.70, "Twindex", color=INK, fontsize=68, fontweight="bold")
    fig.text(0.06, 0.56, "Exact proofs that noisy PDE data", color=INK, fontsize=24)
    fig.text(0.06, 0.49, "cannot tell two parameters apart.", color=INK, fontsize=24)
    fig.text(0.06, 0.30, "certified twins  ·  exact arithmetic  ·  PINN audits",
             color=MUTED, fontsize=17)
    fig.text(0.06, 0.10, "github.com/Arnav-M10/Twindex", color=MUTED, fontsize=16)
    a = fig.add_axes([0.60, 0.56, 0.36, 0.34], facecolor=BG)
    a.plot(xs, val(prob.model.q(w1.theta)), color=BLUE, lw=4)
    a.plot(xs, val(prob.model.q(w2.theta)), color=ORANGE, lw=4)
    a.set_title("two coefficients q(x)", color=MUTED, fontsize=14, loc="left")
    b = fig.add_axes([0.60, 0.12, 0.36, 0.34], facecolor=BG)
    b.plot(xs, val(w1.p), color=BLUE, lw=4)
    b.plot(xs, val(w2.p), color=ORANGE, lw=3, ls=(0, (4, 3)))
    sx = [float(x) for x in prob.sensors]
    sy = [float(y) for y in prob.data]
    b.plot(sx, sy, "o", color=INK, ms=8)
    b.set_title("one set of measurements u(x)", color=MUTED, fontsize=14, loc="left")
    for ax in (a, b):
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
    fig.savefig(out, facecolor=BG)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
