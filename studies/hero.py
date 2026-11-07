"""Render docs/assets/hero.png from the certified theta500 twins (needs matplotlib).

Every plotted curve comes from the exact certificate examples/theta500_pair.json:
q from the certified parameters, u from the certified candidate polynomials
(within rho/8 < 3e-16 of the true solutions, THEORY Theorem 2).
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from twindex.certificate import load_certificate  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, INK, MUTED = "#2f81f7", "#f0663f", "#1f2328", "#59636e"


def poly_values(p, xs):
    coeffs = [float(c) for c in p.coeffs]
    return np.polynomial.polynomial.polyval(xs, coeffs)


def main(out=ROOT / "docs" / "assets" / "hero.png"):
    cert = load_certificate(ROOT / "examples" / "theta500_pair.json")
    prob = cert.problem
    (w1, w2) = cert.witnesses
    xs = np.linspace(0, 1, 801)
    sx = np.array([float(x) for x in prob.sensors])
    sy = np.array([float(y) for y in prob.data])
    eps = float(prob.epsilon)
    q1 = poly_values(prob.model.q(w1.theta), xs)
    q2 = poly_values(prob.model.q(w2.theta), xs)
    u1, u2 = poly_values(w1.p, xs), poly_values(w2.p, xs)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12})
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(15, 4.6), dpi=160,
                                  gridspec_kw={"width_ratios": [1, 1, 1]})
    fig.patch.set_facecolor("white")
    for ax in (a, b, c):
        ax.set_facecolor("white")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(colors=MUTED)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#d0d7de")

    a.plot(xs, q1, color=BLUE, lw=3, label=r"twin A: $\theta_0 = 0$")
    a.plot(xs, q2, color=ORANGE, lw=3, label=r"twin B: $\theta_0 = 1000$")
    a.set_title("1. Two very different coefficients q(x)", loc="left", color=INK, fontsize=13)
    a.set_xlabel("x", color=MUTED)
    a.legend(frameon=False, loc="upper center")

    b.plot(xs, u1, color=BLUE, lw=3)
    b.plot(xs, u2, color=ORANGE, lw=2, ls=(0, (4, 3)))
    b.errorbar(sx, sy, yerr=eps, fmt="o", color=INK, ms=6, capsize=4, lw=1.5,
               label=r"sensor data $\pm\,\varepsilon$")
    b.set_title("2. ...give the same measurements u(x)", loc="left", color=INK, fontsize=13)
    b.set_xlabel("x", color=MUTED)
    b.legend(frameon=False, loc="lower center")

    scale = 1e3
    c.axhline(0, color="#d0d7de", lw=1)
    for x in sx:
        c.plot([x, x], [-eps * scale, eps * scale], color=INK, lw=1.5)
        c.plot([x - 0.012, x + 0.012], [eps * scale] * 2, color=INK, lw=1.5)
        c.plot([x - 0.012, x + 0.012], [-eps * scale] * 2, color=INK, lw=1.5)
    c.plot(sx, (np.array([poly_values(w1.p, np.array([x]))[0] for x in sx]) - sy) * scale,
           "o", color=BLUE, ms=7, label="twin A − data")
    c.plot(sx, (np.array([poly_values(w2.p, np.array([x]))[0] for x in sx]) - sy) * scale,
           "s", color=ORANGE, ms=6, label="twin B − data")
    c.set_ylim(-1.6, 1.6)
    c.set_title(r"3. Both fit every sensor within $\pm\,\varepsilon$", loc="left",
                color=INK, fontsize=13)
    c.set_xlabel("x", color=MUTED)
    c.set_ylabel(r"misfit  ($\times 10^{-3}$)", color=MUTED)
    c.legend(frameon=False, loc="upper center", ncol=2)

    fig.text(0.01, -0.04,
             "Exact certificate: no estimator (least squares, Bayesian, PINN, ...) can recover "
             r"$\theta_0$ from these data with worst-case error below 500.",
             color=MUTED, fontsize=11.5)
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
