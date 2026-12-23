"""Numerical point proposals only. Run chain_lower.py for the proof."""

import json
from pathlib import Path

import numpy as np
from chain_lower import D, Y
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import root


def fit(x):
    def residual(z):
        g, d = z

        def rhs(_, u):
            s, i, b = u
            return [-x * s * i, x * s * i - g * i, g * i - d * b]

        a, b, c = (
            763
            * solve_ivp(
                rhs,
                (0, 11),
                [759 / 763, 1 / 763, 3 / 763],
                t_eval=[4, 8, 11],
                rtol=1e-12,
                atol=1e-14,
                method="DOP853",
            ).y[2]
            - np.array(Y)[[3, 7, 10]]
        )
        return [a + c, b + c]

    return root(
        residual, np.array([0.9918, 0.446]) + (x - 2.8356) * np.array([1.8, -0.194]), tol=1e-11
    ).x


if __name__ == "__main__":
    grid = np.linspace(2.7856, 2.8856, 31)
    f = CubicSpline(grid, [fit(x) for x in grid])
    for gap, count in [(0.01, 218), (0.003, 432), (0.03, 113), (0.1, 45)]:
        scale = np.sqrt(gap / 50)
        a = np.arctan(0.048 / scale)
        x = 2.8356 + scale * np.tan(np.linspace(-a, a, count))
        points = (
            np.rint(
                np.column_stack(
                    (x, f(x) + (gap + 50 * (x - 2.8356) ** 2)[:, None] * np.array([0.018, 0.00043]))
                )
                * D
            )
            .astype(int)
            .tolist()
        )
        Path(f"../chains/local_{gap}.json").write_text(
            json.dumps(dict(bound=23864657000000 - round(gap * D), points=points))
        )
