"""Forward-map examples for ``twindex.general``; requires twindex[general].

Run from the repository root; these are numerical models, not PDE certificates.
"""

import numpy as np


def ridge(theta):
    """Only the sum of two parameters is measured: twins lie on a line."""
    return np.array([theta[0] + theta[1]])


def decay(theta):
    """ODE inverse problem: initial amplitude and decay rate, five observations."""
    from scipy.integrate import solve_ivp

    amplitude, rate = theta
    times = np.linspace(0, 2, 5)
    result = solve_ivp(lambda t, u: -rate * u, (0, 2), [amplitude],
                       t_eval=times, rtol=1e-9, atol=1e-11)
    if not result.success:
        raise RuntimeError(f"ODE solver failed: {result.message}")
    return result.y[0]


def poisson_2d(theta):
    """Five samples of FD -a Laplacian(u) = s on the unit square, u=0.

    Parameters are (a, s). Only s/a is observable, even with a full field.
    The discretization is fixed at 9x9 interior nodes: evidence is about that
    numerical map; no continuum or discretization-error certificate is implied.
    """
    from scipy.sparse import diags, eye, kron
    from scipy.sparse.linalg import spsolve

    diffusivity, source = theta
    if diffusivity <= 0:
        raise ValueError("diffusivity must be positive")
    n = 9
    one_d = diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1])
    laplacian = (kron(eye(n), one_d) + kron(one_d, eye(n))).tocsc() * (n + 1)**2
    solution = spsolve(diffusivity * laplacian, np.full(n * n, source)).reshape(n, n)
    return solution[[2, 2, 4, 6, 6], [2, 6, 4, 2, 6]]
