"""Exact, replayable certificates of data-compatible ambiguity for a PDE inverse problem."""

from importlib import import_module
from typing import Any

__version__ = "0.6.0"


def identify_ode(model: Any, measurements: Any, epsilon: Any, box: Any, target: Any = 0,
                 *, estimate: Any = None, output: Any = None, starts: int = 2,
                 max_iter: int = 60, seed: int = 0, fit_options: Any = None,
                 noise: Any = None) -> Any:
    """Run the ODE evidence workflow; optional numerical imports are lazy."""
    return import_module(".identify", __name__).identify_ode(
        model, measurements, epsilon, box, target, estimate=estimate, output=output,
        starts=starts, max_iter=max_iter, seed=seed, fit_options=fit_options, noise=noise)
