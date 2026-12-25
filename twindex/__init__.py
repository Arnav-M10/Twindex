"""Exact, replayable proofs that noisy data cannot tell parameter sets apart.

Quick tour::

    import twindex as tw

    model = tw.Model("S' = -Vmax*S/(Km + S)", start={"S": 10},
                     ranges={"Vmax": (0.1, 5), "Km": (0.1, 20)})
    print(model.best_fit(times, values))                      # how well can it fit at best?
    print(model.twins(times, values, noise=0.1, parameter="Vmax"))   # is Vmax determined?
    tw.check("certificate.json")                              # replay any certificate exactly

Everything here is imported lazily, so ``import twindex`` needs no third-party
packages; the numerical workflows need ``twindex[general]``.
"""

from importlib import import_module
from typing import Any

__version__ = "0.18.0"

_LAZY = {
    # the short way in
    "Model": ".simple",
    # exact, standard-library core
    "ODEModel": ".ode", "ODEProblem": ".ode", "ODECandidate": ".ode",
    "check_witness_ode": ".ode", "check_pair_ode": ".ode",
    "check_certificate": ".checker", "Verdict": ".checker",
    "read_certificate_json": ".certificate",
    "check_box_ode": ".ode_bounds", "sivia_ode": ".search_ode_bounds",
    "CertifiedResult": ".results", "NumericalEvidence": ".results",
    "Inconclusive": ".results", "Report": ".checker", "REASON_CODES": ".checker",
    # numerical workflows (need numpy/scipy)
    "design_ode": ".design", "read_ode_model": ".identify", "read_ode_data": ".identify",
    "audit_model": ".general", "certify_audit": ".general",
    "write_report": ".report", "rank_measurement_times": ".measurement",
    # model import (need python-libsbml; PEtab also pyyaml)
    "sbml_to_model": ".sbml", "petab_to_problem": ".petab",
}

__all__ = ["__version__", "identify_ode", "check", *_LAZY]


def __getattr__(name: str) -> Any:
    if name in _LAZY:
        return getattr(import_module(_LAZY[name], __name__), name)
    raise AttributeError(f"module 'twindex' has no attribute {name!r}")


def check(certificate: Any, depth: int = 6, workers: int = 1,
          max_megabytes: int | None = None) -> Any:
    """Replay a certificate (a path to JSON or JSON.gz, or a decoded dict) exactly.

    ``workers`` processes share the boxes of a large proof; a script that uses more than one
    needs the usual ``if __name__ == "__main__":`` guard. ``max_megabytes`` raises the limit on
    the size of a file's text (64 by default).
    """
    if not isinstance(certificate, dict):
        certificate = import_module(".certificate_files", __name__).read_certificate_file(
            certificate, max_megabytes and max_megabytes * 1024 * 1024)
    return import_module(".parallel", __name__).check_parallel(certificate, depth, workers)


def identify_ode(model: Any, measurements: Any, epsilon: Any, box: Any, target: Any = 0,
                 *, estimate: Any = None, output: Any = None, starts: int = 2,
                 max_iter: int = 60, seed: int = 0, fit_options: Any = None,
                 noise: Any = None) -> Any:
    """Run the ODE evidence workflow; optional numerical imports are lazy."""
    return import_module(".identify", __name__).identify_ode(
        model, measurements, epsilon, box, target, estimate=estimate, output=output,
        starts=starts, max_iter=max_iter, seed=seed, fit_options=fit_options, noise=noise)
