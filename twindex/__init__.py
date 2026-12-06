"""Exact, replayable proofs that noisy data cannot tell parameter sets apart.

Quick tour::

    import twindex as tw

    model = tw.ODEModel(["S"], ["Vmax", "Km"], ["-Vmax*S/(Km + S)"], ["10"])
    result = tw.identify_ode(model, measurements, "1/100", [(0, 5), (0, 20)], "Vmax")
    print(result.status, result.lower)        # certified_pair, a proved lower bound
    tw.check("certificate.json")               # replay any certificate exactly

Everything here is imported lazily, so ``import twindex`` needs no third-party
packages; the numerical workflows need ``twindex[general]``.
"""

from importlib import import_module
from typing import Any

__version__ = "0.12.0"

_LAZY = {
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


def check(certificate: Any, depth: int = 6) -> Any:
    """Replay a certificate (a path to JSON or JSON.gz, or a decoded dict) exactly."""
    checker = import_module(".checker", __name__)
    if isinstance(certificate, dict):
        return checker.check_certificate(certificate, depth)
    cert = import_module(".certificate_files", __name__).read_certificate_file(certificate)
    return checker.check_certificate(cert, depth)


def identify_ode(model: Any, measurements: Any, epsilon: Any, box: Any, target: Any = 0,
                 *, estimate: Any = None, output: Any = None, starts: int = 2,
                 max_iter: int = 60, seed: int = 0, fit_options: Any = None,
                 noise: Any = None) -> Any:
    """Run the ODE evidence workflow; optional numerical imports are lazy."""
    return import_module(".identify", __name__).identify_ode(
        model, measurements, epsilon, box, target, estimate=estimate, output=output,
        starts=starts, max_iter=max_iter, seed=seed, fit_options=fit_options, noise=noise)
