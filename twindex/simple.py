"""The short way in: equations as text, data as lists or arrays, answers as sentences.

    import twindex as tw

    model = tw.Model('''
        S' = -beta*S*I/763
        I' = beta*S*I/763 - gamma*I
        ''', start={"S": 760, "I": 3}, ranges={"beta": (1, 4), "gamma": (0.1, 1)})
    print(model.best_fit(days, {"I": counts}))
    print(model.range(days, {"I": counts}, noise=40, parameter="beta"))
    print(model.twins(days, {"I": counts}, noise=40, parameter="beta"))

Nothing here is trusted: every "PROVED" rests on a certificate that the exact checker accepted.
"""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

from .ode import ODEModel, ODEProblem

__all__ = ["FitLimits", "Model", "Range", "Twins"]

_LINE = re.compile(r"\s*(?:d([A-Za-z_]\w*)\s*/\s*dt|([A-Za-z_]\w*)\s*'|([A-Za-z_]\w*)_dot)\s*=(.*)")


def exact(value: Any) -> Fraction:
    """A number as the fraction its decimal form shows: 0.1 becomes 1/10, not a binary float."""
    if isinstance(value, (Fraction, int)) and not isinstance(value, bool):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value.strip())
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{value!r} is not a finite number")
    return Fraction(repr(number))


def _equations(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for raw in text.replace(";", "\n").splitlines():
        line = raw.split("#")[0].strip()
        if not line:
            continue
        found = _LINE.fullmatch(line)
        if not found:
            raise ValueError(f"cannot read the equation {line!r}; write S' = ... or dS/dt = ...")
        name = found[1] or found[2] or found[3]
        if name in out:
            raise ValueError(f"two equations for {name!r}")
        out[name] = found[4].strip()
    if not out:
        raise ValueError("no equations given")
    return out


class Model:
    """An ODE model with a range for every parameter.

    ``equations``: text with one line ``S' = ...`` (or ``dS/dt = ...``) per state, or a dict.
    ``start``: initial value of every state, a number or an expression in the parameters.
    ``ranges``: ``{parameter: (low, high)}``. All statements are about these ranges.
    ``observe``: ``{name: expression}`` of what is measured, affine in the states. By default
    every state can be measured under its own name.
    """

    def __init__(self, equations: str | Mapping[str, str], start: Mapping[str, Any],
                 ranges: Mapping[str, tuple[Any, Any]],
                 observe: Mapping[str, str] | None = None) -> None:
        rhs = _equations(equations) if isinstance(equations, str) else dict(equations)
        for name in rhs:
            if name not in start:
                raise ValueError(f"start has no value for {name!r}")
        for name in start:
            if name not in rhs:
                raise ValueError(f"start names {name!r}, which has no equation")
        self.ranges = {}
        for name, pair in ranges.items():
            low, high = (exact(v) for v in pair)
            if low > high:
                raise ValueError(f"the range of {name!r} is empty")
            self.ranges[name] = (low, high)
        self.ode = ODEModel(
            list(rhs), list(ranges), list(rhs.values()),
            [start[s] if isinstance(start[s], str) else str(exact(start[s])) for s in rhs],
            dict(observe) if observe else {s: s for s in rhs})

    @classmethod
    def load(cls, path: str | Path) -> Model:
        """Read a model file of the command line; its ``prior`` gives the ranges."""
        from .identify import read_ode_model
        ode, prior = read_ode_model(path, with_prior=True)
        missing = [p for p in ode.params if p not in prior]
        if missing:
            raise ValueError(f"the file has no prior for {', '.join(missing)}")
        out = cls.__new__(cls)
        out.ode = ode
        out.ranges = {p: (exact(prior[p][0]), exact(prior[p][1])) for p in ode.params}
        return out

    def __repr__(self) -> str:
        ranges = ", ".join(f"{p} in [{float(a):g}, {float(b):g}]"
                           for p, (a, b) in self.ranges.items())
        return f"<twindex.Model of {', '.join(self.ode.states)}; {ranges}>"

    def problem(self, times: Iterable[Any], data: Any, noise: Any = 1,
                target: str | None = None) -> ODEProblem:
        """The exact problem behind the methods below.

        ``data``: values at ``times``, or ``{observable: values}``. NaN and None are skipped.
        ``noise``: largest possible error, one number or ``{observable: number or values}``.
        """
        times, names = list(times), [name for name, _ in self.ode.observables]
        if not isinstance(data, Mapping):
            if len(names) != 1:
                raise ValueError("say what was measured: data={name: values}, with a name from "
                                 + ", ".join(names))
            data = {names[0]: data}
        rows, bounds = [], []
        for name, values in data.items():
            if name not in names:
                raise ValueError(f"{name!r} is not measured by this model; choose from "
                                 + ", ".join(names))
            values = list(values)
            if len(values) != len(times):
                raise ValueError(f"{name!r} has {len(values)} values for {len(times)} times")
            size = noise[name] if isinstance(noise, Mapping) else noise
            sizes = [size] * len(times) if isinstance(size, (str, int, float, Fraction)) or not (
                hasattr(size, "__iter__")) else list(size)
            if len(sizes) != len(times):
                raise ValueError(f"the noise of {name!r} has {len(sizes)} values for "
                                 f"{len(times)} times")
            for t, y, b in zip(times, values, sizes, strict=True):
                if y is None or (isinstance(y, float) and math.isnan(y)) or y != y:
                    continue
                rows.append((exact(t), name, exact(y)))
                bounds.append(exact(b))
        if not rows:
            raise ValueError("no data")
        index = 0 if target is None else self._index(target)
        same = len(set(bounds)) == 1
        return ODEProblem(self.ode, rows, max(bounds), [self.ranges[p] for p in self.ode.params],
                          index, None if same else bounds)

    def _index(self, name: str) -> int:
        if name not in self.ode.params:
            raise ValueError(f"{name!r} is not a parameter; choose from "
                             + ", ".join(self.ode.params))
        return list(self.ode.params).index(name)

    def best_fit(self, times: Iterable[Any], data: Any, noise: Any = None, *, digits: int = 3,
                 workers: int = 1, max_seconds: float = 3600,
                 progress: Callable[[str], None] | None = None) -> FitLimits:
        """Prove how small the largest miss can be, from below and above.

        Without ``noise`` misses are in the units of the data; with it, in multiples of the noise.
        With ``workers`` above 1 a script needs ``if __name__ == "__main__":``.
        """
        from .search_limit import best_fit
        found = best_fit(self.problem(times, data, 1 if noise is None else noise), digits=digits,
                         workers=workers, max_seconds=max_seconds, progress=progress)
        theta = None if found.theta is None else dict(zip(self.ode.params, found.theta,
                                                          strict=True))
        return FitLimits(found.lower, found.upper, theta, noise is not None, found.boxes,
                         found.numerical, found.refutation, found.witness)

    def range(self, times: Iterable[Any], data: Any, noise: Any, parameter: str, *,
              digits: int = 3, workers: int = 1, max_seconds: float = 3600,
              progress: Callable[[str], None] | None = None) -> Range:
        """Prove between which two values ``parameter`` must lie if the data are to be explained.

        A second proof shows two parameter sets that fit near the two ends, so the range cannot
        be much narrower. ``digits`` sets how close the two proofs come.
        """
        return self._range(self.problem(times, data, noise, parameter), digits=digits,
                           workers=workers, max_seconds=max_seconds, progress=progress)

    def range_of(self, measurements: Any, noise: Any, parameter: str, **options: Any) -> Range:
        """``range`` for rows ``(time, observable, value)`` and one bound or one per row."""
        each = tuple(noise) if isinstance(noise, (list, tuple)) else None
        return self._range(ODEProblem(
            self.ode, measurements, max(each) if each else noise,
            [self.ranges[p] for p in self.ode.params], self._index(parameter), each), **options)

    def _range(self, problem: ODEProblem, **options: Any) -> Range:
        from .search_range import parameter_range
        parameter, found = self.ode.params[problem.target], parameter_range(problem, **options)
        one, two = (None if v is None else dict(zip(self.ode.params, v, strict=True))
                    for v in (found.first, found.second))
        return Range(parameter, found.lower, found.upper, found.cut, found.reaches, one, two,
                     found.empty, found.boxes, found.outer, found.inner)

    def twins(self, times: Iterable[Any], data: Any, noise: Any, parameter: str,
              *, starts: int = 2) -> Twins:
        """Search for two parameter sets that both fit, far apart in ``parameter``."""
        from .identify import identify_ode
        problem = self.problem(times, data, noise, parameter)
        found = identify_ode(self.ode, problem.measurements, problem.epsilon, problem.box,
                             parameter, starts=starts, noise=problem.noise)
        if found.lower is None or found.certificate is None:
            return Twins(parameter, None, None, None, found.certificate)
        one, two = (dict(zip(self.ode.params, map(Fraction, w["theta"]), strict=True))
                    for w in found.certificate["witnesses"])
        return Twins(parameter, one, two, found.lower, found.certificate)


def _show(theta: Mapping[str, Fraction]) -> str:
    return ", ".join(f"{k} = {float(v):.6g}" for k, v in theta.items())


def _save(certificates: Mapping[str, dict[str, Any] | None], folder: str | Path) -> list[Path]:
    from .certificate_files import write_certificate_file
    Path(folder).mkdir(parents=True, exist_ok=True)
    out = []
    for name, cert in certificates.items():
        if cert is not None:
            out.append(Path(folder) / f"{name}.json.gz")
            write_certificate_file(cert, out[-1])
    return out


@dataclass(frozen=True)
class FitLimits:
    """Largest miss of the best possible fit: above ``lower``, at most ``upper``."""

    lower: Fraction | None
    upper: Fraction | None
    parameters: dict[str, Fraction] | None
    in_noise_units: bool
    boxes: int
    numerical: float
    refutation: dict[str, Any] | None
    witness: dict[str, Any] | None

    @property
    def can_fit(self) -> bool | None:
        """Can the model explain the data within the noise? None if undecided or without noise."""
        if not self.in_noise_units:
            return None
        if self.upper is not None and self.upper <= 1:
            return True
        return False if self.lower is not None and self.lower >= 1 else None

    def save(self, folder: str | Path) -> list[Path]:
        """Write the certificates, for ``twindex check``."""
        return _save({"no-better-fit": self.refutation, "best-fit": self.witness}, folder)

    def __str__(self) -> str:
        unit = " times the noise" if self.in_noise_units else ""
        out = []
        if self.lower:
            out.append("PROVED: no parameters in the ranges keep every miss within "
                       f"{_decimal(self.lower)}{unit}.")
        if self.upper is not None and self.parameters:
            out.append(f"PROVED: some keep every miss within {_decimal(self.upper)}{unit}: "
                       f"{_show(self.parameters)} (rounded).")
        if self.lower is None:
            out.append("NOT PROVED that nothing fits better; numerically the best largest miss is "
                       f"{self.numerical:.6g}{unit}.")
        if self.can_fit is not None:
            out.append("So the model " + ("can" if self.can_fit else "CANNOT")
                       + " explain these data within the noise.")
        return "\n".join(out)


@dataclass(frozen=True)
class Twins:
    """Two parameter sets that both fit the data, or ``None`` if none were proved."""

    parameter: str
    first: dict[str, Fraction] | None
    second: dict[str, Fraction] | None
    gap: Fraction | None
    certificate: dict[str, Any] | None

    def __bool__(self) -> bool:
        return self.gap is not None

    def save(self, folder: str | Path) -> list[Path]:
        """Write the certificate, for ``twindex check``."""
        return _save({"twins": self.certificate}, folder)

    def __str__(self) -> str:
        if not self:
            return (f"No twins in {self.parameter} were proved. That is not a proof that the data "
                    "determine it.")
        assert self.first and self.second and self.gap is not None
        return (f"PROVED: these data cannot pin down {self.parameter}. Both of these fit every "
                f"measurement within the noise:\n  {_show(self.first)}\n  {_show(self.second)}\n"
                f"So any estimate of {self.parameter} can be off by {float(self.gap) / 2:.4g} or "
                "more in the worst case (rounded).")


@dataclass(frozen=True)
class Range:
    """Where ``parameter`` must lie if the model is to explain the data within the noise."""

    parameter: str
    lower: Fraction
    upper: Fraction
    cut: tuple[bool, bool]             # which ends were proved; the others are the model's range
    reaches: tuple[bool, bool]         # numerically, the fits go on to that end of the range
    first: dict[str, Fraction] | None  # these two fit, near the two ends
    second: dict[str, Fraction] | None
    empty: bool                        # proved: nothing fits
    boxes: int
    outer: dict[str, Any] | None
    inner: dict[str, Any] | None

    def save(self, folder: str | Path) -> list[Path]:
        """Write the certificates, for ``twindex check``."""
        return _save({"nothing-outside": self.outer, "both-fit": self.inner}, folder)

    def __str__(self) -> str:
        p, low, high = self.parameter, _decimal(self.lower), _decimal(self.upper)
        if self.empty:
            return "PROVED: no parameters in the ranges explain these data within the noise."
        said = ([f"at least {low}"] if self.cut[0] else []) + (
            [f"at most {high}"] if self.cut[1] else [])
        out = []
        if said:
            out.append(f"PROVED: if the model explains these data, {p} is {' and '.join(said)}.")
        for cut, reaches, name, end in zip(self.cut, self.reaches, ("lower", "upper"), (low, high),
                                           strict=True):
            if not cut:
                out.append(f"The data give no {name} limit inside the range you set ({end})."
                           if reaches else f"NOT PROVED: a {name} limit for {p}.")
        if self.first and self.second:
            out.append(f"PROVED: the range cannot be narrower than {float(self.first[p]):.10g} to "
                       f"{float(self.second[p]):.10g} (rounded). Both of these fit:\n"
                       f"  {_show(self.first)}\n  {_show(self.second)}")
        return "\n".join(out)


def _decimal(v: Fraction) -> str:
    from decimal import Decimal
    text = format(Decimal(v.numerator) / Decimal(v.denominator), "f")
    return text.rstrip("0").rstrip(".") if "." in text else text
