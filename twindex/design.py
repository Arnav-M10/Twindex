"""Untrusted discovery loop: identify twins, then rank measurements of those twins."""
from dataclasses import dataclass
from fractions import Fraction

from .identify import ODEIdentification, identify_ode
from .measurement import rank_measurement_times
from .ode import ODEProblem, parse_certificate_ode
from .rational import parse_rational
from .results import CertifiedResult, Inconclusive


@dataclass
class ODEDesign:
    identification: ODEIdentification
    measurements: tuple
    ranking: list
    data_construction: str

    def typed(self, *, depth: int = 6) -> CertifiedResult | Inconclusive:
        """Type the identification proof; measurement ranking remains heuristic."""
        return self.identification.typed(depth=depth)


def design_ode(model, measurements, epsilon, box, candidate_times, target=0, *,
               nominal=None, measurement_times=None, observable=None, future_noise=None,
               **identify_options):
    """Identify supplied data (or generate explicitly synthetic numerical data).

    With measurements=None, supply nominal, measurement_times and observable.
    Generated values are numerical integration samples rounded to 12 decimals,
    never exact nominal solutions. Candidate times must lie in both certified
    horizons, even for supplied data. To suggest later experiments, provide
    witnesses certified over that later horizon separately to the ranking API.
    Only a freshly VALID pair is ranked. Scores are heuristic; separates_twins
    excludes at least one of these fixed twins for every future datum at the
    chosen bound. No global reduction, uniqueness or optimality is claimed.
    """
    if future_noise is not None:
        future_noise = parse_rational(future_noise)
        if future_noise <= 0:
            raise ValueError("future_noise must be positive")
    times = tuple(parse_rational(t) for t in candidate_times)
    if measurements is None:
        from .solver_ode import ode_forward
        if nominal is None or measurement_times is None or observable is None:
            raise ValueError('synthetic data require nominal, measurement_times and observable')
        schedule = tuple((parse_rational(t), observable, Fraction(0)) for t in measurement_times)
        if isinstance(target, str):
            index = model.params.index(target)
        else:
            index = target
        p = ODEProblem(model, schedule, epsilon, tuple(box), index)
        exact_nominal = tuple(parse_rational(v) for v in nominal)
        if len(exact_nominal) != model.num_params or any(
                not a <= t <= b for t, (a, b) in zip(exact_nominal, p.box, strict=True)):
            raise ValueError('nominal must lie in the prior with one value per parameter')
        vals = ode_forward(p)(exact_nominal)
        measurements = tuple((t, name, Fraction(f'{float(v):.12f}'))
                             for (t, name, _), v in zip(schedule, vals, strict=True))
        construction = ('Synthetic numerical integration at nominal parameters, '
                        'rounded to 12 decimals.')
        identify_options.setdefault('estimate', exact_nominal)
    else:
        measurements = tuple(measurements)
        construction = 'User-supplied observations; measurement interpretation and bounds assumed.'
    horizon = max(parse_rational(t) for t, _, _ in measurements)
    if any(t < 0 or t > horizon for t in times):
        raise ValueError('candidate times must lie within the measured horizon')
    result = identify_ode(model, measurements, epsilon, box, target, **identify_options)
    ranking = []
    if result.status == 'certified_pair':
        _, problem, pair, _ = parse_certificate_ode(result.certificate)
        ranking = rank_measurement_times(problem, pair, times, future_noise=future_noise)
    return ODEDesign(result, measurements, ranking, construction)
