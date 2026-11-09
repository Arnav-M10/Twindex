"""Policies change proposals, never partition coverage or exact replay."""
from fractions import Fraction as F

import pytest

from twindex.branching import POLICIES, choose_axis
from twindex.checker import Verdict, check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.poly import Poly
from twindex.search_ode_bounds import sivia_ode


def test_scaled_widths_targets_fixed_axes_and_deterministic_ties():
    prior = ((F(0), F(100)), (F(0), F(1)), (F(0), F(0)))
    box = ((F(0), F(10)), (F(0), F(1)), (F(0), F(0)))
    assert choose_axis(box, prior, 0) == 0
    assert choose_axis(box, prior, 0, 'normalized-width') == 1
    assert choose_axis(prior, prior, 1, 'target-weighted') == 1
    assert choose_axis(prior, prior, 2, 'target-weighted') != 2
    assert choose_axis(((F(1), F(1)),), ((F(1), F(1)),), 0) is None
    tied = ((F(0), F(1)),)*2
    assert choose_axis(tied, tied, 1) == 0
    assert choose_axis(tied, tied, 1, target_ties=True) == 1


def test_sensitivity_and_nonfinite_failed_probe_fallback():
    box = ((F(0), F(1)),)*2
    assert choose_axis(box, box, 0, 'sensitivity-guided',
                       forward=lambda t: [t[0]+100*t[1]]) == 1
    for forward in (lambda t: [float('nan')], lambda t: []):
        assert choose_axis(box, box, 0, 'sensitivity-guided', forward=forward) == 0

    def fail(t):
        raise RuntimeError('integration failed')
    assert choose_axis(box, box, 0, 'sensitivity-guided', forward=fail) == 0
    with pytest.raises(ValueError):
        choose_axis(box, box, 0, 'unknown')


@pytest.mark.parametrize('policy', POLICIES)
def test_every_policy_retains_analytic_compatible_set_and_replays(policy):
    p = ODEProblem(ODEModel(['x'], ['a', 'b'], ['a+2*b'], ['0']),
                   ((F(1), 'x', F(2)),), F(1, 4), ((F(0), F(4)), (F(0), F(1))))

    def factory(p, box):
        a, b = [sum(bs)/2 for bs in box]
        return ODECandidate((F(0), F(1)), ((Poly([0, a+2*b]),),), F(10))

    cert, r = sivia_ode(p, max_leaves=8, candidate_factory=factory, branching_policy=policy)
    assert check_certificate(cert).verdict is Verdict.VALID
    # a=0,b=1 and a=9/4,b=0 are compatible; no policy may discard either.
    lo, hi = map(F, r.details['hull'])
    assert lo == 0 and hi >= F(9, 4)
    assert F(r.details['upper']) >= F(9, 4)


def test_fixed_prior_stays_unresolved_without_forged_split():
    p = ODEProblem(ODEModel(['x'], ['a'], ['a'], ['0']),
                   ((F(1), 'x', F(1)),), F(1, 4), ((F(1), F(1)),))
    cert, r = sivia_ode(p, candidate_factory=lambda p, b: None)
    assert cert['paving'] == {'status': 'unresolved'}
    assert not r.details['empty'] and r.details['upper'] == '0'


@pytest.mark.parametrize('policy', POLICIES)
def test_pde_policies_replay_full_prior(policy):
    from pathlib import Path

    from twindex.certificate import parse_certificate, read_certificate_json
    from twindex.search import sivia

    frozen = read_certificate_json(Path('benchmarks/frozen/pde.json'))
    p = parse_certificate(frozen).problem
    cert = sivia(p, max_leaves=4, branching_policy=policy)
    r = check_certificate(cert)
    assert r.verdict is Verdict.VALID
    assert F(r.details['certified_upper']) >= F(frozen['claim']['gap'])
