"""Discrimination ranks are heuristic; only strict disjoint noise tubes separate twins."""
from fractions import Fraction as Q

import pytest

from twindex.measurement import observable_error, rank_measurement_times
from twindex.ode import ODECandidate, ODEModel, ODEProblem, check_witness_ode
from twindex.poly import Poly


def up_to_rounding(value, exact):
    """Checker bounds are rounded UP to dyadics (2**-96 steps): never below exact."""
    return exact <= value <= exact + Q(1, 2**80)


def example():
    model = ODEModel(['u'], ['a'], ['a'], [0], {'u': 'u', 'offset': '2*u+3'})
    problem = ODEProblem(model, ((Q(0), 'u', Q(0)),), Q(1, 10), ((0, 1),))
    pair = [((Q(a),), ODECandidate((Q(0), Q(1)), ((Poly([0, a]),),), Q('.001')))
            for a in (0, 1)]
    return problem, pair


def test_ranking_and_exact_strict_separation():
    p, pair = example()
    rows = rank_measurement_times(p, pair, [0, Q(1, 5), 1], observables=['u'])
    assert [r['time'] for r in rows] == [1, Q(1, 5), 0]
    assert rows[0]['score'] == 10 and rows[0]['separates_twins']
    assert rows[0]['error_bounds'] == (0, 0)
    assert not rows[1]['separates_twins']  # equality at exactly 2 epsilon
    assert not rows[2]['separates_twins']
    # Both fixed twins fit the old measurements. No assertion about other parameters.
    assert rows[1]['difference'] == 2*p.epsilon


def test_affine_observable_weights_and_nonzero_error():
    p, pair = example()
    c = ODECandidate((Q(0), Q(1)), ((Poly([Q('.00001'), 1]),),), Q('.001'), (Q(2),))
    r = check_witness_ode(p, [1], c).to_dict()
    assert up_to_rounding(observable_error(p.model, c, 'offset', Q(1), r), Q('.00002'))
    assert rank_measurement_times(p, pair, [1])[0]['observable'] == 'offset'


@pytest.mark.parametrize('times', [[-1], [Q(2)], [.5]])
def test_outside_horizon_and_float_times_rejected(times):
    p, pair = example()
    with pytest.raises((ValueError, TypeError)):
        rank_measurement_times(p, pair, times)


def test_failed_replay_cannot_produce_separation_claim():
    p, pair = example()
    pair[0] = ((Q(2),), pair[0][1])
    with pytest.raises(ValueError, match='VALID pair'):
        rank_measurement_times(p, pair, [1])


def test_candidate_error_prevents_false_separation_at_boundary():
    p, pair = example()
    pair[1] = ((Q(1),), ODECandidate((Q(0), Q(1)),
                                    ((Poly([Q('.00001'), 1]),),), Q('.001')))
    row = rank_measurement_times(p, pair, [Q(1, 5)], observables=['u'])[0]
    assert row['difference'] > 2 * p.epsilon
    assert row['error_bounds'][0] == 0
    assert up_to_rounding(row['error_bounds'][1], Q('.00001'))
    assert not row['separates_twins']
