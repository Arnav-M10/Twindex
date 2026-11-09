"""Templates must generate checked evidence, and design claims stay pair-specific."""
import json
from pathlib import Path

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.design import design_ode
from twindex.identify import read_ode_model
from twindex.measurement import rank_measurement_times
from twindex.ode import ODEModel


@pytest.mark.parametrize('name', ['sir', 'pk2', 'enzyme', 'michaelis_menten', 'hill_repression',
                                  'predator_prey_holling', 'seasonal_sir'])
def test_templates_end_to_end(name):
    root = Path('examples/ode_templates')
    md = json.loads((root / f'{name}.manifest.json').read_text())
    model = read_ode_model(root / md['model'])
    assert set(md['units']) == set(model.user_states + model.params)
    result = design_ode(model, None, md['epsilon'], md['box'], md['candidate_times'],
                        md['target'], nominal=md['nominal'],
                        measurement_times=md['measurement_times'], observable=md['observable'],
                        future_noise=md['future_noise'], starts=1, max_iter=8,
                        fit_options=md.get('fit_options', dict(segments=2, degree=10,
                                                               max_segments=4, max_degree=14)))
    assert result.identification.report.verdict is Verdict.VALID
    assert check_certificate(result.identification.certificate).verdict is Verdict.VALID
    assert 'Synthetic numerical integration' in result.data_construction
    if result.identification.status == 'certified_pair':
        assert result.ranking and all('separates_twins' in r for r in result.ranking)


def test_wrapper_pair_and_horizon():
    model = ODEModel(['u'], ['a', 'b'], ['a+b'], ['0'])
    result = design_ode(model, [(1, 'u', 1)], '1/100', [(0, 1), (0, 1)], [0, 1],
                        estimate=['1/2', '1/2'], starts=1, max_iter=10)
    assert result.identification.status == 'certified_pair'
    assert result.typed().lower == result.identification.lower
    assert result.typed().upper is None
    assert result.ranking
    with pytest.raises(ValueError, match='horizon'):
        design_ode(model, [(1, 'u', 1)], '1/100', [(0, 1), (0, 1)], [2])


def test_future_bound_is_explicit():
    from tests.test_measurement import example
    p, pair = example()
    assert rank_measurement_times(p, pair, [1], future_noise='1/10')[0]['separates_twins']
    assert not rank_measurement_times(p, pair, [1], future_noise='1')[0]['separates_twins']
    with pytest.raises(ValueError, match='positive'):
        rank_measurement_times(p, pair, [1], future_noise='0')
