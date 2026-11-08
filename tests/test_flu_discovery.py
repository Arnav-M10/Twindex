"""Reconstruct the saved future separation using exact replay, not plotted floats."""
import json
from fractions import Fraction as F
from pathlib import Path

from studies.flu_1978 import N_BOYS, problem
from studies.flu_1978_next import future_bound
from twindex.checker import Verdict
from twindex.measurement import observable_error, observable_value
from twindex.ode import check_pair_ode, check_witness_ode, parse_certificate_ode


def test_saved_five_day_twins_separate_and_both_fail_sixth_count():
    root = Path(__file__).resolve().parents[1] / 'docs' / 'demo' / 'certs'
    cert = json.loads((root / 'r0_pair_day05_extended.json').read_text())
    _, prob, twins, gap = parse_certificate_ode(cert)
    assert len(prob.measurements) == 5 and prob.horizon == 4
    assert all(c.breaks[-1] == 13 for _, c in twins)
    rep = check_pair_ode(prob, *twins, gap)
    assert rep.verdict is Verdict.VALID
    values = [observable_value(prob.model, c, 'I', F(5)) for _, c in twins]
    errors = [observable_error(prob.model, c, 'I', F(5), r)
              for (_, c), r in zip(twins, rep.details['witnesses'], strict=True)]
    # The future allowance uses predictions only, not the real sixth count.
    noise = future_bound(max(values))
    assert abs(values[0] - values[1]) > 2 * noise + sum(errors)
    assert noise * N_BOYS > 60
    # Historical allowance is distinct; both actual incompatibilities replay.
    for th, c in twins:
        assert check_witness_ode(problem(6), th, c).verdict is Verdict.INVALID
