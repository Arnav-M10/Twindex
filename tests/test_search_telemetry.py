"""Diagnostics must agree with independently replayed evidence and partition accounting."""
from fractions import Fraction as F

from twindex.checker import Verdict, check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.poly import Poly
from twindex.search_ode_bounds import sivia_ode


def test_partition_accounting_and_no_proof_change():
    p = ODEProblem(ODEModel(['x'], ['a'], ['a'], ['0']),
                   ((F(1), 'x', F(2)),), F(1, 4), ((F(0), F(4)),))

    def candidate(p, box):
        return ODECandidate((F(0), F(1)), ((Poly([0, sum(box[0])/2]),),), F(10))

    stats = {}
    cert, report = sivia_ode(p, max_leaves=8, candidate_factory=candidate, telemetry=stats)
    plain, _ = sivia_ode(p, max_leaves=8, candidate_factory=candidate)
    assert cert == plain
    assert check_certificate(cert).verdict is Verdict.VALID
    assert stats['outside_boxes'] == report.details['outside_leaves']
    assert stats['upper'] == report.details['upper']
    assert stats['hull'] == report.details['hull']
    assert F(stats['excluded_volume'])+F(stats['unresolved_volume']) == 4
    assert stats['processed_boxes'] == 2*stats['leaf_boxes']-1
    assert stats['outside_boxes']+stats['unresolved_boxes'] == stats['leaf_boxes']
    assert stats['history'][-1]['upper'] == stats['upper']
    assert stats['termination_reason'] == 'max_leaves'
    assert stats['times_seconds']['final_replay'] >= 0
    assert stats['lower'] is None


def test_failed_generation_retains_every_box_and_records_reason(tmp_path):
    import json

    p = ODEProblem(ODEModel(['x'], ['a'], ['a'], ['0']),
                   ((F(1), 'x', F(2)),), F(1, 4), ((F(0), F(4)),))

    def fail(*args):
        raise RuntimeError('test integration failure')

    path = tmp_path/'search_telemetry.json'
    _, r = sivia_ode(p, max_leaves=4, candidate_factory=fail, telemetry=path)
    stats = json.loads(path.read_text())
    assert r.verdict is Verdict.VALID
    assert stats['rejections']['RuntimeError: test integration failure'] == 7
    assert stats['unresolved_volume'] == '4' and stats['excluded_volume'] == '0'
    assert stats['upper'] == '4' and stats['certificate_bytes'] > 0


def test_identification_reports_only_checked_lower_and_no_box_partition(tmp_path):
    import json

    from twindex.identify import identify_ode

    stats = {}
    result = identify_ode(ODEModel(['x'], ['a'], ['a'], ['0']),
                          [('1', 'x', '1')], '1/100', [('1', '1')],
                          starts=1, max_iter=2, telemetry=stats, output=tmp_path,
                          fit_options=dict(segments=1, degree=2, max_segments=1, max_degree=2))
    assert result.status == 'witness_only'
    assert stats['lower'] is None and stats['upper'] is None
    assert stats['box_counts'] is None and stats['volumes'] is None
    saved = json.loads(result.paths['telemetry'].read_text())
    assert saved['replay_verdict'] == 'VALID'
    assert saved['times_seconds']['final_replay'] >= 0
