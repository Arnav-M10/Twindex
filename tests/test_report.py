"""Report claims always follow fresh exact replay, across every pair backend."""
import hashlib
import json
from pathlib import Path

import pytest

from twindex.checker import Verdict
from twindex.cli import main
from twindex.report import write_report

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('path', [
    'examples/regression_pair.json', 'examples/study/2d/twins_2d_pair.json',
    'examples/study/heat/twins_heat_pair.json', 'examples/study/ode/sir_pair.json'])
def test_backend_reports(path, tmp_path):
    assert write_report(ROOT / path, tmp_path).verdict is Verdict.VALID
    text = (tmp_path / 'report.md').read_text()
    assert 'Certified L =' in text and 'No U claimed' in text
    assert (tmp_path / 'observations.png').read_bytes().startswith(b'\x89PNG')
    digest = hashlib.sha256((tmp_path / 'certificate.json').read_bytes()).hexdigest()
    assert digest in text


def test_replaying_corruption_cannot_preserve_certified_L(tmp_path):
    cert = json.loads((ROOT / 'examples/study/ode/sir_pair.json').read_text())
    write_report(cert, tmp_path)
    cert['claim']['gap'] = '1'
    assert write_report(cert, tmp_path).verdict is Verdict.INVALID
    assert 'Certified L =' not in (tmp_path / 'report.md').read_text()
    cert['witnesses'][0]['delta'] = '1/1000000000000000000000000'
    cert['claim']['gap'] = '11/50'
    assert write_report(cert, tmp_path).verdict is Verdict.INCONCLUSIVE
    assert 'Certified L =' not in (tmp_path / 'report.md').read_text()
    cert['problem']['unknown'] = 1
    assert write_report(cert, tmp_path).verdict is Verdict.INVALID
    assert not (tmp_path / 'observations.png').exists()


def test_callable_source_and_numerical_forward_are_separate(tmp_path):
    cert = json.loads((ROOT / 'examples/regression_pair.json').read_text())
    rep = write_report(lambda: cert, tmp_path, forward=lambda theta: [999] * 5)
    assert rep.verdict is Verdict.VALID
    text = (tmp_path / 'report.md').read_text()
    assert 'numerical only' in text


def test_mismatched_numerical_evidence_rejected(tmp_path):
    cert = json.loads((ROOT / 'examples/study/ode/sir_pair.json').read_text())
    from twindex.general import audit_model
    from twindex.ode import parse_certificate_ode
    from twindex.solver_ode import ode_forward
    _, prob, _, _ = parse_certificate_ode(cert)
    audit = audit_model(ode_forward(prob), [y for _, _, y in prob.measurements], prob.box,
                        prob.epsilon, starts=1, max_iter=2)
    assert write_report(cert, tmp_path, numerical_audit=audit).verdict is Verdict.VALID
    audit.problem['data'][0] += 1
    with pytest.raises(ValueError, match='does not match'):
        write_report(cert, tmp_path, numerical_audit=audit)


def test_cli_report_exit_codes(tmp_path):
    assert main(['report', str(ROOT / 'examples/regression_pair.json'),
                 '--output', str(tmp_path)]) == 0
    assert main(['report', str(ROOT / 'examples/study/ode/pk_incompatible.json'),
                 '--output', str(tmp_path)]) == 1


def test_ode_physical_curves_observable_groups_and_tubes(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    cert = json.loads((ROOT / 'examples/study/ode/sir_pair.json').read_text())
    # A second observed quantity at zero retains the same certified pair.
    cert['problem']['model']['observables']['total'] = 'S+I'
    cert['problem']['measurements'].append(['0', 'total', '1'])
    saved = []
    original = Figure.savefig

    def capture(fig, *args, **kwargs):
        saved.append(fig)
        return original(fig, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', capture)
    assert write_report(cert, tmp_path).verdict is Verdict.VALID
    fig = saved[-1]
    assert len(fig.axes) == 4  # two observables, misfit panel, parameter plane
    misfit = fig.axes[2]
    assert misfit.get_ylabel() == 'misfit / noise bound'
    assert misfit.get_title() == 'Both twins stay inside the grey band at every measurement'
    for container in misfit.containers:  # each twin's points lie inside [-1, 1]
        assert all(abs(y) <= 1 for y in container.lines[0].get_ydata())
    for ax, name in zip(fig.axes[:2], ('I', 'total'), strict=True):
        assert ax.get_xlabel() == 'Time t' and ax.get_ylabel() == name
        assert sum(len(line.get_xdata()) > 100 for line in ax.lines) == 2
        assert sum(c.__class__.__name__ == 'FillBetweenPolyCollection'
                   or c.__class__.__name__ == 'PolyCollection' for c in ax.collections) == 2
    assert 'both fit every measurement (proved)' in fig._suptitle.get_text()
    assert 'not an upper bound' in fig._suptitle.get_text()


def test_ode_report_starts_with_plain_words(tmp_path):
    write_report(ROOT / 'examples/gallery/sir.json', tmp_path)
    text = (tmp_path / 'report.md').read_text()
    head = text.split('## ')[0]
    assert ('**In plain words:** two parameter sets, one with R0 = 1 and one with R0 = 3, '
            'both reproduce every measurement') in head
    assert 'better than ±1 in the worst case' in head and '*at least*' in head
    assert '| t=0, I | 0.01 | 1/100 |' in text


def test_ode_report_with_many_measurements(tmp_path):
    """More than 12 measurements: the misfit panel drops tick labels, never crashes."""
    cert = json.loads((ROOT / 'examples/gallery/sir.json').read_text())
    ms = cert['problem']['measurements']
    cert['problem']['measurements'] = (ms * (13 // len(ms) + 1))[:13]
    path = tmp_path / 'many.json'
    path.write_text(json.dumps(cert))
    write_report(path, tmp_path / 'out')
    assert (tmp_path / 'out' / 'report.md').exists()


def test_float_plot_curves_match_exact_evaluation():
    """The plot samples observables in floats; they must agree with exact values."""
    from fractions import Fraction

    from twindex.checker import check_certificate
    from twindex.measurement import observable_error, observable_value
    from twindex.ode import parse_certificate_ode
    from twindex.report import _observable_curve

    cert = json.loads((ROOT / 'examples/study/ode/sir_pair.json').read_text())
    cert['problem']['model']['observables']['total'] = '2*S + I - 1/3'
    _, problem, witnesses, _ = parse_certificate_ode(cert)
    replay = check_certificate(cert).to_dict()
    cand = witnesses[0][1]
    detail = replay['details']['witnesses'][0]
    model = problem.model
    for name in ('I', 'total'):
        grid, vals, bounds = _observable_curve(model, cand, name, detail, 8)
        assert len(grid) == 9 * (len(cand.breaks) - 1)
        for t, v, e in list(zip(grid, vals, bounds, strict=True))[::5]:
            exact_t = Fraction(t)
            k = max(k for k, a in enumerate(cand.breaks[:-1]) if a <= exact_t)
            exact_t = min(max(exact_t, cand.breaks[k]), cand.breaks[k + 1])
            assert v == pytest.approx(float(observable_value(
                model, cand, name, exact_t)), rel=1e-9, abs=1e-12)
            assert e == pytest.approx(float(observable_error(
                model, cand, name, exact_t, detail)), rel=1e-9, abs=1e-15)
