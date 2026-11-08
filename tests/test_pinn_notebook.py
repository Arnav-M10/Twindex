"""Run the notebook's actual proof cells without its optional Torch dependency."""
import json
from fractions import Fraction
from pathlib import Path

from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate

ROOT = Path(__file__).resolve().parents[1]


def test_notebook_proof_cells(tmp_path, monkeypatch):
    notebook = json.loads((ROOT / 'notebooks/pinn_twin.ipynb').read_text(encoding='utf-8'))
    monkeypatch.chdir(tmp_path)
    namespace = {'__name__': '__notebook_test__'}
    cells = [c for c in notebook['cells'] if c['cell_type'] == 'code'
             and 'twindex' in c['metadata'].get('tags', [])]
    assert len(cells) == 2
    for cell in cells:
        exec(compile(''.join(cell['source']), 'pinn_twin.ipynb', 'exec'), namespace)
    pair = load_certificate(tmp_path / 'pinn_twin_evidence/pair.json')
    truth = load_certificate(tmp_path / 'pinn_twin_evidence/truth.json')
    assert pair.problem == truth.problem
    saved_pair = load_certificate(ROOT / 'notebooks/pinn_twin_evidence/pair.json')
    saved_truth = load_certificate(ROOT / 'notebooks/pinn_twin_evidence/truth.json')
    # Floating solves and least-squares compensation can change both candidate
    # coefficients and rounded nuisance parameters across BLAS implementations.
    # Replay each proof independently and check the exact scientific claim.
    for certificate in (pair, truth, saved_pair, saved_truth):
        assert certificate.problem == pair.problem
        assert check_certificate(certificate, depth=4).verdict is Verdict.VALID
    for certificate in (pair, saved_pair):
        assert certificate.kind == 'pair'
        assert certificate.gap == 1000
        assert {w.theta[0] for w in certificate.witnesses} == {Fraction(0), Fraction(1000)}
    for certificate in (truth, saved_truth):
        assert certificate.kind == 'witness'
        assert certificate.witnesses[0].theta == (Fraction(500),) * 4
    assert pair.problem.box == ((Fraction(0), Fraction(1000)),) * 4
    assert pair.problem.target == 0
    assert pair.problem.epsilon == Fraction(1, 1000)
    assert len(pair.problem.sensors) == 5
    assert pair.gap == 1000
    for witness in namespace['report'].details['witnesses']:
        assert Fraction(witness['details']['rho']) / 8 <= pair.problem.epsilon / 10


def test_notebook_has_executed_training_and_figure():
    notebook = json.loads((ROOT / 'notebooks/pinn_twin.ipynb').read_text(encoding='utf-8'))
    code = [c for c in notebook['cells'] if c['cell_type'] == 'code']
    assert all(c['execution_count'] is not None for c in code)
    assert not any(o['output_type'] == 'error' for c in code for o in c['outputs'])
    training = next(c for c in code if 'torch' in c['metadata'].get('tags', []))
    assert 'PINN theta_hat:' in ''.join(
        ''.join(o.get('text', [])) for o in training['outputs'])
    assert any('image/png' in o.get('data', {}) for c in code for o in c['outputs'])
