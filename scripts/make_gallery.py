"""Regenerate the twins gallery: one certified pair and figure per ODE template.

    PYTHONPATH=. python scripts/make_gallery.py

Writes examples/gallery/<name>.json (replayable with `twindex check`) and
docs/assets/gallery/<name>.png. Data are synthetic numerical integrations of
each template's nominal parameters, as recorded in its manifest.
"""
import json
import shutil
import sys
import tempfile
from pathlib import Path

from twindex.checker import Verdict, check_certificate
from twindex.design import design_ode
from twindex.identify import read_ode_model

ROOT = Path(__file__).resolve().parents[1]
# hill_repression and seasonal_sir also certify, but the current search only
# finds twins about 1e-12 apart there, which is not worth a picture.
TEMPLATES = ['michaelis_menten', 'predator_prey_holling', 'pk2', 'enzyme', 'sir']


def build(name):
    root = ROOT / 'examples/ode_templates'
    md = json.loads((root / f'{name}.manifest.json').read_text())
    model = read_ode_model(root / md['model'])
    with tempfile.TemporaryDirectory() as tmp:
        result = design_ode(
            model, None, md['epsilon'], md['box'], md['candidate_times'], md['target'],
            nominal=md['nominal'], measurement_times=md['measurement_times'],
            observable=md['observable'], future_noise=md['future_noise'], starts=1,
            max_iter=8, output=tmp,
            fit_options=md.get('fit_options', dict(segments=2, degree=10,
                                                   max_segments=4, max_degree=14)))
        ident = result.identification
        if ident.status != 'certified_pair':
            return name, ident.status, None
        cert = ident.certificate
        assert check_certificate(cert).verdict is Verdict.VALID
        (ROOT / f'examples/gallery/{name}.json').write_text(json.dumps(cert, indent=1) + '\n')
        shutil.copy(Path(tmp) / 'observations.png', ROOT / f'docs/assets/gallery/{name}.png')
        thetas = [w['theta'] for w in cert['witnesses']]
        return name, ident.status, (model.params, thetas, cert['claim']['gap'], md)


if __name__ == '__main__':
    names = sys.argv[1:] or TEMPLATES
    for name, status, info in map(build, names):
        print(name, status, '' if info is None else info[2])
