"""Copy the ODE templates into the package, with deterministic synthetic data.

    PYTHONPATH=. python scripts/package_templates.py

For each examples/ode_templates/<name>.json + manifest this writes
twindex/data/templates/<name>/{model.json,manifest.json,data.csv}. data.csv
holds numerical integrations of the manifest's nominal parameters, rounded to
12 decimals, exactly as `design_ode` builds them. tests/test_templates_cli.py
checks that the packaged copies match the examples.
"""
import json
from fractions import Fraction
from pathlib import Path

from twindex.identify import read_ode_model
from twindex.ode import ODEProblem
from twindex.rational import format_rational, parse_rational
from twindex.solver_ode import ode_forward

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'examples/ode_templates'
TARGET = ROOT / 'twindex/data/templates'


def data_rows(model, md):
    schedule = tuple((parse_rational(t), md['observable'], Fraction(0))
                     for t in md['measurement_times'])
    box = tuple(tuple(ab) for ab in md['box'])
    problem = ODEProblem(model, schedule, md['epsilon'], box, model.params.index(md['target']))
    values = ode_forward(problem)(tuple(parse_rational(v) for v in md['nominal']))
    # 12-decimal strings are exact rationals, and readable in a CSV.
    return [(t, md['observable'], f'{float(v):.12f}'.rstrip('0').rstrip('.'))
            for (t, _, _), v in zip(schedule, values, strict=True)]


def main():
    for manifest in sorted(SOURCE.glob('*.manifest.json')):
        name = manifest.name.removesuffix('.manifest.json')
        md = json.loads(manifest.read_text())
        model = read_ode_model(SOURCE / md['model'])
        out = TARGET / name
        out.mkdir(parents=True, exist_ok=True)
        (out / 'model.json').write_text((SOURCE / md['model']).read_text())
        (out / 'manifest.json').write_text(manifest.read_text())
        lines = ['t,observable,y'] + [f'{format_rational(t)},{o},{y}'
                                       for t, o, y in data_rows(model, md)]
        (out / 'data.csv').write_text('\n'.join(lines) + '\n')
        print(name, len(lines) - 1, 'rows')


if __name__ == '__main__':
    main()
