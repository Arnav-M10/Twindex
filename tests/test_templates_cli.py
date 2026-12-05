"""`twindex template`: packaged copies match the examples and the printed command works."""
import json
import os
import shlex
from importlib.resources import files
from pathlib import Path

from twindex.cli import main

ROOT = Path(__file__).resolve().parents[1]
PACKAGED = files('twindex').joinpath('data', 'templates')


def test_packaged_templates_match_examples():
    examples = sorted(p.name.removesuffix('.manifest.json')
                      for p in (ROOT / 'examples/ode_templates').glob('*.manifest.json'))
    assert sorted(e.name for e in PACKAGED.iterdir() if e.is_dir()) == examples
    for name in examples:
        md = json.loads((ROOT / f'examples/ode_templates/{name}.manifest.json').read_text())
        assert json.loads(PACKAGED.joinpath(name, 'manifest.json').read_text()) == md
        assert json.loads(PACKAGED.joinpath(name, 'model.json').read_text()) == json.loads(
            (ROOT / 'examples/ode_templates' / md['model']).read_text())
        rows = PACKAGED.joinpath(name, 'data.csv').read_text().splitlines()
        assert rows[0] == 't,observable,y'
        assert [r.split(',')[0] for r in rows[1:]] == md['measurement_times']


def test_template_list_and_unknown(capsys):
    assert main(['template']) == 0
    listing = capsys.readouterr().out
    assert 'michaelis_menten' in listing and 'Vmax/Km' in listing
    assert main(['template', 'nope']) == 1
    assert 'choose one of' in capsys.readouterr().out


def test_template_writes_files_and_a_command_that_works(tmp_path, capsys):
    folder = tmp_path / 'pk'
    assert main(['template', 'pk2', '--output', str(folder)]) == 0
    out = capsys.readouterr().out
    assert (folder / 'model.json').exists() and (folder / 'data.csv').exists()
    assert 'synthetic' in out
    command = out.strip().splitlines()[-1].strip()
    argv = shlex.split(command, posix=os.name != 'nt')  # keep Windows backslashes
    assert argv[:2] == ['twindex', 'ode']
    assert main(argv[1:] + ['--starts', '1', '--max-iter', '20']) == 0
    assert 'VALID: proved that these data cannot pin down k10.' in capsys.readouterr().out


def test_target_all_prints_one_line_per_parameter(tmp_path, capsys):
    folder = tmp_path / 'pk'
    assert main(['template', 'pk2', '--output', str(folder)]) == 0
    capsys.readouterr()
    assert main(['ode', str(folder / 'model.json'), str(folder / 'data.csv'), '--eps', '1/100',
                 '--target', 'all', '--output', str(tmp_path / 'all'), '--starts', '1']) == 0
    out = capsys.readouterr().out
    for name in ('k10', 'k12', 'k21'):
        assert f'  {name}  NOT PINNED DOWN (proved)' in out
        assert (tmp_path / 'all' / name / 'certificate.json').exists()
    assert 'proves nothing' in out
