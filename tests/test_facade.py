"""The top-level facade resolves lazily and keeps the exact core free of numpy."""
import subprocess
import sys

import twindex as tw


def test_every_export_resolves():
    for name in tw.__all__:
        assert getattr(tw, name) is not None


def test_check_accepts_paths_and_dicts():
    assert tw.check("examples/study/ode/sir_pair.json").verdict is tw.Verdict.VALID
    cert = tw.read_certificate_json("examples/study/ode/pk_incompatible.json")
    assert tw.check(cert).verdict is tw.Verdict.INVALID


def test_replay_needs_no_numpy():
    code = ("import sys, twindex as tw; r = tw.check('examples/study/ode/sir_pair.json');"
            "assert r.verdict.value == 'VALID'; assert 'numpy' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True, cwd=".")


def test_the_package_runs_as_a_module():
    run = subprocess.run([sys.executable, "-m", "twindex", "--version"], check=True, cwd=".",
                         capture_output=True, text=True)
    assert run.stdout.strip() == f"twindex {tw.__version__}"
    run = subprocess.run([sys.executable, "-m", "twindex", "check", "examples/invalid_gap.json"],
                         cwd=".", capture_output=True, text=True)
    assert run.returncode == 1 and "INVALID" in run.stdout
