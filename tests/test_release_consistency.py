"""One version everywhere: package, citation and changelog must agree."""
import re
from pathlib import Path

import twindex

ROOT = Path(__file__).resolve().parents[1]


def test_versions_agree():
    v = twindex.__version__
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert re.search(rf"^version: {re.escape(v)}$", cff, re.M), "CITATION.cff version"
    log = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert f"## [{v}]" in log, "CHANGELOG has no section for the current version"
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert 'dynamic = ["version"]' in pyproject and "twindex.__version__" in pyproject


def test_security_policy_supports_current_minor():
    major_minor = ".".join(twindex.__version__.split(".")[:2])
    assert f"| {major_minor}.x" in (ROOT / "SECURITY.md").read_text(encoding="utf-8")


def test_no_generated_artifacts_tracked():
    import subprocess
    files = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True).stdout
    assert ".coverage" not in files.split("\n")
    assert not any(f.startswith(".coverage") for f in files.split("\n"))
