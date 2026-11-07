"""Release verification must fail closed on a contaminated environment."""

import importlib.util
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest


def test_release_rejects_numpy(monkeypatch):
    path = Path(__file__).resolve().parents[1] / "scripts" / "verify_release.py"
    spec = importlib.util.spec_from_file_location("verify_release", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module.importlib.util, "find_spec", lambda name: object())
    with pytest.raises(RuntimeError, match="without numpy"):
        module.verify_release()


def test_sdist_contains_documentation_inputs(tmp_path):
    root = Path(__file__).resolve().parents[1]
    source = tmp_path / "source"
    source.mkdir()
    for name in ("twindex", "docs", "examples", "scripts"):
        shutil.copytree(root / name, source / name, ignore=shutil.ignore_patterns("__pycache__"))
    for path in root.iterdir():
        if (path.is_file() and not path.name.startswith(".")
                and path.suffix in {".md", ".toml", ".in", ".yml", ".cff", ""}):
            shutil.copy2(path, source / path.name)
    subprocess.run(
        [sys.executable, "-m", "build", "--sdist", "--no-isolation", "--outdir", str(tmp_path)],
        cwd=source, check=True, capture_output=True, text=True,
    )
    with tarfile.open(next(tmp_path.glob("*.tar.gz"))) as archive:
        names = {name.partition("/")[2] for name in archive.getnames()}
    assert {
        "mkdocs.yml", "CHANGELOG.md", "docs/changelog.md", "docs/DESIGN.md",
        "docs/THEORY.md", "docs/assets/icon.svg", "docs/assets/logo-light.svg",
        "docs/assets/logo-dark.svg", "scripts/verify_release.py",
    } <= names
