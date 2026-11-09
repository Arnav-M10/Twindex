"""The trusted core imports only the standard library and other trusted modules.

Every import in a trusted module is inspected, including imports inside
functions (the checker dispatches lazily). A violation means untrusted code
could influence a VALID verdict.
"""

import ast
import subprocess
import sys
from pathlib import Path

import pytest

from twindex._trusted import ALLOWED_STDLIB, TRUSTED_MODULES, paths

ROOT = Path(__file__).resolve().parents[1]


def _imports(path: Path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield ("abs", alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level:                       # relative: from .x import y
                if node.module:
                    yield ("rel", node.module.split(".")[0])
                else:                            # from . import name
                    for alias in node.names:
                        yield ("rel", alias.name)
            else:
                yield ("abs", (node.module or "").split(".")[0])


@pytest.mark.parametrize("name", TRUSTED_MODULES)
def test_trusted_module_imports_only_trusted_code(name):
    bad = []
    for kind, mod in _imports(ROOT / "twindex" / f"{name}.py"):
        if kind == "rel" and mod not in TRUSTED_MODULES:
            bad.append(f"twindex.{mod}")
        if kind == "abs" and mod not in ALLOWED_STDLIB:
            bad.append(mod)
    assert not bad, f"{name} imports untrusted modules: {bad}"


def test_manifest_matches_files_and_ci():
    for p in paths():
        assert (ROOT / p).is_file(), p
    ci = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
    assert "python -m twindex._trusted" in ci


def test_replay_with_the_trusted_core_only():
    """Checking certificates never loads numpy, scipy or matplotlib."""
    code = (
        "import sys, json\n"
        "from twindex.certificate import read_certificate_json\n"
        "from twindex.checker import check_certificate\n"
        "for p in sys.argv[1:]:\n"
        "    r = check_certificate(read_certificate_json(p))\n"
        "    assert r.verdict.value in ('VALID', 'INVALID', 'INCONCLUSIVE')\n"
        "bad = [m for m in ('numpy', 'scipy', 'matplotlib') if m in sys.modules]\n"
        "assert not bad, bad\n")
    certs = ["examples/theta500_pair.json", "examples/study/2d/twins_2d_pair.json",
             "examples/study/heat/twins_heat_pair.json", "examples/study/ode/sir_pair.json",
             "examples/study/ode/mm_localization_upper.json"]
    subprocess.run([sys.executable, "-c", code, *certs], check=True, cwd=ROOT)
