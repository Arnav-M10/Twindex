"""Run with the installed wheel's Python, outside the repository."""

import importlib.util
import json
import subprocess
import sys
from importlib.resources import files
from pathlib import Path
from tempfile import TemporaryDirectory

EXPECTED = {
    "regression_pair": ("VALID", 0),
    "theta500_pair": ("VALID", 0),
    "witness_theta500": ("VALID", 0),
    "box_inside": ("VALID", 0),
    "box_outside": ("VALID", 0),
    "paving_regression": ("VALID", 0),
    "paving_theta500": ("VALID", 0),
    "invalid_gap": ("INVALID", 1),
    "invalid_bc": ("INVALID", 1),
    "inconclusive": ("INCONCLUSIVE", 2),
}


def verify_release():
    if importlib.util.find_spec("numpy") is not None:
        raise RuntimeError("Release replay must run without numpy installed")
    directory = files("twindex").joinpath("data")
    names = {p.name.removesuffix(".json") for p in directory.iterdir()
             if p.name.endswith(".json")}
    if names != EXPECTED.keys():
        raise RuntimeError(f"Unexpected bundled examples: {names ^ EXPECTED.keys()}")
    with TemporaryDirectory() as temporary:
        for name, (verdict, code) in EXPECTED.items():
            exported = subprocess.run(
                [sys.executable, "-m", "twindex.cli", "example", name],
                check=True, capture_output=True, text=True,
            )
            if exported.stdout != directory.joinpath(f"{name}.json").read_text(encoding="utf-8"):
                raise RuntimeError(f"Example export differs from bundled data: {name}")
            path = Path(temporary) / f"{name}.json"
            path.write_text(exported.stdout, encoding="utf-8")
            checked = subprocess.run(
                [sys.executable, "-m", "twindex.cli", "check", str(path), "--json"],
                capture_output=True, text=True,
            )
            if checked.returncode != code or json.loads(checked.stdout)[0]["verdict"] != verdict:
                raise RuntimeError(f"Unexpected replay for {name}: {checked}")
            print(f"{name}: {verdict} (exit {code})")


if __name__ == "__main__":
    verify_release()
