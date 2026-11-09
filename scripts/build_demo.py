"""Build the static browser demo data (docs/demo/): curves, claims, certificates, wheel.

Everything the page *claims* comes from a certificate that the page can replay in the
browser. The curves are numerical drawings of the certified parameters, for display.

Run after studies/flu_1978.py and studies/flu_1978_next.py:
    PYTHONPATH=. python scripts/build_demo.py
"""

import json
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "studies"))
from flu_1978 import (  # noqa: E402
    DATES,
    IN_BED,
    MODEL,
    N_BOYS,
    count_bound,
    problem,  # noqa: E402
)

from twindex.checker import Verdict  # noqa: E402
from twindex.ode import check_witness_ode, make_certificate_ode, parse_certificate_ode  # noqa: E402
from twindex.solver_ode import simulate  # noqa: E402

DEMO = ROOT / "docs" / "demo"
FLU = ROOT / "examples" / "study" / "flu_1978"


def curve(theta, horizon=13, n=131):
    sol = simulate(MODEL, theta, horizon, rtol=1e-10, atol=1e-13)
    t = np.linspace(0, horizon, n)
    values = sol(t)[1]
    return [[round(float(a), 4), round(float(b) * N_BOYS, 3)]
            for a, b in zip(t, values, strict=True)]


def flu_scenario(certs):
    summary = json.loads((FLU / "summary.json").read_text(encoding="utf-8"))
    steps = []
    for row in summary["rows"]:
        if row.get("verdict") != "VALID":
            continue
        name = row["certificate"]
        cert = json.loads((FLU / name).read_text(encoding="utf-8"))
        thetas = [[F(v) for v in w["theta"]] for w in cert["witnesses"]]
        certs.append(name)
        steps.append({
            "days": row["days"], "through": row["through"], "certificate": name,
            "gap": cert["claim"]["gap"],
            "twins": [{"r0": float(t[0]), "gamma": float(t[1]), "i0": float(t[2]),
                       "theta": [str(v) for v in t], "curve": curve(t)} for t in thetas]})
    nxt = json.loads((FLU / "next_measurement_day05.json").read_text(encoding="utf-8"))
    # Hindsight: each day-5 twin against the first 6 real days. Replays INVALID.
    ext = json.loads((FLU / "r0_pair_day05_extended.json").read_text(encoding="utf-8"))
    _, _, witnesses, _ = parse_certificate_ode(ext)
    hindsight = []
    for label, (theta, cand) in zip(("low", "high"), witnesses, strict=True):
        prob6 = problem(6)
        verdict = check_witness_ode(prob6, theta, cand).verdict
        assert verdict is Verdict.INVALID, verdict
        name = f"hindsight_day06_{label}_twin.json"
        (DEMO / "certs" / name).write_text(json.dumps(make_certificate_ode(
            prob6, [(theta, cand)], provenance={
                "claim": "this day-5 twin is incompatible with the real 27 Jan count",
                "study": "scripts/build_demo.py"}), indent=1), encoding="utf-8")
        hindsight.append({"twin": label, "r0": float(theta[0]), "certificate": name,
                          "expected": verdict.value})
    nxt["hindsight"] = hindsight
    certs.append("r0_pair_day05_extended.json")
    certs.append("sir_consistent.json")
    return {
        "id": "flu1978", "title": "1978 boarding-school influenza",
        "dates": DATES, "counts": IN_BED, "population": N_BOYS,
        "noise": [float(count_bound(c)) for c in IN_BED],
        "noise_rule": "3*sqrt(count) + 5 boys",
        "steps": steps, "next": nxt,
        "consistent_certificate": "sir_consistent.json",
        "extended_certificate": "r0_pair_day05_extended.json",
    }


def gallery(certs):
    items = [
        ("ode/mm_localization_pair.json", "Enzyme rate: certified lower bound",
         "Michaelis–Menten, synthetic rich-substrate samples: L = 0.02 for Vmax. "
         "Km=1 and S0=10 are fixed; replay the matching upper bound too."),
        ("ode/mm_localization_upper.json", "Enzyme rate: certified upper bound",
         "Full prior Vmax in [0,2]: U = 0.0234375; outer hull [0.98828125,1.01171875]. "
         "Together with the pair: 0.02 <= compatible diameter <= 0.0234375. "
         "Practical localization under this model and noise; synthetic data."),
        ("ode/pk_pair.json", "Drug in the bloodstream",
         "Two elimination rates fit the same early blood samples (two-compartment model)."),
        ("ode/fitzhugh_nagumo_pair.json", "Neuron spikes",
         "Two drive currents fit the same membrane-voltage samples (FitzHugh–Nagumo)."),
        ("ode/sir_pair.json", "Epidemic (synthetic)",
         "Early-epidemic data: twins with R0 = 2.5 and about 1.72."),
        ("ode/pk_incompatible.json", "A twin that fails",
         "A proposed drug twin is proved incompatible with later samples: INVALID."),
        ("../theta500_pair.json", "PDE coefficient",
         "Two coefficient fields differing by up to 1000 fit five sensors."),
        ("heat/twins_heat_pair.json", "Heat equation", "Twins for a reaction–diffusion process."),
        ("2d/twins_2d_pair.json", "2-D diffusion", "Twins on the unit square."),
    ]
    out = []
    for rel, title, blurb in items:
        src = (ROOT / "examples" / "study" / rel).resolve()
        name = "gallery_" + src.name
        shutil.copy(src, DEMO / "certs" / name)
        out.append({"title": title, "blurb": blurb, "certificate": name,
                    "kb": round(src.stat().st_size / 1024, 1)})
    return out


def main():
    (DEMO / "certs").mkdir(parents=True, exist_ok=True)
    (DEMO / "wheels").mkdir(parents=True, exist_ok=True)
    certs = []
    (DEMO / "certs").mkdir(parents=True, exist_ok=True)
    flu = flu_scenario(certs)
    for name in certs:
        shutil.copy(FLU / name, DEMO / "certs" / name)
    gal = gallery(certs)
    # Build before replacing the shipped wheel, so a failed build preserves it.
    # Use the installed build backend; the demo does not need a network build env.
    with tempfile.TemporaryDirectory() as temp:
        subprocess.run([sys.executable, "-m", "pip", "wheel", "-q", "--no-deps",
                        "--no-build-isolation", str(ROOT), "-w", temp], check=True)
        built = next(Path(temp).glob("twindex-*.whl"))
        wheel = built.name
        for old in (DEMO / "wheels").glob("*.whl"):
            old.unlink()
        shutil.copy(built, DEMO / "wheels" / wheel)
    data = {"wheel": wheel, "pyodide": "0.26.4", "flu": flu, "gallery": gal}
    (DEMO / "demo-data.json").write_text(json.dumps(data, separators=(",", ":")),
                                         encoding="utf-8")
    print(f"wrote {DEMO / 'demo-data.json'} with {len(flu['steps'])} flu steps, "
          f"{len(gal)} gallery certificates, wheel {wheel}")


if __name__ == "__main__":
    main()
