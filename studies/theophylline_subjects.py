"""Smallest bound at which the one-compartment model fits each of the 12 theophylline subjects.

Floating point, closed-form solution, the parameter box of the article. For fixed rates the best
initial amount is a linear program. DATA.csv: the R data set datasets::Theoph with the columns
Subject, Time and conc.

Run: python studies/theophylline_subjects.py DATA.csv
Writes studies/results/theophylline_subjects.json.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize


def main():
    data = {}
    with open(sys.argv[1]) as f:
        for row in csv.DictReader(f):
            data.setdefault(int(row["Subject"].strip('"')), []).append(
                (float(row["Time"]), float(row["conc"])))
    ka, ke = np.meshgrid(np.linspace(.01, 5, 120), np.geomspace(.01, 5, 90), indexing="ij")
    amounts, rows = np.linspace(5.3, 16, 60), []
    for subject, pairs in sorted(data.items()):
        t, y = np.array(pairs).T

        def curve(a, e, t=t):
            e = np.where(np.abs(a - e) < 1e-7, e + 1e-6, e)
            return a / (a - e) * (np.exp(-e * t) - np.exp(-a * t))

        def worst(x, curve=curve, y=y):
            a, e = np.clip(x, .01, 5)
            u, one = curve(a, e)[:, None], np.ones((len(y), 1))
            return linprog([0, 1], A_ub=np.vstack([np.hstack([u, -one]), np.hstack([-u, -one])]),
                           b_ub=np.r_[y, -y], bounds=[(5.3, 16), (0, None)]).fun
        shape = curve(ka[..., None], ke[..., None])
        rough = np.min([np.abs(g * shape - y).max(-1) for g in amounts], axis=0).ravel()
        found = min((minimize(worst, (ka.flat[k], ke.flat[k]), method="Nelder-Mead",
                              options={"xatol": 1e-7, "fatol": 1e-8, "maxiter": 400})
                     for k in rough.argsort()[[0, 5, 40]]), key=lambda r: r.fun)
        best = np.clip(found.x, .01, 5)
        rows.append({"subject": subject, "samples": len(t), "b_min": round(found.fun, 4),
                     "ka": round(float(best[0]), 3), "ke": round(float(best[1]), 4)})
        print(rows[-1], flush=True)
    (Path(__file__).resolve().parent / "results/theophylline_subjects.json").write_text(
        json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
