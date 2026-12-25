# Real data

Each folder holds a model (`model.json`, with its prior box) and published
measurements (`data.csv`). `studies/real_data.py` runs `twindex ode` on all of
them and records the result in `studies/results/real_data.json`.

| Case | Data | Model | Noise bound |
|---|---|---|---|
| `bod` | Biochemical oxygen demand, 6 points (Marske 1967, via Bates & Watts 1988; R `datasets::BOD`) | `y' = θ2 (θ1 − y)`, `y(0) = 0` | ±4.6 mg/L |
| `theophylline` | Subject 3 of the theophylline PK study, 11 points (Boeckmann, Sheiner & Beal 1994; R `datasets::Theoph`) | one-compartment oral dosing, first-order absorption | ±1 mg/L |
| `lynx_hare` | Hudson Bay Company lynx and hare pelts 1900–1920, 42 points (as used in Carpenter 2018, *Predator-prey population dynamics*, Stan case study) | Lotka–Volterra | ±10 thousand pelts |
| `gompertz` | Volumes of subcutaneous Lewis lung tumours in 20 mice, 173 points (Benzekry et al. 2014; Zenodo 10.5281/zenodo.3572401) | Gompertz, `V' = a·exp(−βt)·V`, and logistic, `V' = aV(1 − κV)`, with `V(0) = 1` mm³ | one caliper error (√2 × the source's 0.21·max(V, 83)^0.84, which is the spread of a reading minus the mean of two) × a 95% simultaneous quantile |
| `biomd3` | **Simulated**, not measured: C at t = 0..4 from the published parameters | BioModels BIOMD0000000003 (Goldbeter 1991 mitotic oscillator), imported with `twindex import-sbml` | ±0.01 |

Notes on the choices:

* **BOD.** The best possible fit (minimax over both parameters) misses some
  point by 2.96 mg/L, so any smaller bound has no compatible parameters at
  all. The study runs ±4.6 (about 1.5× that) and ±3.2, to show how strongly
  the answer depends on the noise bound you are willing to assume.
* **Theophylline.** `G0 = F·dose/V`. The prior box for `G0`, 5.3–16 mg/L,
  corresponds to a volume of distribution of 0.28–0.85 L/kg at this subject's
  dose of 4.53 mg/kg with full bioavailability, which covers the published range
  for theophylline. ±1 mg/L is a conservative assay-plus-model error; the best
  minimax fit misses by 0.30 mg/L.
* **Lynx–hare.** The best minimax fit misses by 6.6 thousand pelts; trapping
  records are usually given 20–25% error. The study runs the first decade
  (`data_1900_1910.csv`) and the full 20 years. Over 20 years the
  built-in tube bound fails around year 12: its log-norm charges the worst-case growth
  of every oscillation. `studies/lynx_twins.py` certifies twins on all 20 years with
  stored error envelopes.
* **BIOMD3** tests the SBML pipeline on a curated model, not identifiability
  from real measurements.

The data files are small excerpts of public datasets, kept here so the study
reruns offline.
