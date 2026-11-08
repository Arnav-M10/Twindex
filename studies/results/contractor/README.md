# Monotone contractor pavings (exploratory; negative result for U)

`studies/contractor_sivia.py` replaces midpoint bisection with **monotone
contractor cuts**. By THEORY Theorem 6, on a box `[lo, hi]` the slab `θ_j ≥ t`
is outside `C_y` as soon as `u` at the corner `(lo with θ_j = t)` drops below
`y_i − ε` at some sensor. The slab `θ_j ≤ t` is outside as soon as `u` at
`(hi with θ_j = t)` exceeds `y_i + ε`. Each cut is found by a numerical 1-D
root-find (untrusted) and certified as an ordinary `outside` leaf with the exact
two-corner check. The output is a standard paving certificate; nothing new
enters the trusted core.

Headline problem (`d = 3`, 17 sensors, `ε = 10⁻⁵`, prior `[0, 1000]⁴`), Apple M5
Pro, one core:

| run | leaves (out / unresolved) | excluded prior volume | `U` | generation / replay |
|---|---|---|---|---|
| midpoint, boundary priority (`monotone/boundary`) | 9401 / 599 (10 000) | 48.3% | **718.75** | 267 s / 117–120 s |
| contractor, widest-axis bisection | 1938 / 72 (2 000) | **62.4%** | 1000 | 247 s / 109 s |
| contractor, target-biased bisection | 2055 / 35 (2 000) | (n/a) | 1000 | 251 s / 115 s |
| contractor, depth cap lifted (in memory) | 1976 / 35 (2 000) | (n/a) | 1000 | 248 s / 112 s |

**Findings.**
- Contractor cuts exclude volume far more efficiently: 62% of the prior with
  2 000 leaves, against 48% with 10 000 midpoint leaves.
- They do **not** reduce the certified `θ₀` extent at this budget. The boxes that
  reach `θ₀ = 0` or `θ₀ = 1000` stay wide in the other three coordinates, so the
  corner bounds that drive the cuts never fire along `θ₀`. The compatible set is
  a thin, diagonal sliver, and axis-aligned boxes, whether bisected or
  contracted, cannot follow it cheaply.
- Chains of cuts make deep trees. The JSON schema caps paving depth at 200
  because nested JSON decoding is recursive. Lifting the cap in memory (depth
  545) did not change `U`, so the cap is not the obstacle here.

**Implication.** Tighter full-prior upper bounds at `d = 3` likely need boxes
aligned with the sliver, for example parallelotopes in the singular directions
of the sensitivity matrix, certified with the affine families of Theorem 3′.
This is open research.

The VALID 2 000-leaf certificate from the widest-axis run (`TARGET_BIAS = 0`; the
script's current default is the target-biased variant, `0.25`) is kept as evidence:
`d3_m17_eps100000_pair_contractor_2000.json`.
