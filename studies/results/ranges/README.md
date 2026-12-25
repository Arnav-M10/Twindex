# Ranges of the parameters, proved from both sides

Certificates for the 1978 influenza counts: the SIR model at +-40 pupils, the same with a free
number of first cases (`sir_i0`), and the model with a stage in bed (`sibr`) at +-30. The last row is the absorption rate of theophylline
(subject 3) at +-0.4 mg/L. `nothing-outside` proves that every feasible value lies in
the interval; `both-fit` holds two parameter vectors that fit, near its two ends. The digit in the name is the number
of digits asked for.

| Files | Every feasible value lies in | Both of these fit | Boxes |
|---|---|---|---|
| `sir_beta3_*` | [1.60068, 1.77459] | 1.60086, 1.77441 | 54 |
| `sir_beta6_*` | [1.60077213, 1.77449732] | 1.60077231, 1.77449714 | 54 |
| `sir_gamma3_*` | [0.409222, 0.493138] | 0.409307, 0.493054 | 55 |
| `sir_gamma6_*` | [0.409264488, 0.493096107] | 0.409264573, 0.493096023 | 56 |
| `sir_i0_b40_beta3_*` | [1.40186, 2.04249] | 1.40251, 2.04184 | 525 |
| `sir_i0_b40_beta6_*` | [1.40218199, 2.04216186] | 1.40218264, 2.04216122 | 530 |
| `sibr_b30_beta3_*` | [2.68251, 3.6165] | 2.68346, 3.61556 | 1,375 |
| `sibr_b30_beta6_*` | [2.6829847, 3.6160336] | 2.68298564, 3.61603266 | 1,407 |
| `theophylline_b04_ka6_*` | [2.08216494, 2.80952392] | 2.08216567, 2.80952318 | 827 |

Both checkers accept all of them. Replay with `twindex check FILE`.

`sir_i0_b40_beta3_nothing-outside.json.gz` (24 MB), `sir_i0_b40_beta6_nothing-outside.json.gz` (25 MB) and `sibr_b30_beta3_nothing-outside.json.gz` (60 MB) are
attached to release 0.18.0 instead of being stored here; replay them with `--max-megabytes 900`.
`sibr_b30_beta6_nothing-outside.json.gz` (62 MB) is attached to release 0.18.1. `claims.json` states the SIR claims for `studies/external/sir_claims.jl`,
which proves them again with TaylorModels.jl (`studies/results/external_sir_claims.json`).
