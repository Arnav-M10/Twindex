# Ranges of the SIR parameters, proved from both sides

Certificates for the 1978 influenza counts at +-40 pupils. `nothing-outside` proves that every feasible value lies in
the interval; `both-fit` holds two parameter vectors that fit, near its two ends. The digit in the name is the number
of digits asked for.

| Files | Every feasible value lies in | Both of these fit | Boxes |
|---|---|---|---|
| `sir_beta3_*` | [1.60068, 1.77459] | 1.60086, 1.77441 | 54 |
| `sir_beta6_*` | [1.60077213, 1.77449732] | 1.60077231, 1.77449714 | 54 |
| `sir_gamma3_*` | [0.409222, 0.493138] | 0.409307, 0.493054 | 55 |
| `sir_gamma6_*` | [0.409264488, 0.493096107] | 0.409264573, 0.493096023 | 56 |

Both checkers accept all of them. Replay with `twindex check FILE`.
