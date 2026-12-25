# Influenza with error bounds that grow with the count

Certificates for the SIR model and the 1978 influenza counts, written by `studies/count_bounds.py`. The bound for a
day is 10 pupils plus a share of that day's count.

| Files | Share | Proved | Boxes |
|---|---|---|---|
| `factor3_*` | 20% | no parameters fit; all bounds would have to grow by a factor in (1.1236, 1.1249] | 92 |
| `factor6_*` | 20% | the same factor lies in (1.124257, 1.1242582] | 100 |
| `beta3_*` | 30% | infection rate in [1.69457, 1.82351] | 74 |
| `beta6_*` | 30% | infection rate in [1.69464363, 1.8234427] | 74 |
| `gamma3_*` | 30% | recovery rate in [0.503896, 0.593277] | 68 |
| `gamma6_*` | 30% | recovery rate in [0.503941584, 0.593231786] | 68 |

`nothing-outside` and `paving` files prove that nothing else fits; `both-fit` and `witness` files hold parameters that do.
Replay a file with `twindex check FILE`.
