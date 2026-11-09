# Equal-budget policy comparison

All six model searches replayed VALID at both budgets. Negative controls replayed INVALID and INCONCLUSIVE under every policy. No benchmark worker timed out at 20 seconds. A separate `timeout-control.json` deliberately kills a worker at 1 microsecond to verify censoring; it reports null bounds, not a false failure of the mathematics.

Each worker has the same leaf budget, candidate settings and wall limit. This is one run per cell, on the hardware/Python recorded in the JSON; concurrent machine load was uncontrolled. Timing differences are observations, not statistically established speedups.

## 8 leaves / 20 seconds

| Case | Widest U | Normalized U | Target-weighted U | Sensitivity U |
|---|---:|---:|---:|---:|
| linear | 1 | 1 | 1 | 1 |
| decay | 1/2 | 1/2 | 1/2 | 1/2 |
| mm | 2 | 2 | 2 | 2 |
| pk2 | 1 | 1 | 1 | 1 |
| sir | 2 | 2 | 2 | 2 |
| pde | 4 | 4 | 4 | 4 |

| Case | Widest seconds | Normalized seconds | Target-weighted seconds | Sensitivity seconds |
|---|---:|---:|---:|---:|
| linear | 0.503 | 0.533 | 0.486 | 0.535 |
| decay | 0.617 | 0.675 | 0.686 | 0.736 |
| mm | 1.260 | 1.245 | 1.230 | 1.361 |
| pk2 | 1.170 | 1.450 | 1.309 | 1.414 |
| sir | 1.040 | 1.159 | 1.155 | 1.265 |
| pde | 0.137 | 0.137 | 0.145 | 0.142 |

## 32 leaves / 20 seconds

| Case | Widest U | Normalized U | Target-weighted U | Sensitivity U |
|---|---:|---:|---:|---:|
| linear | 35/64 | 35/64 | 35/64 | 35/64 |
| decay | 7/16 | 7/16 | 7/16 | 7/16 |
| mm | 15/8 | 15/8 | 15/8 | 15/8 |
| pk2 | 1 | 1 | 7/8 | 7/8 |
| sir | 15/8 | 2 | 15/8 | 2 |
| pde | 4 | 4 | 4 | 4 |

| Case | Widest seconds | Normalized seconds | Target-weighted seconds | Sensitivity seconds |
|---|---:|---:|---:|---:|
| linear | 0.856 | 0.791 | 0.816 | 0.844 |
| decay | 1.328 | 1.303 | 1.304 | 1.358 |
| mm | 3.525 | 3.529 | 3.602 | 3.927 |
| pk2 | 3.293 | 3.203 | 3.258 | 3.690 |
| sir | 3.010 | 3.068 | 3.022 | 3.341 |
| pde | 0.112 | 0.103 | 0.105 | 0.104 |

At 8 leaves, every policy ties on U. At 32 leaves, target-weighted and sensitivity-guided improve PK2 from 1 to 7/8. Normalized-width and sensitivity-guided LOSE on SIR: U stays 2 instead of 15/8. Linear, decay, MM and PDE tie across policies. Sensitivity probes cost additional time, including on cases where U does not improve. Widest remains the default.

The PDE case has diameter 4 already and cannot demonstrate search acceleration. The one-parameter cases cannot distinguish axis policies. These controls catch regressions but do not establish scaling. MM and SIR remain loose at these budgets. Use larger frozen cases and repeated isolated runs before changing defaults.

L is independently replayed from each exact pair snapshot; U-L and all phase/RSS/size diagnostics are in the JSON. Failed or censored runs are retained, and an upper bound alone never proves nonemptiness.
