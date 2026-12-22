# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0008044 and one with kappa = 0.0008204, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±8.002e-06 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `465a611b372be4cd1fcdee156af2567d32a843a218a8ba180eeedc0d3d3408e5`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 16003579/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: kappa (index 1). Prior: `[1/10, 1], [0, 1/250]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "1"
  ],
  "observables": {
    "V": "V"
  },
  "params": [
    "a",
    "kappa"
  ],
  "rhs": [
    "V*a + (-1)*V**2*a*kappa"
  ],
  "states": [
    "V"
  ]
}
```

**Certified L = 16003579/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=6, V | 46.5024 | 23.4 | 29064/625 |
| t=7, V | 55.1552 | 23.4 | 34472/625 |
| t=11, V | 251.222 | 59.4 | 125611/500 |
| t=12, V | 341.175 | 76.8 | 13647/40 |
| t=13, V | 438.335 | 94.8 | 87667/200 |
| t=14, V | 859.953 | 167 | 859953/1000 |
| t=15, V | 854.728 | 166 | 106841/125 |
| t=18, V | 1143.28 | 212 | 28582/25 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
