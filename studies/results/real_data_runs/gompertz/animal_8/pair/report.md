# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.04859 and one with beta = 0.1236, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.03751 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `9cf447304b559ab907b2b0d26bd7e507173272820c647e6021277d2a1331fc0b`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 15004457211/200000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: beta (index 1). Prior: `[1/10, 3], [1/1000, 1]`.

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
    "beta"
  ],
  "rhs": [
    "a*exp(-beta*t)*V"
  ],
  "states": [
    "V"
  ]
}
```

**Certified L = 15004457211/200000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=11, V | 201.165 | 68.6 | 40233/200 |
| t=12, V | 316.383 | 100 | 316383/1000 |
| t=13, V | 338.24 | 106 | 8456/25 |
| t=14, V | 411.959 | 125 | 411959/1000 |
| t=15, V | 586.667 | 169 | 586667/1000 |
| t=18, V | 991.882 | 262 | 495941/500 |
| t=19, V | 1219.9 | 312 | 12199/10 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
