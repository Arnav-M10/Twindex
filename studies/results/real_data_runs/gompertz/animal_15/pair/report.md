# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.1135 and one with beta = 0.2564, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.07146 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `cbca98f9f9e32312b341fba7ac47ab948e6e3f9f988c19dffbfba095f9f64c57`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 142923607121/1000000000000 across data-compatible parameters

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

**Certified L = 142923607121/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=4, V | 34.1572 | 22.6 | 85393/2500 |
| t=7, V | 153.563 | 37.9 | 153563/1000 |
| t=8, V | 240.712 | 55.3 | 30089/125 |
| t=9, V | 279.214 | 62.7 | 139607/500 |
| t=10, V | 423.001 | 88.8 | 423001/1000 |
| t=11, V | 424.662 | 89.1 | 212331/500 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
