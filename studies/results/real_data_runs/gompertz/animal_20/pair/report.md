# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.08506 and one with beta = 0.1141, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.01454 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `1a61a8b55256546cf42598a13e934c86a27c5be145f6b186522f4b6b63f7ace0`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 5815728121/200000000000 across data-compatible parameters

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

**Certified L = 5815728121/200000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=7, V | 68.8774 | 34 | 344387/5000 |
| t=8, V | 113.918 | 44.4 | 56959/500 |
| t=9, V | 133.386 | 50.7 | 66693/500 |
| t=10, V | 213.201 | 75.2 | 213201/1000 |
| t=11, V | 450.501 | 141 | 450501/1000 |
| t=14, V | 842.852 | 238 | 210713/250 |
| t=15, V | 1069.63 | 291 | 106963/100 |
| t=16, V | 1083.35 | 294 | 21667/20 |
| t=17, V | 1106.76 | 300 | 27669/25 |
| t=18, V | 1289.6 | 341 | 6448/5 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
