# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.04681 and one with beta = 0.11, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.0316 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `28e1360c8f1f2c0e5803dfde450183ba4efa0b4acd0ae4ae504f850a43e61658`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 15799005433/250000000000 across data-compatible parameters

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

**Certified L = 15799005433/250000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 105.726 | 40.6 | 52863/500 |
| t=10, V | 193.448 | 67.5 | 24181/125 |
| t=11, V | 247.537 | 83 | 247537/1000 |
| t=14, V | 660.645 | 189 | 132129/200 |
| t=15, V | 677.33 | 193 | 67733/100 |
| t=16, V | 844.108 | 233 | 211027/250 |
| t=17, V | 1020.25 | 273 | 4081/4 |
| t=18, V | 1257.93 | 325 | 125793/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
