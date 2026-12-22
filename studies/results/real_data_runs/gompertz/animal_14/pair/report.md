# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.03584 and one with beta = 0.04825, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.006206 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `6c7d9f2dee63dfc3f45fe9c91ed340ee9effcf6f6196b4eb8e458ef5dd4786eb`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 12412060361/1000000000000 across data-compatible parameters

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

**Certified L = 12412060361/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=11, V | 69.9004 | 23.1 | 174751/2500 |
| t=14, V | 242.184 | 56.7 | 30273/125 |
| t=15, V | 370.533 | 81 | 370533/1000 |
| t=16, V | 408.186 | 87.9 | 204093/500 |
| t=17, V | 522.235 | 108 | 104447/200 |
| t=18, V | 616.251 | 124 | 616251/1000 |
| t=21, V | 1142.69 | 209 | 114269/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
