# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.01479 and one with beta = 0.05932, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.02226 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `00a46bff36cad5f3a67631d3c06bfe29d0f9dbbc1bb95a229f7829e7f0e9a19d`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 44527031087/1000000000000 across data-compatible parameters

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

**Certified L = 44527031087/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 70.7443 | 23.4 | 707443/10000 |
| t=10, V | 94.6204 | 26.2 | 236551/2500 |
| t=11, V | 118.289 | 31.6 | 118289/1000 |
| t=14, V | 326.417 | 74 | 326417/1000 |
| t=15, V | 477.248 | 102 | 59656/125 |
| t=16, V | 617.306 | 126 | 308653/500 |
| t=17, V | 847.312 | 165 | 105914/125 |
| t=18, V | 1168.65 | 216 | 23373/20 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
