# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0005714 and one with kappa = 0.0007628, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±9.57e-05 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `e9f6efc35586076af2b2a4c3b414e8585b667c5204a82455de3e07295e8e7504`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 95697609/500000000000 across data-compatible parameters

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

**Certified L = 95697609/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=7, V | 49.278 | 33.6 | 24639/500 |
| t=8, V | 76.0582 | 33.6 | 380291/5000 |
| t=9, V | 148.781 | 54.9 | 148781/1000 |
| t=10, V | 118.591 | 45.4 | 118591/1000 |
| t=11, V | 202.428 | 71.1 | 50607/250 |
| t=14, V | 568.548 | 169 | 142137/250 |
| t=15, V | 1006.75 | 274 | 4027/4 |
| t=16, V | 1085.09 | 291 | 108509/100 |
| t=17, V | 1492.06 | 381 | 74603/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
