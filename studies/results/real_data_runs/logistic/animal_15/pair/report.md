# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.00123 and one with kappa = 0.003264, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.001017 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `30f1b62a4d496e7334c08c245429ca79fab1a7ae3860939d94c72453c68d9541`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 2033337811/1000000000000 across data-compatible parameters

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

**Certified L = 2033337811/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=4, V | 34.1572 | 32 | 85393/2500 |
| t=7, V | 153.563 | 53.6 | 153563/1000 |
| t=8, V | 240.712 | 78.2 | 30089/125 |
| t=9, V | 279.214 | 88.6 | 139607/500 |
| t=10, V | 423.001 | 126 | 423001/1000 |
| t=11, V | 424.662 | 126 | 212331/500 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
