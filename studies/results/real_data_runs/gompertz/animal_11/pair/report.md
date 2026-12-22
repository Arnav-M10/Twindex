# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.12.0; certificate SHA-256 `5f9fc49a509dcb755cca9581e92d374c66e5ddf89530e38616f2774a3a1e0bcb`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- proved incompatible with some measurement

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

No certified pair lower bound is reported.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 13.9921 | 23.8 | 139921/10000 |
| t=10, V | 23.745 | 23.8 | 4749/200 |
| t=11, V | 42.2848 | 23.8 | 26428/625 |
| t=14, V | 307.023 | 71.3 | 307023/1000 |
| t=15, V | 439.962 | 96.5 | 219981/500 |
| t=16, V | 545.345 | 116 | 109069/200 |
| t=17, V | 605.468 | 126 | 151367/250 |
| t=18, V | 743.13 | 150 | 74313/100 |
| t=21, V | 963.103 | 186 | 963103/1000 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
