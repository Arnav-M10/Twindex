# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.15.0; certificate SHA-256 `7a1c80ca34cb3a0504d8501e62a9839d9a8f02ba1e99dd30abb385073b33190e`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- proved incompatible with some measurement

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

No certified pair lower bound is reported.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=5, V | 54.8864 | 34.4 | 34304/625 |
| t=6, V | 59.408 | 34.4 | 7426/125 |
| t=7, V | 85.6623 | 35.3 | 856623/10000 |
| t=11, V | 261.573 | 90.2 | 261573/1000 |
| t=12, V | 412.266 | 132 | 206133/500 |
| t=13, V | 488.451 | 152 | 488451/1000 |
| t=14, V | 618.855 | 186 | 123771/200 |
| t=15, V | 798.997 | 231 | 798997/1000 |
| t=18, V | 1218.72 | 329 | 30468/25 |
| t=19, V | 1415.47 | 373 | 141547/100 |
| t=20, V | 1410.15 | 372 | 28203/20 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
