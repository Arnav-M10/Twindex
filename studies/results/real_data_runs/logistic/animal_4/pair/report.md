# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.15.0; certificate SHA-256 `930bc5364033ce5dc5f546a1025044d83479b055f4470b16720e0a536010dd3d`.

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
| t=6, V | 55.3486 | 34.7 | 276743/5000 |
| t=7, V | 56.1758 | 34.7 | 280879/5000 |
| t=11, V | 103.331 | 41.8 | 103331/1000 |
| t=12, V | 155.32 | 58.8 | 3883/25 |
| t=13, V | 167.959 | 62.8 | 167959/1000 |
| t=14, V | 219.379 | 78.6 | 219379/1000 |
| t=15, V | 412.378 | 134 | 206189/500 |
| t=18, V | 584.192 | 179 | 73024/125 |
| t=19, V | 762.074 | 224 | 381037/500 |
| t=20, V | 880.326 | 253 | 440163/500 |
| t=21, V | 1040.07 | 290 | 104007/100 |
| t=22, V | 1335.14 | 358 | 66757/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
