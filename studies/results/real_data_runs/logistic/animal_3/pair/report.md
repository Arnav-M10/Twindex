# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.12.0; certificate SHA-256 `451ebaa89758461e4ad914234bc9a1166a4b928a0e5329388769b35c1a3fab18`.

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
| t=6, V | 89.2313 | 24.9 | 892313/10000 |
| t=7, V | 157.352 | 40.1 | 19669/125 |
| t=11, V | 221.699 | 53.5 | 221699/1000 |
| t=12, V | 327.492 | 74.2 | 81873/250 |
| t=13, V | 461.438 | 99 | 230719/500 |
| t=14, V | 641.445 | 131 | 128289/200 |
| t=15, V | 746.868 | 148 | 186717/250 |
| t=18, V | 1359.46 | 245 | 67973/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
