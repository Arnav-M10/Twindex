# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.12.0; certificate SHA-256 `28c0d143ab1591a68c941f3e993f8c18c4f78dd21773b4f4109a8c7d445f1bf2`.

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
| t=6, V | 18.5673 | 24.1 | 185673/10000 |
| t=7, V | 73.2937 | 24.1 | 732937/10000 |
| t=11, V | 126.821 | 34.4 | 126821/1000 |
| t=12, V | 222.661 | 55.1 | 222661/1000 |
| t=13, V | 244.727 | 59.7 | 244727/1000 |
| t=14, V | 333.63 | 77.4 | 33363/100 |
| t=15, V | 367.475 | 84 | 14699/40 |
| t=18, V | 805.779 | 162 | 805779/1000 |
| t=19, V | 1030.03 | 200 | 103003/100 |
| t=20, V | 1272.82 | 238 | 63641/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
