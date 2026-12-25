# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.15.0; certificate SHA-256 `e0bdda40baca15e0de60b8eec1337182bad1e567967bd592d2dd06cc7b765053`.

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
| t=6, V | 18.5673 | 34 | 185673/10000 |
| t=7, V | 73.2937 | 34 | 732937/10000 |
| t=11, V | 126.821 | 48.6 | 126821/1000 |
| t=12, V | 222.661 | 78 | 222661/1000 |
| t=13, V | 244.727 | 84.4 | 244727/1000 |
| t=14, V | 333.63 | 110 | 33363/100 |
| t=15, V | 367.475 | 119 | 14699/40 |
| t=18, V | 805.779 | 230 | 805779/1000 |
| t=19, V | 1030.03 | 282 | 103003/100 |
| t=20, V | 1272.82 | 337 | 63641/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
