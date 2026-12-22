# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.12.0; certificate SHA-256 `edd5bb73e533d9ab12a9867eec8eae004db96c11c4f6ec5e77271fd84bf8fce3`.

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
| t=5, V | 68.809 | 24.3 | 68809/1000 |
| t=6, V | 59.8533 | 24.3 | 598533/10000 |
| t=7, V | 58.9885 | 24.3 | 117977/2000 |
| t=11, V | 179.665 | 46.5 | 35933/200 |
| t=12, V | 309.788 | 73.5 | 77447/250 |
| t=13, V | 470.571 | 104 | 470571/1000 |
| t=14, V | 480.93 | 106 | 48093/100 |
| t=15, V | 488.778 | 108 | 244389/500 |
| t=18, V | 1021.72 | 200 | 25543/25 |
| t=19, V | 1278.53 | 242 | 127853/100 |
| t=20, V | 1377.38 | 258 | 68869/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
