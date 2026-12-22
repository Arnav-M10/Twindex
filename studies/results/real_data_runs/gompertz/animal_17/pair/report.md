# Twindex evidence report

Exact replay: **INVALID**.

**In plain words:** the exact checker did not accept this certificate, so this report proves nothing.

Twindex 0.12.0; certificate SHA-256 `d36ad7d5a6f590cf216da2ae12cac5f2910d9ed281e0d8087e0a792d04e94320`.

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
| t=9, V | 95.9948 | 26.1 | 239987/2500 |
| t=10, V | 268.431 | 61.8 | 268431/1000 |
| t=11, V | 375.774 | 82 | 187887/500 |
| t=14, V | 639.088 | 128 | 79886/125 |
| t=15, V | 924.356 | 175 | 231089/250 |
| t=16, V | 889.974 | 169 | 444987/500 |
| t=17, V | 1278.54 | 229 | 63927/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
