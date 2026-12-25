# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0005567 and one with kappa = 0.0007841, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0001137 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `77c0064bfb15e40f7e75c242fa35267b95f55bcd34ea98e8587cbab17f9d8bf8`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 227392409/1000000000000 across data-compatible parameters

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

**Certified L = 227392409/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 13.9921 | 33.6 | 139921/10000 |
| t=10, V | 23.745 | 33.6 | 4749/200 |
| t=11, V | 42.2848 | 33.6 | 26428/625 |
| t=14, V | 307.023 | 101 | 307023/1000 |
| t=15, V | 439.962 | 136 | 219981/500 |
| t=16, V | 545.345 | 163 | 109069/200 |
| t=17, V | 605.468 | 178 | 151367/250 |
| t=18, V | 743.13 | 212 | 74313/100 |
| t=21, V | 963.103 | 264 | 963103/1000 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
