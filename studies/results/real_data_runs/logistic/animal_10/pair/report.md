# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0006851 and one with kappa = 0.0008371, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±7.598e-05 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `b935ea8e978cd40e0a84dfc4abdaaba7c8f5ae6aeb4996c061411cb7572f0148`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 151956869/1000000000000 across data-compatible parameters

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

**Certified L = 151956869/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=6, V | 26.88 | 24.1 | 672/25 |
| t=11, V | 144.151 | 38.3 | 144151/1000 |
| t=12, V | 193.402 | 49 | 96701/500 |
| t=13, V | 281.171 | 67.1 | 281171/1000 |
| t=14, V | 294.886 | 69.8 | 147443/500 |
| t=15, V | 391.884 | 88.6 | 97971/250 |
| t=18, V | 744.955 | 152 | 148991/200 |
| t=19, V | 990.332 | 193 | 247583/250 |
| t=20, V | 1085.31 | 209 | 108531/100 |
| t=21, V | 1331.19 | 248 | 133119/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
