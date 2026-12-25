# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0005432 and one with kappa = 0.001151, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0003037 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `1b4eea554216c3dffd955df69d474d4ac4fafec59f530e01c73d3d683bbf2b0e`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 607337277/1000000000000 across data-compatible parameters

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

**Certified L = 607337277/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=6, V | 46.5024 | 33.1 | 29064/625 |
| t=7, V | 55.1552 | 33.1 | 34472/625 |
| t=11, V | 251.222 | 84 | 125611/500 |
| t=12, V | 341.175 | 109 | 13647/40 |
| t=13, V | 438.335 | 134 | 87667/200 |
| t=14, V | 859.953 | 236 | 859953/1000 |
| t=15, V | 854.728 | 235 | 106841/125 |
| t=18, V | 1143.28 | 300 | 28582/25 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
