# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0005392 and one with kappa = 0.001034, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0002473 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `cc53117e7155c414c26dc26f650fa381bd92b9b4f10087441946aebabd79ec3a`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 123660311/250000000000 across data-compatible parameters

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

**Certified L = 123660311/250000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 105.726 | 40.6 | 52863/500 |
| t=10, V | 193.448 | 67.5 | 24181/125 |
| t=11, V | 247.537 | 83 | 247537/1000 |
| t=14, V | 660.645 | 189 | 132129/200 |
| t=15, V | 677.33 | 193 | 67733/100 |
| t=16, V | 844.108 | 233 | 211027/250 |
| t=17, V | 1020.25 | 273 | 4081/4 |
| t=18, V | 1257.93 | 325 | 125793/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
