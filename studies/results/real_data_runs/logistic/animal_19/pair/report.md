# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0007506 and one with kappa = 0.0009088, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±7.912e-05 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `2d13e656f60b5e0dc0f726adc667d82a357d1fa734432f6a367679f7f6765242`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 79120921/500000000000 across data-compatible parameters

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

**Certified L = 79120921/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 105.726 | 28.7 | 52863/500 |
| t=10, V | 193.448 | 47.7 | 24181/125 |
| t=11, V | 247.537 | 58.7 | 247537/1000 |
| t=14, V | 660.645 | 134 | 132129/200 |
| t=15, V | 677.33 | 137 | 67733/100 |
| t=16, V | 844.108 | 164 | 211027/250 |
| t=17, V | 1020.25 | 193 | 4081/4 |
| t=18, V | 1257.93 | 230 | 125793/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
