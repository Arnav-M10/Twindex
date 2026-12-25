# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0004612 and one with kappa = 0.0008749, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0002069 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `6936c14eb47d1e664bac4e43c15c14ccd9af4947e04ab3a42151aa674e9674ab`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 206853339/500000000000 across data-compatible parameters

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

**Certified L = 206853339/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=11, V | 109.368 | 41.8 | 13671/125 |
| t=14, V | 390.509 | 122 | 390509/1000 |
| t=15, V | 430.638 | 132 | 215319/500 |
| t=16, V | 413.646 | 128 | 206823/500 |
| t=17, V | 544.865 | 161 | 108973/200 |
| t=18, V | 749.495 | 210 | 149899/200 |
| t=21, V | 1312.83 | 337 | 131283/100 |
| t=22, V | 1414.76 | 359 | 35369/25 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
