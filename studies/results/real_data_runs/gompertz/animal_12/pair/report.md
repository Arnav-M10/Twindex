# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.05769 and one with beta = 0.0735, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.007901 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `e99394ef2590cbe46753e8b1734d15fd0a5d19d3216b552ec6a094bc088889d4`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 7901493097/500000000000 across data-compatible parameters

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

**Certified L = 7901493097/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=11, V | 109.368 | 29.6 | 13671/125 |
| t=14, V | 390.509 | 86.1 | 390509/1000 |
| t=15, V | 430.638 | 93.5 | 215319/500 |
| t=16, V | 413.646 | 90.3 | 206823/500 |
| t=17, V | 544.865 | 114 | 108973/200 |
| t=18, V | 749.495 | 149 | 149899/200 |
| t=21, V | 1312.83 | 238 | 131283/100 |
| t=22, V | 1414.76 | 254 | 35369/25 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
