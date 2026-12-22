# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.1027 and one with beta = 0.1229, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.01006 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `101a6fec943787f1334eeeea1ac16e359d768b70c7bdade261dd065002cdc18d`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 10064327719/500000000000 across data-compatible parameters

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

**Certified L = 10064327719/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=5, V | 54.8864 | 24.3 | 34304/625 |
| t=6, V | 59.408 | 24.3 | 7426/125 |
| t=7, V | 85.6623 | 25 | 856623/10000 |
| t=11, V | 261.573 | 63.8 | 261573/1000 |
| t=12, V | 412.266 | 93.5 | 206133/500 |
| t=13, V | 488.451 | 108 | 488451/1000 |
| t=14, V | 618.855 | 132 | 123771/200 |
| t=15, V | 798.997 | 163 | 798997/1000 |
| t=18, V | 1218.72 | 232 | 30468/25 |
| t=19, V | 1415.47 | 264 | 141547/100 |
| t=20, V | 1410.15 | 263 | 28203/20 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
