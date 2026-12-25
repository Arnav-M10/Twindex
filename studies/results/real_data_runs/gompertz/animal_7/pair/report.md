# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.09694 and one with beta = 0.1953, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.04917 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `6028f34334d204097ebc720114d0c9057732bdfbb3e36df2a19354f592961786`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 4916880223/50000000000 across data-compatible parameters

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

**Certified L = 4916880223/50000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=6, V | 94.728 | 36.5 | 11841/125 |
| t=7, V | 126.094 | 46.3 | 63047/500 |
| t=11, V | 333.137 | 105 | 333137/1000 |
| t=12, V | 538.681 | 157 | 538681/1000 |
| t=13, V | 669.93 | 188 | 66993/100 |
| t=14, V | 762.528 | 210 | 95316/125 |
| t=15, V | 923.718 | 247 | 461859/500 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
