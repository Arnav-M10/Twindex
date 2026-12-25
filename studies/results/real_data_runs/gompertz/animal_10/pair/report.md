# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.0357 and one with beta = 0.1039, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.03412 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `fad7fc93400a1e61085bfe12774a279825adaee2da3c7be606bb847495369fc9`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 68243148483/1000000000000 across data-compatible parameters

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

**Certified L = 68243148483/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=6, V | 26.88 | 34 | 672/25 |
| t=11, V | 144.151 | 54.1 | 144151/1000 |
| t=12, V | 193.402 | 69.3 | 96701/500 |
| t=13, V | 281.171 | 94.8 | 281171/1000 |
| t=14, V | 294.886 | 98.7 | 147443/500 |
| t=15, V | 391.884 | 125 | 97971/250 |
| t=18, V | 744.955 | 215 | 148991/200 |
| t=19, V | 990.332 | 273 | 247583/250 |
| t=20, V | 1085.31 | 295 | 108531/100 |
| t=21, V | 1331.19 | 350 | 133119/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
