# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.07697 and one with beta = 0.1105, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.01677 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `3b9cf7fb4aeeec1d05664b5e20f293ec47c39d8edb8891feb3062b01e664cd8e`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 3353654587/100000000000 across data-compatible parameters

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

**Certified L = 3353654587/100000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=7, V | 50.0218 | 23.4 | 250109/5000 |
| t=11, V | 309.519 | 70.8 | 309519/1000 |
| t=12, V | 324.896 | 73.8 | 40612/125 |
| t=13, V | 450.842 | 97.1 | 225421/500 |
| t=14, V | 572.451 | 119 | 572451/1000 |
| t=15, V | 664.337 | 134 | 664337/1000 |
| t=18, V | 1151.69 | 214 | 115169/100 |
| t=19, V | 1338.38 | 242 | 66919/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
