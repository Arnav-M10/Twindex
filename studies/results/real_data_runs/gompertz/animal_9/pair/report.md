# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.06851 and one with beta = 0.09126, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.01137 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `ac1cd703dba73fb4af84111c426123490443b5835752f91d64148251f413a33d`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 909926077/40000000000 across data-compatible parameters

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

**Certified L = 909926077/40000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=6, V | 18.5673 | 34 | 185673/10000 |
| t=7, V | 73.2937 | 34 | 732937/10000 |
| t=11, V | 126.821 | 48.6 | 126821/1000 |
| t=12, V | 222.661 | 78 | 222661/1000 |
| t=13, V | 244.727 | 84.4 | 244727/1000 |
| t=14, V | 333.63 | 110 | 33363/100 |
| t=15, V | 367.475 | 119 | 14699/40 |
| t=18, V | 805.779 | 230 | 805779/1000 |
| t=19, V | 1030.03 | 282 | 103003/100 |
| t=20, V | 1272.82 | 337 | 63641/50 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
