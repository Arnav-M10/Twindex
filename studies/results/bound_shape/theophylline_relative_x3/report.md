# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with ka = 1.267 and one with ka = 4.663, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine ka from these data to better than ±1.698 in the worst case. This says ka is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `a91b307a8c12e88cf79e5c4f46bf33e4de8c81e7a7b8bf195cba92257fdc63d6`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; ka differs by 3395513438333/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: ka (index 0). Prior: `[1/100, 5], [1/100, 5], [53/10, 16]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "G0",
    "0"
  ],
  "observables": {
    "C": "C"
  },
  "params": [
    "ka",
    "ke",
    "G0"
  ],
  "rhs": [
    "(-1)*g*ka",
    "(-1)*C*ke + g*ka"
  ],
  "states": [
    "g",
    "C"
  ]
}
```

**Certified L = 3395513438333/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=0, C | 0 | 0.179 | 0 |
| t=27/100, C | 4.4 | 0.969 | 22/5 |
| t=29/50, C | 6.9 | 1.42 | 69/10 |
| t=51/50, C | 8.2 | 1.65 | 41/5 |
| t=101/50, C | 7.8 | 1.58 | 39/5 |
| t=181/50, C | 7.5 | 1.53 | 15/2 |
| t=127/25, C | 6.2 | 1.29 | 31/5 |
| t=707/100, C | 5.3 | 1.13 | 53/10 |
| t=9, C | 4.9 | 1.06 | 49/10 |
| t=243/20, C | 3.7 | 0.844 | 37/10 |
| t=2417/100, C | 1.05 | 0.368 | 21/20 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
