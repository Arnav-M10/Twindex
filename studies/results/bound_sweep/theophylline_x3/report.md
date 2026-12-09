# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with ka = 1.469 and one with ka = 4.044, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine ka from these data to better than ±1.288 in the worst case. This says ka is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `8ba2d4566a936768ff8c26bb213d31691bf0731e838ec4511186ac00e334a970`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; ka differs by 2575072268343/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Absolute noise bound for every measurement: 112863/125000.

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

**Certified L = 2575072268343/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | Exact data |
| --- | --- | --- |
| t=0, C | 0 | 0 |
| t=27/100, C | 4.4 | 22/5 |
| t=29/50, C | 6.9 | 69/10 |
| t=51/50, C | 8.2 | 41/5 |
| t=101/50, C | 7.8 | 39/5 |
| t=181/50, C | 7.5 | 15/2 |
| t=127/25, C | 6.2 | 31/5 |
| t=707/100, C | 5.3 | 53/10 |
| t=9, C | 4.9 | 49/10 |
| t=243/20, C | 3.7 | 37/10 |
| t=2417/100, C | 1.05 | 21/20 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
