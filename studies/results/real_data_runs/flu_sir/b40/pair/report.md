# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 1.601 and one with beta = 1.774, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.08678 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `cabefcea0e38ae6ac4babfd1b9c0a16696bfa22df6931e4f7f949da94df5fd6a`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 173551284197/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: beta (index 0). Prior: `[1, 4], [1/10, 1]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "(760/763)",
    "(3/763)"
  ],
  "observables": {
    "I": "I"
  },
  "params": [
    "beta",
    "gamma"
  ],
  "rhs": [
    "(-1)*S*I*beta",
    "(-1)*I*gamma + S*I*beta"
  ],
  "states": [
    "S",
    "I"
  ]
}
```

**Certified L = 173551284197/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=1, I | 0.0104849 | 0.0524 | 8/763 |
| t=2, I | 0.034076 | 0.0524 | 26/763 |
| t=3, I | 0.0996068 | 0.0524 | 76/763 |
| t=4, I | 0.294889 | 0.0524 | 225/763 |
| t=5, I | 0.390564 | 0.0524 | 298/763 |
| t=6, I | 0.338139 | 0.0524 | 258/763 |
| t=7, I | 0.305374 | 0.0524 | 233/763 |
| t=8, I | 0.247706 | 0.0524 | 27/109 |
| t=9, I | 0.167759 | 0.0524 | 128/763 |
| t=10, I | 0.0891219 | 0.0524 | 68/763 |
| t=11, I | 0.0380079 | 0.0524 | 29/763 |
| t=12, I | 0.0183486 | 0.0524 | 2/109 |
| t=13, I | 0.00524246 | 0.0524 | 4/763 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
