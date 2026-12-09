# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** one parameter set (c = 1.172) provably reproduces every measurement within its noise bound. One fit says nothing about whether other values of c also fit.

Twindex 0.12.0; certificate SHA-256 `0bb674212695e20dbb4b5c73c89d6371b61c07a6c05fbb3f6c57e0d11de88a90`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- theta is data-compatible

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Absolute noise bound for every measurement: 45417/6250.

Target: c (index 2). Prior: `[1/5, 1], [1/100, 1/20], [2/5, 3/2], [1/100, 1/20], [20, 50], [1, 15]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "H0",
    "L0"
  ],
  "observables": {
    "H": "H",
    "L": "L"
  },
  "params": [
    "a",
    "b",
    "c",
    "d",
    "H0",
    "L0"
  ],
  "rhs": [
    "H*a + (-1)*H*L*b",
    "(-1)*L*c + H*L*d"
  ],
  "states": [
    "H",
    "L"
  ]
}
```

No certified pair lower bound is reported.

## Observations

| Location / observable | Value | Exact data |
| --- | --- | --- |
| t=0, H | 30 | 30 |
| t=0, L | 4 | 4 |
| t=1, H | 47.2 | 236/5 |
| t=1, L | 6.1 | 61/10 |
| t=2, H | 70.2 | 351/5 |
| t=2, L | 9.8 | 49/5 |
| t=3, H | 77.4 | 387/5 |
| t=3, L | 35.2 | 176/5 |
| t=4, H | 36.3 | 363/10 |
| t=4, L | 59.4 | 297/5 |
| t=5, H | 20.6 | 103/5 |
| t=5, L | 41.7 | 417/10 |
| t=6, H | 18.1 | 181/10 |
| t=6, L | 19 | 19 |
| t=7, H | 21.4 | 107/5 |
| t=7, L | 13 | 13 |
| t=8, H | 22 | 22 |
| t=8, L | 8.3 | 83/10 |
| t=9, H | 25.4 | 127/5 |
| t=9, L | 9.1 | 91/10 |
| t=10, H | 27.1 | 271/10 |
| t=10, L | 7.4 | 37/5 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
