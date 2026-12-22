# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.04732 and one with beta = 0.05741, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.005047 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `50a0ee05b1820d7ce73f4051f84479843b958d415d068ecb6b1653c438c34569`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 5047002819/500000000000 across data-compatible parameters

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

**Certified L = 5047002819/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=7, V | 67.3616 | 23.8 | 42101/625 |
| t=8, V | 73.2771 | 23.8 | 732771/10000 |
| t=9, V | 81.9226 | 23.8 | 409613/5000 |
| t=10, V | 141.193 | 37.1 | 141193/1000 |
| t=11, V | 291.416 | 68.3 | 36427/125 |
| t=14, V | 719.39 | 146 | 71939/100 |
| t=15, V | 891.258 | 175 | 445629/500 |
| t=16, V | 1026.12 | 197 | 25653/25 |
| t=17, V | 1387.77 | 253 | 138777/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
