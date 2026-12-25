# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with beta = 0.03151 and one with beta = 0.07685, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine beta from these data to better than ±0.02267 in the worst case. This says beta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `7db5f93bcd588836e2b4392616721ee86856edf7dcc4ad9cda126704f21d86cb`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; beta differs by 22670941379/500000000000 across data-compatible parameters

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

**Certified L = 22670941379/500000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=7, V | 67.3616 | 33.6 | 42101/625 |
| t=8, V | 73.2771 | 33.6 | 732771/10000 |
| t=9, V | 81.9226 | 33.6 | 409613/5000 |
| t=10, V | 141.193 | 52.5 | 141193/1000 |
| t=11, V | 291.416 | 96.5 | 36427/125 |
| t=14, V | 719.39 | 206 | 71939/100 |
| t=15, V | 891.258 | 247 | 445629/500 |
| t=16, V | 1026.12 | 278 | 25653/25 |
| t=17, V | 1387.77 | 358 | 138777/100 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
