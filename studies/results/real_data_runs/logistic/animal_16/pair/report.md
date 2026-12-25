# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0004568 and one with kappa = 0.0008671, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0002051 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.15.0; certificate SHA-256 `b4c8783f547b10ebb58e34bca4dfd050d30b7a065ab030c6a619518aa7c1c167`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 20514507/50000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: kappa (index 1). Prior: `[1/10, 1], [0, 1/250]`.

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
    "kappa"
  ],
  "rhs": [
    "V*a + (-1)*V**2*a*kappa"
  ],
  "states": [
    "V"
  ]
}
```

**Certified L = 20514507/50000000000.** The target diameter is at least this exact checked gap.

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
