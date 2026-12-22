# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0003216 and one with kappa = 0.000769, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0002237 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `97cc9c7294e085b68ad54192abcfba57932e6bdf481a78b3f5aa50afb25a5d15`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 44741201/100000000000 across data-compatible parameters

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

**Certified L = 44741201/100000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=9, V | 70.7443 | 23.4 | 707443/10000 |
| t=10, V | 94.6204 | 26.2 | 236551/2500 |
| t=11, V | 118.289 | 31.6 | 118289/1000 |
| t=14, V | 326.417 | 74 | 326417/1000 |
| t=15, V | 477.248 | 102 | 59656/125 |
| t=16, V | 617.306 | 126 | 308653/500 |
| t=17, V | 847.312 | 165 | 105914/125 |
| t=18, V | 1168.65 | 216 | 23373/20 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
