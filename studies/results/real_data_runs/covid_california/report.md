# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with R0_CA = 1.502 and one with R0_CA = 4.998, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine R0_CA from these data to better than ±1.748 in the worst case. This says R0_CA is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.10.0; certificate SHA-256 `3ea98c1409bbb0d27fda96531a8c2f055ed0edd7536c42dddb3663eb365e54ee`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; R0_CA differs by 6993/2000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: R0_CA (index 1). Prior: `[100, 1000], [3/2, 5], [1/100, 1/5]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "I0_CA",
    "0",
    "39560000 + (-1)*I0_CA"
  ],
  "observables": {
    "y_I_CA": "I_"
  },
  "params": [
    "I0_CA",
    "R0_CA",
    "gamma_CA"
  ],
  "rhs": [
    "(-1)*I_*gamma_CA + (1/39560000)*I_*S_*R0_CA*gamma_CA",
    "I_*gamma_CA",
    "(-1/39560000)*I_*S_*R0_CA*gamma_CA"
  ],
  "states": [
    "I_",
    "R_",
    "S_"
  ]
}
```

**Certified L = 6993/2000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=0, y_I_CA | 225 | 343 | 225 |
| t=1, y_I_CA | 187 | 343 | 187 |
| t=2, y_I_CA | 282 | 343 | 282 |
| t=3, y_I_CA | 462 | 343 | 462 |
| t=4, y_I_CA | 430 | 343 | 430 |
| t=5, y_I_CA | 460 | 343 | 460 |
| t=6, y_I_CA | 901 | 343 | 901 |
| t=7, y_I_CA | 758 | 343 | 758 |
| t=8, y_I_CA | 437 | 343 | 437 |
| t=9, y_I_CA | 757 | 343 | 757 |
| t=10, y_I_CA | 1286 | 343 | 1286 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
