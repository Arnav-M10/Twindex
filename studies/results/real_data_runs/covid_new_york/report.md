# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with R0_NY = 1.501 and one with R0_NY = 4.997, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine R0_NY from these data to better than ±1.748 in the worst case. This says R0_NY is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.10.0; certificate SHA-256 `25e92d59172092a89469d64b2b2597e5da05e3480aff42a1511ab63df3dd8c77`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; R0_NY differs by 6993/2000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: R0_NY (index 1). Prior: `[1000, 10000], [3/2, 5], [1/100, 1/5]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "I0_NY",
    "0",
    "19540000 + (-1)*I0_NY"
  ],
  "observables": {
    "y_I_NY": "I_"
  },
  "params": [
    "I0_NY",
    "R0_NY",
    "gamma_NY"
  ],
  "rhs": [
    "(-1)*I_*gamma_NY + (1/19540000)*I_*S_*R0_NY*gamma_NY",
    "I_*gamma_NY",
    "(-1/19540000)*I_*S_*R0_NY*gamma_NY"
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
| t=0, y_I_NY | 2945 | 1.28e+03 | 2945 |
| t=1, y_I_NY | 3400 | 1.28e+03 | 3400 |
| t=2, y_I_NY | 4090 | 1.28e+03 | 4090 |
| t=3, y_I_NY | 5084 | 1.28e+03 | 5084 |
| t=4, y_I_NY | 4797 | 1.28e+03 | 4797 |
| t=5, y_I_NY | 5160 | 1.28e+03 | 5160 |
| t=6, y_I_NY | 7036 | 1.28e+03 | 7036 |
| t=7, y_I_NY | 6999 | 1.28e+03 | 6999 |
| t=8, y_I_NY | 7534 | 1.28e+03 | 7534 |
| t=9, y_I_NY | 7237 | 1.28e+03 | 7237 |
| t=10, y_I_NY | 7015 | 1.28e+03 | 7015 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
