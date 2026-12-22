# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with kappa = 0.0006836 and one with kappa = 0.0009278, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine kappa from these data to better than ±0.0001221 in the worst case. This says kappa is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `abab8ea662d4f15e2dcf2d2e9886dcf746540b40038db0ad1d20f274f64538b4`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; kappa differs by 48828107/200000000000 across data-compatible parameters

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

**Certified L = 48828107/200000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=7, V | 68.8774 | 24.1 | 344387/5000 |
| t=8, V | 113.918 | 31.4 | 56959/500 |
| t=9, V | 133.386 | 35.9 | 66693/500 |
| t=10, V | 213.201 | 53.1 | 213201/1000 |
| t=11, V | 450.501 | 99.6 | 450501/1000 |
| t=14, V | 842.852 | 169 | 210713/250 |
| t=15, V | 1069.63 | 206 | 106963/100 |
| t=16, V | 1083.35 | 208 | 21667/20 |
| t=17, V | 1106.76 | 212 | 27669/25 |
| t=18, V | 1289.6 | 241 | 6448/5 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
