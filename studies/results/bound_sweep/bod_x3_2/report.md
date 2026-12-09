# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with theta2 = 0.2251 and one with theta2 = 1.602, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine theta2 from these data to better than ±0.6882 in the worst case. This says theta2 is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `dd2d507e86a92f40cbb2f2085bd8bb69ca9c561d30bafc77b9d212c21a57623c`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; theta2 differs by 86028253823/62500000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Absolute noise bound for every measurement: 221931/50000.

Target: theta2 (index 1). Prior: `[1, 60], [1/100, 10]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "0"
  ],
  "observables": {
    "y": "y"
  },
  "params": [
    "theta1",
    "theta2"
  ],
  "rhs": [
    "theta1*theta2 + (-1)*y*theta2"
  ],
  "states": [
    "y"
  ]
}
```

**Certified L = 86028253823/62500000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | Exact data |
| --- | --- | --- |
| t=1, y | 8.3 | 83/10 |
| t=2, y | 10.3 | 103/10 |
| t=3, y | 19 | 19 |
| t=4, y | 16 | 16 |
| t=5, y | 15.6 | 78/5 |
| t=7, y | 19.8 | 99/5 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
