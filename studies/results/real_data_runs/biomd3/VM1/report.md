# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with VM1 = 0.3 and one with VM1 = 29.97, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine VM1 from these data to better than ±14.84 in the worst case. This says VM1 is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.11.0; certificate SHA-256 `dd001aced73d730129e93cf4e98c2c8dae2be3412d561d95049bdf68171911d4`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; VM1 differs by 29672999997163/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Absolute noise bound for every measurement: 1/100.

Target: VM1 (index 0). Prior: `[3/10, 30], [1/10, 10], [1/20, 5]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "(1/100)",
    "(1/100)",
    "(1/100)"
  ],
  "observables": {
    "C": "C",
    "M": "M",
    "X": "X"
  },
  "params": [
    "VM1",
    "VM3",
    "Kc"
  ],
  "rhs": [
    "(((1/40))) - (C*((1/100))) - (((C*((1/4)))*X)*((C + ((1/50)))**(-1)))",
    "((((1 + ((-1)*M)))*(((C*VM1)*((C + Kc)**(-1)))))*(((((1/200)) + ((-1)*M)) + 1)**(-1))) - ((M*((3/2)))*((((1/200)) + M)**(-1)))",
    "(((((M*VM3)))*(1 + ((-1)*X)))*(((((1/200)) + ((-1)*X)) + 1)**(-1))) - (((((1/2)))*X)*((((1/200)) + X)**(-1)))"
  ],
  "states": [
    "C",
    "M",
    "X"
  ]
}
```

**Certified L = 29672999997163/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | Exact data |
| --- | --- | --- |
| t=0, C | 0.01 | 1/100 |
| t=1, C | 0.0347582 | 6951642749/200000000000 |
| t=2, C | 0.059286 | 59285987341/1000000000000 |
| t=3, C | 0.0835683 | 83568294651/1000000000000 |
| t=4, C | 0.107607 | 107607380447/1000000000000 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
