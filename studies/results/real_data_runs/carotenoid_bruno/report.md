# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with init_b10_1 = 3.813 and one with init_b10_1 = 4.66, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine init_b10_1 from these data to better than ±0.4235 in the worst case. This says init_b10_1 is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.11.0; certificate SHA-256 `45a422e694d7c646f98a0d51b3186c24eaa0d0f3674e25eb38463b16f058c207`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; init_b10_1 differs by 847018255413/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: init_b10_1 (index 0). Prior: `[1/100000, 1000], [1/100000, 1000], [1/100000, 1000], [1/100000, 1000], [1/100000, 1000], [1/100000, 1000], [1/100000, 1000]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "0",
    "0",
    "init_b10_1",
    "0",
    "0",
    "0",
    "0"
  ],
  "observables": {
    "ob10": "b10"
  },
  "params": [
    "init_b10_1",
    "k5",
    "kb1",
    "kb2",
    "kc1",
    "kc2",
    "kc4"
  ],
  "rhs": [
    "0",
    "(-1)*bcry*kc1",
    "(-1)*b10*kb2 + bcry*kc1",
    "b10*kb2",
    "(-1)*ohb10*kc4",
    "ohb10*kc4 + bcry*kc1",
    "0"
  ],
  "states": [
    "bcar",
    "bcry",
    "b10",
    "bio",
    "ohb10",
    "ohbio",
    "zea"
  ]
}
```

**Certified L = 847018255413/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=5, ob10 | 3.97338 | 0.813 | 794677/200000 |
| t=15, ob10 | 3.97612 | 0.813 | 1988059/500000 |
| t=30, ob10 | 3.12959 | 0.641 | 312959/100000 |
| t=60, ob10 | 3.13142 | 0.642 | 1565709/500000 |
| t=90, ob10 | 3.10554 | 0.637 | 3105543/1000000 |
| t=120, ob10 | 2.2797 | 0.469 | 1139851/500000 |
| t=180, ob10 | 1.32161 | 0.277 | 1321613/1000000 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
