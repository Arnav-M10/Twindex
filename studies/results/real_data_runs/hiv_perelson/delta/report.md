# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with delta = 0.3526 and one with delta = 1.006, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine delta from these data to better than ±0.3266 in the worst case. This says delta is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.12.0; certificate SHA-256 `a9cfdc546b36d3c30fdb69e8ce3be8f839e64a9065fa6bc8021ac45cf5d11491`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; delta differs by 653202314477/1000000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: delta (index 1). Prior: `[1/10, 100], [1/100, 10]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "(60245283/4000)",
    "1860000",
    "1860000",
    "0"
  ],
  "observables": {
    "task0_model0_perelson1_V": "V"
  },
  "params": [
    "c",
    "delta"
  ],
  "rhs": [
    "(10725000000377257499937053631/2500000000000000000000000000000)*Vin + (-1)*Tstar*delta",
    "(-1)*Vni*c + (-1)*Vin*c + (240000000013491/500000000000)*Tstar*delta",
    "(-1)*Vin*c",
    "(-1)*Vni*c + (240000000013491/500000000000)*Tstar*delta"
  ],
  "states": [
    "Tstar",
    "V",
    "Vin",
    "Vni"
  ]
}
```

**Certified L = 653202314477/1000000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=0, task0_model0_perelson1_V | 1.38164e+06 | 9.22e+05 | 2210625175803335167370784129/1600000000000000000000 |
| t=21/200, task0_model0_perelson1_V | 1.45952e+06 | 9.74e+05 | 2335227955391861347844550387/1600000000000000000000 |
| t=169/1000, task0_model0_perelson1_V | 2.89755e+06 | 1.93e+06 | 2318041365103788771227479179/800000000000000000000 |
| t=141/500, task0_model0_perelson1_V | 2.49743e+06 | 1.67e+06 | 199794112098843703173452793/80000000000000000000 |
| t=123/250, task0_model0_perelson1_V | 2.94723e+06 | 1.97e+06 | 943114142057982641861782539/320000000000000000000 |
| t=757/1000, task0_model0_perelson1_V | 2.10401e+06 | 1.4e+06 | 3366423372676215944868822867/1600000000000000000000 |
| t=1029/1000, task0_model0_perelson1_V | 4.30739e+06 | 2.87e+06 | 861477838189637902930694301/200000000000000000000 |
| t=1253/1000, task0_model0_perelson1_V | 3.07882e+06 | 2.05e+06 | 4926106441318802272868034993/1600000000000000000000 |
| t=1533/1000, task0_model0_perelson1_V | 1.80191e+06 | 1.2e+06 | 1441525260412087363756847571/800000000000000000000 |
| t=7/4, task0_model0_perelson1_V | 1.60721e+06 | 1.07e+06 | 2571543571852859276329279497/1600000000000000000000 |
| t=1019/500, task0_model0_perelson1_V | 1.32538e+06 | 8.84e+05 | 21206104091695550473388736771/16000000000000000000000 |
| t=3013/1000, task0_model0_perelson1_V | 936266 | 6.25e+05 | 14980261759841259593854691673/16000000000000000000000 |
| t=3987/1000, task0_model0_perelson1_V | 676453 | 4.51e+05 | 5411627616956852562300296619/8000000000000000000000 |
| t=621/125, task0_model0_perelson1_V | 378911 | 2.53e+05 | 3031284862058800700835934311/8000000000000000000000 |
| t=1493/250, task0_model0_perelson1_V | 231885 | 1.55e+05 | 3710155178437667477210247027/16000000000000000000000 |
| t=6973/1000, task0_model0_perelson1_V | 123016 | 8.21e+04 | 98412824260467689879148204111021/800000000000000000000000000 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
