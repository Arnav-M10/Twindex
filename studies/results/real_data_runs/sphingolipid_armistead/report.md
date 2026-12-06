# Twindex evidence report

Exact replay: **VALID**.

**In plain words:** two parameter sets, one with k00 = 0.001 and one with k00 = 330.3, both reproduce every measurement within its noise bound, and the exact checker verified this. So no method can determine k00 from these data to better than ±165.2 in the worst case. This says k00 is *at least* this uncertain; it does not say how uncertain it actually is.

Twindex 0.11.0; certificate SHA-256 `b453136d98e69e5f17e549cfb24c75b09f857cfac9c5fd4f6be8a272ade63f38`.

[Certificate](certificate.json) · [Exact replay details](replay.json)

- twins certified; k00 differs by 82584029381127/250000000000 across data-compatible parameters

**No U claimed** (no upper bound on the uncertainty). A small lower bound or a failed search proves nothing about uniqueness.

## Assumptions

Polynomial ODE; affine observables; exact parameter-dependent initial values; weighted tube proves existence over the candidate horizon.
Noise is deterministic and bounded componentwise, not a statistical interval.
Each measurement has its own absolute noise bound (the Noise column under Observations).

Target: k00 (index 0). Prior: `[1/1000, 1000], [1/1000, 1000], [1/1000, 1000], [1/1000, 1000], [1/1000, 1000], [1/1000, 1000], [1/1000, 1000], [1/1000, 1000], [1/2, 999/1000], [-999/1000, -1/1000]`.

Model and initial/boundary data (exact input):

```json
{
  "initial": [
    "(247/250)",
    "(79/200000)",
    "(1551/1000)",
    "(183/250000)"
  ],
  "observables": {
    "Cer_obs": "Cer",
    "S1P_obs": "S1P",
    "Sphinga_obs": "Sphinga",
    "Sphingo_obs": "Sphingo"
  },
  "params": [
    "k00",
    "k0",
    "k_d",
    "k1",
    "k2",
    "k3",
    "k4",
    "k5",
    "alpha_hai1a",
    "alpha_cer"
  ],
  "rhs": [
    "Sphinga*k0 + Sphingo*k2 + (-1)*Cer*k1 + (-1)*Cer*k_d",
    "S1P*k4 + (-1)*Sphingo*k3 + Sphingo*k3*alpha_hai1a + (-1)*Sphingo*k2 + Cer*k1",
    "(-1)*S1P*k5 + (-1)*S1P*k4 + Sphingo*k3 + (-1)*Sphingo*k3*alpha_hai1a",
    "k00 + k00*alpha_cer + (-1)*Sphinga*k0"
  ],
  "states": [
    "Cer",
    "Sphingo",
    "S1P",
    "Sphinga"
  ]
}
```

**Certified L = 82584029381127/250000000000.** The target diameter is at least this exact checked gap.

## Observations

| Location / observable | Value | ± Noise | Exact data |
| --- | --- | --- | --- |
| t=0, Sphinga_obs | 0.000806 | 0.000194 | 403/500000 |
| t=0, Sphinga_obs | 0.000618 | 0.000194 | 309/500000 |
| t=0, Sphinga_obs | 0.000675 | 0.000194 | 27/40000 |
| t=0, Sphinga_obs | 0.000828 | 0.000194 | 207/250000 |
| t=2, Sphinga_obs | 0.00017662 | 0.000194 | 176620209326007/1000000000000000000 |
| t=2, Sphinga_obs | 0.000144833 | 0.000194 | 72416447887237/500000000000000000 |
| t=2, Sphinga_obs | 0.000137135 | 0.000194 | 68567450735357/500000000000000000 |
| t=2, Sphinga_obs | 0.000181913 | 0.000194 | 181912527619117/1000000000000000000 |
| t=0, Cer_obs | 1.02701 | 0.272 | 51350711492413/50000000000000 |
| t=0, Cer_obs | 0.886289 | 0.272 | 443144370252229/500000000000000 |
| t=0, Cer_obs | 0.945776 | 0.272 | 189155251331489/200000000000000 |
| t=0, Cer_obs | 1.09427 | 0.272 | 21885381092071/20000000000000 |
| t=2, Cer_obs | 0.612245 | 0.272 | 153061134657389/250000000000000 |
| t=2, Cer_obs | 0.665791 | 0.272 | 665790676225569/1000000000000000 |
| t=2, Cer_obs | 0.712635 | 0.272 | 178158657268343/250000000000000 |
| t=2, Cer_obs | 0.641981 | 0.272 | 320990579549943/500000000000000 |
| t=0, Sphingo_obs | 0.00038424 | 0.000156 | 192119868054911/500000000000000000 |
| t=0, Sphingo_obs | 0.000391938 | 0.000156 | 391938220558207/1000000000000000000 |
| t=0, Sphingo_obs | 0.000371486 | 0.000156 | 371485514201383/1000000000000000000 |
| t=0, Sphingo_obs | 0.000431025 | 0.000156 | 26939092355769/62500000000000000 |
| t=2, Sphingo_obs | 0.000334878 | 0.000156 | 334877541530201/1000000000000000000 |
| t=2, Sphingo_obs | 0.000231659 | 0.000156 | 115829369164781/500000000000000000 |
| t=2, Sphingo_obs | 0.00020323 | 0.000156 | 101614967481591/500000000000000000 |
| t=2, Sphingo_obs | 0.000227794 | 0.000156 | 227793942150799/1000000000000000000 |
| t=0, S1P_obs | 1.421 | 0.453 | 1421/1000 |
| t=0, S1P_obs | 1.682 | 0.453 | 841/500 |
| t=0, S1P_obs | 1.614 | 0.453 | 807/500 |
| t=0, S1P_obs | 1.498 | 0.453 | 749/500 |
| t=0, S1P_obs | 1.541 | 0.453 | 1541/1000 |

![Observations and candidate samples](observations.png)

Curves and samples are candidate polynomial values. Data bars show the applicable absolute noise bounds. Candidate error bands or bars are certified only for witnesses whose own replay is VALID; consult replay.json for bounds.

## Numerical evidence

[Numerical audit](numerical-audit.json): numerical evidence, not proof.
Its sampled gaps and local rank diagnostics provide no global upper bound.
