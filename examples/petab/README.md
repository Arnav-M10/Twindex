# PEtab problems

Four problems copied unchanged from the
[Benchmark-Models-PEtab](https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab)
collection (commit `49900951`, BSD 3-Clause; see `LICENSE-Benchmark-Models-PEtab`),
so the PEtab workflow runs offline:

| Folder | Paper | Data |
|---|---|---|
| `Bertozzi_PNAS2020` | Bertozzi et al., *PNAS* 117 (2020): SIR model of early COVID-19 | confirmed cases, New York and California, March 2020 |
| `Perelson_Science1996` | Perelson et al., *Science* 271 (1996): HIV-1 dynamics under ritonavir | plasma HIV-1 RNA of one patient, 7 days |
| `Armistead_CellDeathDis2024` | Armistead et al., *Cell Death Dis.* (2024): sphingolipid metabolism with ceramide feedback | lipidomics of wild-type and mutant zebrafish embryos |
| `Bruno_JExpBot2016` | Bruno et al., *J. Exp. Bot.* 67 (2016): carotenoid cleavage by *Arabidopsis* CCD4 | in vitro product time courses |

```bash
twindex import-petab examples/petab/Bertozzi_PNAS2020/problem.yaml \
    --condition u_CA --sigmas 2 --output covid_ca
twindex ode covid_ca/model.json covid_ca/data.csv --target R0_CA
```

Results for both are in [docs/real-data.md](../../docs/real-data.md).
