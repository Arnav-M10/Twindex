# The best possible fits, proved

Certificates behind the "best possible fit" results on the 1978 influenza counts. A *paving* proves that no
parameters in the box keep every miss within the lower limit; a *witness* proves that the stated parameters keep
every miss within the upper limit. Unit: pupils.

| Files | Model | Best worst-case miss | Boxes |
|---|---|---|---|
| `sir_3_*` | SIR | in (24.835, 24.861] | 119 |
| `sir_5_*` | SIR | in (24.84804, 24.8483] | 125 |
| `sibr_3_*` | SIR with a stage in bed | in (23.852, 23.877] | 2,791 |
| `sibr_6_*` | SIR with a stage in bed | in (23.864648, 23.864672] | 2,823 |

`sibr_3_paving.json.gz` and `sibr_6_paving.json.gz` (over 100 MB each) are attached to release 0.16.0 on GitHub
instead of being stored here. Replay a file with

```console
$ twindex check studies/results/best_fit/sir_5_paving.json.gz
```

The large ones need `--max-megabytes 900`.
