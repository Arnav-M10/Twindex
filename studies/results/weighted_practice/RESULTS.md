> **Status (repository note).** This is the report of the agent that produced these files, kept as delivered.
> Independently confirmed with `studies/weighted_practice_check.py`: the 1,345 stage leaves tile the box and
> every stage, BOD and theophylline file is VALID in both checkers. Not independently checked: the SIR and
> four-parameter files, timings, sizes, and the count of leaves that no single datum excludes.
> Paths in the replay section refer to the agent's bundle; here the files are in this directory
> (the stage leaves in `stage_certs.tar`) and the scripts in `studies/`.

# Does combining measurements pay at realistic tolerances?

**[PROVED]** On the full three-parameter stage-in-bed prior at **±20 pupils**, the new weighted search gives **1,345 outside leaves and zero unresolved**. Both exact APIs accepted every saved general-format box certificate. Exact midpoint reconstruction covers the prior. **[KNOWN]** The published single-datum proof uses 1,598 boxes. **[PROVED]** The difference is 253 boxes, or **15.83% fewer** relative to that proof. This is a comparison of two constructions. It does not give a lower bound for every single-datum strategy.

**[NUMERICS]** The new files total **37,525,908 gzip bytes** (36,646.4 KiB), plus 28,745 bytes for the plain tree index. That is about **6.27% more** compressed storage before the index than the paper's 34,484 KiB. Summed main and reference times were 10.74 and 23.05 minutes respectively. Both are below the reported totals, with different verification settings. A timing gain attributable to weights alone remains **[OPEN]**.

**[PROVED]** The clearest matched improvement is biochemical oxygen demand (BOD). At ±3.2 mg/L and the paper's outward interval [0.481,0.683], widest-relative-side search needs **454 total leaves with the single rule and 77 with the weighted rule** in these runs. With adaptive splits the weighted run uses **23**. All three have one retained leaf. **[NUMERICS]** The matched weighted file uses 80,655 versus 352,861 gzip bytes and both checkers ran faster. Adaptive weighting cuts leaves further but stores more pieces and bytes than widest-side weighting.

**[PROVED]** The four-parameter stage-in-bed problem at ±40 has a certified transmission diameter between **0.26 and 0.32 per day** on the restricted prior below. The algorithm used only individual observations on the three outside leaves. This demonstrates an enclosure with four genuinely varying parameters. It supplies no evidence that weights enabled it.

**[NUMERICS]** For SIR and theophylline, fewer leaves did not reliably translate into smaller files or quicker checks. On theophylline a particularly large count reduction came with 187,108 extra gzip bytes versus matched single pruning.

## [PROVED] How to read the comparison

Every new successful row below is backed by saved general-format files accepted by both public APIs. Count both outside and unresolved leaves. The multi column counts outside leaves with more than one stored observation. Pieces include unused tails. Bytes are sums of independent gzip files at level 9, excluding the index, checker and documents. For a stock single paving there is no separate geometry index.

**[KNOWN]** Rows marked published come from the supplied paper, main.tex influenza table and cost paragraph (lines 648–664, 800–830), ESM_1.tex cost table and notes (lines 290–333), and docs/real-data.md. Both checkers accepted those proofs according to the author. The paper reports large-file totals in core time, with up to 32 time cells including retries and 13 processes. The values for the saturated model are accepting replay seconds.

**[OPEN]** Both paper tables label the size column as KiB of gzip JSON. I reproduce that unit. The handoff and docs/real-data.md also call 387,530 the four-parameter piece count. I could not independently establish that number as a piece count. The large files are missing from the zip. Dashes indicate unavailable measurements. There is no new verdict on those original files.

**[NUMERICS]** All new timings are wall seconds inside each API, excluding loading and gzip. The main depth is 3. Reference replay normally tries one cell and retries at eight where necessary. Tables include the cost of failed first attempts. Pair checks use the successful setting in the manifest. Concurrent load, trial policies, per-leaf parsing, search settings and hardware can affect comparisons. The published baseline and new runs have the same physical model, prior, observations, tolerance and parameter order 2 for the school infeasibility cases. They are not a controlled timing experiment.

| Case | Method | Leaves | Multi | Pieces | gzip bytes | Main | Reference |
|---|---|---:|---:|---:|---:|---:|---:|
| Stage 20 | published single | 1,598 | 0 | — | 34,484 KiB | 15 min | 2.1 h |
| Stage 20 | weighted search | 1,345 | 469 | 44,681 | 37,525,908 | 644.21 s | 1,382.78 s |
| SIR 20 | original and single pruning | 73 | 0 | 1,377 | 488,795 | 15.27 | 23.96 |
| SIR 20 | weighted pruning | 66 | 6 | 1,358 | 497,719 | 14.81 | 48.71 |
| SIR free first cases 20 | published single | 1,080 | 0 | — | 14,942 KiB | 13 min | 1.8 h |
| SIR free first cases 20 | weighted | OPEN | — | — | — | — | — |
| Saturated SIR 20 | published single | 360 | 0 | — | 4,699 KiB | 333 | 618 |
| Saturated SIR 20 | weighted | OPEN | — | — | — | — | — |
| Stage free first cases 20 | published single | 10,399 | 0 | — | 387,530 KiB | 3.8 h | 28 h |
| Stage free first cases 20 | weighted | OPEN | — | — | — | — | — |
| SIR 40 | supplied single | 94 | 0 | 1,881 | 660,285 | 21.89 | 69.00 |
| SIR 40 | single pruning | 92 | 0 | 1,815 | 629,320 | 21.83 | 59.45 |
| SIR 40 | weighted pruning | 80 | 8 | 1,971 | 720,480 | 22.46 | 67.54 |
| Theophylline 1 | supplied single | 158 | 0 | 1,166 | 263,545 | 4.99 | 11.76 |
| Theophylline 1 | single pruning | 157 | 0 | 1,189 | 283,659 | 5.33 | 12.58 |
| Theophylline 1 | weighted pruning | 39 | 12 | 1,389 | 470,767 | 3.66 | 13.23 |
| BOD paper interval | single widest | 454 | 0 | 1,936 | 352,861 | 2.30 | 4.91 |
| BOD paper interval | weighted widest | 77 | 32 | 372 | 80,655 | 0.41 | 0.90 |
| BOD paper interval | single adaptive | 164 | 0 | 869 | 200,032 | 1.15 | 2.12 |
| BOD paper interval | weighted adaptive | 23 | 16 | 515 | 119,661 | 0.50 | 0.75 |
| BOD handoff interval | single widest | 331 | 0 | 1,401 | 248,956 | 1.53 | 5.75 |
| BOD handoff interval | weighted widest | 65 | 29 | 324 | 69,548 | 0.34 | 1.37 |
| BOD handoff interval | weighted adaptive | 15 | 13 | 419 | 98,175 | 0.50 | 0.70 |
| Stage free first cases 40, local | adaptive with weights allowed | 4 | 0 | 63 | 76,292 | 1.77 | 15.64 |

## [PROVED] What the stage search checks

The prior is β in [1,6], γ in [0.2,3], δ in [0.1,2]. Initial S,I,B are (759,1,3)/763. Only B is observed, on days 1 through 13. The common bound is 20/763. Stage.json encodes midpoint splits starting from r, with child suffixes 0 and 1. Its separate open list records any unfinished region. Each closed leaf is an ordinary box_ode file on the original problem. The reproduction script checks the model, data and common bound, reconstructs the exact rational boxes, binds the hash of every saved file, and rejects missing or surplus leaves. Splitting a parent covers it by the two children. Thus closed leaves certify precisely the stated part of the prior. The tree's geometry check complements the two public API calls on every leaf.

**[PROVED]** Of 469 multi-measurement leaves, **342** have no strictly positive single-datum margin on any day through the final supported measurement, using exactly the same family and envelope. The other 127 multi-measurement leaves already admit a single test. A further 876 leaves use the ordinary test. The control evaluates the bed component at each day with rational Horner-equivalent power sums, subtracting the common tolerance, the envelope and the absolute sum of parameter coefficients scaled by products of half-widths. The signed support cancels variation before taking absolute values. This explains a local benefit without attributing the entire tree difference to weights. Later days or another candidate are outside this control.

**[NUMERICS]** The search builds order-two solution jets and uses the supplied combine_search LP. It normalizes the absolute weights by the tolerances. It penalizes each nonconstant common monomial by its combined absolute coefficient and each observation by its envelope budget. The LP is solved on observations available at each candidate end time. A single nonzero coefficient falls back to the ordinary test. Strict exact replay handles every floating decision, including weight rounding. New stage proposals try (time degree, bits, mesh per day) = (5,24,4) then degree 8 with 40 bits and meshes 4, 8, 16 and 32. The envelope inflation is 0.12. Failed boxes split by estimated degree-three defect contributions when the family separates, otherwise by weighted parameter variation with a small individual-variation term. This differs from the paper's single-datum policy.

**[NUMERICS]** In the controlled pruning runs only fully excluded subtrees are eligible. At each visited internal node both policies try the same order 2, degree 8, 40 bits, 0.08 inflation and meshes 4, 8, 16, 32. A success replaces the entire subtree. A failure retains the old split and eventually its original leaves. The slab searches instead cut at the stated range endpoints and bisect outside. BOD also tries meshes 1 and 2. The adaptive rule can choose different axes when the LP changes. The paper's BOD paving has 697 leaves and a slightly tighter unrounded range. Its older certificate uses a different family representation. Both new searches use order 2 with the same outward endpoints. The handoff text gives the looser interval [0.449,0.752], so both settings are reported.

## [PROVED] Twin bounds

| Problem | Certified fitting target values, displayed approximately | Certified outer interval |
|---|---|---|
| SIR 40 | 1.6008527, 1.7744040 | [1.59998, 1.77528] |
| Theophylline 1 | 1.3735162, 4.3715821 | [1.36, 4.40] |
| BOD 3.2 | 0.4834472, 0.6798220 | [0.481, 0.683] |
| Stage free first cases 40 | 2.78, 3.04 | [2.76, 3.08] |

**[PROVED]** Exact values are in the pair files. Display rounding makes no claim about feasibility at rounded values. The four-parameter prior uses β in [2.6,3.25], γ in [0.991,0.993], δ in [0.445,0.447] and initial infectious count in [0.99,1.01]. The two witnesses fix the latter three at (0.992,0.446,1). This is a deliberately local problem. It differs from the published four-parameter infeasibility proof at ±20.

## [NUMERICS] CPU accounting and gaps

The main stage search consumed **2,605.86 CPU seconds** (0.724 core-hours) summed over three workers, measured from the worker loops. This includes proposal generation, rejected attempts and 2,015.24 CPU seconds on the successful saved files. Of 1,345 leaves, 1,314 passed the reference checker at one cell and 31 required eight. All three workers were launched with nice -n 10, checked their priority and stopped naturally with an empty queue. Their per-process hard limit was 2,610 CPU seconds. At most one additional study process was used concurrently after the limits changed. No orphaned study workers remained. Across both handoffs I estimate around 1.5 core-hours including pilots, diagnostics, tests and repeat checks. This is an estimate because there was no unified process accounting before the limits were set.

The non-stage saved-file replays cost 489 CPU seconds including duplicate controls and twins. Additional proposal CPU seconds were 31.3 for SIR 20, 36.7 for SIR 40, 20.3 for theophylline, 17.0 for the looser BOD interval, 29.1 for the tighter one and 16.6 for the local four-parameter range. These numbers exclude abandoned pilots and setup. Runs were concurrent. The manifest separates individual file costs.

**[OPEN]** Before the final limits arrived, multiple pilots had started in parallel at default priority, including work on other ±20 models. I stopped the remaining jobs by process ID and checked for orphaned workers. The last logged closed/open counts were 25/11 single and 26/11 weighted for free-initial SIR, 30/11 for each preliminary stage search, and 16/13 single and 15/14 weighted for a broader four-parameter pilot. Those counts are provisional and have no whole-paving verdict. The broader pilot used sibr4, distinct from the published narrower sibr4s. The three saturated runs stopped at about 89 CPU seconds each before producing an accepted full result. They did not log incremental leaf counts. The six school pilots each logged 62–70 CPU seconds at their last completed node. No further ±20 runs outside the three-parameter stage model were made after the limits changed. The four-parameter ±40 result above was completed earlier.

**[OPEN]** Cost estimates for omitted comparisons use the published replay cost alone as a scale, assuming comparable proof sizes. Saturation is about 0.26 core-hours per replay, free-initial SIR about 2.02, the old stage proof about 2.35 and the published four-parameter proof about 31.8. A fresh search would cost additional time and a different weighted tree could change these figures. The earlier large files were not used as evidence for new verdicts. No five-parameter result or new general complexity theorem is claimed.

## [KNOWN] Replay

Use Python 3.11 in the bundled Twindex directory. Individual commands and SHA-256 hashes are in Manifest.csv. Geometry alone verifies the index and the arithmetic control, without rerunning the two exclusion APIs. The stage command also reruns both checkers, which can take considerable time. The two checkers are unchanged. This patch touches only studies. Regeneration requires NumPy and SciPy and the data from the supplied checkout. Use a fresh directory for generation because finish writes a stage-only manifest.

```sh
export PYTHONPATH=.:studies
nice -n 10 python -S studies/replay_practice.py geometry
nice -n 10 python -S studies/replay_practice.py ranges
nice -n 10 python -S studies/replay_practice.py stage
nice -n 10 python -S studies/replay_practice.py 'certs/sir20-*'
nice -n 10 python -S studies/replay_practice.py 'certs/sir40-*'
nice -n 10 python -S studies/replay_practice.py 'certs/theo-*'
nice -n 10 python -S studies/replay_practice.py 'certs/bod-*'
nice -n 10 python -S studies/replay_practice.py 'certs/tight-*'
nice -n 10 python -S studies/replay_practice.py 'certs/four-*'
```

**[KNOWN]** The ranges command checks hashes, twin containment, problem equality and retained hulls. For the SIR pair the explicit vector of thirteen identical 40/763 noise bounds equals the paving's common epsilon. The command expands the omitted noise vector before comparison. Like geometry this check supplements API verification.

**[KNOWN]** To regenerate the weighted stage search in a fresh copy, initialize with `nice -n 10 python studies/stage_budget.py init`, then run one to three instances of `nice -n 10 python studies/stage_budget.py 1` with distinct last arguments. After all exit, use `nice -n 10 python studies/stage_budget.py finish`. The queue and limits are local to this run. A nonempty unresolved list means the search is incomplete. Search timings depend on the host.
