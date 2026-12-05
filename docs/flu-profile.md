# R0 day by day: certified twins next to profile likelihood

The 1978 boarding-school influenza outbreak (763 boys, daily counts of boys
confined to bed, 22 Jan to 4 Feb) is a standard SIR example. After each day,
how well could R0 have been known? The figure puts two answers side by side.

![Profile-likelihood 95% intervals and certified twin intervals for R0, by day](assets/flu_profile.png)

- **Blue: profile likelihood**, the standard practical-identifiability tool.
  Gaussian errors with σ = √count (the Poisson approximation), one-parameter
  χ² threshold 3.84, over the same SIR model and prior box. It is a numerical
  optimisation; nothing about it is proved.
- **Orange: certified twins** from `studies/flu_1978.py`. Under the stated
  noise bound (each count trusted to within 3√count + 5 boys), the R0 values at
  both ends of the bar provably fit every count seen so far. The bar is an
  *inner* bound: the set of compatible R0 values is at least this wide. Each bar
  is a certificate in `examples/study/flu_1978/` that `twindex check` replays.

## What the comparison shows

**The two methods agree on the main story.** Through day 5 neither can rule
out R0 = 20, the edge of the prior: the data are still in the exponential
phase, where only the growth rate is determined. On day 6 the counts turn over
and both narrow to roughly 3–6.

**The details differ because the noise models differ.** From day 7 on, the
profile interval (about 3.6 to 4.2) is narrower than the certified twins (about
3.2 to 4.7). That is not a contradiction: a 95% interval under Gaussian errors
of √count is a stronger assumption than a hard bound of 3√count + 5. On day 5
the profile excludes R0 below 3.5, while a certified twin at R0 = 2.52 fits
every count within the hard bound. Which statement you need depends on which
noise assumption you can defend.

**What only the certificate gives you.** The orange bars are checkable by
anyone, without trusting the optimiser that found them, and they stay true if
the profile optimiser missed a better fit. What only the profile gives you is
a statistical interval: Twindex claims no upper bound on R0's uncertainty
here.

The profile is computed on a grid of 80 R0 values, so its endpoints move in
steps of about 4%; days 9 to 14 share the same grid interval.

Rebuild: `PYTHONPATH=. python studies/flu_profile.py` (about 15 minutes;
writes `studies/results/flu_profile.json` and the figure).
