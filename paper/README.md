# Paper draft

`twindex.tex` is a working draft: *Twins in the Data: Exact, Replayable
Certificates of Non-Identifiability for Nonlinear PDE Inverse Problems*.

Build (needs [tectonic](https://tectonic-typesetting.github.io)):

```console
$ cd paper && tectonic twindex.tex
```

Figures come from `docs/assets/`, which is generated from checked-in certificates
(`studies/hero.py`, `studies/results_figure.py`).

## Before submission

- [x] Add monotone two-corner pavings with `L ≤ D ≤ U` and the
      degree/sensor/noise phase diagram.
- [ ] Address [the adversarial referee review](REVIEW.md), especially LP
      feasibility scaling, baseline regeneration and matched box-test ablations.
- [ ] Verify every bibliography entry marked `VERIFY` in `references.bib`
      against the publisher's page.
- [ ] Have a PDE specialist read §3 (Lemma 1 to Corollary 7).
- [ ] Choose a venue and reformat. Candidates: SIAM/ASA JUQ, SIAM J. Sci.
      Comput., Inverse Problems, J. Comput. Phys.; or an ML venue (NeurIPS,
      ICML, ICLR) with the PINN case study in front.
