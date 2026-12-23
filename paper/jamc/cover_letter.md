Dear Editor-in-Chief,

Please consider the enclosed manuscript, "Exact certificates of
parameter ambiguity and infeasibility in nonlinear ordinary differential
equations", for publication as an original research article in the Journal of
Applied Mathematics and Computing.

**Subject area.** Numerical analysis: validated numerical methods and a
posteriori error bounds for ordinary differential equations, with applications
to inverse problems. It also touches the journal's interests in the theory of
algorithms (certifying algorithms) and in mathematical biology. A handling
editor in numerical analysis or numerical methods for differential equations
would suit the paper best.

**Summary.** When measurement errors are known only to lie within stated
bounds, the parameters of a model compatible with the data form a set whose
extent is twice the best worst-case error any estimator can guarantee. The paper
proves bounds on this extent, or proves the set empty, and packages each proof
as a file that a separate checker verifies in exact rational arithmetic,
independently of the optimiser and integrator that produced it. The mathematical
contributions are:

- a soundness theorem for pair and paving certificates, with the link to the
  radius of information, and a converse: for rational models, every strictly refuted
  parameter is excluded by some certificate, and under mild conditions the certified
  bounds can in principle be made as tight as desired;
- a theorem that lets a certificate store its own error bound: a candidate solution of
  any order in the parameters and a polynomial envelope of its error, whose validity
  reduces to finitely many inequalities between rational numbers. It covers single
  parameters and whole boxes, and keeps rational right-hand sides as written, without
  auxiliary states;
- a lower bound on the number of boxes that such a proof of infeasibility needs near the edge of
  feasibility, when each box is refuted by a single measurement.

Checked enclosures of ODE solutions exist (Qian and Platzer, cited in the paper), and
completeness is known for proofs about polynomial initial value problems. What is new, to
our knowledge, is that two-sided statements about parameters given data are issued as exact
files that a separate checker verifies.

**Evidence.** On tumour volumes from 20 animals, with a published
initial volume and measurement-error model and parameters in stated boxes, the certificates settle all 40 cases of
two growth laws, and where the law is feasible lower and upper bounds agree within 6%. None of
five epidemic models, with two to four parameters in stated boxes, reproduces a school
influenza outbreak within 20 pupils. Two
separately written exact checkers accept every certificate, and an independent
Taylor-model integrator confirms all 72 distinct
feasible vectors of the main results and refutes 68
nearby ones.

The manuscript is original, has not been published, and is not under
consideration elsewhere. All code, data and certificates are openly available, as
described in the Declarations. The author declares no competing interests.

Sincerely,
Arnav Mittal
University of North Texas, Denton, Texas, USA
ArnavMittal@my.unt.edu
ORCID 0009-0004-5500-1155
