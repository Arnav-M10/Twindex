Dear Editor-in-Chief,

Please consider the enclosed manuscript, "Exact, checkable certificates of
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
as a file that a small checker verifies in exact rational arithmetic,
independently of the optimiser and integrator that produced it. The mathematical
contributions are:

- a soundness theorem for pair and paving certificates, with the link to the
  radius of information;
- a theorem that lets a certificate store its own error bound: a candidate solution of
  any order in the parameters and a polynomial envelope of its error, whose validity
  reduces to finitely many inequalities between rational numbers. It covers single
  parameters and whole boxes, and keeps rational right-hand sides as written, without
  auxiliary states.

**Evidence.** On tumour volumes from 20 animals, with a published
measurement-error model, the certificates settle all 40 cases of two growth
laws: the Gompertz law is infeasible for nine animals and the logistic law for
eleven, and in the other 20 cases lower and upper bounds agree within 6%. For a
school influenza outbreak they prove that no model of an epidemic family with up to
four parameters, in the stated boxes, reproduces the data within 20 pupils. At 40 pupils they
determine the range of feasible transmission rates within 2%, and they do the same for the
absorption rate in a three-parameter pharmacokinetic model. Two
separately written exact checkers accept the certificates, and an independent
Taylor-model integrator confirms all 74 feasible parameter vectors and refutes 68
nearby ones.

The manuscript is original, has not been published, and is not under
consideration elsewhere. All code, data and certificates are openly available, as
described in the Declarations. The author declares no competing interests.

Sincerely,
Arnav Mittal
University of North Texas, Denton, Texas, USA
ArnavMittal@my.unt.edu
ORCID 0009-0004-5500-1155
