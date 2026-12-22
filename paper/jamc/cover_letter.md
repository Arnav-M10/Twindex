Dear Editor-in-Chief,

Please consider the enclosed manuscript, "Exact, independently checkable
certificates of parameter ambiguity in nonlinear ODE inverse problems under
bounded measurement error", for publication as an original research article
in the Journal of Applied Mathematics and Computing.

**Subject area.** Numerical analysis and scientific computing: validated
numerical methods for ordinary differential equations, a posteriori error
bounds, and inverse problems. A handling editor in numerical analysis or
computational methods for differential equations would suit the paper best.

**Summary.** When measurement errors are known only to lie within stated
bounds, the parameters of an ODE model compatible with the data form a set
whose extent is the best worst-case error any estimator can guarantee. The
paper proves bounds on this extent and packages each proof as a certificate
file that a small checker verifies in exact rational arithmetic, independently
of the optimiser and floating-point integrator that produced it. The
mathematical contributions are:

- a soundness theorem for pair and paving certificates, with the link to the
  radius of information;
- an a posteriori tube theorem in a weighted logarithmic norm for
  piecewise-polynomial candidates, with versions uniform over parameter boxes
  and interval initial values;
- a tube theorem for rational right-hand sides whose quotient rules keep every
  denominator of the model as written, so no singularity is simplified away
  and no auxiliary states are added.

**Evidence.** On eight datasets from seven published sources, ten pair
certificates are accepted by two separately written exact checkers, the main
one taking at most 2.2 s each. All 26 certified parameter vectors, including
six for a rational model, are confirmed by an independent validated integrator
(TaylorModels.jl), and all 20 nearby perturbed parameter vectors are proved
infeasible. On that rational model, direct tubes certify all six twins, while
the standard recasting approach certifies none, even with twice the segment
budget.

**Fit with the journal.** The work is applied and computational mathematics:
new error bounds, their exact implementation and cost, and their use on
real data. It does not depend on any biological or medical claim; the
datasets serve as test problems.

The manuscript is original, has not been published, and is not under
consideration elsewhere. A preprint will be posted on arXiv. All code, data
and certificates are openly available, as described in the Declarations. The
author declares no competing interests.

Sincerely,
Arnav Mittal
University of North Texas, Denton, Texas, USA
ArnavMittal@my.unt.edu
ORCID 0009-0004-5500-1155
