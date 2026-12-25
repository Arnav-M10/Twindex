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
- a theorem on the length of such proofs: for a fixed rational model whose optima satisfy
  second-order conditions (for ranges also a constraint qualification), m binary digits of the best
  possible fit, or of the range of a parameter, have a proof with a bounded number of boxes and O(m^2) bits, if the measurements
  are combined with weights that vary over the box;
- bounds that show when the weights are needed: if the active data pin the optimum down to first
  order, a bounded number of convex pieces with one measurement each suffices; otherwise, when each
  piece is refuted by a single measurement, some models require at least c 2^(m/2) boxes parallel to the axes, and a number of convex pieces of
  any shape that grows with m.

The multipliers behind the third point are known in global optimisation (Neumaier), and Data
Collaboration (Frenklach, Packard and co-workers) has combined all data for surrogate models; both
are cited and compared. Checked enclosures of ODE solutions exist (Qian and Platzer, cited in the paper), and
completeness is known for proofs about polynomial initial value problems. What is new, to
our knowledge, is that two-sided statements about parameters given data are issued as exact
files that a separate checker verifies.

**Evidence.** For the daily counts of the 1978 school influenza outbreak, 54 boxes prove the range
of the infection rate of the SIR model to three digits and also to six (525 and 530 boxes if the initial number of infectious pupils is free), the best worst-case misfit is proved to five digits, and an extra stage lowers it by at most one pupil. Neither the SIR model nor
four extensions, with two to four parameters in stated boxes, reproduce the
outbreak within 20 pupils. The nearest existing method, linear programs with contraction, was run on the same enclosures and is reported beside ours. Two
separately written exact checkers accept every certificate, and an independent
Taylor-model integrator confirms all 130
parameter vectors behind the pairs and best fits and refutes 124
altered ones.

The manuscript is original, has not been published, and is not under
consideration elsewhere. All code, data and certificates are openly available, as
described in the Declarations. The author declares no competing interests.

Sincerely,
Arnav Mittal
University of North Texas, Denton, Texas, USA
ArnavMittal@my.unt.edu
ORCID 0009-0004-5500-1155
