# Combining measurements in exact ODE exclusion certificates

> **Status of this document.** These are working notes for the study in this directory.
> The labels [PROVED], [NUMERICS], [KNOWN] and [OPEN] are the notes' own. What this
> repository checks by program is narrower: the two finite facts replayed by `replay.py`
> (the 9,033-leaf weighted paving and the 13,600-point chain), whose programs rest on
> Sections 1, 9 and 10. The asymptotic statements (Sections 2 to 8, 11 and 12) have
> written proofs here but no machine check in this repository, and some sections name
> scripts and files that are not shipped here.

## Scope and corrections

**[PROVED]** Let the model, horizon, parameter cube, affine state observation maps and measurement times be fixed and rational. Use positive rational tolerances bounded below by a fixed number, with bounded data values. Suppose all solutions exist through the horizon and all denominators are nonzero along them. Use the direct polynomial or rational representation with polynomial initial conditions. Write $r_0$ for the prior half-side and $s=\min_\Theta M>0$ for the normalized gap. Under the growth and transverse-gradient assumptions in Sections 4 and 5, the minimum number of single-datum axis-aligned leaves is at least order $s^{-d/2}$, while a weighted paving exists with $O(1+\log^+(r_0^2 K/s))$ leaves. The constants are independent of the gap. The upper bound holds for any allowed parameter order $Q\ge1$ because affine families suffice. Section 6 gives a matching worst-case logarithmic lower bound for **any constant measurement weights per box**, even with perfect range evaluation.

**[PROVED]** This is an existence result about leaves with arbitrary rational precision, time refinement and certificate size. It does not bound bit complexity, search time, or the output of the heuristic LP. Fixed limits on segments, terms, integer lengths, tree depth or candidate count must be lifted for an asymptotic claim. E.g. the two supplied paving parsers cap the candidate array at 10,000. The upper theorem does not apply automatically to lifted elementary initial enclosures that discard parameter correlation. The initial error can then be first order. The exact checker cost model matters.

**[PROVED]** The unrestricted uniform lemma is false. In the second example of Section 6 (the rates $t^2-4n^2\pm n$), replace the common bound by $b=s$ and both data by $-(1+s)b$. On the cube centered at zero of radius $r=s$, the minimum violation is $s$ for small $s$: the larger positive-side residual is $(1+s)b+t^2-4n^2+|n|\ge(1+s)b$, with equality at zero where both opposite sides are negative. At $(r,r)$ and $(-r,-r)$ the average of each residual is $(1+s)b-16r^2=s-15s^2$, within $[-b,b]$ for small $s$. A strict constant separator on the cube would also separate this average, impossible. Yet $s/r^2=1/s$. The model itself is fixed. A uniform lower tolerance is one sufficient remedy.

## 1. Exact test

**[PROVED]** Write $R_i=h_i(u(t_i))-y_i$, $f_{i,\pm}=\pm R_i/b_i-1$ and $M=\max f_{i,\pm}$. Set $z=(\theta-c)/r$, with $|z_l|\le1$. For a validated candidate let the predicted residual be $a_i+\sum_{\alpha\ne0}d_{i\alpha}z^\alpha$, and $E_i=\sum_m |\kappa_{im}|\varepsilon_m(t_i)$. The coefficients already include the radii. For any feasible parameter, $\sum w_i R_i\le\sum |w_i|b_i$. The validated lower bound on the difference is

$$
L(w)=\sum_i w_i a_i-\sum_i |w_i|(b_i+E_i)
      -\sum_{\alpha\ne0}\left|\sum_i w_i d_{i\alpha}\right|.
$$

Indeed each error costs at most $|w_i|E_i$, and each common monomial has magnitude at most one. Thus $L>0$ excludes the whole leaf. Equality proves nothing. Each nonzero weight needs a verified tube through that datum, including all intervening jumps. A single weight recovers one signed test. No LP optimality or normalization is trusted.

## 2. Uniform affine candidates, including the actual coefficient tests

**[PROVED]** **Lemma 2.1 (uniform smoothness).** Use $P$ parameters, a cube of positive rational half-side $r$ and rational center $c$, and a positive rational time horizon. Throughout use componentwise maxima for vectors and the sum of absolute monomial coefficients for a scalar polynomial in normalized deviations. The latter norm is submultiplicative by convolution. Let $T>0$ be the horizon. The solution $U(t,c)$ and its parameter derivatives $V_l$ have bounded time derivatives through order two on the compact cylinder. To see the regularity used here, nearby trajectories remain in a fixed smooth tube by the integral equation and Gronwall on each compact trajectory. Difference quotients in a parameter satisfy linear integral equations with averaged derivatives of the field along intervening segments, converging uniformly to the coefficients $F_u,F_{\theta_l}$ by continuous dependence. Subtracting the limiting linear equation and applying Gronwall gives $V_l'=F_u V_l+F_{\theta_l}$ with differentiated initial data. The same argument on this enlarged system gives the second parameter derivatives. Time differentiation gives the stated time bounds. A finite subcover gives uniform bounds, and compactness gives $|D_m|\ge d_0>0$ on the graph.

**[PROVED] Lemma 2.2 (rational interpolation).** Choose a rational $B\ge1$ bounding $U,V_l$ and their first two time derivatives componentwise. Use rational $0<r\le1$. On a common rational grid of maximum step $h\le r^2$ approximate each of $U,V_l$ by a continuous polygon, taking exact initial values and rational knot values within $\min(h_{left},h_{right})^2$ of the true values (use the available step at an endpoint). Initial values are rational at rational centers. On each step of length $a$ the secant derivative differs from the true derivative by at most $(B+2)a$ by averaging and endpoint rounding. Integrating from the left gives value error at most $(B+3)a^2$. Write $A=B+3$, $p=q_0+r\sum_l q_l z_l$ for these polygons. The unrounded formal family is $p_*=U+r\sum_l V_l z_l$.

**[PROVED] Lemma 2.3 (majorant).** Polynomial majorants can be chosen as follows. Take rational $R\ge 4(1+P)(B+A+1)+2(1+T+\max_\Theta\|\theta\|_\infty)$. For each state use
$H_m(t,v,\theta,\xi)=N_m(t,v,\theta)-\xi D_m(t,v,\theta)$.
For $H_m,D_m,u_{0m}$ (and all states) choose a common rational $C\ge1$ bounding
$\sum_\nu |a_\nu|(1+|\nu|)^2 R^{|\nu|}$
for their monomial lists. At arguments of coefficient norm at most $R$, this bounds the polynomial, the sum of first derivative norms and the sum of ordered second derivative norms by direct differentiation. Thus changing all arguments by at most $e$ in that norm costs at most $Ce$ on a segment inside this ball.

**[PROVED] Lemma 2.4 (coefficient cancellation).** For $H_m(t,p_*,c+rz,p_{*m}')$ the terms of degrees zero and one vanish by the ODE and its variational equations. Before scaling by $r$, the norm at formal radius one is at most $C$, so the remaining norm is at most $Cr^2$. Polygon rounding adds at most $C(1+P)Ar^2$. Put $J=C[1+(1+P)A]$. The initial discrepancy has norm at most $Cr^2$ by the identical degree argument for the initial polynomial. These are bounds on **expanded coefficients**, including the defect used by both checkers.

**[PROVED] Lemma 2.5 (strict comparison).** Choose rational $0<d<d_0$, $L_0=1+4(C+J+1)/d$. On a rational partition with steps $a\le1/L_0$ start a scalar polygon $e$ at $(C+1)r^2$ with slope $L_0(e_{left}+r^2)$ on each step. Use it for every state. Then $e+r^2\le2(e_{left}+r^2)$ locally and $e\le E r^2$ globally, for any rational $E>(C+2)\exp(L_0T)$, by multiplying $1+L_0a\le\exp(L_0a)$. Refine the candidate grid to include this partition before fitting. Take rational $0<r_*\le1$ so that $Er_*^2\le1$ and
$C[1+PB+(1+P)A+E]r_*<d/2$.
For $r\le r_*$ the denominator on the candidate plus independent normalized tube variables differs from its graph value in coefficient norm by less than $d/2$. Thus its signed constant coefficient less the absolute sum of the others exceeds $d/2$. The same bound holds for natural interval evaluation at fixed time in the reference checker: expand the input intervals about the graph values, bounding every change by the absolute polynomial majorant via telescoping products. The enclosing state intervals have radii about the graph at most $PBr+(1+P)Ar^2+Er^2$ and the parameter radius is $r$. The derivative row of $H_m$ costs at most $C$ in summed absolute norms, also for the reference interval evaluation of $N_v-\xi D_v$ by the same majorant. Hence

$$
(d/2)e' > C e+Jr^2 .
$$

This proves the strict stored-envelope inequalities even with the diagonal bounded absolutely. There are no jumps. 

**[PROVED] Lemma 2.6 (finite acceptance).** For the finite tests, on each fixed polygon segment every residual coefficient, derivative product and signed denominator term is a time polynomial. On a restriction $t=t_0+a x$, its nonconstant power coefficients tend uniformly to zero with $a$, by the finite Taylor formula. At any fixed common degree the Bernstein coefficients therefore tend uniformly to the left value (the change of basis is a fixed finite matrix). The strict slack survives absolute sums. For the reference checker, centered power sums for the time polynomials converge to point values by that same Taylor estimate. The finite interval operations on time, state and parameter ranges are continuous here. Parameter intervals do not shrink in this argument. Their full width has already been charged in Lemma 2.5. In both implementations the entry tests use the expanded initial error for the direct mode and the actual envelope for later steps. The separate rounded scalar error for non-envelope tests is irrelevant. At time zero the expanded initial error is smaller than the chosen envelope. Serialize $q_l$ without a radius since the readers apply that factor. Finitely many sufficiently short rational restrictions therefore pass both tests. Restrict the **same** polygons, retaining their slopes and continuity. These arguments concern the arithmetic without resource caps. In particular the candidate precision can track $r^2$ or smaller at every scale.

## 3. Lemma A and rational weights

**[PROVED]** **Lemma 3.1 (affine minimax).** Let $D$ be a uniform upper bound for $\max_i\|\kappa_i\|_1/b_i$, $H$ bound the operator norms of the normalized Hessians, and $M_0$ bound $M$ above globally, all uniform by the hypotheses. Set

$$
K=1+PH/2+D[(1+P)A+E]+\max(0,M_0)/r_*^2.
$$

On cubes with $r>r_*$ the sufficient condition of Lemma 3.2 is vacuous. On the rest the following affine estimate applies. Otherwise let $\ell_j$ be the affine Taylor polynomials at the center. Taylor gives $|f_j-\ell_j|\le PHr^2/2$. Set $v=\min_\Lambda\max_j\ell_j$. The compact convex image $\ell(\Lambda)$ is disjoint from the open convex set $(-\infty,v)^m$ where $m=2n$. A separating nonzero normal pointing toward the image must be nonnegative since the open set is unbounded below in every coordinate. Normalize to sum one. Its supremum on the open set is $v$, so $\min_\Lambda\sum\lambda_j\ell_j\ge v$. The reverse inequality follows at a minimizer of the maximum.

**[PROVED] Lemma 3.2 (Lemma A).** If $\min_\Lambda M>Kr^2$, a rational weighted certificate exists on $\Lambda$. Use $w_i=(\lambda_{i,+}-\lambda_{i,-})/b_i$. Then $\sum |w_i|b_i\le1$, so netting opposite signs only improves the constant penalty. The exact minimum of an affine combination on the cube subtracts the sum of absolute combined slopes. Replacing values and slopes by their polygon approximations costs at most $D(1+P)Ar^2$ by the coefficient bound, and the envelope costs at most $DEr^2$. Consequently
$L(w)\ge\min_\Lambda M-[PH/2+D((1+P)A+E)]r^2>0$
under the stated test. Continuity gives rational weights with strict margin. In fact vertex inequalities for the stored affine family with signed weights split into positive and negative parts form a rational LP, with a rational feasible solution whenever strict success is possible. 

**[PROVED] Lemma 3.3 (effective version with bounds).** One can enumerate rational candidates and weights, but a search that waits for success on a failing box need not terminate. With the uniform bounds supplied, the polygon construction plus finite LP gives a per-box decision, subdividing directly for $r>r_*$. For example knot values can be enclosed to the prescribed accuracy by rational Euler integration of the augmented system: use a compact rational neighborhood with field derivative bound $L$ and second time derivative bound $B'$, and step $h'$ giving $B'Th'\exp(LT)/2$ below both the neighborhood clearance and the requested accuracy. The estimate follows by iterating the local error recurrence $(1+Lh')e+B'h'^2/2$ from zero. Rational neighborhood bounds may be taken as additional input. The theorem does not assert that finding efficient bounds is easy.

## 4. Counting and a checkable growth condition

**[PROVED]** Assume $M(\theta)\ge s+g\|\theta-\theta_*\|_2^2$ on the root, $s=\min M>0$, $g>0$. Subdivide only when the sufficient test of Section 3 fails. At half-side $r=r_0 2^{-k}$ any subdivided cube has a point within $\sqrt{K/g}\,r$ of the minimizer and $Kr^2\ge s$. Its center lies in the coordinate cube of radius $(1+\sqrt{K/g})r$ about the minimizer. Each projected grid has spacing $2r$, so at most
$m=(\lfloor1+\sqrt{K/g}\rfloor+1)^P$
centers occur at one level. Put $J_*=\max(0,1+\lfloor\log_2(Kr_0^2/s)/2\rfloor)$. There are at most $J_*$ internal levels. Replacing a leaf by $2^P$ children increases the leaf count by $2^P-1$. Thus

$$N_{\rm leaves}\le1+(2^P-1)mJ_*.$$

Binary serialization by splitting each coordinate in turn preserves this leaf count. Several isolated wells work with distance to the nearest well and an extra factor equal to their number. No dimension-free bound follows for full simultaneous subdivision, whose first split alone produces $2^P$ children.

**[PROVED]** A sufficient local certificate uses a simplex vector on active constraints, $F=\sum\lambda_j f_j$, with $\nabla F(\theta_*)=0$ and $\nabla^2 F\succeq2g_1 I$ in a ball of radius $\rho$. Integration twice along rays gives $M\ge F\ge s+g_1\|\theta-\theta_*\|^2$ there. A verified exterior lower bound $M\ge s+\eta$ gives global $g=\min(g_1,\eta/\operatorname{diam}(\Theta)^2)$. One can bound Hessians by interval enclosures and check the matrix inequality e.g. by diagonal dominance after subtracting $2g_1 I$. Exact stationarity must also be proved, for example by enclosing a root of the active stationarity and equal-value equations. Small numerical gradients alone do not suffice.

A less restrictive **[PROVED]** criterion replaces $F$ by $\sum\lambda_j(\theta)f_j(\theta)$ with nonnegative affine weights summing to one locally. The same integration proof applies including all product derivatives. In particular if constant stationary weights are strictly positive on their support, and the weighted Hessian there at the minimizer is positive definite on the common gradient kernel, this criterion applies locally. Write $a_j=\nabla f_j(\theta_*)$ and use $\lambda_j(\theta)=\lambda_j^*[1+L a_j^T(\theta-\theta_*)]$. Stationarity preserves the sum and positivity holds on a small ball. The new Hessian at the center adds $2L\sum\lambda_j^* a_j a_j^T$. This makes it positive definite for large $L$: otherwise unit counter-directions for $L\to\infty$ have a convergent subsequence limiting to the kernel with nonpositive original curvature, a contradiction. Continuity supplies a ball and a positive lower eigenvalue. Uniformity across a family requires uniform certificates.

## 5. A shorter single-datum lower bound and finite-gap variant

**[PROVED]** Let a fixed ball about $\theta_*$ lie in the prior. Let $W$ be a $d$-dimensional subspace, $d\ge1$, and let $J$ be a set of one-sided constraints with $f_j(\theta_*)=s$ and gradients orthogonal to $W$. Require uniform Hessian norm bounds $H$ for $j\in J$ throughout the ball, and $f_j\le0$ there for $j\notin J$. For every $j\in J$ and unit vector $w\in W$, require $\sum_l|\partial_l f_j(\theta_*)|\,|w_l|\ge\gamma>0$ uniformly. In fact allow $\|\Pi_W\nabla f_j(\theta_*)\|\le\eta$ for $j\in J$ and $f_j(\theta_*)\le s$, retaining the coordinate absolute sum bound $\gamma$ and Hessian norm bound $H$. Let $R$ be at most one third the ball radius. Consider the central $d$-disk of radius $R$ in $\theta_*+W$. A one-datum refuted box meeting the disk has one fixed violating sign by continuity and connectedness. It belongs to $J$ because other signs cannot violate there.

For two disk points $x,x+Tw$ in it with $\|w\|=1$, take the mixed corner $v=x+T\sum_{a_lw_l<0}w_l e_l$, $a=\nabla f_j(\theta_*)$. The box contains it and $\|v-\theta_*\|\le3R$. The chosen sum of products is $(a\cdot w-\sum|a_l w_l|)/2\le-(\gamma-\eta)/2$. Taylor at the center yields

$$0<f_j(v)\le s+\eta R-(\gamma-\eta)T/2+9HR^2/2.$$

Thus for $\eta<\gamma$ each intersection has diameter at most $D_R=2(s+\eta R+9HR^2/2)/(\gamma-\eta)$. It lies in a $d$-ball of radius $D_R$ around any of its points. Comparing volumes gives $N\ge(R/D_R)^d$. With $R=\sqrt s$ sufficiently small and $\eta=0$ this proves the claimed $c s^{-d/2}$ directly. Larger gaps up to a fixed maximum cost at least one box. For $\eta\le\gamma/2$ the bound scales at least as $(\sqrt{s}+\eta)^{-d}$ for small $s$. It describes a finite range if the gradients are only approximately tangent. A small dual multiplier by itself does not verify the hypothesis for every possible refuting datum.

**[PROVED]** The shrinking disk avoids any need to control distant slices. The longer argument in the handoff can also be localized by integrating only over intersections with the central disk.

## 6. Common examples and sharpness

**[PROVED]** In the supplied test take $\Theta=[-1/4,1/4]^2$, $0<s\le1/4$, $b=1/(1+s)$, both data $-1$. At time one the residuals are $1+x^2+y^2\pm(x+y)$, positive throughout. Therefore
$M=s+(1+s)(x^2+y^2+|x+y|)$.
At zero the plus observation sides are active, the opposite sides are negative, the Hessian norms are at most $5/2$, and on $W=\operatorname{span}(1,-1)$ the absolute coordinate sum is $(1+s)\sqrt2$ on unit vectors. Both theorems apply with $d=1$, $g=1$. Equal weights cancel the original linear part, but the prescribed absolute-monomial rule **charges the squares**. For the exact quadratic family on the root, even with zero error, its per-datum equal-weight margin is $1-b-2r_0^2$, nonpositive for $s\le1/7$. An evaluator exploiting nonnegative squares can instead certify the entire root, using a strictly positive envelope slope smaller than $1-b$ for the exact trajectory. The counts below use the prescribed rule.

**[PROVED]** The logarithm cannot in general be removed by better constant weights or sharper range bounds. Take $\Theta=[-1/32,1/32]^2$, $n=x+y$, $t=x-y$, and rates $t^2-4n^2\pm n$ for two zero-start states with the same data and tolerance as above at time one. Residuals are positive. Since $|n|\le1/16$,
$M=s+(1+s)(t^2-4n^2+|n|)\ge s+(1+s)(t^2+n^2)$.
The same active gradients and tangent line work with bounded Hessians. The two data are again $-1$ at time one with bound $1/(1+s)$. For any separating constant signed weights, replacing negative entries by their absolute values increases the left side because the residuals are positive, without changing the tolerance penalty. Normalize the resulting weights to sum one.

If a box contains $(a,-a)$ and $(b',-b')$ with $0<a<b'\le1/32$, it contains both mixed corners. The average weighted violation there, divided by $1+s$, is
$$s/(1+s)+(a+b')^2-4(b'-a)^2.$$
For $b'\ge4a$ this is at most $s-11(b')^2/16$ (use $a/b'\le1/4$). It is negative if $b'\ge2\sqrt s$. Hence no box covers two points of the sequence $a=2\sqrt s\,4^k\le1/32$, $k\ge0$. Its length is $\Omega(\log(1/s))$. Together with Section 4 this proves worst-case sharpness for constant separators.

**[PROVED]** In this last example parameter-dependent weights $(1\pm5n)/2$ are nonnegative and sum to one. They give the exact combined violation $s+(1+s)(t^2+n^2)$. Thus a one-box proof is possible with a polynomial identity and sign-aware square bounds. This is a different certificate rule. It is not silently used in the reported computations.

**[PROVED]** A general one-box existence statement is also possible if degree and verification effort are unrestricted. On the compact cube choose continuous simplex weights proportional to $\max(f_j,0)$, whose sum before normalization is at least $s$. Their combined violation is $\sum(f_j^+)^2/\sum f_j^+\ge s/m$ for $m$ sides. Approximate the weights by tensor Bernstein polynomials on the scaled unit cube using rational simplex values at grid points. They stay in the simplex. Uniform convergence follows from uniform continuity: the polynomial is the expectation at independent binomial proportions with total mean squared distance at most $P/(4k)$ for degree $k$ per axis. The probability outside distance $\epsilon$ is at most $P/(4k\epsilon^2)$, and rounding the simplex values costs at most the maximum rounding error. Bounded $f_j$ therefore preserve strict positivity at sufficient accuracy. For polynomial constraints the combined polynomial has positive Bernstein coefficients after degree elevation: each monomial of degree vector $\alpha$ has coefficients $\prod_l (i_l)_{\alpha_l}/(k)_{\alpha_l}$ with falling factorials, uniformly approaching $\prod_l(i_l/k)^{\alpha_l}$ by expanding the fixed products. For general ODEs this proves existence of polynomial separators only. It gives no cheap global validated representation of the trajectories or degree bound independent of the gap.

## 7. Optional target restriction

**[PROVED]** To exclude only the part with $\theta_j\ge v$, add $\mu(v-\theta_j)$ to the residual sum for any rational $\mu\ge0$. This term is nonpositive on the target part. Add $\mu(v-c_j)$ to the center and $-\mu r_j$ to the normalized linear coefficient for $j$ before taking absolute values, creating that coefficient if missing. A strict positive bound now excludes just that part. A whole-leaf outside verdict would be unsound unless the leaf lies on the target side. An ordinary tree can instead split at $v$, keep the other side, and apply the existing test on the restricted child. The optional multiplier field is not part of this implementation.

## 8. Literature and priority

**[KNOWN]** See [Novelty.md](Novelty.md) for sources on aggregation, clustering, active rank, covering estimates and second-order bounds. **[OPEN]** The universal single-box obstruction, the lower bound for arbitrary constant separators and the separation appear new in this formulation. Priority is unresolved. Section 5 builds on Theorem 6 of the handoff. The packing principle in Section 9 is elementary.

## 9. A search-independent finite lower bound on the school data

**[PROVED] Chain certificate.** Suppose $p_1,\ldots,p_N$ are distinct points of the prior, monotone in each coordinate (directions can differ by coordinate). Write $H_k$ for the smallest axis-aligned box containing $p_k,p_{k+1}$. Suppose for every $k$ and every measurement $i$ there is some $q_{ki}\in H_k$ at which that measurement fits. The witnesses may depend on the measurement. An axis-aligned box containing $p_k$ and any $p_l$ with $l>k$ contains $H_k$ by coordinate monotonicity. Each possible refuting datum therefore fails somewhere in the box. A one-datum cover must have at least $N$ members, even allowing overlaps, arbitrary endpoints and exact solution ranges. This proof needs no condition on gradients, activity or the true optimum.

**[PROVED]** For the stage-in-bed system, in fractions of 763 pupils,
$$S'=-\beta SI,\qquad I'=\beta SI-\gamma I,\qquad B'=\gamma I-\delta B,$$
with initial $(759,1,3)/763$, the observations of $763B$ at integer days 1 through 13 are $(8,26,76,225,298,258,233,189,128,68,29,14,4)$. The prior is $[2.7356,2.9356]\times[0.8918,1.0918]\times[0.4260,0.4660]$. The files in chains/ contain coordinates and bounds as integer multiples of $10^{-12}$. The proof program studies/chain_lower.py is separate from the Twindex checkers. It checks all coordinates, monotonicity and all 13 measurements on each edge. For adjacent points $a,b$ it tries the three corners
$(a_1,a_2,b_3),(b_1,b_2,a_3),(b_1,a_2,b_3)$,
and takes the union of the sets of fitted days. Only a full union passes.

| Tolerance in pupils | Verified minimum number required (lower bound only) |
|---:|---:|
| 23.764657 | 45 |
| 23.834657 | 113 |
| 23.854657 | 218 |
| 23.861657 | 432 |
| 23.863657 | 730 |
| 23.864357 | 1,350 |

**[PROVED] Arithmetic of the point checker.** Write $U=2^{144}$ and $D=10^{12}$. One step is $1/8$ day with local time $x\in[0,1]$. Store coefficients in units of $1/U$ and parameters in units of $1/D$. Start by rounding each initial component down, with error at most one unit. Given degree $k$ coefficients of the state polynomials through $k=33$, evaluate the $k$th power coefficient of the vector field by exact convolution, divide by $8(k+1)$, and round down on the state grid to obtain coefficient $k+1$. Negative integer floor division gives the same strict one-unit error bound. Consequently the defect in normalized time from powers below 34 has integrated infinity norm at most $34/U$: coefficient $k$ costs at most $(k+1)/U$ times $x^k$ simultaneously in all components.

For higher powers let $A=\sum_{i+j\ge34}|S_i I_j|$ in integer coefficient units and write $\beta_0,\gamma_0,\delta_0$ for the stored integers. A bound in state grid units on their integrated defect is
$$
\frac{\beta_0 A+U[(\gamma_0+\delta_0)|I_{34}|+\delta_0|B_{34}|]}{8DU}.
$$
This overbounds the linear terms and uses $x^k\le1$ for the omitted product. The program accumulates $A$ by suffix sums. It adds one after flooring the high-order bound. Within a tube of radius $1/128$ the row sums of absolute Jacobian entries in normalized time are bounded by
$$
L=\frac{\max\{\beta_0(\sum|S_i|+\sum|I_i|+U/64)+\gamma_0 U,(\gamma_0+\delta_0)U\}}{8DU}.
$$
Thus, up to first exit, the error in grid units throughout the step is at most $(e_{\rm in}+\mathrm{defect})\exp(L)$ by the integral inequality. The checker requires $0\le L<1$ and uses $\exp(L)\le(1-L/8)^{-8}$ from $1-z\le e^{-z}$. It rounds the resulting bound up and requires it strictly below $U/128$. This prevents first exit and ensures continuation since a bounded polynomial solution on a finite interval can be extended. Polynomial endpoint sums are exact and become the next initial coefficients. A day fits only if $|763 B_{\rm end}-Y_j U|+763 e_{\rm out}\le bU$ in integer units, with rational pupil bound $b$. All decisions use integers. The point proposals from studies/propose_chain.py use floating point and have no role in validity.

**[PROVED] Public replay.** The typed copies in followup/chains add a prior and versioned kind to the original point lists. The reference proof uses the same continuation argument with degree 32, unit $2^{-152}$, radius $1/256$, exponential majorant $(1-L/16)^{-16}$ and the larger low-order sup defect $32\cdot33/2$ grid units. Its product tail is summed in the opposite order. For SIR use initial $(760,3,0)/763$, zero discharge and observe $763I$. The chain increases in transmission and decreases in removal. After mixed corners and the second endpoint the programs may try an 11 by 11 grid interpolated between adjacent points, flooring in integer units. Integer endpoints keep every witness inside the hull. The fitted sets must still cover all days. The full SIBR chains use the same corner rule as the local ones.

## 10. Validated parameter series and compact weighted pavings

**[PROVED] Lemma 10.1 (coefficient error).** This section supplies the justification for the integer computations. Use local time $x$ from zero to one on each eighth of a day. Write the parameters as midpoints plus radii times separate variables $z_j$. Let $\mathcal A$ be the real absolutely summable power series in these variables with the coefficient sum norm. It is complete and multiplication is bounded by convolution. A polynomial ODE therefore has a unique local solution there by contraction of the integral equation on a small closed ball of continuous functions. Boundedness on a finite time interval permits continuation because the derivative stays bounded and a limit exists at the endpoint. Evaluation at any real $|z_j|\le1$ is a bounded algebra map and recovers the required trajectory. In particular a norm bound here controls derivatives on smaller boxes. A uniform bound only on real function values would be insufficient.

Write $p=(p_S,p_I,p_B)$ for a step polynomial, $\Delta$ for the exact solution minus $p$, and $u_i=\|\Delta_i\|_{\mathcal A}$. In this paragraph quantities are in physical fractions, before integer scaling. Let $m_i$ be the sum of absolute coefficients of $p_i$ in both time and parameters, $p_{i0}$ its joint constant, and $i_-=2p_{I0}-m_I$. Denote parameter centers by $\beta,\gamma,\delta$ and widths by $r,t,h$. For a tentative upper bound $c_i$ on $u_i$ throughout the step, the upper right derivatives satisfy
$$
D^+u\le q+\tfrac18
\begin{pmatrix}
-\beta i_-+r m_I &(\beta+r)(m_S+c_S)&0\\
(\beta+r)(m_I+c_I)&(\beta+r)m_S-\gamma+t&0\\
0&\gamma+t&-\delta+h
\end{pmatrix}u .
$$
Here $q_i$ bounds the norm of the defect $p'_i-F_i(p)/8$ uniformly in $x$. For a scalar diagonal term $a\Delta_i$ the derivative of its norm contributes $a u_i$ even for $a<0$, by expanding $\|(1+a\,dx)\Delta_i\|$. Bound the remaining products absolutely. Specifically the susceptible diagonal retains $-\beta p_{I0}$, all remaining coefficients cost $\beta(m_I-p_{I0})+r m_I$. Charge the quadratic term to $c_S u_I$ in row one and $c_I u_S$ in row two. The removal and discharge diagonals retain the negative center rates. All off-diagonals are nonnegative.

Take the straight line from entrance errors $e$ to proposed exit errors $v$ with $c=\max(e,v)$ componentwise. Require its slope strictly above the displayed right side at both endpoints with $u$ replaced by that line. Affinity gives strict inequality throughout. For a formal comparison even at initial equality, increase both endpoints by a common sufficiently small positive amount and recompute the caps. Strictness persists by continuity. At first contact the error in a touching component has upper derivative strictly below the barrier slope, and the other components remain bounded. Equivalently a first positive excursion has a left endpoint at equality where strict upper right derivative precludes the excursion (take the infimum of all violating times and use the finite number of components). Let the increase decrease to zero. This also prevents finite-time blowup. The next step starts with the exact coefficient sums of $p(1)$ and error $v$.

**[PROVED] Lemma 10.2 (defect accounting).** In studies/sibr_stationary.py take total parameter degree $N=5$, time degree $k_*=26$, state scale $U=2^{164}$, parameter scale $10^{18}$, and common radius $10^{-3}$. For the compact paving take $N=2$, $k_*=14$, both scales $2^{56}$. Round each box center to nearest and its maximal distance to either endpoint upward on that grid. Use the resulting enlarged parameter box. Initial fractions rounded down cost at most one state grid unit each. In both cases generate coefficient $k+1$ by equating time coefficient $k$ of the normalized ODE, dividing by $k+1$ and rounding with error below one unit. Retain all total degrees through $N$. There are $m=\binom{N+3}3$ such monomials. The first two states are independent of discharge, so convolution may omit those terms. The contribution of these roundings to $q_i$ in state units is at most $m k_*(k_*+1)/2$. The compact calculation also truncates each retained coefficient of $p_S p_I$ to the state grid before multiplying by transmission. Add $m k_*(\beta+r)/8$ grid units for that step of the algorithm, with rates in physical units.

For each product of two parameter monomials of combined degree $j$, let $A$ be the product of the absolute time coefficient sums and $V$ the portion with time powers adding to at least $k_*$. Use physical units. The omitted infection terms cost at most
$$
\frac18\begin{cases}
(\beta+r)V& j<N,\\
\beta V+rA& j=N,\\
(\beta+r)A& j>N.
\end{cases}
$$
These three cases enumerate all missing time and parameter indices. Suffix sums compute $V$. For a linear term use the same rule with the second factor one, replacing $\beta,r$ by the relevant center and width. Add the relevant flux errors for each row. The compact implementation groups the high mass and the additional degree-$N$ low mass and rounds outward. The stationary implementation combines products before dividing. Both require the strict endpoint inequalities of Lemma 10.1 with integer upper bounds. Their iterative guesses for $v$ need no convergence theorem since failure to find a passing bound cannot certify a leaf.

**[PROVED] Lemma 10.3 (compact claim).** Both school modules recompute these polynomials and bounds at every weighted leaf. The second implementation constructs the convolution from tuples of variable indices. The coefficient combination pays for the pupil factor 763, the errors, the common tolerance and all nonconstant monomials as in Section 1. Positive margin through the greatest selected day proves exclusion. Recursively partition at the indicated coordinate midpoint. A null leaf is permissible only for an exterior claim and only inside the closed cube in Section 11. This proves coverage by induction. The compact format reconstructs an enclosure from the box. Its arithmetic and storage costs differ from the saved general-purpose envelopes. No conclusion about the relative speeds of those formats is used in the separation.

## 11. The stage-in-bed theorem

**[PROVED] Lemma 11.1 (root enclosure).** Let $B(\theta)=\max_i|763B_i(\theta)-Y_i|$ where $B_i$ denotes the in-bed state on day $i$. In this section let $F_4,F_8,F_{11}$ denote the signed pupil residuals with signs $-,-,+$. Set
$$
C=(2.83557294497457,0.991813244401459,0.446005294280947),\quad
W=(0.016042811660683,0.360584152930204).
$$
There is exactly one solution within componentwise radius $\rho=10^{-10}$ of $(C,W)$ of
$$
\Phi=(F_4-F_{11}, F_8-F_{11},\ \sum_j w_j\nabla F_j)=0,\qquad
w_{11}=1-w_4-w_8 .
$$
All decimals used for checks are rational. The solution has each multiplier greater than $0.016$, common signed value $23.8646598<B_*<23.8646601$, and every remaining absolute error below 21. Opposite sides are strictly inactive.

To reproduce, compute the 13 enclosures of Lemmas 10.1–2 about $C$. For a derivative of order $a=0,1,2$ on the inner half of the parameter box the error bound is the state series error times $763(10^3)^a$ times $1,1,3$ respectively. Indeed a degree-$n$ monomial after differentiation costs at most $(n)_a2^{a-n}$ for $n\ge a$, yielding those maxima. Differentiate retained monomials exactly and charge nonconstant terms at the requested radius. Use midpoint-radius arithmetic with product radius $|c_1|r_2+r_1(|c_2|+r_2)$. For the interval Jacobian $J$ on the five-dimensional box, take $A$ the exact inverse of its midpoint. The script verifies invertibility and
$$
q=\|I-AJ\|_\infty<3\cdot10^{-7},\qquad
\|A\Phi(C,W)\|_\infty+\rho q<3\cdot10^{-11}
$$
using row sums of absolute upper bounds. Thus $x\mapsto x-A\Phi(x)$ maps the closed box strictly into itself and contracts. The sign and value tests are over this box.

**[PROVED] Lemma 11.2 (rank and growth).** Put $a_j=\nabla F_j(\theta_*)$ at this root and $v=a_4\times a_8$. For every active row the script squares the sum of interval lower bounds on $|a_{jl}v_l|$ and checks it exceeds $49^2$ times an upper bound on $\|v\|^2$. Thus $v\ne0$. Stationarity gives rank exactly two and common kernel dimension one. Its unit directions have absolute coordinate sum greater than 49 in pupil units.

On $Q=C+[-0.0002,0.0002]^3$, set $h=\theta-\theta_*$ and $\lambda_j=w_j(1+0.01a_j^Th)$. These weights are positive by interval evaluation using $|h_l|\le0.0002+\rho$, and sum to one by stationarity. Taylor expansion of each residual along the segment from the root gives
$$
B(\theta)-B_*\ \ge\ \tfrac12 h^T
\left[\sum_j \lambda_j\int_0^1 2(1-u)\nabla^2 F_j(\theta_*+uh)\,du
+0.02\sum_j w_j a_j a_j^T\right]h .
$$
The integral is a convex average. Bound each Hessian on $Q$ with the same series. Let $H_c$ be the midpoint matrix of the bracket enclosure and $p$ the largest row sum of entry radii. Symmetry bounds spectral perturbation by $p$. All leading principal minors of $H_c-(p+8)I$ are strictly positive by exact determinant tests. This proves growth at least $4\|h\|_2^2$ throughout $Q$. This calculation uses the endpoint weights in the Taylor sum and needs no third derivatives.

**[PROVED] Theorem 11.3 (both priors).** On the local prior of Section 9 and on $[1,6]\times[0.2,3]\times[0.1,2]$ the enclosed parameter is the unique global minimizer. The two exterior pavings certify $B>23.8646602$ outside $Q$. The squared diameters are $0.0816$ and $36.45$. Thus global growth in pupil units holds with $g_{\rm raw}=10^{-6}$ locally and $2\cdot10^{-9}$ on the full prior, since each times its squared diameter is below $10^{-7}$. Every point with $B\le23.8646602$ lies in $Q$ and within $\sqrt{(23.8646602-B_*)/4}$ of the same root. This rules out a separate well at that level. It does not classify higher local minima.

For common rational $23\le b<B_*$, let $s=B_*/b-1$. The normalized constants may be taken as $g=g_{\rm raw}/24$ and $\gamma=49/24$. Inactive sides stay below zero on a fixed ball by strict slack and continuity. Nonnegative state fractions sum to at most one, by the inward direction at zero and total derivative $-\delta B_i$ in continuous time. Hence there is global existence and uniform smoothness. For rectangles in Sections 2–3 take $r$ the largest half-width and replace each linear factor $rz_l$ by its actual half-width times $z_l$. Every upper estimate remains valid. For initial half-widths $d_l$ and maximum $d_{\max}$ the per-level center bound in Section 4 becomes
$$\prod_l\left(\lfloor1+\sqrt{K/g}\,d_{\max}/d_l\rfloor+1\right)$$
by spacing $2d_l2^{-k}$. Therefore on **each** prior, for all sufficiently small positive $s$, every axis-parallel single-datum cover has at least $c s^{-1/2}$ boxes and there exists a constant-weight-per-leaf paving with at most $C'(1+\log(1/s))$ leaves, for fixed positive constants independent of $b$. The latter uses the uncapped rational construction. A matching weighted lower bound on these data remains **[OPEN]**.

## 12. Why Section 5 does not predict the SIR counts

**[PROVED]** In studies/sir_geometry.py use Lemma 10.1 with initial $(760,3,0)/763$ and dummy discharge centered at one, which has no effect on $S,I$. Observe $763I$. On the box of radius $10^{-7}$ around $(1.681266786610688,0.45242486397047593)$ the same contraction argument for the first two equalities of Lemma 11.1 gives a root with common value between 24.847 and 24.849. Other absolute residuals are below 24. The cyclic two-row determinants of the three signed gradients all have the same strict sign. They give a positive stationary combination by cofactor expansion. Rank is two, so the common kernel has dimension zero. For every unit direction some row has strictly positive projection by rank and positive stationarity. Compactness gives a uniform positive maximum projection, hence strict local minimality by Taylor's formula.

The day 4 gradient has signs $(-,+)$ and day 8 has $(+,+)$. For any line direction $w$, one of these rows satisfies $|a_j\cdot w|=\sum_l|a_{jl}w_l|$. Thus $\eta\ge\gamma$ for every proposed line including both rows in the test. Both rows violate at the center for all reported tolerances, so neither may be dropped. The symmetric approximate-tangent bound is vacuous there. For a two-dimensional subspace the projection bound is at least as large. This rules out that explanation at this root.

**[NUMERICS]** Along $(1,-0.49)$ the three directional derivatives in pupils per unit transmission are approximately $-685,7.1,2.94$. A one-sided move rapidly improves day 4 while the remaining two change slowly. Following the equal-error curve for days 8 and 11 motivates the decreasing-removal point proposals. The certified chains show a finite obstruction, without explaining every split of a heuristic tree. **[OPEN]** A global identification of the SIR optimizer with this root and a sharp prediction of the leaf counts have not been established.
