# Theory

This document proves every mathematical fact the Twindex checker relies on. Each
VALID verdict is a consequence of the results below plus exact rational
arithmetic; no floating-point computation is involved in checking.

Notation: `I = [0, 1]`, `‖f‖ = max_{x∈I} |f(x)|`.

## 1. The problem

For `θ ∈ ℝ⁴` let

```
q(x; θ) = Σ_{j=0}^{3} θ_j B_j(x),   B_j(x) = C(3, j) x^j (1 − x)^{3−j},
```

and consider

```
(P_θ)   −u''(x) + q(x; θ) u(x)³ = 1  on (0, 1),   u(0) = u(1) = 0.
```

The `B_j` are nonnegative on `I` and sum to 1. Hence **θ ≥ 0 (componentwise)
implies q ≥ 0 on I**. Every prior box Twindex accepts has `lo_j ≥ 0`, so every θ
the checker reasons about satisfies `q ≥ 0`.

## 2. A one-dimensional comparison lemma

**Lemma 1.** Let `c ∈ C(I)` with `c ≥ 0`, and let `w ∈ C²(0,1) ∩ C(I)` satisfy
`−w'' + c w ≥ 0` on `(0,1)` and `w(0) ≥ 0`, `w(1) ≥ 0`. Then `w ≥ 0` on `I`.

*Proof.* Suppose `w(x₀) < 0` for some `x₀`. Let `(a, b)` be the connected
component of the open set `{x ∈ I : w(x) < 0}` containing `x₀`. At an endpoint
inside `(0,1)` we have `w = 0` by continuity. At an endpoint equal to 0 or 1 we
have `w ≥ 0` by hypothesis and `w ≤ 0` as a limit of negative values, so again
`w = 0`. On `(a, b)`, `c w ≤ 0`, so `−w'' ≥ −c w ≥ 0`: `w` is concave on `[a, b]`.
A concave function vanishing at both ends of an interval is `≥ 0` on it,
contradicting `w(x₀) < 0`. ∎

## 3. Existence, uniqueness and a priori bounds

**Theorem 1.** If `q ∈ C(I)` and `q ≥ 0`, then `(P_θ)` has exactly one solution
`u ∈ C²(I)`, and `0 ≤ u(x) ≤ x(1 − x)/2` on `I`.

*Proof.*

*Existence.* On `H¹₀(0,1)` consider `E(v) = ∫₀¹ ( ½ v'² + ¼ q v⁴ − v ) dx`.
In one dimension `H¹₀ ⊂ C(I)` with `‖v‖ ≤ ‖v'‖_{L²}`, so `E` is well defined.
`E(v) ≥ ½‖v'‖²_{L²} − ‖v'‖_{L²}` (because `q ≥ 0`), so `E` is coercive. It is
strictly convex (sum of the strictly convex `½‖v'‖²`, the convex `¼∫ q v⁴` and a
linear term) and weakly lower semicontinuous: the first term is a norm squared,
and the second is continuous under the compact embedding `H¹₀ ⊂ C(I)`. So `E`
has a unique minimiser `u`. Its Euler–Lagrange equation is the weak form
`∫ u' φ' + q u³ φ − φ = 0` for all `φ ∈ H¹₀`. Since `q u³ − 1 ∈ C(I)`, the weak
second derivative `u'' = q u³ − 1` is continuous, so `u ∈ C²(I)` solves `(P_θ)`
classically.

*Uniqueness.* If `u₁, u₂` are classical solutions, `e = u₁ − u₂` satisfies
`−e'' + c e = 0` with `c = q (u₁² + u₁u₂ + u₂²) ≥ 0`, since
`a² + ab + b² = (a + b/2)² + ¾ b² ≥ 0`, and `e(0) = e(1) = 0`. Lemma 1 applied to
`e` and to `−e` gives `e = 0`.

*Lower bound.* Suppose `min u < 0`, attained at an interior `x₀`. Then
`u''(x₀) ≥ 0` and `q u³(x₀) ≤ 0`, so `−u''(x₀) + q u(x₀)³ ≤ 0 < 1`,
contradicting the equation. Hence `u ≥ 0`.

*Upper bound.* Let `w = x(1−x)/2`, so `−w'' = 1`. Then `v = w − u` satisfies
`−v'' = 1 − (1 − q u³) = q u³ ≥ 0` with `v(0) = v(1) = 0`, and Lemma 1 (with
`c = 0`) gives `v ≥ 0`. ∎

## 4. The barrier bound (from a candidate to the true solution)

**Theorem 2.** Let `q ≥ 0` on `I` and let `u` solve `(P_θ)`. Let `p` be a
polynomial with `p(0) = p(1) = 0`, set `r = −p'' + q p³ − 1`, and suppose
`‖r‖ ≤ ρ`. Then for every `x ∈ I`

```
|u(x) − p(x)| ≤ ρ · x(1 − x) / 2.
```

*Proof.* Put `e = u − p` and `c = q (u² + u p + p²) ≥ 0` (as above); `c` is
continuous. Subtracting the equations,

```
−e'' + c e = (−u'' + q u³) − (−p'' + q p³) = 1 − (r + 1) = −r.
```

Let `b = ρ x(1−x)/2`, so `−b'' = ρ` and `b ≥ 0`. For `w± = b ∓ e`,

```
−w±'' + c w± = ρ + c b ± r ≥ ρ − |r| ≥ 0,
```

and `w±(0) = w±(1) = 0`. Lemma 1 gives `w± ≥ 0`, i.e. `|e| ≤ b`. ∎

Notes.
* The bound needs **no** assumption about how `p` was obtained: no convergence
  of a numerical method, no spectral tail estimate and no inverse-operator norm.
  It also holds pointwise; the checker uses the pointwise value `x_i(1−x_i)/2` at
  each sensor, which is never larger than `1/8`.
* The hypotheses the checker must verify are exactly: `p(0) = 0`, `p(1) = 0`
  (exact rational equality), `θ ≥ 0` (via the prior box), and `‖r‖ ≤ ρ` (§6).

## 5. Uniform bounds over a parameter box

**Theorem 3.** Fix `p`. For `θ, c ∈ ℝ⁴`,
`r(x; θ) = r(x; c) + Σ_j (θ_j − c_j) B_j(x) p(x)³`. Consequently, if
`|θ_j − c_j| ≤ h_j` for all `j`,

```
‖r(·; θ)‖ ≤ ‖r(·; c)‖ + Σ_j h_j ‖B_j p³‖.
```

*Proof.* `q` is linear in `θ` and `r` depends on `θ` only through `q p³`. The
inequality is the triangle inequality. ∎

So one candidate `p` and one exact computation give a residual bound `ρ_B` valid
for **every** `θ` in a box `B = c ± h`. If `B` lies in a prior box with `lo ≥ 0`,
Theorem 2 then applies to every `θ ∈ B` with the same `ρ_B`.

## 6. Certified sup norms of polynomials

Let `p` have degree at most `n`, and write it in the Bernstein basis of degree
`n` on `I`:

```
p(x) = Σ_{i=0}^{n} b_i C(n, i) x^i (1 − x)^{n−i},
b_i = Σ_{k=0}^{i} [C(i, k) / C(n, k)] a_k     (a_k = monomial coefficients).
```

**Fact A (enclosure).** The basis functions are nonnegative on `I` and sum to 1,
so `p(x)` is a convex combination of the `b_i` and `|p(x)| ≤ max_i |b_i|`.

**Fact B (endpoints).** `b_0 = p(0)` and `b_n = p(1)`.

**Fact C (subdivision).** The de Casteljau algorithm at `t = 1/2` maps the
coefficients `b` of `p` on `[α, β]` to the exact Bernstein coefficients of `p`
on `[α, m]` and `[m, β]`, where `m = (α + β)/2`. Each step averages adjacent
entries; the implementation keeps integer numerators and multiplies the common
denominator by `2ⁿ`, so the computation is exact.

**Algorithm (`sup_abs_bound`).** Start from the piece `I`. Keep a best attained
value `L`: the maximum of `|b_0|` and `|b_n|` over every piece generated so far,
each of which is `|p|` at a point by Fact B. Repeatedly take the piece with the
largest enclosure `U = max |b_i|`. If `U ≤ L`, stop: by Fact A every remaining
piece satisfies `|p| ≤ U ≤ L` on it. Otherwise, if the piece has reached the
depth limit, record `U`; if not, split it by Fact C. Return the maximum of `L`
and all recorded `U`.

**Theorem 4.** The returned value `R` satisfies `R ≥ ‖p‖`.

*Proof.* The pieces form a partition of `I` into dyadic intervals; every point
lies in some piece that was either recorded (bound `U ≤ R`), discarded when its
enclosure fell to `U ≤ L ≤ R`, or never split because the loop stopped (its
enclosure is at most the popped `U`, which is `≤ L ≤ R`). In each case Fact A
bounds `|p|` on that piece by a quantity `≤ R`. ∎

`L` is also a lower bound on `‖p‖`, so `R − L` measures how tight the result is.

## 7. From sensor inequalities to the claims

Fix a problem instance (sensors `x_i`, rational data `y_i`, tolerance `ε`,
prior box `Θ ⊆ [0, ∞)⁴`, target index `k`), and let
`C_y = {θ ∈ Θ : max_i |u_θ(x_i) − y_i| ≤ ε}`.

Suppose Theorem 2 (or Theorem 3 with Theorem 2) gives `|u_θ(x_i) − p(x_i)| ≤ s_i`.
By the triangle inequality:

* if `|p(x_i) − y_i| + s_i ≤ ε` for every `i`, then `θ ∈ C_y` (**certified
  compatible**);
* if `|p(x_i) − y_i| − s_i > ε` for some `i`, then `θ ∉ C_y` (**certified
  incompatible**);
* otherwise these sufficient conditions decide nothing (**inconclusive**).

For a box `B ⊆ Θ` with a uniform bound, the same three cases certify
`B ⊆ C_y`, `B ∩ C_y = ∅`, or nothing.

**Corollary (pair certificate).** If `θ, θ' ∈ C_y` are certified compatible,
then `D_Q(y) := sup_{φ,φ'∈C_y} |φ_k − φ'_k| ≥ |θ_k − θ'_k|`. Moreover every
estimator `T` (any function of the data) satisfies

```
max( |T(y) − θ_k|, |T(y) − θ'_k| ) ≥ |θ_k − θ'_k| / 2,
```

because both `θ` and `θ'` are consistent with the same observed `y` at noise
level `ε`. This is the triangle inequality. So no method, PINN or otherwise, can
recover `θ_k` from these data with worst-case error below half the certified gap.

**Theorem 5 (paving certificate).** Let a binary tree be given whose root box is
`Θ` and in which every internal node splits its box `B` on an axis `j` at a point
`m` with `lo_j(B) < m < hi_j(B)` into the two closed boxes
`{θ ∈ B : θ_j ≤ m}` and `{θ ∈ B : θ_j ≥ m}`. Suppose every leaf labelled
*inside* is certified `⊆ C_y`, and every leaf labelled *outside* is certified
`∩ C_y = ∅`, by §5 and the case analysis above. Let `In` be the inside leaves and
`Out⁺` the inside and unresolved leaves. Then

```
max_{B∈In} hi_k(B) − min_{B∈In} lo_k(B)  ≤  D_Q(y)  ≤  max_{B∈Out⁺} hi_k(B) − min_{B∈Out⁺} lo_k(B),
```

where the left side requires `In ≠ ∅`. If `Out⁺ = ∅` then `C_y = ∅`.

*Proof.* Coverage: by induction on the tree, the leaves cover `Θ`, because each
split writes its box as the union of its two children. *Upper bound:* let
`θ ∈ C_y ⊆ Θ`. Then `θ` lies in some leaf, and that leaf is not an outside leaf
(those are disjoint from `C_y`), so it belongs to `Out⁺` and
`θ_k ∈ [min_{Out⁺} lo_k, max_{Out⁺} hi_k]`. Hence any two points of `C_y` differ
in coordinate `k` by at most the stated width. If `Out⁺ = ∅` no leaf can contain
`θ`, so `C_y = ∅`. *Lower bound:* pick an inside leaf `A` attaining the maximum
of `hi_k` and an inside leaf `A'` attaining the minimum of `lo_k`. Then choose
`θ ∈ A` with `θ_k = hi_k(A)` and `θ' ∈ A'` with `θ'_k = lo_k(A')`. Both lie in
`C_y` because inside leaves are subsets of `C_y`. ∎

The checker verifies the split condition at every node, recomputes every leaf
box exactly from the root and the splits, re-certifies every inside and outside
leaf, and compares the claimed bounds with the two expressions above.

## 8. What a certificate does not say

* It concerns the declared data `y` and the bounded-noise model `max_i |noise_i| ≤ ε`.
  It is not a statistical statement and does not assert non-identifiability
  for exact (noise-free) data.
* A pair certificate gives a **lower** bound on `D_Q(y)`. Upper bounds need a
  covering of `Θ` by a paving certificate (Theorem 5), and a paving is only as
  tight as its unresolved leaves allow.
* INCONCLUSIVE means the sufficient inequalities did not close. It is not
  evidence that the claim is false.

## 9. Related work

The ingredients are classical; Twindex's contribution is putting them together
in an exact, independently replayable checker.

* Optimal recovery and the radius of information: Micchelli & Rivlin (1977);
  Foucart & Liao, arXiv 2111.02601 and arXiv 2401.11112.
* Optimal recovery for parametric PDEs: Binev et al., *SIAM/ASA JUQ* 5 (2017);
  Cohen, Dahmen, Mula & Nichols, *SIAM/ASA JUQ* 10 (2022), arXiv 2009.02687.
* Guaranteed (set-membership) parameter estimation and set inversion: Milanese
  & Vicino (1991); Jaulin & Walter, *Automatica* 29 (1993); Raïssi, Ramdani &
  Candau, *Automatica* (2004).
* Certified reduced-basis possibility regions: Sen et al., *J. Comput. Phys.*
  (2006); Nguyen, Rozza, Huynh & Patera (2011).
* Maximum-principle a posteriori analysis for semilinear problems: Nochetto,
  Schmidt, Siebert & Veeser.
* Computer-assisted proofs for PDEs: Nakao, Plum & Watanabe (2019).
* Error certification for physics-informed networks: Eiras et al., ICML 2024.
