# Theory

This document proves every mathematical fact the Twindex checker relies on. Each
VALID verdict is a consequence of the results below plus exact rational
arithmetic; no floating-point computation is involved in checking.

Notation: `I = [0, 1]`, `‖f‖ = max_{x∈I} |f(x)|`.

## 1. The problem

A *model* fixes a coefficient degree `d ≥ 0`, a polynomial source `g`,
boundary values `α, β` (rational; default 0), and a nonlinearity

```
f(u) = Σ_{m ∈ M} a_m u^m,   every m ∈ M odd,   every a_m ≥ 0.
```

For `θ ∈ ℝ^{d+1}` let

```
q(x; θ) = Σ_{j=0}^{d} θ_j B_j(x),   B_j(x) = C(d, j) x^j (1 − x)^{d−j},
```

and consider

```
(P_θ)   −u''(x) + q(x; θ) f(u(x)) = g(x)  on (0, 1),   u(0) = α,  u(1) = β.
```

The original (v1) model is `d = 3`, `f(u) = u³`, `g = 1`, `α = β = 0`.

Two facts are used throughout.

* The `B_j` are nonnegative on `I` and sum to 1. Hence **θ ≥ 0 (componentwise)
  implies q ≥ 0 on I**. Every prior box Twindex accepts has `lo_j ≥ 0`.
* For odd `m`, define `h_m(a, b) = Σ_{i=0}^{m−1} a^i b^{m−1−i}`, so that
  `a^m − b^m = (a − b) h_m(a, b)`. Because `t ↦ t^m` is nondecreasing for odd `m`,
  `h_m(a, b) ≥ 0` whenever `a ≠ b`; by continuity it is also `≥ 0` when `a = b`.
  Setting `H(a, b) = Σ_m a_m h_m(a, b) ≥ 0` gives
  **f(a) − f(b) = (a − b) H(a, b) with H ≥ 0 continuous**.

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

## 3. Existence and uniqueness

**Theorem 1.** If `q ∈ C(I)` and `q ≥ 0`, then `(P_θ)` has exactly one solution
`u ∈ C²(I)`.

*Proof.*

*Existence.* Let `F(t) = Σ_m a_m t^{m+1}/(m+1)`. Each `m + 1` is even, so `F` is
convex and `F ≥ 0`. Let `ℓ(x) = α(1 − x) + βx` and write `u = ℓ + v` with
`v ∈ H¹₀(0,1)`. Consider
`E(v) = ∫₀¹ ( ½ (v' + ℓ')² + q F(ℓ + v) − g (ℓ + v) ) dx`. In one dimension
`H¹₀ ⊂ C(I)` with `‖v‖_{L²} ≤ ‖v‖ ≤ ‖v'‖_{L²}`, so `E` is well defined and
`E(v) ≥ ½‖v'‖²_{L²} − (|ℓ'| + ‖g‖_{L²})‖v'‖_{L²} − C` for a constant `C`, which
is coercive. `E` is strictly convex
(strictly convex `½‖v'‖²`, plus the convex `∫ q F(v)` since `q ≥ 0`, plus a
linear term). It is weakly lower semicontinuous: the first term is a norm
squared, and the other two are continuous under the compact embedding
`H¹₀ ⊂ C(I)`. So `E` has a unique minimiser `u`, whose Euler–Lagrange equation is
`∫ u' φ' + q f(u) φ − g φ = 0` for all `φ ∈ H¹₀`, with `u = ℓ + v`. Since `q f(u) − g ∈ C(I)`, the
weak second derivative `u'' = q f(u) − g` is continuous, and `u ∈ C²(I)` solves
`(P_θ)` classically, with `u(0) = α`, `u(1) = β`.

*Uniqueness.* If `u₁, u₂` are classical solutions, `e = u₁ − u₂` satisfies
`−e'' + c e = 0` with `c = q H(u₁, u₂) ≥ 0` (§1), and `e(0) = e(1) = 0`.
Lemma 1 applied to `e` and to `−e` gives `e = 0`. ∎

*Special case (v1 model, `f(u) = u³`, `g = 1`).* Here also
`0 ≤ u ≤ x(1 − x)/2`. *Lower bound:* at a negative interior minimum `x₀`,
`−u''(x₀) + q u(x₀)³ ≤ 0 < 1`, a contradiction. *Upper bound:* `v = x(1−x)/2 − u`
satisfies `−v'' = q u³ ≥ 0` with zero boundary values, so `v ≥ 0` by Lemma 1.
The checker does not use these bounds.

## 4. The barrier bound (from a candidate to the true solution)

**Theorem 2.** Let `q ≥ 0` on `I` and let `u` solve `(P_θ)`. Let `p` be a
polynomial with `p(0) = α` and `p(1) = β`, set `r = −p'' + q f(p) − g`, and suppose
`‖r‖ ≤ ρ`. Then for every `x ∈ I`

```
|u(x) − p(x)| ≤ ρ · x(1 − x) / 2.
```

*Proof.* Put `e = u − p` and `c = q H(u, p)`. By §1, `c ≥ 0`, and it is
continuous. Subtracting the equations, and using `f(u) − f(p) = (u − p) H(u, p)`,

```
−e'' + c e = (−u'' + q f(u)) − (−p'' + q f(p)) = g − (r + g) = −r.
```

Let `b = ρ x(1−x)/2`, so `−b'' = ρ` and `b ≥ 0`. For `w± = b ∓ e`,

```
−w±'' + c w± = ρ + c b ± r ≥ ρ − |r| ≥ 0,
```

and `w±(0) = w±(1) = 0`, because `e = u − p` vanishes at both ends. Lemma 1
gives `w± ≥ 0`, i.e. `|e| ≤ b`. ∎

Notes.
* The bound needs **no** assumption about how `p` was obtained: no convergence
  of a numerical method, no spectral tail estimate and no inverse-operator norm.
  It also holds pointwise; the checker uses the pointwise value `x_i(1−x_i)/2` at
  each sensor, which is never larger than `1/8`.
* The hypotheses the checker must verify are exactly: `p(0) = 0`, `p(1) = 0`
  (exact rational equality), `θ ≥ 0` (via the prior box), and `‖r‖ ≤ ρ` (§6).
  With inhomogeneous boundary values the first two become `p(0) = α`, `p(1) = β`.

## 5. Uniform bounds over a parameter box

**Theorem 3.** Fix `p`. For `θ, c ∈ ℝ^{d+1}`,
`r(x; θ) = r(x; c) + Σ_j (θ_j − c_j) B_j(x) f(p(x))`. Consequently, if
`|θ_j − c_j| ≤ h_j` for all `j`,

```
‖r(·; θ)‖ ≤ ‖r(·; c)‖ + Σ_j h_j ‖B_j f(p)‖.
```

*Proof.* `q` is linear in `θ` and `r` depends on `θ` only through `q f(p)`. The
inequality is the triangle inequality. ∎

So one candidate `p` and one exact computation give a residual bound `ρ_B` valid
for **every** `θ` in a box `B = c ± h`. If `B` lies in a prior box with `lo ≥ 0`,
Theorem 2 then applies to every `θ ∈ B` with the same `ρ_B`.

**Theorem 3′ (affine candidate families).** Fix polynomials `p₀, s₀, …, s_d`
with `p₀(0) = α`, `p₀(1) = β` and every `s_j(0) = s_j(1) = 0`, a centre `c` and
half-widths `h ≥ 0`. For `Δ ∈ D = Π_j [−h_j, h_j]` put

```
p_Δ = p₀ + Σ_j Δ_j s_j,     θ = c + Δ.
```

The residual `r(x; Δ) = −p_Δ'' + q(x; c + Δ) f(p_Δ) − g` is a polynomial in
`(x, Δ)`. Write it as `Σ_α Δ^α R_α(x)`, a finite sum over multi-indices `α`.
Then:

1. `sup_{x∈I, Δ∈D} |r(x; Δ)| ≤ ρ_D := Σ_α h^α ‖R_α‖`, where `h^α = Π_j h_j^{α_j}`;
2. if `c + D ⊆ [0, ∞)^{d+1}`, then for every `θ = c + Δ` with `Δ ∈ D`,
   `|u_θ(x) − p_Δ(x)| ≤ ρ_D x(1−x)/2`;
3. at each `x`, `{p_Δ(x) : Δ ∈ D} = [p₀(x) − Σ_j h_j |s_j(x)|, p₀(x) + Σ_j h_j |s_j(x)|]`.

*Proof.* (1) `|Δ^α| ≤ h^α` on `D`, then the triangle inequality. (2) For a fixed
`Δ`, `p_Δ` is a polynomial with `p_Δ(0) = α`, `p_Δ(1) = β`, and its residual is bounded by
`ρ_D` by (1). Since `θ ≥ 0`, `q ≥ 0`, so Theorem 2 applies to the candidate `p_Δ`.
(3) `p_Δ(x)` is affine in `Δ`, so over the box it attains exactly the interval
`p₀(x) ± Σ_j h_j |s_j(x)|`. ∎

With all `s_j = 0` this is exactly Theorem 3. The gain comes from choosing `s_j`
close to the sensitivities `∂u/∂θ_j`: the first-order terms `R_{e_j}` then
nearly cancel, leaving a residual that is `O(|h|²)`. The checker expands `r`
exactly (rational arithmetic, at most 20 000 monomials in `Δ`) and computes every
`‖R_α‖` with the certified bound of §6.

Sensor tests over the box (§7) use the exact interval from (3). Every `θ ∈ c + D`
is compatible if `max(|lo_i − y_i|, |hi_i − y_i|) + s_i ≤ ε` at every sensor.
No `θ` is compatible if `lo_i − y_i > ε + s_i` or `y_i − hi_i > ε + s_i` at some
sensor. Here `s_i = ρ_D x_i(1−x_i)/2`.

### 5.1 Monotone two-corner boxes

**Lemma 2 (positivity).** If `q ≥ 0`, `g ≥ 0` on `I` and `α, β ≥ 0`, then the
solution of `(P_θ)` satisfies `u ≥ 0`.

*Proof.* Write `f(u) = u φ(u)` with `φ(u) = Σ_m a_m u^{m−1}`. Every `m − 1` is
even and every `a_m ≥ 0`, so `φ ≥ 0`, and `φ(u(x))` is continuous. Then
`−u'' + c u = g ≥ 0` with `c = q φ(u) ≥ 0`, and `u(0) = α ≥ 0`, `u(1) = β ≥ 0`.
Lemma 1 gives `u ≥ 0`. ∎

**Theorem 6 (monotone dependence on θ).** Under the hypotheses of Lemma 2, if
`0 ≤ θ ≤ θ'` componentwise, then `u_θ ≥ u_θ'` on `I`.

*Proof.* Let `w = u_θ − u_θ'` and write `q = q(·; θ)`, `q' = q(·; θ')`.
Subtracting the two equations,

```
−w'' + q (f(u_θ) − f(u_θ')) = (q' − q) f(u_θ').
```

By §1, `f(u_θ) − f(u_θ') = H(u_θ, u_θ') w` with `H ≥ 0`, so the left side is
`−w'' + c w` with `c = q H ≥ 0`. On the right, `q' − q = Σ_j (θ'_j − θ_j) B_j ≥ 0`,
and `f(u_θ') ≥ 0` because `u_θ' ≥ 0` (Lemma 2) and `f` is nondecreasing with
`f(0) = 0`. Since `w(0) = w(1) = 0`, Lemma 1 gives `w ≥ 0`. ∎

**Corollary 7 (two-corner box).** Let `B = Π_j [lo_j, hi_j] ⊆ [0, ∞)^{d+1}` and
assume the hypotheses of Lemma 2. Let `p_lo` and `p_hi` be candidates for
`θ = lo` and `θ = hi` with residual bounds `ρ_lo`, `ρ_hi` (Theorem 2). Then for
every `θ ∈ B` and every `x ∈ I`,

```
p_hi(x) − ρ_hi x(1−x)/2  ≤  u_hi(x)  ≤  u_θ(x)  ≤  u_lo(x)  ≤  p_lo(x) + ρ_lo x(1−x)/2.
```

So `B ⊆ C_y` if every sensor interval lies in `[y_i − ε, y_i + ε]`, and
`B ∩ C_y = ∅` if some sensor interval misses it entirely.

*Proof.* `lo ≤ θ ≤ hi`, so Theorem 6 gives the two middle inequalities. Theorem 2
gives the outer ones. ∎

Corollary 7 needs only two ordinary residual bounds per box, independent of the
box width. Its sensor intervals enclose the true range `[u_hi(x), u_lo(x)]` up to
the two corner errors, so they are nearly sharp. The checker certifies `g ≥ 0`
exactly: every Bernstein coefficient of every piece of a dyadic subdivision is
`≥ 0`, which implies `g ≥ 0` (§6, Fact A). It reports INVALID if some attained
value is negative, and INCONCLUSIVE if neither is decided.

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
prior box `Θ ⊆ [0, ∞)^{d+1}`, target index `k`), and let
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

**Theorem 8 (oriented paving).** Fix a rational origin `o`, an invertible
rational matrix `A` and a root box `R` in coordinates `φ`, and set
`θ = o + A φ`. Suppose `R` contains the interval hull of `A⁻¹(Θ − o)`, and take a
bisection tree over `R` whose leaves are `φ`-boxes `P`. Write `θ(P)` for the
parallelotope `o + A P` and `H(P)` for its exact interval hull. Suppose:

* every leaf labelled *outside* either satisfies `H(P) ∩ Θ = ∅`, or carries a
  candidate family `p_Δ = p₀ + Σ_k Δ_k s_k` (with `θ = o + A(c + Δ)`, `c` the centre
  of `P`, `Δ ∈ P − c`) that the sensor tests of Theorem 3′ prove incompatible;
* every leaf labelled *inside* satisfies `H(P) ⊆ Θ` and is proved compatible in
  the same way.

Let `In` be the inside leaves and `Out⁺` the inside and unresolved leaves with
`H(P) ∩ Θ ≠ ∅`. Then

```
max_{In} hi_k(H(P)) − min_{In} lo_k(H(P))  ≤  D_Q(y)  ≤
max_{Out⁺} min(hi_k(H(P)), hi_k(Θ)) − min_{Out⁺} max(lo_k(H(P)), lo_k(Θ)).
```

*Proof.* Every `θ ∈ Θ` has `φ = A⁻¹(θ − o) ∈ R`, hence lies in `θ(P)` for some
leaf `P`. A leaf with `H(P) ∩ Θ = ∅` contains no point of `Θ`. For `θ ∈ θ(P) ∩ Θ`
we have `θ ≥ 0`, so `q ≥ 0`. Since `q(c_θ + AΔ) = q(c_θ) + Σ_k Δ_k E_k` with
`E_k = Σ_j A_{jk} B_j`, the expansion of Theorem 3′ with directions `E_k` bounds
the residual of the family member at `Δ = φ − c`, and Theorem 2 applies. Hence
outside leaves contain no point of `C_y`, and inside leaves (which lie in `Θ`)
contain only points of `C_y`. The upper bound follows as in Theorem 5, using
`H(P) ∩ Θ` as an enclosure of each remaining leaf. For the lower bound, `θ_k` over
the parallelotope `θ(P)` attains both ends of `H(P)_k` at vertices. ∎

Oriented pavings let the leaves follow a thin, slanted compatible set, for
example by choosing the columns of `A` along the singular directions of the
sensitivity matrix. Monotone corners (Corollary 7) are not used in oriented
pavings, because the componentwise order is not preserved by `A`.

## 7.1 Two space dimensions (unit square)

Let `Ω = (0, 1)²`, `q(x, y; θ) = Σ_{j,k} θ_{jk} B_j(x) B_k(y)` with `θ ≥ 0` (so
`q ≥ 0`), `f` as in §1, `g` a polynomial, and consider

```
(P²_θ)   −Δu + q f(u) = g in Ω,   u = 0 on ∂Ω.
```

*Well-posedness.* `E(v) = ∫_Ω ½|∇v|² + q F(v) − g v` is coercive, strictly convex
and weakly lower semicontinuous on `H¹₀(Ω)`. Since `H¹₀ ⊂ L^r` for every `r < ∞` in
two dimensions, `∫ q F(v)` is finite. The unique minimiser is the unique weak
solution `u`. Monotone truncation (Stampacchia) gives `u ∈ L^∞`, and interior
elliptic regularity makes `u` continuous, in fact smooth, inside `Ω`.

**Theorem 9 (2-D barrier).** Let `p` be a polynomial vanishing on `∂Ω` with
`|−Δp + q f(p) − g| ≤ ρ` on `Ω̄`. Let `w ∈ C²(Ω̄)` satisfy `−Δw ≥ 1` in `Ω` and
`w ≥ 0` on `∂Ω`. Then `|u − p| ≤ ρ w` in `Ω`.

*Proof.* `e = u − p ∈ H¹₀(Ω)` is a weak solution of `−Δe + c e = −r` with
`c = q H(u, p) ∈ L^∞`, `c ≥ 0` (§1). The functions `v± = ρw ∓ e` satisfy
`−Δv± + c v± ≥ ρ + cρw ± r ≥ 0` weakly, because `ρw ≥ 0` on `Ω̄` (by the weak
maximum principle, `−Δw ≥ 0` and `w ≥ 0` on `∂Ω` give `w ≥ 0`), and `v± ≥ 0` on
`∂Ω`. The weak maximum principle for `−Δ + c` with `c ≥ 0` (Gilbarg–Trudinger,
Theorem 8.1) gives `v± ≥ 0` a.e. Since `u` and `p` are continuous in `Ω`, the
bound holds pointwise. ∎

The checker uses, pointwise at each sensor, the minimum of the three barriers
`x(1−x)/2`, `y(1−y)/2` and `(x(1−x) + y(1−y))/4`. Each satisfies `−Δw = 1` and
vanishes or is nonnegative on `∂Ω`, so each bound holds separately. The residual
bound is certified by the tensor-product Bernstein enclosure (`twindex/poly2.py`),
whose Facts A–C hold coordinatewise. *Corner compatibility:* a
polynomial vanishing on `∂Ω` has `Δp = 0` at the corners, so its residual there is
`−g(corner)`. If `g` is nonzero at a corner, the solution is not `C²` up to that
corner and `ρ ≥ |g(corner)|`. This floor can block certification at small `ε`,
though a large enough `ε` can still close. For small residuals, use sources that
vanish at the corners. "`p` vanishes on `∂Ω`" is checked exactly on
the coefficient grid: the first row and column vanish, and the row and column
sums vanish.

## 7.2 Time-dependent problems (heat equation)

Let `Q = (0, 1) × (0, 1]` (time scaled to `[0, 1]`), `q(x; θ) = Σ_j θ_j B_j(x)` with
`θ ≥ 0`, `f` as in §1, `g(x, t)` and `u₀(x)` polynomials with `u₀(0) = u₀(1) = 0`, and
consider

```
(H_θ)   u_t − u_xx + q f(u) = g in Q,   u(0, t) = u(1, t) = 0,   u(x, 0) = u₀(x).
```

*Well-posedness.* `f` is nondecreasing with `f(0) = 0` and `q ≥ 0`, so the
comparison principle gives uniqueness and an a-priori `L^∞` bound. Standard theory
for semilinear parabolic equations with monotone lower-order terms gives a solution
that is `C^{2,1}` in `Q` and continuous on `Q̄`. With the compatibility below it is
smooth up to the corners to the order used. See Lieberman, *Second Order Parabolic
Differential Equations*, Ch. 2 and 5.

**Theorem 10 (parabolic barrier).** Let `p(x, t)` be a polynomial that matches the
data exactly: `p(0, t) = p(1, t) = 0` and `p(x, 0) = u₀(x)`. Suppose
`|p_t − p_xx + q f(p) − g| ≤ ρ` on `Q̄`. Then

```
|u − p| ≤ ρ · min(t, x(1 − x)/2)   in Q.
```

*Proof.* `e = u − p` vanishes on the parabolic boundary. It satisfies
`e_t − e_xx + c e = −r`, where `r` is the residual of `p` and
`c = q H(u, p) ≥ 0` is bounded (§1). Let `w` be either `t` or `x(1 − x)/2`. Both
satisfy `w_t − w_xx = 1` and `w ≥ 0` on `Q̄`. The functions `v± = ρw ∓ e` then
satisfy `v±_t − v±_xx + c v± = ρ(1 + c w) ± r ≥ 0` and `v± ≥ 0` on the parabolic
boundary. The weak maximum principle for `∂_t − ∂_xx + c` with bounded `c ≥ 0`
gives `v± ≥ 0`, so `|e| ≤ ρw`. Taking the smaller barrier pointwise finishes the
proof. ∎

The checker verifies the data conditions exactly on the coefficient grid
`c[i][j]` of `x^i t^j`:

- row 0 vanishes (`p(0, t) = 0`);
- every column sum vanishes (`p(1, t) = 0`);
- column 0 equals the coefficients of `u₀` (`p(x, 0) = u₀`).

The residual bound uses the tensor Bernstein enclosure of §7.1. Sensors must have
`0 < x < 1` and `0 < t ≤ 1`.

*Corner compatibility.* At a corner `(c, 0)` with `c ∈ {0, 1}`, `p(c, t) = 0`
forces `p_t(c, 0) = 0`, so the residual there is `−u₀″(c) − g(c, 0)`. Any data with
`u₀″(c) + g(c, 0) ≠ 0` therefore force `ρ` to be at least that value. Polynomial
candidates converge quickly only when the next order also holds. For `g = 0`,
differentiating the equation in time at the lateral boundary gives `u_xxt = 0`.
Consequently the equation differentiated twice in space requires
`u₀⁗(c) = (q f(u₀))″(c)`. When `f′(0) = 0`, this reduces to `u₀⁗(c) = 0`
(using `u₀(c) = 0` and the odd-power form of `f`). A linear reaction term can
make the right-hand side nonzero, so vanishing fourth derivatives alone need
not suffice. The default cubic nonlinearity and
`u₀ = x − (5/3)x³ + x⁵ − (1/3)x⁶` satisfy both orders. In this setting,
space-time Chebyshev candidates with `n = 16` reach `ρ ≈ 6.5·10⁻³`, and
`n = 24` reaches `ρ ≈ 4·10⁻⁴`. The certified twins in `tests/test_parabolic.py`
are `θ₀ = 5` and `θ₀ = 10` at noise level `ε = 10⁻³`.

## 7.3 Polynomial ODE systems

Let `F(t, u; θ)` be a polynomial vector field on `ℝ × ℝⁿ` and `u₀(θ)` a polynomial
initial value. Signs are unrestricted. Consider

```
(O_θ)   u′ = F(t, u; θ),   u(0) = u₀(θ),   t ∈ [0, T],
```

with observables `y = c·u + c₀` (affine in the state) measured at times `tᵢ`. `F` is
smooth, so `(O_θ)` has a unique maximal solution, which may blow up. Write `|·|` for
the max norm on `ℝⁿ`. Write `μ(A) = maxᵢ (Aᵢᵢ + Σ_{j≠i} |Aᵢⱼ|)` for its logarithmic
norm, which is subadditive and positively homogeneous, hence convex.

A candidate consists of:

- breaks `0 = b₀ < … < b_K ≥ T`;
- on each segment, polynomials `p_k(τ)` in `τ = (t − b_k)/h_k`;
- a tube radius `δ > 0`.

On segment `k`, let `ρ_k ≥ sup |p_k′ − F(t, p_k)|`, and let
`μ_k ≥ sup { μ(∂F/∂u(t, v)) : t ∈ segment, |v − p_k(t)| ≤ δ }`.

**Theorem 11 (tube validation).** Let `E₀ = |p₀(0) − u₀|`. For `k ≥ 1`, let
`E_k = Ē_{k−1} + |p_k(0) − p_{k−1}(1)|`, where `Ē_{k−1}` is the end-of-segment
bound below. Suppose that on every segment `μ_k⁺ h_k < 1`, where `x⁺ = max(x, 0)`,
and

```
(E_k + ρ_k h_k) / (1 − μ_k⁺ h_k) < δ.
```

Then the solution exists on `[0, b_K]`, and for `t = b_k + s` in segment `k`

```
|u(t) − p_k(t)| ≤ E_k / (1 − μ_k s) + ρ_k s / (1 − μ_k⁺ s)  =: B_k(s),
```

with `Ē_k = B_k(h_k)`.

*Proof.* Fix segment `k` and suppose `|e(b_k)| ≤ E_k` with `e = u − p_k`. As long as
`|e| ≤ δ`, the segment from `p_k` to `u` lies in the tube. Hence
`e′ = A(t) e − r` with `A = ∫₀¹ ∂F/∂u(t, p_k + σe) dσ`, and by convexity
`μ(A) ≤ μ_k`. The upper Dini derivative then satisfies
`D⁺|e| ≤ μ(A)|e| + |r| ≤ μ_k|e| + ρ_k` (Dahlquist 1958; see Söderlind, BIT 46 (2006) 631–652). Comparison
with the scalar equation gives

```
|e(b_k + s)| ≤ E_k e^{μ_k s} + ρ_k (e^{μ_k s} − 1)/μ_k.
```

Two inequalities bound the right-hand side:

- `e^x ≤ 1/(1 − x)` for every `x < 1`, including negative `x`.
- `(e^{μs} − 1)/μ = ∫₀ˢ e^{μσ} dσ ≤ s · e^{μ⁺s} ≤ s/(1 − μ⁺s)`.

Together they give `B_k`.

The supremum of `B_k` over `[0, h_k]` is at most `(E_k + ρ_k h_k)/(1 − μ_k⁺ h_k) < δ`.
So the first time `|e|` reached `δ` would contradict the bound. The solution therefore
stays in the tube, which also rules out blow-up, and the estimate holds on the whole
segment. Induction over the segments, together with the triangle inequality at each
jump, finishes the proof. ∎

*Weighted norms.* Given exact scales `w_i > 0`, apply the theorem to
`z_i = u_i / w_i`. That system has right-hand side `F_i / w_i` and Jacobian
`J_ij w_j / w_i`. In practice:

- the residual and the initial or jump errors are divided by `w_i`;
- the tube becomes `|v_i − p_i| ≤ δ w_i`;
- `μ_w = max_i (J_ii + Σ_{j≠i} |J_ij| w_j / w_i)`;
- an observable `c·u` picks up `Σ_j |c_j| w_j B`.

Nothing else changes. Scaling matters for models whose states carry very
different units (`tests/test_ode.py::test_state_scales_rescue_badly_scaled_units`).

**Corollary.** At a measurement `(tᵢ, y = c·u + c₀, yᵢ)` the checker compares
`|c·p(tᵢ) + c₀ − yᵢ| ± ‖c‖₁ B(tᵢ)` with `ε`. The verdict rules are those of §7: a
witness is VALID when every sum is `≤ ε`, and INVALID when some difference
exceeds `ε`. INVALID is sound because `(O_θ)` has a unique solution, which the
theorem places within `B` of `p`.

*Certified enclosures.* Both `ρ_k` and the zero-order diagonal term of `μ_k` are
univariate polynomials in `τ`, bounded by Bernstein enclosures with de Casteljau
refinement (§6). The diagonal term uses a signed upper bound, so dissipative
systems keep `μ_k < 0`.

Every other contribution is bounded through the tube expansion. Write
`v = p_k(τ) + δs` with `|s| ≤ 1` and expand
`∂F/∂u(t, v) = Σ_α c_α(τ) s^α`. Then `|s^α| ≤ 1` gives

```
Jᵢᵢ + Σ_{j≠i} |Jᵢⱼ| ≤ sup c⁽ⁱⁱ⁾₀ + Σ_{α≠0} sup |c⁽ⁱⁱ⁾_α| + Σ_{j≠i} Σ_α sup |c⁽ⁱʲ⁾_α|.
```

Model strings are parsed by a closed grammar (`twindex/mpoly.py`): numbers, names,
`+ − *`, division by nonzero constants, and integer powers. Decimal literals are
read exactly, so `"0.1"` means `1/10`.

*Example (tests/test_ode.py).* Consider SIR (`S′ = −βSI`, `I′ = βSI − γI`,
`S₀ = 0.99`, `I₀ = 0.01`), with `I` observed at `t = 0.5, 1, …, 4` and `ε = 10⁻³`.
Twindex certifies both `(β, γ) = (0.5, 0.2)` and `(0.72, 0.4178)` as data-compatible.
These share the early growth rate `βS₀ − γ`, yet their reproduction numbers
`β/γ` are 2.5 and about 1.72. Early-epidemic data of this kind provably cannot
determine `R₀`.

## 7.4 Elementary right-hand sides (certified polynomialization)

Right-hand sides may use `+ − *`, division by any expression, integer powers
(including negative ones), `exp`, `sin` and `cos`. This covers Michaelis–Menten
and Hill kinetics, Monod growth, Holling responses, frequency-dependent
incidence `βSI/N`, Arrhenius rates `exp(−E/T)` and periodic forcing.

**Construction.** Atoms are processed innermost first. Each non-polynomial atom
`a` whose argument depends on time or on a state becomes an auxiliary state.
Write `ḋ = ∂_t d + Σ_x ∂_x d · F̃_x` for the derivative of an argument `d` along
the lifted vector field `F̃`; the sum runs over every lifted state `x`. Then:

| atom | auxiliary state | equation | initial value |
|---|---|---|---|
| `1/D` | `z` | `z′ = −z² Ḋ` | `1/D(0)` (exact rational) |
| `exp(g)` | `z` | `z′ = z ġ` | `exp(g(0))` (exact rational interval) |
| `sin(g)`, `cos(g)` | `s`, `c` | `s′ = c ġ`, `c′ = −s ġ` | `sin g(0)`, `cos g(0)` (intervals) |

A reciprocal `1/D` whose argument involves only parameters is a derived
constant `1/D(θ)`. It is computed exactly per `θ`, and its value is INVALID if
`D(θ) = 0`. The lifted right-hand side `F̃` is a polynomial.

**Theorem 12.** Let `v = (u, z)` solve the lifted system on `[0, T]` with the
exact (possibly irrational) initial values above. Then `u` solves the original
system on `[0, T]`, and every denominator `D(u(t))` is nonzero there.

*Proof.* Take the atoms in creation order. Each atom's argument involves only
states and earlier atoms, which are already known to equal their intended
expressions.

- **Reciprocal.** Let `w = D z`. Then `w′ = Ḋ z + D(−z² Ḋ) = Ḋ z (1 − w)`, and
  `w(0) = 1`. This is a linear equation in `w` with continuous coefficient, so
  `w ≡ 1`. Hence `z = 1/D` and `D ≠ 0`.
- **Exponential.** `w = z e^{−g}` has `w′ = z ġ e^{−g} − z e^{−g} ġ = 0`, so `w ≡ 1`.
- **Sine and cosine.** Let `φ = g(u(t))`, so that `φ′ = ġ`. Both `(s, c)` and
  `(sin φ, cos φ)` solve the linear system `s′ = c ġ`, `c′ = −s ġ` with the same
  initial value. By uniqueness they coincide, and the phase is pinned, not only
  the circle `s² + c² = 1`.

So each atom equals its intended expression, `F̃(v) = F(u)`, and `u′ = F(u)`. ∎

**Certification.** Theorem 11 applies to the lifted polynomial system with one
change: an initial value given only as an interval `[lo, hi]` contributes
`max(|p(0) − lo|, |p(0) − hi|)` to `E₀`. This bounds `|p(0) − v(0)|` for the true
initial value whatever it is. Nothing is chosen inside the interval, so a
candidate that assumes a wrong value of, say, `exp(1)` pays for the difference.

The enclosures of `exp`, `sin` and `cos` at a rational point `x` with `|x| ≤ 64`
are exact Taylor sums with Lagrange remainder `|x|^k/k!`, multiplied by
`3^{⌈x⌉}` for `exp` with `x > 0`. They are rounded outward to multiples of 2⁻¹⁶⁰.
Initial arguments that involve earlier atoms are evaluated in exact interval
arithmetic.

The checker derives the lifting itself, deterministically, from the original
model strings in the certificate. The witness supplies candidates for the
auxiliary states as well. Observables refer to the user's states only. A model
whose true solution reaches a singularity, for example `u′ = 1/(1 − u)` at
`t = 1/2`, can never be certified past it, because Theorem 11 would prove that
the lifted solution exists there.

*Prior work.* Polynomialization of elementary ODEs is classical; see Hemery,
Fages and Soliman (2021) and the quadratization literature. What is new here is
that the lifting runs inside an exact, replayable certificate checker.

## 7.5 Rational right-hand sides without lifting (direct rational tubes)

Lifting `1/D` adds a state `z = 1/D` with `z′ = −z² Ḋ`. Off the invariant
manifold `zD = 1` that equation can expand strongly when `D` is small: on a
3-state cell-cycle model (BioModels BIOMD0000000003) the best weighted log-norm
of the lifted 9-state system is about 200 near `t = 0`, while the original
3-state system has log-norm below 0.2 throughout. Theorem 11 then needs
segments shorter than 1/200 and loses the tube within a few of them. Rational
models can instead be certified on the user's states alone.

**Setting.** Suppose every right-hand side uses only `+ − *`, `/` and integer
powers. Then each component is an exact quotient `F_i = N_i / D_i` of
polynomials in `(t, u, θ)`; the checker builds `N_i, D_i` from the model string
by the rules `a/b ± c/d = (ad ± cb)/(bd)` (or `(a ± c)/b` when `b = d`),
`(a/b)(c/d) = ac/(bd)`, `(a/b)/(c/d) = ad/(bc)` when `d = 1` and
`(a d²)/(b c d)` otherwise, `(a/b)^k = a^k/b^k` for `k ≥ 1`, `(a/b)^0 = b/b`, and `(a/b)^(−k) = b^k/a^k`
when `b = 1` and `b^(k+1)/(a^k b)` otherwise. The quotient is not reduced. It
equals `F` wherever `D_i ≠ 0`, and every denominator of every subexpression
divides `D_i`, so `D_i ≠ 0` also means the model *as written* is defined there:
`x′ = 1/(1/y)` keeps `y` in its denominator instead of simplifying to `y`,
which would hide the singularity at `y = 0`, and `(1/y)**0` keeps `y` as `y/y`
instead of becoming `1` (both found in internal adversarial audits, December 2026).

**Theorem 13 (direct rational tubes).** Let a candidate for the user's states
satisfy the hypotheses of Theorem 11 with `F = N/D`, where on segment `k`, for
every component `i` and every `(t, v)` in the tube `|v_j − p_j(t)| ≤ δ w_j`:

1. `0 < L_i ≤ D_i(t, v) ≤ U_i` (after replacing `(N_i, D_i)` by `(−N_i, −D_i)`
   if `D_i < 0` on the whole tube);
2. `ρ_k ≥ max_i sup_τ |p_i′ D_i(t, p) − N_i(t, p)| / (L_i w_i)`;
3. with `P_ij = ∂_j N_i · D_i − N_i · ∂_j D_i` (so `∂F_i/∂u_j = P_ij / D_i²`),
   `μ_k ≥ max_i ( d_i + Σ_{j≠i} (sup_tube |P_ij| / L_i²) w_j / w_i )`, where
   `d_i = sup_tube P_ii / L_i²` if that supremum bound is positive and
   `d_i = sup_tube P_ii / U_i²` otherwise.

Then the conclusions of Theorem 11 hold for the original system: the solution
exists on `[0, b_K]` and stays within `B_k(s)` of the candidate.

*Proof.* On the tube `D_i ≥ L_i > 0`, so `F` is a smooth function there and the
proof of Theorem 11 goes through unchanged; it only uses `F` on the tube and
on the candidate, which lies in the tube. It remains to check the two bounds.
At the candidate, `p_i′ − F_i = (p_i′ D_i − N_i)/D_i` and `D_i ≥ L_i`, which
gives (2). For (3), on the tube `D_i² ∈ [L_i², U_i²]`. If `P_ii ≤ S` with
`S > 0` then `P_ii / D_i² ≤ S / L_i²`; if `S ≤ 0` then `P_ii ≤ S ≤ 0` and
`P_ii / D_i² ≤ S / U_i²`. Off the diagonal `|P_ij / D_i²| ≤ sup|P_ij| / L_i²`.
So `μ_w(∂F/∂u) ≤ μ_k` on the tube, as Theorem 11 requires. ∎

*Certified enclosures.* `L_i`, `U_i` and the bounds on `P_ij` come from the same
tube expansion as §7.3: with `v = p(τ) + δ w ∘ s`, `|s_j| ≤ 1`, a polynomial
`G(t, v) = Σ_α c_α(τ) s^α` satisfies
`inf c_0 − Σ_{α≠0} sup|c_α| ≤ G ≤ sup c_0 + Σ_{α≠0} sup|c_α|`, with the signed
Bernstein bounds of §6 for `c_0`. If neither `L_i > 0` nor `U_i < 0` is
proved, the segment is INCONCLUSIVE. All other parts of the check (initial
error, jumps, measurements, verdict rules) are those of §7.3.

**Mode selection.** The certificate format is unchanged. A witness for a model
whose right-hand sides are rational but not polynomial is checked by
Theorem 13 when its candidate has exactly one polynomial per *user* state, and
by Theorems 11–12 (lifting) when it has one per lifted state. The counts differ
whenever lifting adds a state, so a candidate cannot be read in the wrong mode.
Models with `exp`, `sin` or `cos` always use lifting. Box and paving
certificates with one tube radius (§7.3 uniform over a parameter box) use lifting too;
those with a stored envelope (§7.6) may use the user's states directly.

*Undefined models.* Direct mode keeps the §7.4 rule: if some denominator is
exactly zero at the initial state (or identically zero, such as `x − x`), the
model is undefined at θ and the witness is INVALID. A denominator whose sign is
merely *not proved* on some segment's tube gives INCONCLUSIVE. The independent
reference checker (`twindex_ref`) answers INCONCLUSIVE in the first case too;
both readings are sound, since neither ever reports VALID for an undefined model.

### 7.6 Stored error envelopes over a parameter box

Let `Λ` be a box of parameters with centre `c`, and on segment `k` let the candidate be
`p^θ(t) = Σ_a (θ − c)^a q_a(t)`. Write each component of the right-hand side as
`F_m = N_m/D_m` with polynomials in `(t, u, θ)` (`D_m = 1` for polynomial models) and put
`G_m = N_m − (∂_t p_m^θ) D_m`. The certificate stores polynomials `e_m(t)` per segment.

**Theorem 14 (stored envelopes).** Suppose that for every `θ ∈ Λ`, on every segment up to the
one containing `t_i`, with the tube `T(t) = {v : |v_m − p_m^θ(t)| ≤ e_m(t) for all m}`:

1. on the first segment `e_m(0)` bounds `|u_{0,m}(θ) − p_m^θ(0)|`, and on every later one
   `e_m` at its left end is at least the previous `e_m` at its right end plus the jump of
   `p_m^θ`;
2. `D_m` has one strict sign `σ_m` on the tube and, for all `t` and all `v, v̂ ∈ T(t)`,
   `|D_m(v)| e_m′ > σ_m ∂_m G_m(v̂) e_m + Σ_{l≠m} |∂_l G_m(v̂)| e_l + |G_m(p^θ)|`.

Then for every `θ ∈ Λ` the solution exists up to `t_i` and `|u_m − p_m^θ| ≤ e_m` there.

*Proof.* Fix `θ` and let `e* = u − p^θ`. While `u` is in the tube it can be continued, since
the tube is compact and `F` is smooth on it. Let `t*` be the last time up to which
`|e*_m| ≤ e_m` for all `m`, and suppose it lies before the end of the segment. For some `m`
and sign `s`, `s e*_m(t*) = e_m(t*)`. There `e*_m′ = G_m(u)/D_m(u)`, and the mean value
theorem along the segment from `p^θ` to `u`, which lies in the tube, bounds `s σ_m G_m(u)` by
the average of the right-hand side of 2 over that segment, hence strictly by
`|D_m(u)| e_m′(t*)`. So `s e*_m′ < e_m′` for every such pair `(m, s)` and the inequalities
persist beyond `t*`, a contradiction. ∎

Nothing requires `e_m ≥ 0` separately: the argument never leaves times at which the tube is
nonempty. *Checking.* Substitute `θ = c + r∘ζ` and `v = p^θ + e∘ξ` with `|ζ_j|, |ξ_m| ≤ 1`
and expand. A polynomial with Bernstein coefficients `b_i` satisfies
`|q| ≤ Σ |b_i| B_i` on [0, 1], so at a common degree condition 2 follows from the signs of
finitely many rationals; the segment is halved, three times at most, where that fails. The reference checker
instead evaluates `N`, `D` and their derivatives in interval arithmetic on time cells, halved
where the test fails. At a measurement the exclusion test charges
`Σ_a r^a |h · q_a(t_i)| + Σ_m |h_m| e_m(t_i)`.

A witness is the case `Λ = {θ}` without coefficients `q_a`: it is VALID if every datum is met
with `Σ_m |h_m| e_m(t_i)` added to the misfit, and INVALID if one is missed with it subtracted.

**Theorem 15 (completeness of stored envelopes).** Let `F` be rational. A datum `i` *refutes*
`θ ∈ Θ` if `u_θ` exists up to `t_i` with every `D_m ≠ 0` along it and misses datum `i` by more
than its bound; `Z ⊇ C_y` is the set of parameters no datum refutes. In exact arithmetic without
size limits:

1. every refuted `θ` has a neighbourhood in which every box with rational vertices is excluded by
   a certificate that passes the test above, already without parameter coefficients. So some paving
   leaves only leaves within any given distance of `Z` unresolved, and if `Z` is empty, `C_y = ∅`
   has a certificate;
2. every rational `θ` that is regular on `[0, H]` and meets all data strictly has a VALID witness.

*Proof sketch.* Take a rational polynomial `p` within `δ` of `u_θ` in C¹ and one envelope
`e ≈ η exp(λt)` for all states. On a small tube the computed bounds satisfy `|D_m| ≥ d`,
`Σ_l |∂_l G_m| ≤ A` and `|G_m(p)| ≤ Cδ`, so `λ = (A+1)/d` and `δ < η/(2C)` make condition 2 strict.
On short segments the Bernstein coefficients are close to the values, so the test proves it. A
Lebesgue number of the resulting cover of `Θ` gives the paving. The full proof is in the paper. ∎

The theorem promises existence, not a cost; the implemented checkers also round some
quantities outward to 2⁻⁹⁶ and cap sizes.

### 7.7 Stored frames for long horizons

A stored envelope bounds each state error by itself. Cancellation between the states is lost, so
on an oscillator the bound grows with every cycle although the true error does not. A *frame*
stores the change of coordinates in which the linearised error equation is nearly at rest.

Fix the parameter and let `F(t, u)` be polynomial. On breaks `0 = a_0 < … < a_K = T` let the
candidate `p` and an `n × n` matrix `W` be polynomials on each segment; both may jump at the
breaks. The certificate also stores radii `r_m > 0` and rates `λ_j ≥ 0`, `Λ = diag(λ)`. Write

`e = u − p`, `ρ = p' − F(t, p)`, `A = ∂_u F(t, p)`, `R = W' + W A + Λ W`,

and let `e⁰_m` bound the initial error `|u_m(0) − p_m(0)|`. For each row `j` define the
nondecreasing function

```
M_j(t) = Σ_m |W_jm(0)| e⁰_m
       + ∫_0^t ( |(Wρ)_j| + Σ_i |R_ji| r_i + ½ Σ_{a,b} c_{j,ab} r_a r_b ) dτ
       + Σ_{a_k ≤ t} ( Σ_m |W_jm(a_k⁺) − W_jm(a_k⁻)| r_m + |Σ_m W_jm(a_k⁺) (p_m(a_k⁺) − p_m(a_k⁻))| ),
```

where `c_{j,ab}(τ) ≥ |Σ_m W_jm(τ) ∂_a ∂_b F_m(τ, x)|` for every `x` with `|x − p(τ)| ≤ r`.

**Theorem 16 (stored frames).** Suppose that for every `t ∈ [0, T]`, with either one-sided value
of `W` at a break, every vector `v` with `|v_j| ≤ M_j(t)` for all `j` satisfies
`W(t) x = v ⟹ |x_m| < r_m` for all `m`. Then the solution exists on `[0, T]` and
`|u_m(t) − p_m(t)| < r_m` for all `t` and `m`, with both one-sided values of `p` at a break.

*Proof.* Taking `v = 0` shows that `W(t)` is invertible. Put `v = W e`. Between breaks
`e' = A e + N − ρ` with `N = F(t, p + e) − F(t, p) − A e`, hence

`v' = −Λ v + R e + W N − W ρ`.

Taylor's formula with integral remainder gives
`N_m = ∫_0^1 (1 − s) Σ_{a,b} ∂_a∂_b F_m(t, p + s e) e_a e_b ds`, so
`|(W N)_j| ≤ ½ Σ c_{j,ab} r_a r_b` as long as `|e| ≤ r`. Since `λ_j ≥ 0`, the scalar equation
`v_j' = −λ_j v_j + g_j` gives `|v_j(t)| ≤ |v_j(s)| + ∫_s^t |g_j|`. At a break `e` jumps by
`−(p⁺ − p⁻)` and so `v⁺ − v⁻ = (W⁺ − W⁻) e⁻ − W⁺ (p⁺ − p⁻)`. Altogether `|v_j(t)| ≤ M_j(t)` for
as long as `|e| ≤ r` has held up to `t`.

At `t = 0` the hypothesis gives `|e(0)| < r`. Let `t*` be the first time at which some
`|e_m| = r_m`, for either one-sided value. Up to `t*` (and for the left value there) `|e| ≤ r`,
so `|v(t*)| ≤ M(t*)` for the value concerned, and the hypothesis gives `|e(t*)| < r`: a
contradiction. So the error stays strictly inside the radii. A solution of a polynomial system
that stays bounded can be continued, so `u` exists on `[0, T]`. ∎

**Why this helps.** If `W` solves `W' = −W A − Λ W` exactly, then `R = 0` and the error enters
only through the defect, weighted by `W`, and through the quadratic term. For a periodic orbit
with all Floquet multipliers of modulus one (Lotka–Volterra), `W` with `Λ = 0` and its inverse
grow only linearly in time, not exponentially. For an attracting cycle the rates `λ_j` remove the
exponential growth that `W` would otherwise have in the contracting directions.

**What the checkers test.** Both bound the integrals segment by segment in exact arithmetic and
use `V = W(τ = 1/2)^{-1}`, an exact rational matrix, on each segment, and the identity
`e = V v + (I − V W) e`. They bound its terms differently.

* `twindex.frame`: with `κ ≥ max_m Σ_i sup|(I − V W)_mi| r_i / r_m < 1`
  it is enough that `Σ_j |V_mj| M_j < (1 − κ) r_m` for every `m`, with `M_j` at the end of the
  segment. Integrals of absolute values are bounded through Bernstein coefficients, whose mean is
  the integral; the quadratic term keeps the sum over `m` inside the absolute value.
* `twindex_ref`: the same identity, but entry by entry. If `B ≥ sup|I − V W|` entrywise,
  `c = |V| M`, and `g = c + B g` has a positive solution `g`, then `B g < g`, the powers of `B`
  tend to zero and `|e| ≤ c + B c + B² c + … ≤ g`. It is enough that `g_m < r_m`. Integrals are
  bounded by sums of enclosures on subintervals, the quadratic term by interval arithmetic
  without the frame inside the absolute value.

A witness with a frame is VALID if in addition every datum is met with `Σ_m |h_m| r_m` added to
the misfit, exactly as for an envelope. Frames are implemented for single parameters (witnesses
and pairs), not for boxes of parameters, and for polynomial right-hand sides; a rational model is
used in its polynomial (lifted) form.

Following the error in moving coordinates is classical in validated integration (Lohner's QR
method, preconditioned Taylor models). The point here is only that the frame is *stored* and that
the test above is a finite, exact computation that needs no integrator.

### 7.8 Affine weights, and how many boxes a proof needs near the best fit

Let the box be `θ = c + r∘x`, `x ∈ [−1, 1]^P`, with an envelope candidate `p^θ` whose terms have
order at most `Q ≥ 1` in `x`. Put `|x| = max_j |x_j|`. A *graded* envelope stores two families of
polynomials, `e_m(t)` and `g_m(t)`, and stands for the error bound `e_m + g_m |x|^(Q+1)`. The
candidate also stores a weight `w_i ≠ 0` and slopes `m_i ∈ ℚ^P` for each datum `i` it uses, and
numbers `ρ_1, …, ρ_P ≥ 0`.

**Theorem 17 (graded envelopes and affine weights).** Let `F = N/D` be polynomial or rational and
suppose, on every segment up to the last datum used:

1. condition 1 of Theorem 14 holds for `e` with the terms of order at most `Q` in `x` of the
   initial error and with the jumps; `g_m(0)` is at least the sum of the absolute values of the
   coefficients of the terms of higher order of the initial error, and `g_m` does not decrease
   across a break;
2. condition 2 of Theorem 14 holds on the tube of radius `e + g` for `e`, with only the terms of
   order at most `Q` in `x` of the defect `G_m(p^θ) = Σ_a G_{m,a}(t) x^a`, and also for `g`, with
   `Σ_{|a|>Q} |G_{m,a}(t)|` in place of `|G_m(p^θ)|`. (A bound on the value of the sum of these terms
   would not do: terms of different order may cancel at `|x| = 1` and not inside.)

Then `|u_m − p_m^θ| ≤ e_m + g_m |x|^(Q+1)` for every `θ` in the box. For a datum `i` let
`R_i(x) = h_i·p^θ(t_i) − y_i` (plus the constant term of the observable, if any), `σ_i = sign w_i`, `E_i = Σ_m |h_im| e_m(t_i)` and
`Γ_i = Σ_m |h_im| g_m(t_i)`. If `|w_i| ≥ Σ_j |m_ij|` for every `i` used and

`Σ_i (w_i + m_i·x) (R_i(x) − σ_i (b_i + E_i)) − Σ_i (|w_i| + Σ_j |m_ij|) Γ_i Σ_l x_l² > 0`

for all `x ∈ [−1, 1]^P`, then no `θ` in the box meets all the data.

*Proof.* First, `e, g ≥ 0`. This holds at the start. Let `t*` be the last time up to which it
holds, and let a component of `g` (or `e`) vanish there. Up to `t*` the tube is nonempty, so
condition 2 applies, and its right-hand side at that component is at least zero. So the
derivative is positive (after the change of sign that makes `D_m > 0`) and the component stays
nonnegative beyond `t*`; at a break it does not fall below zero either. Now fix `θ`, that is `x`, and
put `ν = |x|^(Q+1) ∈ [0, 1]` and `B = e + ν g`. The tube of radius `B` lies in that of radius
`e + g`. Every monomial of order above `Q` is at most `ν` in absolute value. The condition for `e` plus
`ν` times the condition for `g` is therefore condition 2 of Theorem 14 for `B`, and condition 1
holds in the same way. Theorem 14 gives the first claim.

If `θ` met datum `i`, then `σ_i R_i(x) ≤ b_i + E_i + Γ_i ν`. The factor `w_i + m_i·x` has the sign
`σ_i` or is zero, and is at most `|w_i| + Σ_j |m_ij|` in absolute value, so
`(w_i + m_i·x)(R_i − σ_i (b_i + E_i)) ≤ (|w_i| + Σ_j |m_ij|) Γ_i ν`, and
`ν ≤ |x|² ≤ Σ_l x_l²` since `Q ≥ 1`. Summing over `i` contradicts the inequality. ∎

*Checking.* The first sum is a polynomial in `x`. Subtract `Σ_l ρ_l (1 − x_l²) ≥ 0`. Bound each
monomial of order three or more by `|c x^a| ≤ ½|c| (x_i² + x_j²)` for two of its factors `x_i`, `x_j`,
or drop it if `c > 0` and all its powers are even. A quadratic form in `(1, x)` is left, and it is
enough that its matrix is positive definite. `twindex.quadratic` tests this by exact
elimination, `twindex_ref` by the leading principal minors. No optimisation is trusted.

**How many boxes?** Let `u_θ` exist on `[0, max t_i]` with all `D_m ≠ 0` for every `θ ∈ Θ`, let
`M(θ) = max_i |h_i·u_θ(t_i) − y_i| / b_i`, and let `b* = min_Θ M > 0` be the *best possible
fit*. At the level `λ = b* − s`, that is with bounds `λ b_i`, no parameter fits, and a paving has to
prove it. Call a minimiser `θ*` *regular* if it is interior to `Θ` and there are sides
`f_i(θ) = σ_i (h_i·u_θ(t_i) − y_i)/b_i`, `i ∈ J`, with `f_i(θ*) = b*`, and `λ_i > 0`,
`Σ λ_i = 1`, such that `Σ λ_i ∇f_i(θ*) = 0` and `Σ λ_i ∇²f_i(θ*)` is positive definite on
`W = {d : d·∇f_i(θ*) = 0 for i ∈ J}`. (For `W = {0}` nothing is asked of the Hessian.)

**Theorem 18 (the number of boxes does not grow).** If all minimisers are regular, there are `N`
and `s_0 ∈ (0, b*)` such that for every `0 < s ≤ s_0` with `b* − s` rational a paving with at most `N` leaves, each passing
the test of Theorem 14 or 17, proves that no parameter fits at the level `b* − s`.

*Proof.* Regular minimisers are isolated by the inequality (∗) below, so there are finitely many.
Take one, and write `a_i = ∇f_i(θ*)`, `λ_i(θ) = λ_i (1 + L a_i·(θ − θ*))` and
`Φ_s = Σ_i λ_i(θ) (f_i − b* + s)`. Then `Φ_s(θ*) = s`, and
`∇Φ_s(θ*) = Σ λ_i a_i + s L Σ λ_i a_i = 0`. The Hessian there is
`Σ λ_i ∇²f_i + 2L Σ λ_i a_i a_iᵀ`, which is positive definite for `L` large: otherwise unit
vectors `d_L` with a nonpositive value would accumulate at some `d ∈ W` with `dᵀ(Σ λ_i ∇²f_i) d ≤ 0`.
Fix such an `L`, independent of `s`, and `κ > 0` with Hessian `⪰ 2κI`. The solution is analytic
in `θ`, so near `θ*`, uniformly in `s ≤ 1`,

(∗) `Φ_s(θ) ≥ s + (κ/2) |θ − θ*|₂²`,

and as the `λ_i(θ)` are positive with sum one near `θ*`, `M(θ) ≥ b* + (κ/2)|θ − θ*|₂²` there.

*The box around `θ*`.* Take a cube with rational centre `c`, `|c − θ*| ≤ ε`, and half-width `r`. Let
the family have order `Q = 2`, its terms being rational polynomials in `t` within `δ` in C¹ of the Taylor
coefficients of `u_θ` at `c`. The terms of order at most 2 of its defect are `O(δ)`, those of
higher order `O(r³)`, with constants independent of `r ≤ r_0`, `s`, `c`. As in the proof of
Theorem 15, rational polynomials close to `η exp(Kt)` and `C r³ exp(Kt)` in all states are then a
graded envelope that passes the test, with `K` and `C` independent of `r`, `s`, `c`, and `η` as small as we like if `δ` is
small enough. Use the weights `σ_i λ_i(θ)/b_i`, written in `x`; they satisfy
`|w_i| ≥ Σ_j |m_ij|` for `r` and `ε` small. With `ρ = 0` the form tested is, up to terms that tend to
zero with `δ` and `η` for fixed `r`, `s`, `c`,

`Φ_s(c) + r ∇Φ_s(c)·x + ½ r² xᵀ ∇²Φ_s(c) x − O(r³) Σ_l x_l²`.

Here `Φ_s(c) ≥ s`, `|r ∇Φ_s(c)| = O(rε)`, and the quadratic part is at least `(κ/2) r² |x|₂²` once
`r` and `ε` are small. Fix such an `r`. The form is positive definite if `C' r² ε² < s κ r²/2`, so
`ε = κ' √s` with a small constant `κ'` will do. Being strict, the inequalities survive the choice of small `δ`, `η` and
rational weights. So one box of half-width `r`, which does not depend on `s`, is excluded.

*The rest.* For small `s` these cubes contain the cubes `V` of half-width `r/2` around the minimisers.
On the compact set `Θ \ int V` we have `M ≥ b* + η_0` with `η_0 > 0`, so each of its points is refuted
at a rational level above `b*` by one datum and, by Theorem 15, has a neighbourhood in which every
rational box is excluded at that level, hence at the smaller level `b* − s`. Let `ℓ` be a Lebesgue number of this
cover. Take `r` below a quarter of the smallest nonzero difference between equal coordinates of two
minimisers. Cut `Θ` midway between any two consecutive distinct values of a coordinate of the
minimisers. For small `s` these cuts meet no cube, and each part holds at most one cube. Cut
each part along the faces of its cube, and the pieces outside the cubes into boxes of diameter
below `ℓ`. The number of cuts and so the number of leaves is bounded independently of `s`. ∎

**Theorem 19 (families on a larger box).** Let the family, `e` and `g` of Theorem 17 satisfy its conditions 1
and 2 on a box `B'` with normalized parameters `x ∈ [−1, 1]^P`, and let `B = {lo_l ≤ x_l ≤ hi_l}` be a part of `B'`. If the weights satisfy
`|w_i| ≥ Σ_j |m_ij|` and the inequality of Theorem 17 holds for all `x` in `B`, then no `θ ∈ B` meets all the data. It is enough that the form
left after bounding the monomials of order three or more as in Theorem 17 and subtracting `Σ_l ρ_l (x_l − lo_l)(hi_l − x_l)`, `ρ_l ≥ 0`, is positive definite. `B'` need not lie in `Θ`.

*Proof.* The bounds hold on `B' ⊇ B`, the rest of the proof of Theorem 17 concerns one `x` at a time, and the subtracted
terms are nonnegative on `B`. ∎

**Ranges.** Let `Θ` have nonempty interior (drop coordinates of zero width), all bounds `b_i` be positive, and solutions
exist on `Θ` up to the last time with all `D_m ≠ 0`, as in Theorem 15. Let `C = {θ ∈ Θ : M(θ) ≤ 1}` be nonempty and `τ = max_C θ_j`, below the upper end of `Θ` in
`θ_j`. To prove `θ_j < τ + δ` on `C`, a paving excludes `Θ_δ = {θ ∈ Θ : θ_j ≥ τ + δ}`. Call a maximiser `θ*` *regular* if there are
sides `f_i`, `i ∈ J`, with `f_i(θ*) = 1`, a set `A ∌ j` of coordinates in which `θ*` lies on a face of `Θ`, with
outward normal `n_k = ±e_k`, and `λ_i, ν_k, μ > 0` such that

`Σ_J λ_i ∇f_i(θ*) + Σ_A ν_k n_k = μ e_j`,

and `Σ λ_i ∇²f_i(θ*)` is positive definite on `W = {d : d·∇f_i(θ*) = 0 for i ∈ J, d_k = 0 for k ∈ A}`.

**Theorem 20 (bounded numbers of boxes for ranges).** If all maximisers are regular, there are `N` and `δ_0 > 0` such that for
every `0 < δ ≤ δ_0` with `τ + δ` rational a paving of `Θ_δ` with at most `N` leaves, each passing the test of
Theorem 14 or 19, proves `θ_j < τ + δ` on `C`. The same holds for the minimum. Theorem 18 also remains true for minimisers on faces of `Θ`, if
`Σ_J λ_i ∇f_i(θ*) + Σ_A ν_k n_k = 0`, `Σ_J λ_i = 1`, with this `W`. As in Theorem 15, the checker is taken without its limits on size.

*Proof.* Let `a_i = ∇f_i(θ*)`, `λ_i(θ) = λ_i (1 + L a_i·(θ − θ*))` and `Φ = Σ λ_i(θ)(f_i − 1)`. Then `Φ(θ*) = 0`,
`∇Φ(θ*) = μ e_j − Σ ν_k n_k`, and the Hessian at `θ*` is `H = Σ λ_i ∇²f_i + 2L Σ λ_i a_i a_iᵀ`. Let
`Z = {d : d_j = 0, d_k = 0 for k ∈ A}`. On `W` we have `μ d_j = Σ λ_i a_i·d + Σ ν_k n_k·d = 0`, so `W ⊂ Z`, and as in Theorem 18
`dᵀHd ≥ 2κ|d|²` on `Z` for some `κ > 0` and a fixed large `L`. Write `m` for the smallest of `μ` and the `ν_k`, and split
`x = z + y` with `z ∈ Z` and `y` in the directions `j` and `A`. Then `½ xᵀHx ≥ (κ/2)|z|² − C|y|²`.

*The box at `θ*`.* Let `B'` have half-width `r` and a rational centre `c` with `c_j = τ + δ`, `c_k = θ*_k` for `k ∈ A` and
`|c_k − θ*_k| ≤ ε` for the others (coordinates of `θ*` may be irrational), and let `B = B' ∩ Θ_δ`. In `x = (θ − c)/r`, `0 ≤ x_j ≤ 1` on `B`, and for
`k ∈ A` the inward coordinate `|x_k| = −n_k·x` runs over `[0, 1]`. Solutions exist on a neighbourhood of `Θ`, so `B'` may leave `Θ`. Take
the family of order 2 at `c`, the graded envelope and the weights as in Theorem 18. Up to terms that tend to zero with the error of the
family, the form is `Φ(c) + r ∇Φ(c)·x + ½ r² xᵀ∇²Φ(c)x − O(r³)|x|²`, where `Φ(c) ≥ μδ − O(δ² + ε²)` and
`∇Φ(c) = μ e_j − Σ ν_k n_k + O(δ + ε)`. Subtract `μ r x_j (1 − x_j)` and `ν_k r |x_k| (1 − |x_k|)`, with nearby rational multipliers as for the weights. This turns `μ r x_j` into `μ r x_j²` and `ν_k r |x_k|` into
`ν_k r x_k²`. What is left is at least

`μδ − O(δ² + ε²) − O(r(δ + ε))|x| + m r |y|² + r²((κ/2)|z|² − C|y|²) − O(r³ + r²(δ + ε))|x|²`.

For a small fixed `r`, and `δ`, `ε` small, the quadratic terms are at least `(κ/4) r² |x|²`: in the directions `y` the term `m r |y|²` wins. So the
form is positive definite if `ε² ≤ κ' δ` with a small constant `κ'` and `δ` is small. The size `r` does not depend on `δ`.

*The rest.* The same estimate for `θ ∈ Θ` with `θ_j ≥ τ` near `θ*` gives `Φ(θ) > 0` for `θ ≠ θ*`, hence `M(θ) > 1` as the `λ_i(θ)` are positive. So maximisers
are isolated and finite in number. A point of `C` with `θ_j ≥ τ` is a maximiser. So `M > 1` on `{θ ∈ Θ : θ_j ≥ τ}` without neighbourhoods of the maximisers, and by
compactness `M ≥ 1 + η_0` there. The last part of the proof of Theorem 18 applies. For a minimiser on a face the proof is the same
with `f_i(θ*) = b*`, `f_i − b* + s` for `f_i − 1`, `s` for `μδ`, `μ = 0` and `m` the smallest `ν_k`: `Φ_s(θ*) = s`, and the gradient of `Φ_s` at `θ*`
is `−(1 + sL) Σ ν_k n_k`. The weights `λ_i(θ)` need not have sum one here, but they are positive near `θ*`, so `Φ_0 > 0` still gives `M > b*`. ∎

*Why the larger box is needed.* On a box centred away from the face, the terms of order above `Q` are charged with `Γ Σ x_l²`, which stays at
`Γ = O(r^(Q+1))` at the corner nearest `θ*`, where the violation is only `μδ`. With `B' = B` the test therefore needs, in general, boxes
that shrink with `δ`; there are exceptions, such as solutions that are linear in the parameters.

**Theorem 21 (short proofs).** Fix a rational instance as in Theorem 18 or 20 with the rates used in the form `N/D`. (a) If `b* > 0` and
all minimisers are regular, then for all rational `ℓ₋ < b* < ℓ₊` at distances between `2^(−m−1)` and `2^(−m)` from `b*` and with `O(m)`
bits, a paving proves that nothing fits at the level `ℓ₋` and a witness that something fits at `ℓ₊`. (b) If the maximisers and minimisers of `θ_j` on `C` are regular,
and at one of each some direction `d` into `Θ` has `d·∇f_i < 0` for all `i` with `f_i = 1`, then a paving encloses the range with an excess
of at most `2^(−m)` at each end, and a pair has a gap that is at most `2^(−m)` too small. The number of leaves is bounded, the certificates have `O(m²)` bits, and the
rules without limits on size check them in time polynomial in `m`.

The proof is in the supplement of the article (Section S14 of `paper/jamc/ESM_1.tex`): polynomials of degree `O(m)` in time on a mesh that does not depend on `m`, and
bars `2^(−3m) U_k (1 + K h v)` and `r³ U_k (1 + K h v)`. The theorem is about the existence of short proofs, not about the time to find
them. If denominators depend on parameters alone, the programs recast the model and refuse graded envelopes; writing `1 + a` as
`1 + a (1 + u − u)` avoids this, here and in Theorems 18 and 20. `studies/short_proofs.py` replays an example up to `m = 200`.

**One example, three rates.** Let `Θ = [−1/32, 1/32]²`, `n = p + q`, `d = p − q`, and let two states start at zero
with rates `d² − 4n² + n` and `d² − 4n² − n`. Both are measured at `t = 1` with value `−1`. The misfits are
`1 + d² − 4n² ± n`, and `b* = 1`, attained only at zero, because `|n| ≤ 1/16`. At the level
`1/(1+s)`, `0 < s ≤ s_0`:

* leaves that each use a **single datum** number at least `c s^(−1/2)`, whatever bounds the solutions (the
  lower bound of the paper, with the line `n = 0` as tangent space);
* leaves with **constant weights** number at least `c log(1/s)`, whatever bounds the solutions; `O(log(1/s))` always
  suffice if the optima are regular, whatever the dimension of `W` (Proposition 11 of the article).
  Both residuals are positive, so the weights may be taken nonnegative with sum one. If a box contains
  `(a, −a)` and `(b, −b)` with `0 < 4a ≤ b`, it contains the corners `(a, −b)` and `(b, −a)`. The two
  weighted violations there, times `(1+s)`, average to `s + (1+s)((a+b)² − 4(b−a)²) ≤ s − (11/16) b²`, so one is not
  positive if `b² ≥ (16/11) s`. So no box contains two of the points `(a, −a)`, `a = 2√s·4^k ≤ 1/32`;
* with **affine weights one box** is enough for every `s > 0`: the weights `(1 ± 5n)/2` are positive with
  sum one and give the violation `1 + d² − 4n² + 5n² − 1/(1+s) = s/(1+s) + d² + n²`.

Theorem 6 of the article is about boxes parallel to the axes. In the coordinates `n`, `d` two pieces with one datum
each suffice here. For the example of `studies/short_proofs.py`, whose residuals are `1 + 2(n − d²) − 8n²` and
`1 − 2(n − 4d²) − 8n²`, no change of coordinates helps: convex pieces of any shape that use one datum each number at
least `m/14 − 1` at the bound `1 − 2^(−m)` (Proposition S5 of the supplement), and one box with affine weights is enough.

If the active data pin the optimum down to first order (the subspace `W` is zero), one datum for each piece needs only
`O(log(1/s))` axis-parallel boxes, or a bounded number of convex polytopes (Proposition 10 of the article). So the power
law appears only where some direction is left free to first order, and there constant weights already remove it
(`studies/constant_weights_growth.py`); affine weights remove the logarithm that may remain.

If boxes that hold no optimum may be dropped by a first-order test (one direction lowers every residual that can be the
largest in the box), `O(log(1/s))` boxes suffice for every dimension of `W`, provided that the multipliers are unique
(Proposition S6 of the supplement, for exact solutions; `studies/first_order_examples.py`). The power law is therefore a
property of the plain test with one datum; against first-order tests affine weights turn a logarithm into a constant.
The checkers do not implement a first-order test.

`tests/test_affine_weights.py` replays the last case at `s = 10⁻³` and `10⁻⁸` with both checkers.

**Certified best fit.** A paving at the level `lower` and a witness at the level `upper` enclose
`b*` (the minimum over the declared box). If all minimisers are regular, then by Theorems 15 and 18 more digits need sharper leaves near
the minimiser, not more of them. `twindex best-fit` searches for both certificates;
nothing in the search is trusted.

*What is known.* That multipliers depending affinely on the point make a second-order
sufficient condition into a proof on one box of fixed size is due, in substance, to Neumaier (*J.
Global Optim.* 9 (1996) 141–151), and the growth of the number of boxes near a minimiser is the
*cluster problem* of global optimisation (Du & Kearfott, *J. Global Optim.* 5 (1994) 253–265;
Wechsung, Schaber & Barton, *J. Global Optim.* 58 (2014) 429–438; Kannan & Barton, *J. Global Optim.*
69 (2017) 629–676). New here are the graded envelope, which carries this over to
solutions of differential equations known only through error bounds, and the finite exact test.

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
  & Vicino (1991); Jaulin & Walter, *Automatica* 29:1053–1064 (1993),
  doi:10.1016/0005-1098(93)90106-4; Raïssi, Ramdani & Candau, *Automatica*
  40:1771–1777 (2004), doi:10.1016/j.automatica.2004.05.006; Braems et al.,
  *Inverse Probl. Sci. Eng.* 15:895–910 (2007), doi:10.1080/17415970701191907;
  Johnson & Tucker, *Automatica* 44:2422–2426 (2008),
  doi:10.1016/j.automatica.2008.01.032; Kieffer & Walter, *Int. J. Adapt.
  Control Signal Process.* 25:191–207 (2011), doi:10.1002/acs.1194; Paulen,
  Villanueva & Chachuat, *IMA J. Math. Control Inf.* 33:563–587 (2016),
  doi:10.1093/imamci/dnu055. These compute inner and outer approximations of
  the feasible parameter set; a Twindex pair is a special case of an inner
  approximation (two proved points) and a paving is an outer one.
* Set-membership and bounded-error identifiability: Jauberthie,
  Travé-Massuyès & Verdière, *Int. J. Appl. Math. Comput. Sci.* 26:803–813
  (2016), doi:10.1515/amcs-2016-0057; Jung et al., *Ind. Eng. Chem. Res.*
  58:13675–13685 (2019), doi:10.1021/acs.iecr.8b05274; El Wajeh et al.,
  *Bull. Math. Biol.* 84:130 (2022), doi:10.1007/s11538-022-01075-7 (stochastic
  search, no guarantee of the global optimum).
* Identifiability of derived quantities and practical identifiability:
  Simpson & Maclaren, *PLoS Comput. Biol.* 19:e1011515 (2023),
  doi:10.1371/journal.pcbi.1011515 (profile likelihood); Pant, Saucedo &
  Pogudin, medRxiv (2026), doi:10.64898/2026.01.16.26344284 (structural R0).
* Polynomial recasting of elementary ODEs (the lifting of Theorem 12):
  Kerner, *J. Math. Phys.* 22 (1981); Savageau & Voit, *Math. Biosci.*
  87:83–115 (1987), doi:10.1016/0025-5564(87)90035-6; Hemery, Fages & Soliman,
  arXiv 2106.15884 (2021); Bychkov et al., arXiv 2303.10285 (quadratization).
* Checkable certificates for continuous and nonlinear problems: Gao, Kong &
  Clarke, arXiv 1409.6414 (2014) (dReal unsatisfiability proofs); Immler,
  *J. Autom. Reasoning* 61:73–111 (2018), doi:10.1007/s10817-017-9448-y
  (verified ODE solver); Qian & Platzer, arXiv 2611.25303 (2026) (Lean 4 proof
  checking of forward reachability). Twindex applies the untrusted-search,
  small-checker pattern to inverse claims; its checkers are not formally
  verified.
* Certified reduced-basis possibility regions: Sen et al., *J. Comput. Phys.*
  (2006); Nguyen, Rozza, Huynh & Patera (2011).
* Maximum-principle a posteriori analysis for semilinear problems: Nochetto,
  Schmidt, Siebert & Veeser.
* Computer-assisted proofs for PDEs: Nakao, Plum & Watanabe (2019).
* Error certification for physics-informed networks: Eiras et al., ICML 2024.
