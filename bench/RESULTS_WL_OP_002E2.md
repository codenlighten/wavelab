# WL-OP-002E2 — Settling P7: the exact reachable dimension under localized damping

002E's P7 predicted that one damped cell drives the reachable dimension to its
maximum while the interaction stays rank one — "maximal state complexity and
minimal interaction complexity in the same operator". It could not be settled,
because the instrument was a floating-point Arnoldi with a relative tolerance:
it returned 228 of 242 for the damped operator and **228 for the undamped one
too**, so it did not separate the two cases at all.

This experiment recomputes the same dimensions over a finite field, where
Krylov termination is an exact predicate — the space closes at the first `k`
with `A^k b` in the span of its predecessors, and "in the span" is decided by
Gaussian elimination with no threshold anywhere.

**P7 is now settled, and it is refuted.** So is the figure its annotation
quoted as the exact answer. The replacement is a stronger and opposite result.

---

## 1. Method, and what it does not cover

Exact arithmetic needs rational operator entries, so this is the one place in
these tests that builds the stencil from its closed form instead of probing
the stepper. The model is the intended one: with `h = 1`, `c = 1` and
`dt = 0.4·cfl_dt_max = 0.4/√2`,

    mu = (c·dt/h)^2 = 0.16/2 = 2/25   exactly,   K = mu·L

for the 5-point Dirichlet Laplacian `L`, and damping enters as the rational
`d_i = alpha_i·dt`. Three limitations are carried explicitly:

- **The model is not the realization.** A theorem about the intended operator
  does not certify the implemented floating-point one — 002E's P2 is the
  standing example, where an exact identity held only to half an ulp. X8
  measures the distance: the rational `K` sits **0.75 ulp** from the `K` the
  stepper actually produces and **0.125 ulp** in the damping. Everything below
  is a claim about an operator that far from the realized one. Close, and not
  identical.
- **Modular rank is a lower bound.** `rank over F_p ≤ rank over Q`, with
  equality unless `p` divides a relevant minor. That is the useful direction
  for "the space is full", and every figure was computed over four primes
  (2³¹−1, 2000000011, 1000000007, 998244353) with complete agreement.
- Not attempted: 3D, heterogeneous wave speed, more than one source, and any
  rational- (as opposed to modular-) arithmetic computation.

---

## 2. Round one: the frozen predictions, and what happened to them

| # | prediction | outcome |
|---|---|---|
| X1 | undamped dimension = 2 × accessible modes = 144 | **refuted — my figure, not the method** |
| X2 | one damped cell → full 242 | **refuted — 128** |
| X3 | uniform damping changes nothing | held, 102 |
| X4 | 242 at every damped-cell position | **refuted — 102 to 196, never 242** |
| X5 | 242 for all k = 1…40 | **refuted, and not monotone in k** |
| X6 | `dim R = 2 dim V` (001N) | **revised: an inequality, strict in 2 of 13** |
| X7 | identical over four primes | held |
| X8 | a few ulps from the realized operator | held, 0.75 and 0.125 ulp |
| X9 | the probe cannot separate the two | held, at every tolerance |

### 2.1 X1: the law I quoted was the wrong law

The accessibility law of 002B counts **modes**. The reachable dimension counts
**distinct eigenvalues** among them, because degenerate modes share a temporal
recurrence and the Krylov space carries one direction per distinct pole. The
corrected statement, checked against an independent cyclotomic computation
over `Z[x]/Φ₂₄` that shares no code with the modular Krylov:

    dim R(A,b) = 2 · #{ distinct eigenvalues among accessible modes }

| source | accessible modes | distinct eigenvalues | exact dim |
|---|---|---|---|
| (4,3) | 72 | **51** | **102** |
| (1,1) | 121 | 55 | 110 |
| (6,6) | 36 | 19 | 38 |
| (5,7) | 121 | 55 | 110 |
| (2,9) | 90 | 53 | 106 |

For the source at (4,3) the 72 accessible modes collapse to 51 distinct
eigenvalues — 34 simple, 16 pairs and one class of six — giving 102, not 144.
002C2 and 002G had already measured this collapse; it is their "classes". P7's
annotation quoted the mode count as if it were the dimension, and that has
been corrected in `test_pencil.cpp`.

### 2.2 X2 and X4: localized damping does not make the state space full

One damped cell gives **128 of 242**. Across positions the dimension ranges
from 102 to 196 and never reaches 242:

| damped cell | exact dim of 242 |
|---|---|
| (4,3) — **the source cell** | **102 (unchanged from undamped)** |
| (6,6) | 128 |
| (3,9) | 156 |
| (6,1) | 180 |
| (2,7) | 192 |
| (1,1), (11,11) | 196 |

The prediction was wrong in direction, not only in value. The argument behind
it — that no interior cell is a common node of all accessible modes, since
`m = 1` is always accessible — was sound, but answered a different question:
not being a common node makes the space *grow*, it does not make it *full*.

### 2.3 X5: the number of damped cells does not determine the dimension

| case | k | exact dim of 242 |
|---|---|---|
| E1 one cell | 1 | 128 |
| E2 two separated | 2 | 168 |
| E3 cluster of 5 | 5 | **146** |
| E4 sparse | 8 | 234 |
| E5 strip | 11 | 178 |
| E6 boundary ring | 40 | 182 |

Five damped cells give a *smaller* space than two. Which cells they are
decides the answer, not how many.

---

## 3. Round two: the structure behind the refutations

Formed after seeing the round-one numbers, and therefore tested on
configurations that played no part in forming it — a 15×15 grid, a different
source, a different prime, and damping patterns not in the sweeps above.

Since `D = Σ_c d_c e_c e_cᵀ` sends every vector into `span{e_c}`, the joint
closure ought to be the smallest `K`-invariant subspace containing `b` and
every damped cell's indicator:

    V  =  K(K, e_s) + Σ_{c damped} K(K, e_c)                      (H1)

This explains every round-one figure at once: the source-cell case adjoins
nothing because `e_s` is already in the first term; position matters because
`K(K, e_c)` is the damped cell's own modal accessibility; and `k` does not
determine the answer because overlapping cells contribute overlapping spaces.

| case | dim V | span sum | dim R | bound 2·dim V | |
|---|---|---|---|---|---|
| undamped | 51 | 51 | 102 | 102 | tight |
| source cell itself | 51 | 51 | 102 | 102 | tight |
| E1 one cell | 64 | 64 | 128 | 128 | tight |
| E2 two separated | 84 | 84 | 168 | 168 | tight |
| E3 cluster of 5 | 103 | 103 | **146** | 206 | **001N strict** |
| E4 sparse | 117 | 117 | 234 | 234 | tight |
| E5 strip of 11 | **89** | **101** | 178 | 178 | **H1 strict** |
| E6 boundary ring | 121 | 121 | **182** | 242 | **001N strict** |

**Both relations turned out to be inequalities, and each has a counterexample
here.**

### 3.1 H1 is an inclusion, and the mechanism is identifiable

E5, a straight strip of eleven cells, gives `dim V = 89` against a span sum of
101. The flaw in the argument is visible once stated: `D v` is the single
combination `Σ_c d_c v_c e_c`, **not each `e_c` separately**. Recovering the
individual indicators needs words in `K` and `D` to separate the damped cells,
and with one shared damping value a symmetric pattern can fail to separate
them — the mechanism the 001L review anticipated when it noted that distinct
damping coefficients let polynomials isolate coordinates.

That gives a sharp falsifiable prediction, frozen before it was run: giving
E5's eleven cells **distinct** damping values should close the gap with
nothing else changed. **Confirmed** — `dim V` goes from **89 to exactly 101**,
the span sum.

### 3.2 The 001N bound is strict in two cases

`dim R ≤ 2 dim V` is tight in 11 of 13 configurations and strict for E3 (146
against 206) and E6 (182 against 242). 001N gave it as an inequality and said
equality was not automatic under damping; both halves of that are now
measured. `dim R` stayed **even** in every configuration — the two temporal
layers still contribute equally — but its half is not `dim V` in general, and
**this experiment does not identify what it is.** That is the open question it
leaves behind.

### 3.3 What survives: the bound that matters

    dim R  ≤  2 dim V  ≤  2 ( dim K(K,e_s) + Σ_c dim K(K,e_c) )     (H2)

Held in every configuration, on both grids. The right-hand side grows with the
**damped cells** and never with `n`.

On the fresh 15×15 grid (338 ambient, source (7,2), a different prime):

| damping | dim R | dim V | span sum | H2 bound |
|---|---|---|---|---|
| none | 134 | 67 | 67 | 67 |
| the source cell | **134** | 67 | 67 | 134 |
| one other cell | 268 | 134 | 134 | 140 |
| two cells | 294 | 147 | 147 | 225 |
| six cells | 324 | 162 | 162 | 565 |

H1 held with equality on all five, the 001N inequality held on all five, and
H3 — damping the source cell adjoins nothing — reproduced exactly: 134 either
way. The undamped 134 matches `2 × 67` distinct eigenvalues from the
independent cyclotomic count.

---

## 4. The headline

P7 claimed maximal state complexity alongside minimal interaction complexity.
The exact computation says the opposite: **the localization that makes the
interaction rank-k also keeps the state space small.** State complexity under
localized damping is bounded by the damped cells' own modal accessibility, not
by `n`. "Full reachable dimension with a cheap interaction" is not what this
operator does — and the cell that costs the least to damp, the source cell
itself, costs exactly nothing in state dimension.

The 002E economics are unaffected: those were MAC counts for the interaction
correction, measured independently, and nothing here touches them. What
changes is the *interpretation* 002E offered for them.

---

## 5. The instrument, side by side

| tolerance | probe, undamped | probe, damped | separation |
|---|---|---|---|
| 1e-6 | 218 | 218 | 0 |
| 1e-8 | 228 | 228 | 0 |
| 1e-10 | 228 | 228 | 0 |
| 1e-12 | 230 | 230 | 0 |
| **exact** | **102** | **128** | **26** |

The probe never separates the two operators, and never comes within 100 of the
known undamped answer at any tolerance. This was the third instrument
limitation of the 002E round, after the squaring floor and the Hankel horizon.
The pattern is worth stating plainly: a numerical rank or dimension is only as
good as the scale information and resolution behind it, which is the argument
for the exact methods of 002C2, 002G and this experiment.

Cost: 941,087 modular multiplications for the undamped dimension and 1,766,780
for one damped cell, at 242 ambient dimensions. The whole file runs in about
12 seconds.

---

## 6. Open questions this leaves

1. **What is `dim R / 2` when the 001N bound is strict?** E3 and E6 are the
   two cases; both have a symmetry the others lack, but that is an
   observation, not an explanation.
2. **Is `dim R` always even?** It was in all 18 configurations measured. The
   undamped case follows from 001G's factorization, which needs uniform
   damping; under localized damping there is no proof here.
3. **Which cells lie in `K(K, e_s)`?** H3 says damping them is free. The
   source cell is one; a characterization would make it a usable dispatch rule.
4. The separation condition behind H1: shared damping values on a symmetric
   pattern fail to separate, distinct values succeed. Where exactly is the
   boundary?
5. 3D, heterogeneous wave speed, and multiple sources remain untouched.

## 7. Corrections made to earlier work

- `test_pencil.cpp` P7: the annotation claimed the exact undamped reachable
  dimension was 144. It is 102. The 144 is the accessible mode count doubled,
  which only bounds the dimension. The test now asserts the bound as a bound
  and carries the measured figure.
- P7's prediction of a full 242-dimensional reachable space is marked refuted
  in place, with the measured 128 and the structural reason.
