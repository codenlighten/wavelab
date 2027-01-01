# WL-OP-002E6 — Exact classification of structure-preserving perturbations

Protocol frozen in `bench/WL_OP_002E6_PROTOCOL.md` before any measurement.
Implementation: `tests/unit/perturb_class.hpp` (namespace `wlpb`), tests in
`tests/unit/test_perturb_class.cpp`. Everything below is exact over `F_p` on
two split primes `p ≡ 1 (mod 240)`, `2147482801` and `2147482081`, with the
eigenvalue *naming* done exactly over `Z` by the 002C2 cyclotomic reduction.

Reference configuration: undamped 13×13 grid, interior 121 cells, source at
grid `(4,3)`, `μ = 2/25`. Unseen configurations: 9×9 and 11×11 with four
different sources.

## 1. What was asked

002E4 found that the realized floating-point spatial operator is
`K_realized = cdt2·L + εI` — a uniform diagonal shift — and that this leaves
every structural quantity untouched. That was one instance, not a
classification. 002E6 asks which perturbations are harmless in general.

## 2. The answer

"Structure preserving" is not a property of the perturbation. It is a statement
about **one subspace**: the unperturbed spatial Krylov space `V = K(K, b)`. A
perturbation is harmless exactly when `V` survives as an invariant subspace
containing `b`, and there are two separate sufficient mechanisms:

| mechanism | condition | what it gives |
|---|---|---|
| polynomial | `K' = q(K)` | `K(K',b) ⊆ V` always; **equality iff `q` is injective on the accessible spectrum** |
| range containment | `ran(K'−K) ⊆ V` | `K(K',b) ⊆ V`, whatever the perturbation does to the dynamics |

Source-aligned feedback (002E3) is the special case `ran(ΔK) ⊆ span(b)` of the
second mechanism. The uniform shift of 002E4 and a uniform rescaling are the
same case of the first, because both are affine and an affine map with nonzero
leading coefficient is injective on any set. Those were not two discoveries.

## 3. Baseline

| quantity | value |
|---|---|
| accessible modes | 72 |
| distinct accessible eigenvalues over `Z` (cyclotomic) | 51 |
| distinct accessible eigenvalues over `F_p` | 51 |
| `dim V` measured | 51 |
| `dim R` measured | 102 |

The 102 reproduces the certificate of 002E2/002E4, and the `Z` and `F_p` class
counts agree, so the modular arithmetic is not merging classes that `Z` keeps
apart. The dense operators are checked against the matrix-free `apply_K` and
`apply_stacked` on random vectors, so the classification is applied to the
same operator the rest of the program measures.

## 4. Law A

> `dim K(q(K), b) = #{ distinct values among q(λ₁), …, q(λ_k) }`

Measured against the prediction for nine polynomials on both primes. Every
entry agreed:

| `q` | `dim K(q(K),b)` | predicted |
|---|---|---|
| `x` | 51 | 51 |
| `x + 7` | 51 | 51 |
| `3x` | 51 | 51 |
| `3x + 5` | 51 | 51 |
| `x²` | **51** | 51 |
| `x² + cx` | **49** | 49 |
| `x³` | 51 | 51 |
| `x² + 3x + 5` | 51 | 51 |
| `2x³ + x` | 51 | 51 |

`x²`, `x³` and `2x³ + x` are not affine and cost nothing, because the
accessible spectrum `λ_{m,n} = −4μ(sin²(mπ/2L) + sin²(nπ/2L))` is strictly
negative and those maps are injective on a one-signed set. Degree is not what
matters; injectivity on the accessible spectrum is.

## 5. The prediction that failed, and the law that replaced it

**P3 predicted that `q(x) = x² + cx` with `c = −(λ_1 + λ_2)` drops `dim V` by
exactly 1.** It drops it by **2**. The prediction assumed a generic spectrum.
The sine spectrum is additively degenerate: `λ_i + λ_j` depends only on the
multiset of `sin²` values, so one sum is generally attained by several pairs,
and each pair costs a dimension.

Counting the pairs exactly over `Z` in `Z[x]/Φ₂₄` gives the exact answer, and
the measurement matches it on both primes:

| target sum | exact pairs over `Z` | colliding pairs mod `p` | `dim V` | measured |
|---|---|---|---|---|
| first two classes | 2 | 2 (both primes) | 51 → 49 | drop 2 |
| **heaviest**, modes (8,6)+(4,6) | **25** | 25 (both primes) | 51 → **26** | drop 25 |

So a *single* quadratic perturbation can destroy half the reachable dimension,
and exactly how much it destroys is computable in integer arithmetic before the
perturbation is applied. That is a sharper statement than the one that was
frozen, and it arrived by the frozen one being wrong.

### A defect of my own, found before publication

The first version of this experiment selected "the first two eigenvalues" by
sorting their `F_p` residues. That is not a canonical order — it names a
different pair on every prime — and the two primes duly reported collision
counts of 2 and 5. That was not a discovery about modular arithmetic; it was a
selection bug. Every eigenvalue that has to be *named* is now named in
`Z[x]/Φ_Q` and only then evaluated in `F_p`, and the primes agree. Had the run
stopped at "the primes disagree, therefore `F_p` is inventing degeneracies",
this report would have contained a false finding.

## 6. The other classes

| test | result |
|---|---|
| S1 uniform shift, 4 values incl. the realized one | `V` **and** `R` canonical forms identical, both primes |
| S2 uniform scaling, 3 values; and 2 mixed affine cases | identical canonical forms, both primes |
| S2 control, scale 0 | collapses to `dim V = 1`, as it must |
| S4 source-aligned feedback, 5 random `F` | `R` canonical form identical every time |
| S5 range in `V`, 4 random rank-3 perturbations | `K(K',b) ⊆ V` every time; `dim V' = 51 ≤ 51`, `dim R' = 102 ≤ 102` |
| S6 heterogeneous diagonal | `dim V` 51 → **121**, the full interior; containment fails |
| S7 similarity `SKS⁻¹`, `b → Sb` | dimension preserved, canonical form **changed** |
| S8 four unseen configurations | see below |
| S9 two primes | agree on every classification above |

The heterogeneous diagonal is the sharpest contrast in the experiment: the same
grid, a diagonal perturbation of the same *shape* as the harmless uniform one,
and the reachable space goes from 51 to the entire 121-dimensional interior. A
uniform diagonal shift and a non-uniform one are not neighbouring cases.

S5 is worth one qualification: containment is what the theorem gives, and
containment is what was checked. In all four trials the dimension happened to
stay exactly 51 rather than dropping, but equality is not claimed — the
perturbation is free to lose dimensions inside `V`, and a different draw could.

S7 is the reason the protocol insisted on canonical forms rather than
dimensions. A similarity preserves `dim V` exactly and changes the space
completely. Any certificate has to state which of the two it certifies; the
ones in this series certify the space.

## 7. Unseen configurations

Developed on 13×13 only; these were run afterwards without adjustment.

| grid | interior | source | distinct over `Z`/`F_p` | `dim V` | `dim R` |
|---|---|---|---|---|---|
| 9×9 | 49 | (2,3) | 25 | 25 | 50 |
| 9×9 | 49 | (3,3) | 25 | 25 | 50 |
| 11×11 | 81 | (4,5) | 33 | 33 | 66 |
| 11×11 | 81 | (2,7) | 41 | 41 | 82 |

On every one of these, on both primes: `dim V` equals the distinct-eigenvalue
count, `dim R = 2 dim V`, the affine perturbation `5K + 13I` leaves the
canonical form of `V` identical, Law A predicts the dimension of `x²` and
`x³ + 2` correctly, and the heterogeneous diagonal grows the space.

## 8. Frozen predictions

| | prediction | outcome |
|---|---|---|
| P1 | affine perturbations preserve the reachable **subspace** | **confirmed**, 9 cases × 2 primes, `V` and `R` |
| P2 | `x²` preserves `dim V` despite not being affine | **confirmed** |
| P3 | `x² + cx` drops `dim V` by exactly 1 | **refuted** — drops 2; the exact `Z` count predicts 2 |
| P4 | Law A holds with equality for every `q` tested | **confirmed**, 9 polynomials × 2 primes, plus the unseen configurations |
| P5 | `ran(ΔK) ⊆ V` keeps `K(K',b) ⊆ V` and `dim R' ≤ 2 dim V` | **confirmed**, 4 trials |
| P6 | a heterogeneous diagonal breaks containment and grows `V` | **confirmed**, 51 → 121 |
| P7 | similarity preserves the dimension, not the space | **confirmed** |

Six of seven confirmed. The one failure produced the better law.

## 9. What this does not establish

* **Not a floating-point statement.** The classification is over `F_p` for
  perturbations given exactly. It says which exact perturbations are harmless.
  It does not certify any rounded operator beyond the uniform shift 002E4
  already handled, and a heterogeneous rounding is precisely the case S6 shows
  to be destructive.
* **Range containment is sufficient, not necessary.** A perturbation failing it
  may still be harmless; nothing here tests necessity.
* **Law A assumes diagonalizability** with the stated accessible spectrum.
  Nontrivial Jordan structure is out of scope, and the accessible spectrum used
  is the one 002B derived for a separable pinned grid.
* **Damping is not covered.** Every measurement here is undamped, where
  `dim R = 2 dim V` is available. Under localized damping 002E5 measured a
  deficit, and the classification of perturbations *of the damped* operator is
  a separate question.
* **One-signedness is a property of this operator**, not of wave operators in
  general. The reason `x²` is free here is that the Dirichlet spectrum is
  strictly negative; an indefinite spectrum would collide `λ` with `−λ`.
* **No performance claim.** Dimensions and subspaces only. The whole set of
  cases runs in about 4.5 s, which is a statement about the grid sizes, not
  about any method being fast.

## 10. Suite

002E6 cases alone: 8 passed, 231 assertions. Full suites after the change:
272/272 test cases, 5,015 assertions (double) and 5,018 (float), no warnings
under `-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion
-Werror`.
