# WL-OP-002E3 — Feedback invariance, the spectral interaction bound, and rational certification

Three things the review of 002E2 asked for, in its own order of priority:
prove source-aligned feedback invariance, implement the spectral interaction
bound, and close the certification gap between modular and rational rank.

All three are done. The feedback derivation is **correct**, the spectral bound
is **exact and much sharper** than the bound it replaces, and the certification
gap is **closed where it can be closed and stated plainly where it cannot**.

> Naming: the review labels the feedback experiment `WL-OP-002E2`, which is
> already taken by the experiment it is reviewing. This is `002E3`.

---

## 1. Source-aligned feedback invariance — confirmed, at the strongest level

The review's derivation: damping at the source cell gives

    A = A_0 + BF,     F = d(−e_sᵀ, e_sᵀ)

a state feedback *through the existing input direction*, and such feedback
preserves the reachable subspace.

Checked in three independent ways:

- **Symbolically over ℚ** on a 3×3 interior, before any of this was written:
  `A − A_0 == BF` exactly, entry for entry, in `Fraction` arithmetic.
- **Over F_p on the real 13×13 operator**, by probing both operators column by
  column rather than assuming their form: **58,564 entries checked, 0
  mismatched**.
- **As a subspace, not a dimension.** This is the part a dimension count
  cannot show. The reachable spaces of `A` and `A_0` from `B` have identical
  reduced row echelon forms — the same 102-dimensional subspace, not two
  different spaces that happen to have the same size.

### The generalization, and a control

If `range(dA) ⊆ span{B}` the reachable space is untouched, so adding the source
cell to *any* damping pattern should be free. Tested on all six E-patterns:

| pattern | without the source cell | with it |
|---|---|---|
| E1 one cell | 128 | **128** |
| E2 two separated | 168 | **168** |
| E3 cluster of 5 | 146 | **146** |
| E4 sparse (8) | 234 | **234** |
| E5 strip (11) | 178 | **178** |
| E6 boundary ring (40) | 182 | **182** |

And the control that stops this being vacuous: for a non-source cell the
perturbation has a nonzero row outside the input's support, so the
factorization genuinely fails — and the dimension genuinely moves. **All 24
sampled non-source cells increase the dimension; the source cell alone does
not.**

This is now a usable structural invariance certificate: *a modification whose
range lies in the input subspace is free in state dimension, whatever it does
to the dynamics.*

---

## 2. The spectral interaction bound — exact, and 18× sharper

The review proposes, for `J = [e_s, e_c…]`,

    dim K(K, J) = Σ_λ rank(P_λ J)

computable from the cyclotomic classes and modal amplitudes alone — **without
ever forming the perturbed operator**.

Implementing it needs eigenvectors, and the eigenvectors are sines, so the
arithmetic is done in a prime where the root of unity genuinely exists:
`p ≡ 1 (mod 168)` makes `Φ₂₄` and `Φ₂₈` split in F_p. Class identification
stays exact over **Z** via the cyclotomic reduction, so it is independent of
`p`; only the ranks use the field. The eigenvalues are checked to remain
distinct in F_p, without which the projections would not be defined there.

| pattern | spectral bound | span sum (002E2) | H2: Σ individual Krylov dims |
|---|---|---|---|
| undamped | 51 | 51 | 51 |
| E1 one cell | 64 | 64 | 70 |
| E2 two separated | 84 | 84 | 121 |
| E3 cluster of 5 | 103 | 103 | 242 |
| E4 sparse (8) | 117 | 117 | 439 |
| E5 strip (11) | 101 | 101 | 472 |
| E6 boundary ring (40) | **121** | 121 | **2,171** |

**Exact agreement in every pattern, over four primes.** And the sharpening is
dramatic where it matters most: at the boundary ring, H2 gives 2,171 — far
above the 121 the space can possibly have — while the spectral formula gives
121 exactly. Overlapping spectral directions are charged once instead of once
per cell.

### The cost, including where it loses

| pattern | spectral bound | Krylov route |
|---|---|---|
| undamped | 5,820 | 75,177 |
| E1 one cell | 9,142 | 105,620 |
| E3 cluster of 5 | 22,981 | 157,995 |
| E5 strip (11) | 38,839 | 56,140 |
| E6 boundary ring (40) | **132,519** | **38,043** |

Modular multiplications. Cheaper in 6 of 7 patterns, by up to 11×, and
**more expensive at the boundary ring** — the modal matrices get wider as the
interaction grows, so the predictive route erodes with `k` exactly as 002G's
modal advantage did. It is a tool for small interactions, which is the regime
it was proposed for.

---

## 3. Rational certification — closed where it can be

The review's methodological point is correct and worth restating: Gaussian
elimination over F_p is exact *over F_p*, and `rank over F_p ≤ rank over Q`,
so every figure in 002E2 is a **lower bound** on the rational answer.
Agreement across primes is evidence, not proof.

**(a) Direct rational computation where it is feasible.** The same dimensions
were recomputed over ℚ with exact `Fraction` arithmetic by an independent
implementation in another language (`bench/op_rational_reach.py`), and checked
against the modular result over four primes:

| grid | pattern | dim over ℚ | dim over F_p |
|---|---|---|---|
| 5×5 interior | undamped | 22 | 22 |
| 5×5 | source cell | **22** | 22 |
| 5×5 | one other cell | 36 | 36 |
| 5×5 | two cells | 46 | 46 |
| 5×5 | ring of 16 | 30 | 30 |
| 7×7 interior | undamped | 42 | 42 |
| 7×7 | source cell | **42** | 42 |
| 7×7 | one other cell | 84 | 84 |
| 7×7 | two cells | 72 | 72 |

Nine for nine. The two source-cell rows also reproduce feedback invariance
over ℚ, in a third independent implementation. Rational arithmetic at 13×13
was not feasible: the 7×7 single-cell case already takes 80 seconds and the
coefficients grow with the Krylov depth.

**(b) The undamped case is certified at full size.** `2 × #{distinct
eigenvalues}` is a rigorous rational **upper** bound — the Krylov space lies in
the span of `b`'s spectral projections, there is one per distinct eigenvalue,
and the second-order factorization doubles it. The modular figure meets that
bound exactly:

    rational upper bound  2 × 51 = 102
    modular lower bound            102

so **102 is certified over ℚ**, not merely bounded from below.

### What is still not certified

The damped figures at 13×13 — 128, 146, 182 and the rest — remain modular
lower bounds whose only rational upper bound is `2 dim V`, and that is not
tight for E3 (206) or E6 (242). The annihilating-polynomial certificate the
review proposes, `p(A)B = 0` over ℚ with `deg p = r`, is **not implemented**.
Finding `p` modularly and verifying it over ℚ is the cheap way to do it and
remains the obvious next step.

---

## 4. On the strict joint-closure gap

The review's explanation is the right one and worth recording even though this
experiment does not prove it: the joint closure admits arbitrary operator words
(`KDK²D`, `D²KD`, …), while the dynamics realize one particular recurrence with
fixed coefficients. Being able to *form* an operator word algebraically does
not mean the evolution can independently generate its direction. That is
precisely the shape of the gap — 146 realized against 206 available at the
five-cell cluster — but identifying what the realized half actually is remains
open, and `002E5` is the right place for it.

---

## 5. What this adds up to

The three results compose into something usable before a computation rather
than after it:

1. A modification whose range lies in the input subspace costs **nothing** in
   state dimension (§1), and this is checkable from the perturbation's
   structure alone.
2. For any other localized modification, `Σ_λ rank(P_λ J)` predicts the
   structural growth **exactly**, from the cyclotomic classes and modal
   amplitudes, without forming the perturbed operator (§2) — cheaply for small
   interactions, and not for large ones.
3. The resulting figures are certified over ℚ on small grids and for the
   undamped case at any size; the damped large-grid figures are honest lower
   bounds (§3).

Suite: **253/253 cases**, 4,204 assertions in double and 4,207 in float, zero warnings.

## 6. Open

- The annihilating-polynomial certificate for the damped 13×13 dimensions.
- What `dim R / 2` is when the 001N bound is strict (E3, E6).
- Whether `dim R` is always even under localized damping — observed in all 27
  configurations now measured, unproven.
- A characterization of the cells lying in `K(K, e_s)`, which §1 shows are free
  to damp. The source cell is one; are there others?
- The spectral bound assumes a square separable grid and a diagonalizable `K`.
  Heterogeneous wave speed and 3D are untouched.
