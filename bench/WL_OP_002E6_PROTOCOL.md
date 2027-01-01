# WL-OP-002E6 — Exact classification of structure-preserving perturbations

Frozen before any measurement. Every prediction below is recorded here first
and is reported as stated, whether or not it survives.

## 1. What this experiment is for

002E4 found that the realized floating-point spatial operator is
`K_realized = cdt2*L + eps*I` — a **uniform** diagonal shift — and that this
leaves every structural quantity untouched. That is one instance. It is not a
classification. 002E6 asks the general question:

> Which perturbations of the spatial operator leave the reachable subspace
> unchanged, and why?

The answer proposed here is that "preserves structure" is not one property but
a statement about **one subspace**: the unperturbed spatial Krylov space
`V = K(K, b)`, `b = e_s`. A perturbation is harmless exactly when `V` survives
as an invariant subspace containing `b`. Two sufficient mechanisms are claimed,
and they are different:

1. **Polynomial.** `K' = q(K)`. Then `K(q(K), b) ⊆ V` always, because every
   power of `q(K)` is a polynomial in `K`. Equality is *not* automatic: it
   depends on `q`.
2. **Range containment.** `K' = K + ΔK` with `ran(ΔK) ⊆ V`. Then `K' V ⊆ V`
   and `b ∈ V`, so `K(K', b) ⊆ V` — whatever `ΔK` does to the dynamics.
   Source-aligned feedback (002E3) is the special case `ran(ΔK) ⊆ span(b)`.

A third case is claimed to be genuinely destructive: a heterogeneous diagonal
perturbation, whose range is not contained in `V`.

## 2. The quantitative law under test

For `K` diagonalizable with accessible eigenvalues `λ_1, …, λ_k` (the distinct
eigenvalues whose spectral projection of `b` is nonzero), the claim is

> **Law A.**  `dim K(q(K), b) = #{ distinct values among q(λ_1), …, q(λ_k) }`

so a polynomial perturbation costs exactly the number of eigenvalue
**collisions** it creates. Affine `q(x) = a x + ε` with `a ≠ 0` is injective on
any set, so it collides nothing, which is why both the uniform shift and a
uniform rescaling are harmless — they are the same fact, not two facts.

This law makes a prediction that contradicts the obvious guess. The accessible
spectrum of the Dirichlet grid is `λ_{m,n} = -4μ(sin²(mπ/2L) + sin²(nπ/2L))`,
which is **one-signed** (strictly negative). Squaring is injective on a
one-signed set. So `q(x) = x²` should *preserve* the dimension even though it is
not affine, while a shifted square `q(x) = x² + cx` with `c = -(λ_i + λ_j)`
should drop it by exactly one, because that `c` forces exactly one collision.

## 3. The quantity measured

Everything is exact over `F_p`. Subspaces are compared by their **reduced row
echelon canonical form**, not by dimension: two spaces of equal dimension are
reported as different spaces when their canonical forms differ. Dimension
equality and subspace equality are reported separately throughout, because
they are not the same claim.

Primes are split primes `p ≡ 1 (mod 2L)` so that the mode arithmetic of §2 has
a genuine root of unity in `F_p`.

## 4. Tests

| id | test |
|----|------|
| S1 | Uniform shift `K + εI`, several ε including the realized one: `V` and `R` canonical forms identical |
| S2 | Uniform scaling `aK`, `a ≠ 0`: `V` canonical form identical. Control: `a = 0` must collapse |
| S3 | Law A over a battery of polynomials `q`, dimension against the predicted collision count |
| S4 | Source-aligned feedback `A → A + BF` for arbitrary `F`: `R` canonical form identical |
| S5 | Range containment: `ΔK` built from actual basis vectors of `V`, check `K(K',b) ⊆ V` and `dim R' ≤ 2 dim V` |
| S6 | Counterexample: heterogeneous diagonal `ΔK`, containment must fail |
| S7 | Similarity `K → SKS⁻¹`, `b → Sb`: dimension preserved, canonical form changed |
| S8 | Prediction on configurations not used to develop the law |
| S9 | Two independent primes agree on every classification above |

## 5. Frozen predictions

* **P1.** Uniform shift and nonzero uniform scaling preserve the reachable
  subspace exactly — identical canonical forms, not merely identical
  dimensions — in every configuration and on both primes.
* **P2.** `q(x) = x²` preserves `dim V` on this grid, despite not being affine,
  because the accessible spectrum is one-signed.
* **P3.** `q(x) = x² + cx` with `c = -(λ_1 + λ_2)` for two accessible
  eigenvalues drops `dim V` by **exactly 1**.
* **P4.** Law A holds with equality for every polynomial tested.
* **P5.** Every perturbation with `ran(ΔK) ⊆ V` keeps `K(K', b) ⊆ V`, and
  `dim R' ≤ 2 dim V`.
* **P6.** A heterogeneous diagonal perturbation breaks containment, and
  `dim K(K', b) > dim V`.
* **P7.** Similarity preserves the dimension but changes the canonical form —
  so "structure-preserving" splits into two inequivalent properties, and any
  certificate must say which one it certifies.

## 6. What this experiment will not establish

* Nothing here is a floating-point statement. The classification is over `F_p`
  for perturbations given exactly. It says which *exact* perturbations are
  harmless; it does not certify any particular rounded operator beyond the one
  002E4 already handled.
* Law A assumes `K` is diagonalizable with the stated accessible spectrum.
  Repeated eigenvalues with nontrivial Jordan structure are out of scope.
* Range containment is a **sufficient** condition. A perturbation failing it
  may still be harmless; no claim is made that the condition is necessary.
* The damped operator is tested only where stated. `D` nonzero changes the
  spatial object, and the `dim R = 2 dim V` identity is not available there
  (002E5 measured the deficit).
* No performance claim of any kind. This experiment measures dimensions and
  subspaces, not time.
