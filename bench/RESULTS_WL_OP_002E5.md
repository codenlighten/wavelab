# WL-OP-002E5 — why the joint-closure bound is strict, and a predictor that does not need the temporal operator

The question: `dim R ≤ 2 dim V` was tight in six of the eight configurations
of 002E2 and strict in two, both with a deficit of exactly 60. Why those two,
and is the shared 60 a mechanism or a coincidence?

**It is answered.** The deficit counts repeated eigenvalues of the *spatial*
operator restricted to the joint closure, two dimensions per repeat:

> **deficit = 2 dim V − dim R = 2 × (dim V − #distinct eigenvalues of M|_V)**

confirmed in 7 of 7 fitted configurations and, more importantly, used to
**predict dim R correctly in 9 of 9 configurations it was never fitted to**,
from spatial data alone, at about a third of the cost.

And the review's §6 question has a clean answer: the two deficits of 60 arise
from the same mechanism — both patterns leave exactly 30 repeated eigenvalues
— but **the two cancellation factors are coprime.** Same degree, no shared
root.

---

## 1. The route, and that it is exact

The review's derivation, which this confirms rather than assumes. With

    A = [[M, -N], [I, 0]],  M = 2I + K - D,  N = I - D,  B = (b, 0)

the resolvent is `(zI-A)^{-1}B = (z Q(z)^{-1}b, Q(z)^{-1}b)` with
`Q(z) = z²I - zM + N`, so `p_b = det Q / g` where `g` is what the adjugate
shares with the determinant. Restricted to `V`, `det Q_V` has degree
`2 dim V`, hence `dim R = 2 dim V - deg g_V`.

**E5.1 — the identity, not assumed.** Both operators are built by *probing*,
never from their intended form, and the identity is checked by solving both
systems at pseudo-random points of `F_p`: **verified at 36 random points, 0
singular**, across three configurations and two primes.

**E5.2 — the restricted pencil.** `A|_{V⊕V}` is built in an RREF basis of `V`,
and the invariance `MV, NV ⊆ V` is **checked, not assumed**, by rebuilding
each image from its coordinates and comparing entry for entry.

**E5.3 — the factor.** `g = charpoly(A|_{V⊕V}) / p_b`, by exact polynomial
division over `F_p`. A nonzero remainder would have refuted the whole framing;
the remainder is zero in every configuration, on three primes.

**E5.9 — against the rational certificates.** `deg p_b` reproduces every
dimension 002E4 certified over ℚ: 102, 128, 168, 146, 234, 178, 182.

| configuration | dim V | 2 dim V | dim R | deg g |
|---|---|---|---|---|
| undamped | 51 | 102 | 102 | 0 |
| one damped cell | 64 | 128 | 128 | 0 |
| two separated | 84 | 168 | 168 | 0 |
| cluster of 5 | 103 | 206 | **146** | **60** |
| sparse of 8 | 117 | 234 | 234 | 0 |
| strip of 11 | 89 | 178 | 178 | 0 |
| boundary ring | 121 | 242 | **182** | **60** |

---

## 2. The mechanism

In the undamped case `V` is a single-vector Krylov space of `K`, so `M|_V`
*cannot* have a repeated eigenvalue, and the bound is tight automatically.
Damping makes `V` the closure under both `K` and `D`, which is larger, and
`M|_V` can then carry repeats. Each repeat costs the Krylov sequence two
dimensions, because the pair `(A|_{V⊕V}, b)` stops being cyclic.

| configuration | dim V | distinct eigenvalues of M\|_V | excess | 2 × excess | deficit |
|---|---|---|---|---|---|
| undamped | 51 | 51 | 0 | 0 | 0 |
| one damped cell | 64 | 64 | 0 | 0 | 0 |
| two separated | 84 | 84 | 0 | 0 | 0 |
| cluster of 5 | 103 | 73 | 30 | 60 | **60** |
| sparse of 8 | 117 | 117 | 0 | 0 | 0 |
| strip of 11 | 89 | 89 | 0 | 0 | 0 |
| boundary ring | 121 | 91 | 30 | 60 | **60** |

**7 of 7.** Both strict cases leave exactly 30 repeated eigenvalues, which is
why both deficits are 60.

### E5.4 — but the two factors are not the same polynomial

| prime | g₃ == g₆ | deg gcd(g₃, g₆) | palindromic |
|---|---|---|---|
| 2147483647 | no | **0** | no / no |
| 2000000011 | no | **0** | no / no |
| 1000000007 | no | **0** | no / no |

The two degree-60 factors are **coprime**: they share no root. The damping
patterns differ, so the repeated eigenvalues differ; only their *number*
coincides. The review's caution that "equality of degree alone does not imply
that the factors are identical" is exactly right, and this is the measurement
of it. One unexplained regularity: `g₃(1) == g₆(1)` in all three primes. It is
recorded, not claimed as meaningful.

---

## 3. E5.8 — the predictor, on configurations it was never fitted to

The relation above was fitted to seven configurations, so by itself it is a
description. The test is prediction: compute `dim V` and the distinct
eigenvalues of `M|_V` — **spatial quantities only, never applying the stacked
operator** — and predict `dim R`.

| unseen configuration | k | dim V | distinct | deficit | predicted | actual | spatial mulmods | temporal mulmods |
|---|---|---|---|---|---|---|---|---|
| centred 3×3 block | 9 | 115 | 85 | 60 | 170 | **170** | 1,100,402 | 3,327,444 |
| both diagonals | 21 | 113 | 83 | 60 | 166 | **166** | 1,060,686 | 3,194,462 |
| ring inset 1 | 32 | 120 | 90 | 60 | 180 | **180** | 1,197,183 | 3,558,171 |
| ring inset 2 | 24 | 115 | 85 | 60 | 170 | **170** | 1,056,129 | 3,309,977 |
| four corners | 4 | 111 | 81 | 60 | 162 | **162** | 1,081,434 | 3,221,273 |
| centred X of 9 | 9 | 114 | 84 | 60 | 168 | **168** | 1,048,424 | 3,256,915 |
| inner square of 4 | 4 | 77 | 61 | **32** | 122 | **122** | 565,779 | 1,804,794 |
| off-centre plus5 (control) | 5 | 104 | 104 | 0 | 208 | **208** | 1,304,832 | 3,970,572 |
| L shape of 7 (control) | 7 | 118 | 118 | 0 | 236 | **236** | 1,732,293 | 4,666,416 |

**9 of 9**, including the two asymmetric controls where the predictor must
*not* invent a deficit. The spatial route costs about **a third** of the
temporal route in modular multiplications.

---

## 4. The frozen hypotheses, as they came out

Frozen in `bench/WL_OP_002E5_PROTOCOL.md` before any measurement.

| | prediction | outcome |
|---|---|---|
| **G1** | the deficit takes several values; 60 is not special | **CONFIRMED** — but only after the sweep was fixed, see below |
| **G2** | the deficit is structural, not an accident of `d = 1/10` | **CONFIRMED** — unchanged at `d = 1/10, 1/3, 2/5, 3/10, 1/7` |
| **G3** | distinct per-cell values destroy the deficit | **CONFIRMED** — deficit → 0, `dim R` → the full 206 and 242 |
| **G4** | symmetry is necessary but not sufficient | **CONFIRMED** — every strict case is dihedral; the single centre cell and the entire interior are dihedral and tight |
| **G5** | `dim R` and the deficit are even throughout | **CONFIRMED** — 65 of 65 |
| **G6** | the word span is still growing when the Krylov stops | **REFUTED, and the test was ill-posed** |

### G1, and a mistake worth recording

The **first** sweep of 55 patterns found deficits of **0 and 60 and nothing
else**, and I reported that as a refutation of my own G1. It was not. That
sweep contained almost no dihedrally symmetric shapes other than rings and
centred clusters, and it was the *shape family* that was degenerate, not the
system. Adding ten more symmetric shapes gives:

**deficit histogram over 65 patterns: 0 × 48, 32 × 1, 36 × 2, 48 × 3, 60 × 11.**

Four distinct nonzero deficits. G1 is confirmed as frozen. The four-cell
square and cross at varying radius are the clearest demonstration — the same
shape and the same `k`, moved outward, gives 32, 36, 48, 60:

| pattern | k | dim V | dim R | deficit |
|---|---|---|---|---|
| square of 4 at radius 2 | 4 | 77 | 122 | **32** |
| square of 4 at radius 3 | 4 | 91 | 146 | **36** |
| square of 4 at radius 4 | 4 | 95 | 142 | **48** |
| square of 4 at radius 5 | 4 | 111 | 162 | **60** |
| cross of 4 at radius 2 | 4 | 90 | 132 | **48** |
| cross of 4 at radius 3 | 4 | 90 | 144 | **36** |
| cross of 4 at radius 4 | 4 | 92 | 136 | **48** |
| cross of 4 at radius 5 | 4 | 102 | 144 | **60** |

The deficit is not monotone in radius, and the cross at radius 3 has the same
`dim V` as at radius 2 with a different deficit. Nothing here predicts the
deficit from the geometry; the predictor computes it.

### G6, and why it was a bad test

I predicted the closure would still be growing when the Krylov sequence
stopped. Measured, the closure saturates at **word length 28** (cluster) and
**15** (ring) while the Krylov runs to step **145** and **181**. But word
length and Krylov step are not the same unit — one generator application
against one stacked application — so the comparison as frozen does not test
what I wrote. The honest statement is that the frozen test was ill-posed; the
mechanism in §2 is what explains the deficit.

---

## 5. What this does not establish

- **Why a given pattern leaves a given number of repeats is unexplained.**
  The predictor computes the repeats; it does not derive them from the
  geometry. A law of the kind 001C and 001N produced — a closed form in the
  pattern — is not here.
- **One grid, one `μ`, one source cell, one damping value** except where a
  hypothesis varied them. 3D, heterogeneous wave speed and multiple sources
  are untouched.
- **Everything is over `F_p`.** A modular computation can understate a rank
  and overstate a gcd, so `g` as computed is evidence about the rational
  factor, not proof of it. Every figure is taken on three primes and the
  dimensions are cross-checked against 002E4's rational certificates, but the
  *factor* `g` itself has not been lifted to ℤ or certified.
- **The 3× cost advantage is modular multiplications, not wall-clock**, in the
  same unit 001J and 001L used. It is not a measured end-to-end speedup, and
  the spatial route still needs the joint closure, which dominates it.
- `g₃(1) == g₆(1)` is unexplained.
- The review's §5 proposal — Wiedemann with Berlekamp–Massey to cut the
  discovery cost — is **not implemented**. Discovery remains the expensive
  step.

---

## 6. Test and suite state

New: `tests/unit/pencil_factor.hpp`, `tests/unit/test_pencil_factor.cpp`
(6 cases), `bench/gap_sweep.cpp`, `bench/WL_OP_002E5_PROTOCOL.md`.

Two defects fixed while building this: the polynomial helpers tripped
`-Werror=null-dereference` on every vector copy-assignment, which CI enforces
and which previously only appeared on CI's newer GCC — the header now takes
const references and rebuilds by `reserve`/`push_back` throughout. And a
`char const*` in a ternary inside a doctest `MESSAGE` printed a raw pointer
again, fixed with `std::string`.
