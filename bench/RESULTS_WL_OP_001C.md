# WL-OP-001C — Reachable, Observable and Minimal Dimensions

Tests: [`tests/unit/test_operator_dimension.cpp`](../tests/unit/test_operator_dimension.cpp),
helpers in [`tests/unit/operator_probe.hpp`](../tests/unit/operator_probe.hpp),
exact certificate in [`bench/op001c_certify.py`](op001c_certify.py).
9 test cases, 85 assertions, passing at both precisions in CI.

**Headline: on this system the computational dimension does depend on the
question asked — 24 states instead of 50 — and the reduction is exact, not
approximate. But the discovery had to be done in exact arithmetic, because
floating point could not determine the rank at all.**

---

## 1. The reachable dimension obeys a closed-form law

The 1D stencil updates `i = 1 … n-2` and **pins `un[0] = un[n-1] = 0`**, so
for `n = 25` the dynamics live on 23 interior cells with Dirichlet ends — not
on a 25-cell box. Mode shapes are `sin(mπi/24)`, `m = 1…23`, with distinct
frequencies, so a kick at cell `s` cannot reach a mode having a node at `s`.
Each reached mode contributes two state dimensions:

    reachable(s) = 2 · #{ m ∈ 1..23 : 24 ∤ m·s }

| source cell | 12 | 8 | 6 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| **predicted** | 24 | 32 | 36 | 40 | 46 |
| **measured** | **24** | **32** | **36** | **40** | **46** |

Five different answers from **one operator**, differing only in where the
excitation is applied. The maximum over all interior cells is **46 = 50 − 4**,
the four missing coordinates being the two pinned cells' `u` and `u_prev`.

**I got this wrong first.** My initial prediction was 26 and 50, from an
assumed 25-cell box. Measurement said 24 and 36. The symmetry argument was
sound; the boundary model was not. The law above was then checked at three
positions it had never been fitted to (6, 4, 5) and held at all three.

## 2. Floating point cannot determine the Hankel rank here

Recorded as a measured negative, and pinned by a test so it cannot be quietly
forgotten:

| α | s | reachable | rank(1e-6) | rank(1e-9) | rank(1e-12) |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 12 | 24 | 26 | 31 | 40 |
| 0.00 | 5 | 46 | 25 | 32 | 40 |
| 0.05 | 12 | 24 | 25 | 31 | 39 |
| 0.20 | 5 | 46 | 23 | 30 | 38 |

The estimate slides with the cutoff; the separation margin never exceeds
**~1.8** at any damping tried, i.e. there is no gap to find. At `s = 5` it
reads *below* the reachable dimension and at `s = 12` *above* it — **a rank
not bounded by reachability is round-off, not structure.** The Markov
parameters come from ~100 applications of an operator with `|λ| ≈ 1`, which
seeds every unreachable direction with round-off.

Two attempts failed before this was accepted: singular values from `MᵀM`
(squaring costs half the precision of the small values) and rank-revealing
modified Gram-Schmidt (no squaring, same answer). The first version reported
a Hankel rank of exactly **20** for four systems whose reachable dimensions
were 24, 36 and 48 — **a constant answer is the signature of measuring one's
own threshold.**

## 3. Exact arithmetic settles it

Your §4 is the right instrument. `float64` values are dyadic rationals, so
the stored operator re-encodes with **no loss**: scaling by `2^53` makes it
integral, verified entry by entry. Ranks then come from `GF(p)` for four
independent primes.

| source cell | rank 𝓡 | rank 𝓞 | rank 𝓗 = 𝓞𝓡 | law | 4 primes agree |
|---|---:|---:|---:|---:|---|
| 12 | 24 | 24 | **24** | 24 | yes |
| 8 | 32 | 32 | **32** | 32 | yes |
| 6 | 36 | 36 | **36** | 36 | yes |
| 5 | 46 | 46 | **46** | 46 | yes |
| 4 | 40 | 40 | **40** | 40 | yes |

**CORRECTION (made in WL-OP-001D).** This section originally argued that
`rank over GF(p) <= rank over Q` gives a lower bound, that the Arnoldi
reachable dimension gives an upper bound, and that the two coinciding
**pinned the rank exactly**. *That was over-stated.* The upper bound came
from a **floating-point** Arnoldi breakdown, which certifies nothing over Q:
a residual of 1e-16 is not a residual of zero.

The lower-bound half stands — `rank over GF(p) <= rank over Q` is exact, and
agreement between primes is corroboration rather than proof, since only
finitely many primes can drop a rank.

The gap is closed by [`bench/op_exact_certify.py`](op_exact_certify.py),
which rebuilds the Krylov basis in exact `Fraction` arithmetic and verifies
**invariance** (`A·v` reduces to exactly zero against the basis, for every
basis vector) and **source containment** (`b` is in `V`) over Q. Those two,
with independence by construction of the echelon form, bound the dimension
from **both** sides over Q. Every dimension in the table above has since been
re-certified that way and all agree; see
[`RESULTS_WL_OP_001D.md`](RESULTS_WL_OP_001D.md) section 6.

As your §4 notes, this certifies the exact rational model of the stored
coefficients, which is **not** the same mathematical object as the rounded
floating-point evolution. 001A measured the latter; this certifies the former.

## 4. The hard source — §4's warning, taken and then measured

Both wavecli source forms are **hard**: `inject_sources_` runs after the
stencil and sets `u_next(loc) = value`, so the source row of `A` is
**replaced**, not added to. My earlier cases modelled an additive state kick,
which is a different system. Built properly and checked against the real
stepper with a `HarmonicSource` attached:

    worst |stepper − (A_hard x + B u)| = 2.22e-16   (scale 1.96)

So `A_hard` with `B = e_src` is exactly what wavelab runs.

**Does the overwrite change the dimension? Two of my guesses were refuted.**

- *Guess 1*: hard and soft dimensions simply differ. **Wrong** — both 24 at
  the centre.
- *Guess 2*: clamping cell `s` cuts the interior into independent halves of
  `s−1` and `23−s` cells, giving `2(s−1) + 2(23−s) + 2 = 46` away from the
  centre. **Wrong** — `s = 8` measures 32, not 46.

Swept over **every** interior cell: the hard-source operator has the **same
reachable dimension** as the additive-kick one, and both follow the law of
§1. The operators are genuinely different — `A_hard ≠ A` by more than 0.1 in
the replaced row, while `A_hard` matches the stepper to 2e-16 — but that
difference does not move this invariant at any source position. A
measurement, not a theorem, and exactly why §4 is right that the two must not
be *assumed* equal.

## 5. `AV = VA_r`, and a reduction that keeps its contract

At Arnoldi breakdown the Krylov space is `A`-invariant, so `V = Q` satisfies
the reduction relation with no residual:

    worst |AV − V A_r| < 1e-12 · scale,  for k = 24 and k = 32

Reproducing the Markov parameters would only be fitting the data the basis was
built from. The contract is inputs the reduction has **never seen**:

| test | result |
|---|---|
| 200 Markov parameters, 24 of 50 states | gap < 1e-9 · magnitude |
| **600-step pseudorandom broadband excitation** | **worst gap 4.15e-12** against magnitude 19.28 |
| **negative control**: one reduced entry perturbed by 1e-8 | gap **6.82e-05** — **16 000×** worse |

The negative control is the point: without it the agreement would be
measuring nothing.

## 6. Dual certificate (§6)

For `q = cᵀx` with `(zI − A)x = b`, solving `(zI − A)ᵀw = c` gives `q = wᵀb`
with no reconstruction of `x`:

    primal cᵀx = 0.168318      dual wᵀb = 0.168318
    agreement 2.78e-17         dual residual 8.88e-16

The residual is computed and asserted, not assumed.

## 7. What is NOT established

- **Only 1D, 25 cells, uniform medium, single input and single output.** No
  2D/3D, no heterogeneous medium, no PML. Molecular runs live in all three.
- **No claim that the discovery is economical.** Extracting `A` costs 50
  stepper calls and the exact certificate costs four 50×50 `GF(p)`
  eliminations. At molecular grid sizes neither is affordable as done here;
  this says a reduction *exists and is exact*, not that finding it scales.
- **No benchmark against a conventional solver** (WL-OP-003).
- **Perturbed medium untested** — the configuration table's last row, which is
  the one that would break the symmetry the reduction rests on. That is the
  natural 001D entry point.
- **Multi-input / differential-probe rows of the table untested**, so
  "excitation isolates a symmetry sector" is shown only for one input.

## 8. Where this leaves the programme

The claim that *the requested observation determines the representation
needed to answer it* is now **demonstrated on one small system**: the same
operator needs 24 states for a centred interrogation and 46 for a generic
one, the reduction is exact to 4e-12 on unseen inputs, and the dimensions are
certified in exact arithmetic rather than read off a tolerance.

The honest caveat is §7's second bullet. Nothing here yet shows the
*discovery* is cheaper than the computation it replaces — which is, as your
closing note says, the central question.
