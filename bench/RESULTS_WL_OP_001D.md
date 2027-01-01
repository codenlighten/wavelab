# WL-OP-001D / 001D2 — Symmetry Breaking, and Exact vs Effective Complexity

Tests: [`tests/unit/test_operator_perturbed.cpp`](../tests/unit/test_operator_perturbed.cpp).
Exact certificates: [`bench/op_exact_certify.py`](op_exact_certify.py).
8 test cases, 91 assertions, both precisions, in CI.

**All six frozen predictions held.**

---

## The headline

**Exact structural complexity changes abruptly; effective computational
complexity evolves gradually.** At an asymmetry of **1e-12** the exact
reachable dimension has already jumped from 24 to **46** — certified over ℚ —
while floating-point Arnoldi still reports **24** and the original 24-state
model is accurate to **1.16e-12**.

Those are two different quantities, and conflating them would have produced
either of two wrong engineering conclusions: that the reduction is robust
(it is not, exactly) or that it is useless under perturbation (it is not,
effectively).

## 1. The reachable law in closed form

The review's `r(s) = 2(24 − gcd(24,s))` is **identical** to the mode count of
001C, not merely in agreement with it. `#{m ∈ 1..23 : 24 | m·s}` counts the
multiples of `24/gcd(24,s)` below 24, of which there are `gcd(24,s) − 1`, so

    2 · #{m : 24 ∤ m·s} = 2·(23 − (gcd − 1)) = 2·(24 − gcd(24,s))

Verified at **all 23 interior cells**: the gcd form, the mode count and the
measured dimension agree everywhere. The closed form is the better statement
and is now the one the tests assert.

## 2. The hard-source coincidence, explained

001C recorded as an unexplained coincidence that `A_hard` and `A` have equal
reachable dimension at all 23 positions while being different operators. The
review's explanation is correct and is now checked rather than asserted:

    A_hard = (I − B e_sᵀ) A = A + BK,   K = −e_sᵀA,   B = e_s

Zeroing row `s` **is** that expression — verified **exactly, entry by entry,
worst difference 0.0**, not to a tolerance. So the hard source is a
state-feedback transformation, and state feedback preserves the reachable
subspace, `R(A,B) = R(A+BK,B)`.

To test the theorem rather than the single case it explains, the same check
runs with a **random** feedback row `K` through the same `B`: reachable
dimension is 24 for `A`, for `A_hard`, and for `A + BK`. The empirical
coincidence was a theorem all along.

As the review notes, this says nothing about the transfer functions or the
observable dimensions being equal; those remain separate questions.

## 3. Symmetry is what the reduction rests on — with controls

| perturbation | reachable(12) | exact certificate |
|---|---:|---|
| none (uniform) | 24 | **24**, certified |
| **mirrored pair** (cells 7 and 17) | 24 | **24**, certified |
| **uniform coefficient change** (all interior cells) | 24 | **24**, certified |
| **single asymmetric** (cell 7 alone) | **46** | **46**, certified |
| **random heterogeneous** (all cells, pseudorandom) | **46** | — |

The two controls are what make this mean anything. The mirrored pair changes
the operator by more than 0.01 per entry and the uniform change likewise, yet
**neither moves the dimension at all**. Without them, the asymmetric result
would be equally consistent with "any perturbation destroys the reduction",
which is a much weaker claim. The asymmetric case differs from the mirrored
control *only* in that the mirror cell is left alone.

## 4. Exact vs effective, measured side by side

Perturbation at cell 7, swept logarithmically. "Effective" is
floating-point Arnoldi at a 1e-8 breakdown tolerance; "exact" is certified
over ℚ with an invariance certificate.

| ε | **exact dim** | effective dim | old 24-state rel. error | repaired dim | repaired error |
|---:|---:|---:|---:|---:|---:|
| 0 | **24** | 24 | ~1e-16 | 24 | — |
| 1e-12 | **46** | **24** | 1.16e-12 | 24 | — |
| 1e-10 | **46** | **24** | 1.13e-10 | 24 | — |
| 1e-8 | **46** | 46 | 1.13e-08 | 24 | — |
| 1e-6 | **46** | 46 | 1.13e-06 | 46 | 2.00e-13 |
| 1e-4 | **46** | 46 | 1.13e-04 | 46 | 2.00e-13 |
| 1e-2 | **46** | 46 | 1.13e-02 | 46 | 2.20e-13 |
| 1e-1 | **46** | 46 | 9.34e-02 | 46 | 2.95e-13 |

Three things to read off it.

**The exact dimension jumps immediately.** Every nonzero ε gives 46. There is
no small-perturbation regime in which the exact reduction survives.

**The old model degrades linearly**, relative error ≈ **1.13 · ε** across ten
orders of magnitude. Not a cliff. A 24-state model of a 50-state operator
remains accurate to 1e-6 at ε = 1e-6, long after the exact reduction is dead.

**The effective dimension is not a property of the operator.** It changes at
ε = 1e-8 because that is the breakdown tolerance, not because anything
happens to the system there. Reporting it without the tolerance would be
meaningless, and the ε = 1e-8 row — effective dimension 46 but repair still
declining to grow the basis — is the two thresholds disagreeing, which is
exactly the artefact one should expect.

## 5. Localized updates and incremental repair

For the mirrored perturbation, `A′V` stays inside `span(V)` to **< 1e-12 ·
scale**: the old representation is still invariant and needs **no repair at
all**. For the asymmetric one the escape exceeds `1e-3 · scale`, and repair
is required.

Repair grows the existing basis with escaping directions rather than
rediscovering from scratch, and restores the contract fully — relative error
**2.0e-13** at 46 states. On this system repair reaches the same dimension as
rediscovery, so the saving is in avoided work, not in a smaller result.

**Verification cost scales steeply with the dimension discovered**: certifying
dimension 24 takes **~2.9 s**, dimension 46 takes **~35–57 s**, about 15×
more for under twice the dimension. The economics of discovery, which the
review asks about, are unfavourable in exactly the regime where the answer is
least useful.

## 6. The 001C over-claim, withdrawn and replaced

WL-OP-001C combined a finite-field rank (a lower bound on the rational rank)
with a **floating-point** Arnoldi breakdown used as an upper bound, and called
the result "pinned exactly". **That was over-stated.** A floating-point
termination certifies nothing over ℚ: a residual of 1e-16 is not a residual
of zero, and agreement between primes does not supply the missing bound.

[`bench/op_exact_certify.py`](op_exact_certify.py) closes the gap. It builds
the Krylov basis with exact `Fraction` arithmetic in reduced row-echelon form
and certifies, over ℚ:

- **invariance** — `A·v` reduces to exactly zero against the basis for every
  basis vector `v`, checked directly on all of them and not only via the
  `Aʳb` argument
- **source containment** — `b ∈ V`, verified rather than assumed
- **independence** — by construction of the echelon form

Together these make `V` an `A`-invariant subspace containing the source, so
it contains the reachable subspace; independence and `b ∈ V` give the
converse. Hence `dim R(A,b) = r` **exactly, with both bounds over ℚ**. The
finite-field rank is retained only as an independent cross-check.

Every dimension quoted in this document carries that certificate. All twelve
operators certified; mod-p agrees with the rational answer in every case.

The distinction the review drew still stands and is not removed by any of
this: **the exact rational model of the stored coefficients is not the same
mathematical object as the rounded floating-point evolution.** 001A measured
the latter to 3.23e-14; this certifies the former. Both are needed.

## 7. What is NOT established

- **1D, 25 cells, single input, single output, no PML.** Unchanged from 001C.
- **No claim that discovery or repair is economical.** §5's cost figures point
  the other way at this size, and nothing here extrapolates to a molecular
  grid.
- **Only reachability.** Observable dimension and minimal realization under
  perturbation are untested; the review is explicit that feedback invariance
  does not transfer to them.
- **The random heterogeneous case has no exact certificate** — only the
  floating-point dimension. It is the one row of §3 without one.
- **The repair procedure is not proven minimal.** It restores the contract and
  reaches the rediscovery dimension here; whether it ever finds a *smaller*
  sufficient basis than rediscovery is untested, and on this system it cannot,
  since 46 is already exact.

## 8. Where this leaves the programme

The structural-computing hypothesis now has a measured form on the actual
wave operator, with its failure mode mapped as carefully as its success:

- the dimension needed depends on the question asked — **certified**, 24 vs 46
- the dependence is a symmetry property, with symmetric controls that do not
  move it — **certified**
- breaking the symmetry destroys the exact reduction **immediately**, at
  1e-12 — **certified**
- but the effective reduction survives far past that point, degrading as
  **1.13 · ε** — measured
- and the old representation can be repaired incrementally instead of
  rediscovered — measured

The open question is unchanged and is now sharper: **discovery and
verification cost more than the computation they replace** at this scale.
Nothing here suggests that reverses at larger scale; it is the thing that
must be shown.
