# WL-OP-001F — incremental repair under a new interaction

**Question.** When a new interaction appears, can an existing certified
reduction be *repaired* — its basis extended until the new operator closes on
it — instead of rediscovered from nothing? And is repair cheaper?

**Answer, in one line.** Repair has two regimes and **no way of telling which
one it is in**. Below its own breakdown tolerance it silently does nothing and
reports success, leaving a model wrong by 1.8e-6 relative. Above it, repair is
both cheaper than rediscovery *and more accurate* — it lands on the dimension
certified over ℚ, where rediscovery from the input alone over-states it by ten.

Test file: `tests/unit/test_operator_repair.cpp` (8 cases, 47 assertions).
Scripts: `bench/op_basis_closure.py`.

Predictions P1–P6 were frozen in the test file's header before the first run.
**P1, P3 and P4 are refuted. P6 is refuted as written and confirmed inverted.
P2 and P5 held.** The frozen block is left verbatim with the outcome appended
beneath it; §6 explains why no assertion was fitted afterwards.

---

## 1. What repair means here

Block Arnoldi seeded with the whole old basis: apply `A` to every basis vector,
orthogonalise, append whatever survives the tolerance, repeat until nothing new
appears. That is the cheapest construction that restores invariance while
keeping the old basis, and it is what "incremental repair rather than
rediscovery" describes.

**Cost is counted, not timed.** Every application of the operator to a vector
increments a counter, for repair and rediscovery alike, so the comparison is in
one unit rather than in wall time on a shared machine.

The two starting points are 001E's: the **minimal** 46-state basis certified
over ℚ for the bit-exact barrier, and the **composed** 92-state direct sum of
two independently certified halves. The new interaction is the barrier
beginning to leak, whose exact reachable dimension 001E certified at **84**.

## 2. The failure: an interaction beneath repair's own tolerance

At δ = 1e-4:

| | |
|---|---:|
| repair, from the 46-state basis | **46 → 46**, 46 applications |
| escape repair had to judge | 4.35e-10, against its tolerance of 1e-8 |
| exact reachable dimension (001E, over ℚ) | **84** |
| retained model's output error | **3.53e-05** on a magnitude of 19.7 |
| retained model's relative error | **1.79e-06** |
| rediscovery, for comparison | 94 states, 94 applications |

Repair adds nothing and reports itself finished. The escape it would have had
to notice sits two orders of magnitude *below* the tolerance it judges by, so
there is nothing for it to see — and it does not report that there is nothing
it can see. The retained model is not invariant by any reading and is wrong at
the 1e-6 level.

The composed 92-state basis is **equally blind** under the same interaction:
92 → 92, the same 3.53e-05 error, from a basis twice the size.

This is pinned as a measured defect — the test asserts the error is *above*
1e-7 relative — so that an improvement to repair breaks the test rather than
passing silently.

## 3. The result worth having, which no prediction anticipated

At δ = 1e-2, where the leak is large enough for repair to see:

| | dimension | applications |
|---|---:|---:|
| **repair, from the 46-state basis** | **84** | 84 |
| rediscovery, from the input alone | 94 | 94 |
| exact, certified over ℚ in 001E | **84** | — |

**Repair lands on the exact dimension; rediscovery over-states it by ten.**
This is the same over-statement 001E caught: once round-off injects directions
whose orthogonalised norm clears the breakdown tolerance, Krylov iteration from
a single vector keeps appending them. Seeding with the old basis suppresses
them. Incremental repair is not merely cheaper here — it is **more accurate
than starting again**.

The repaired basis is genuinely valid: escape 1.80e-13 against a scale of 2.25,
output error 8.81e-12 against a magnitude of 20.0. And the repaired space sits
inside the rediscovered one, with residual **7.17e-31** — rediscovery
over-covers rather than mis-covers. P6 was written the other way round.

Repair from the **composed** basis under the same interaction goes 92 → 94,
above the exact 84 and above its own starting size. P2 held: repair can never
shrink what it starts from, so composition's excess survives it.

## 4. Cost

| | applications |
|---|---:|
| repair from 46 states (δ = 1e-4, no growth) | 46 |
| repair from 92 states (δ = 1e-4, no growth) | 92 |
| repair from 46 states (δ = 1e-2, grows to 84) | 84 |
| rediscovery at δ = 1e-4 or 1e-2 | 94 |
| **three-stage sequence, staying incremental** | **214** |
| **three-stage sequence, rediscovering each time** | **272** |

Repair is cheaper in every row — refuting P4, which predicted it would be
dearer because verifying invariance costs one application per basis vector. It
does cost that, but the floor is `dim(Q)` and rediscovery's cost is the *final*
dimension, which here is larger. The saving at δ = 1e-4 is bought entirely by
stopping early and getting the wrong answer, so it is not a saving; the saving
at δ = 1e-2 is real.

**Repeated repair accumulates.** Along δ = 1e-4 → 1e-2 → 1e-1 the incremental
dimension runs 46 → 46 → 84 → 84, monotone, ending on the certified 84; fresh
rediscovery reports 94, 94, 84. Repair can never give a dimension back, which
is P5 and is the structural cost of incrementality — though on this system it
never had to.

## 5. Two controls

- **No interaction, no growth.** Repairing each basis against the operator it
  was built for adds exactly zero dimensions and costs exactly one application
  per vector (46 and 92). Without this, every growth above could be an artefact
  of the repair procedure rather than of the interaction.
- **A leak below the arithmetic floor.** At δ = 1e-12 repair also adds nothing,
  and here that is correct: the retained model's error is **4.63718e-12**,
  bit-identical to the δ = 0 row measured in the same case. The floor is
  measured, not invented. Note the consequence — **δ = 1e-12 and δ = 1e-4 are
  indistinguishable to repair and completely different in consequence.**

## 6. What "certified" has meant in 001C–001F

These experiments certify the **dimension** of a reachable space exactly: the
Krylov space of an exact integer input under an exact integer matrix, with
invariance and source containment verified over ℚ. Every reduced *model* they
run, though, is a basis of float64 vectors from Gram-Schmidt, whose escape is
~1e-13 and which the tests report as invariant.

`bench/op_basis_closure.py` asks whether that float basis is an invariant
subspace **over ℚ**. On a 13-cell system, ambient dimension 26:

| source | exact reachable dim | ℚ-span of the float basis | **its exact closure** |
|---:|---:|---:|---:|
| 6 | 12 | 12 | **20** |
| 5 (control) | 22 | 22 | 22 |

For source 6 the float basis spans the right dimension and **is not
`A`-invariant over ℚ at all**: closing it grows 12 → 20. Its measured escape of
5.51e-17 is invariance in floating point and nothing whatever over ℚ.

So the honest statement of what 001C–001F establish is: **the dimension is
certified exactly; the float basis is an approximation to the space of that
dimension, accurate to ~1e-13 in the only sense a float basis can be, and is
not itself a certified invariant subspace.** No amount of reorthogonalisation
would change that.

**A design defect in my own first version of this test, recorded because it is
the kind this project keeps catching.** The first export used source offset 5
only. With `gcd(12,5) = 1` every interior cell is reachable, so the reachable
space *is* the 22-dimensional interior coordinate subspace — and floating-point
arithmetic can never introduce a nonzero entry on the pinned cells, so a float
basis of it lies in it exactly. The closure returned 22, "invariant", and the
test could not have returned anything else. Source 6, with `gcd(12,6) = 6`,
gives a proper subspace that is not coordinate-aligned, and answers the
question. Both are exported, and the test asserts the pinned-cell entries are
exactly zero so the contrast is the one being claimed.

## 7. What this does not show

- **One repair strategy, not repair in general.** A tolerance-free repair — one
  that tested invariance exactly, or at a tolerance tied to the perturbation
  rather than to the arithmetic — would not have the blindness of §2. That is
  the obvious next design and it was not built here.
- **The repaired dimensions are not themselves certified.** They are measured by
  the same floating-point means that §3 shows can over-state by ten. The
  anchors are 001E's exactly certified 46 and 84, for the same operators.
- **Repair's accuracy advantage in §3 is one data point**, on one system, at one
  δ. The mechanism — seeding suppresses spurious directions — is plausible and
  consistent with 001E, and is not established.
- **No observability anywhere**, in this or any earlier 001 experiment.
- **Nothing here is about molecules.** It is about a 1D operator with a leaking
  barrier, and the interaction is a wave speed, not a chemical one.
