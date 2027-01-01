# WL-OP-002E5 — protocol, frozen before measurement

**Question.** The joint-closure bound `dim R ≤ 2 dim V` is tight in six of the
eight configurations measured in 002E2 and strict in two. Why those two, and
is the fact that both deficits equal 60 a shared mechanism or a coincidence?

The measured starting point (13×13 grid, 242 ambient, source (4,3),
`μ = 2/25`, damping `1/10`), all exact over F_p and agreeing on four primes:

| pattern | k | dim V | dim R | 2 dim V | deficit |
|---|---|---|---|---|---|
| undamped | 0 | 51 | 102 | 102 | 0 |
| source cell only | 1 | 51 | 102 | 102 | 0 |
| E1 one cell | 1 | 64 | 128 | 128 | 0 |
| E2 two separated | 2 | 84 | 168 | 168 | 0 |
| E3 cluster of 5 | 5 | 103 | **146** | 206 | **60** |
| E4 sparse | 8 | 117 | 234 | 234 | 0 |
| E5 strip of 11 | 11 | 89 | 178 | 178 | 0 |
| E6 boundary ring | 40 | 121 | **182** | 242 | **60** |

## Why a deficit is possible at all

`A(v,w) = (Mv − (I−D)w, v)` with `M = 2I + K − D`. Both `M` and `I−D`
preserve `V`, so `R ⊆ V ⊕ V` and `dim R ≤ 2 dim V`. `dim R` is the degree of
the monic input-dependent minimal polynomial of `A` at `b` — exactly the
object 002E4 certifies. The bound is therefore strict precisely when
`(A|_{V⊕V}, b)` is **not cyclic**: when the quadratic pencil restricted to `V`
has repeated roots, so distinct spatial directions share a temporal pole.

That is the same mechanism as the undamped collapse: there `dim V` is already
the number of **distinct eigenvalues** (51), not the number of accessible
modes (72), so the bound is tight. A deficit means a *second* collapse,
inside `V ⊕ V`, that `V` alone does not see.

## Frozen hypotheses

Stated with their predictions before any of the sweep below is run. Each is
recorded as pass or refuted, whichever way it comes out.

**G1 — the deficit takes many values; 60 is not special.**
Sweep at least 40 damping patterns of varied size, shape and placement and
record `deficit = 2 dim V − dim R` exactly, on at least two primes.
*Prediction: several distinct nonzero deficits appear.* If only 0 and 60
appear, that is a real and surprising finding and must be reported as one.

**G2 — the deficit is structural, not an arithmetic accident of `d = 1/10`.**
Recompute E3 and E6 with `d ∈ {1/3, 1/7, 2/5, 3/10}`.
*Prediction: the deficit is unchanged.* This is a genuine risk: if it moves,
the deficit is a property of the particular damping value and not of the
geometry, and the whole framing above is wrong.

**G3 — distinct per-cell damping values destroy the deficit.**
Give each damped cell its own value on E3 and E6, as H4 did for E5.
*Prediction: the deficit falls, to 0 where the values are generic enough*,
because distinct values break the degeneracy that makes the pencil
non-cyclic.

**G4 — symmetry of the damped set is necessary but not sufficient.**
E1 (the single centre cell) is invariant under the full dihedral symmetry of
the 11×11 interior and is tight; E3 and E6 are invariant and are strict.
*Prediction: among dihedrally symmetric patterns both tight and strict cases
occur, so symmetry alone predicts nothing.*

**G5 — `dim R` and the deficit are both even throughout.**
*Prediction: even in every swept case.* Observed in every configuration so
far and still unproven.

**G6 — the closure keeps growing after the dynamics stops.**
For a strict case, find the step at which the Krylov sequence of `A` from `b`
stops producing new directions and compare it with the dimension of the span
of words of length ≤ t in `{K, D}` applied to `e_s`.
*Prediction: the word span is still growing at that step* — forming an
operator word algebraically is not the same as the dynamics generating its
direction.

## What this experiment will not do

- It will not prove a general law. Every figure is one grid, one `μ`, one
  source cell unless the hypothesis says otherwise.
- It will not establish that the deficit is predictable from the pattern
  without computing `dim R`. If a predictor appears, it is a correlation on
  this sweep until tested on configurations chosen afterwards.
- Modular ranks are lower bounds on rational ranks. Agreement across primes
  is evidence, not certification; any headline figure that matters gets an
  annihilating-polynomial certificate via 002E4's machinery.
