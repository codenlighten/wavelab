# WL-OP-001E / 001E2 — composing independently certified reduced systems

**Question.** 001C and 001D certified reductions of one system. Do certificates
*compose*? Given two subsystems whose reductions are each verified, is the
reduction of the composed system the direct sum, and is its dimension the sum
of the parts?

**Answer, in one line.** Composition preserves *validity* and destroys
*minimality*. The direct sum of two certified reductions is always a valid
certified reduction of the composition, but its dimension is the sum of the
parts only when the parts have **disjoint spectra**. Two identical subsystems
driven by one input need 46 states, not 92 — certified exactly over ℚ, not
estimated.

Test file: `tests/unit/test_operator_compose.cpp` (8 cases, 77 assertions,
passing in both the float and the double build; full suites 154/154 float and
153/153 double). Certifier: `bench/op_compose_certify.py`.

Predictions P1–P6 were frozen in the test file's header before the first run.
**P1–P5 held. P6 held in substance and was refuted in its number** — see §9,
which is the most useful thing in this document.

---

## 1. The construction, and why it is not an algebraic contrivance

The 1D stepper updates cells `1 … n-2` as

```
un[i] = (2 - a·dt)·uc[i] - (1 - a·dt)·up[i] + (c[i]·dt)² · lap[i]
```

and pins `un[0] = un[n-1] = 0`. With `alpha = 0` and `c[i] = 0` that cell
becomes `un[i] = 2·uc[i] - up[i]`, which started from zero stays **exactly**
zero forever, and which contributes nothing to either neighbour's Laplacian
because that reads `uc[i] = 0`.

So **a single zero-speed cell is an exact barrier**, not an approximate one. A
49-cell grid with `c = 0` at cell 24 contains two independent copies of the
23-interior-cell Dirichlet system of 001C, each with period 24.

This matters: both subsystems come out of the **real stepper**, probed with
unit basis vectors. The composition under test is physical, not a block matrix
the test file assembled for itself. The barrier and the right-region slowing
both *reduce* `c`, so `max_c = 1` and `dt` is identical for every operator
compared here.

A one-directional subtlety, worth recording because it looks like a defect and
is not: the barrier cell's state *does* enter its neighbours' Laplacian, while
nothing enters the barrier (`A[24][j] = 0` for every `j` but its own two).
Started from zero and driven away from the barrier, it stays zero, so the two
regions are decoupled — and `span(left)` is exactly `A`-invariant.

## 2. P1 — the barrier is exact, not small

| quantity | measured |
|---|---:|
| operator entries crossing the barrier | 4608 |
| worst crossing magnitude | **0.0 exactly** |
| barrier row, `A[24][24]` / `A[24][24+n]` | 2.0 / −1.0 exactly |
| worst other entry in the barrier row | **0.0 exactly** |
| right-region field over 400 stepper steps, impulse on the left | **bit-exactly 0** |
| peak left-region amplitude over those steps | 2.23 |

The last row is the vacuity guard: without it, "the right region is exactly
zero" would also be satisfied by a simulation in which nothing happens at all.

**Defect injection.** Adding `1e-20` to `cdt2` in the stencil — a leak twenty
orders of magnitude below any tolerance in the suite, and below the point
where the barrier's physical effect is observable at all — fails **2 cases and
4 assertions**: `worst_brow == 0.0` reports `1e-20 == 0`, the bit-exactness of
the far region fails, and the reachability law reads 94 where it should read
46. The exact-equality claims are what make a leak that small visible; a
tolerance-based test would have passed it. The source was restored and the
double suite re-verified afterwards.

## 3. P2 — each region obeys the 001C law, isolated and composed

`r(s) = 2·(24 − gcd(24, s))` on the region-local offset, measured three ways:
in the isolated 25-cell system, and in each region of the 49-cell composition.

| offset | law | isolated | composed, left | composed, right |
|---:|---:|---:|---:|---:|
| 7 | 46 | 46 | 46 | 46 |
| 5 | 46 | 46 | 46 | 46 |
| 12 | 24 | 24 | 24 | 24 |
| 8 | 32 | 32 | 32 | 32 |
| 6 | 36 | 36 | 36 | 36 |

The composed system also reproduces the isolated system's `dt` exactly, so the
operators being compared differ only in the medium.

## 4. P3 — THE CENTRAL RESULT: shared spectra do not add

Two **identical** regions, one input driving cell 7 of the left region and cell
5 of the right (absolute cells 7 and 29).

| | dimension |
|---|---:|
| left region driven alone | 46 |
| right region driven alone | 46 |
| sum of the parts | 92 |
| **both driven from one input** | **46** |

Not 92. The two blocks are the same matrix, so they share a spectrum, and a
single input cannot excite two independent directions per eigenvalue: the
reachable space contains one direction for each *distinct* eigenvalue present,
and the union of the two regions' excited mode sets is 23 modes — 46 stacked
dimensions — not their sum.

The input does reach both regions: the peak right-region amplitude over 200
steps is 2.13. Without that control the collapse would be consistent with the
right region never having been excited at all.

**Certified exactly over ℚ**: `wl_op_cmp_shared.hex`, dimension 46, invariance
and source containment both verified, three mod-p cross-checks agreeing. This
is not a floating-point dimension.

## 5. P4 — separating the spectra restores addition

Slow the right region to `c = 0.5`. The parts are unchanged in dimension; the
spectra no longer coincide.

| | dimension |
|---|---:|
| left region alone | 46 |
| right region alone | 46 |
| **both driven from one input** | **92** |

92 is also the entire live dimension of the grid: 46 live cells, stacked. So
dimensions *do* add — when the parts share no eigenvalue. P3 and P4 differ in
nothing but the right region's wave speed.

## 6. P5 — composition preserves validity

`V_L` and `V_R` were each certified on their **own** 25-cell system, with no
knowledge of the other and none of the composition. Each is invariant for its
own operator to `< 1e-12 · scale`. They were then embedded into the 98-state
composed space as a direct sum.

The two embeddings overlap only at the barrier cell, where both are exactly
zero — barrier leakage in the embedded basis **0.0 exactly**, worst Gram
deviation from orthonormality 6.66e-16 — so the direct sum really is an
orthonormal basis of a 92-dimensional subspace.

| composed system | escape from span(V) | left-probe error | right-probe error |
|---|---:|---:|---:|
| identical regions (`c_right = 1`) | 1.01e-15 / 2.09 | 7.09e-13 / 21.6 | 2.46e-12 / 19.2 |
| separated spectra (`c_right = 0.5`) | 9.97e-16 / 2.22 | 7.09e-13 / 21.6 | 8.82e-12 / 21.1 |

Errors are worst-case over a 400-step pseudorandom excitation the basis never
saw, against the signal magnitude at the probe. The direct sum of two
independently certified reductions is a valid certified reduction of the
composition, in both regimes.

## 7. Validity without minimality — the cost of composing

For the identical-region case both of the following are valid certified
reductions of the *same* system under the *same* input:

| certificate | dimension | escape | worst output error |
|---|---:|---:|---:|
| direct sum `V_L ⊕ V_R`, composed from the parts | 92 | 1.01e-15 / 2.09 | 2.46e-12 / 19.2 |
| rediscovered on the composed system | **46** | 2.28e-13 / 2.06 | 7.86e-12 / 21.6 |

The composed certificate is **twice the size** for the same accuracy. The
excess is exactly the shared spectrum. This is the practical content of 001E:
composing certificates is sound and cheap, but it does not find the minimal
realization, and the gap is not a rounding effect — it is a factor of two.

## 8. 001E2 — a leaky barrier

Barrier speed `c = δ` instead of 0. The coupling enters the stencil through
`(c·dt)²`, so the prediction frozen beforehand was that the error of the
decoupled 46-state model grows as **δ², not δ**.

| δ | **exact dim** | effective dim | decoupled-model rel. error | err / δ² |
|---:|---:|---:|---:|---:|
| 0 | **46** | 46 | 1.27687e-13 | — (exact barrier) |
| 1e-12 | **84** | 46 | 1.27687e-13 | at the floor |
| 1e-10 | not certified | 46 | 1.27687e-13 | at the floor |
| 1e-8 | not certified | 46 | 1.34655e-13 | at the floor |
| 1e-6 | not certified | 46 | 1.43313e-10 | 143.3 |
| 1e-4 | **84** | 94 | 1.43439e-06 | 143.4 |
| 1e-2 | not certified | 94 | 1.40992e-02 | 141.0 |
| 1e-1 | **84** | 84 | 5.10413e-01 | 51.0 (saturated) |

**The 001D phenomenon reproduces in the composed setting, and more sharply.**
At δ = 1e-12 the exact reachable dimension is already **84** while the
floating-point dimension is 46 and the 46-state decoupled model's error is
*bit-identical to the exact-barrier case*. Exact structural complexity jumps
the instant the barrier leaks at all; effective computational complexity does
not move until δ² clears the arithmetic floor, six decades later.

**The quadratic law holds to three digits across four decades of δ²**
(1e-12 → 1e-4), with coefficient ≈ 143, and begins to break only at δ = 0.1
where the model's error is 51% and the linearisation no longer applies.

Three rows sit **at the arithmetic floor**: `δ² ≤ 1e-16` is at or below double
epsilon, so the coupled and uncoupled operators agree to the last bit of the
reduced model's output. The error at δ = 1e-12 is not merely small, it is
*1.27687e-13 — identical to the δ = 0 row*. The test asserts that identity and
requires at least three rows genuinely above the floor before judging the
quadratic law, so the claim cannot rest on rows where no leak is representable.

The floor used is the **measured** δ = 0 row, not a constant chosen to make the
rows pass. The first version of this test used an invented 1e-13 and failed,
because the floor is 1.27687e-13.

## 9. The δ = 0.1 anomaly, and the prediction it refuted

The effective dimension is **not monotone**: 94 at δ = 1e-4 and 1e-2, then 84
at δ = 0.1. At most one of those can be a property of the operator.

The exact certificates settle it, and **against the prediction frozen in this
experiment**. P6 said the dimension would jump to 94. It is **84**, at every δ
certified — 1e-12, 1e-4 and 1e-1 alike. So the 94 readings are the artefacts
and the 84 at δ = 0.1 was the correct one.

**Floating-point Arnoldi can over-state a dimension as well as under-state
it.** 001C found the under-stating failure, where a smoothly decaying Hankel
spectrum returned the tolerance instead of the rank. This is the opposite
failure: once round-off injects components outside the true invariant subspace
whose orthogonalised norm exceeds the breakdown tolerance of 1e-8, the
iteration keeps appending spurious directions — here ten of them — and reports
a *larger* dimension than the operator has. A breakdown test cannot
distinguish "the space closed" from "what is left is my own round-off", in
either direction.

P6's substance held: the exact dimension does jump abruptly at the smallest
representable leak while the effective model degrades smoothly as δ². Only its
number was wrong. No assertion in the test file was tuned afterwards — the
dimension column of the sweep is reported, not checked — and the frozen
prediction block is left verbatim, with the outcome appended beneath it.

**The mechanism that sets 84 rather than 94 is not established.** 94 = 2·47
would be the whole interior of the leaking 47-cell chain. A single-cell
perturbation at cell 24 is mirror-symmetric about the centre of that chain,
and the two driven cells (7 and 29) are not a mirror pair, so the parity
argument of 001D does not obviously apply. Whether the deficit of 2·5
dimensions is the shared-spectrum effect of §4 acting on one chain, or a
property of the perturbed medium alone, is being decided by certifying the
same operator under a **single** input; that result is not in yet and is named
in §11 as open.

## 10. Exact rational certificates

Every dimension quoted as exact below is bounded from **both** sides: at least
`r` because `r` independent vectors are exhibited in reduced row-echelon form
over ℚ, and at most `r` because `span(V)` is verified `A`-invariant — `A·v`
reduces to exactly zero for **every** basis vector, not merely for the `Aʳb`
that ended the iteration — and `b` is verified to lie in `V`.

Each float64 entry is a dyadic rational, so scaling the operator by `2^53`
makes it an integer matrix; the scaling is verified lossless entry by entry,
and multiplying by a nonzero constant changes neither the Krylov space, nor
its invariance, nor the membership of `b`. mod-p ranks are reported as an
independent lower bound only; the claim does not rest on them.

| operator | input cells | dim | invariant | b ∈ V | mod-p | exact time |
|---|---|---:|---|---|---|---:|
| `cmp_left` — exact barrier, one source | 7 | **46** | True | True | 46, 46, 46 | 24.5 s |
| `cmp_shared` — identical regions | 7, 29 | **46** | True | True | 46, 46, 46 | 110.8 s |
| `cmp_d0` — same, from the sweep | 7, 29 | **46** | True | True | 46, 46, 46 | 130.4 s |
| `cmp_d1e-12` — leak 1e-12 | 7, 29 | **84** | True | True | 84, 84, 84 | 4114.5 s |
| `cmp_d0.0001` — leak 1e-4 | 7, 29 | **84** | True | True | 84, 84, 84 | 2050.2 s |
| `cmp_d0.1` — leak 1e-1 | 7, 29 | **84** | True | True | 84, 84, 84 | 1916.6 s |
| `cmp_split` — separated spectra | 7, 29 | **92** | True | True | 92, 92, 92 | **34.4 s** (see below) |

Every certified row carries both bounds and three agreeing mod-p cross-checks.

**The cost is the hard news.** Dimension 46 costs 25–130 s; dimension 84 costs
**1917–4115 s** — a factor of 20 to 40 for a dimension not quite twice as
large. The integer scaling exponent matters as much as the dimension: the
δ = 1e-12 operator needs `2^133` where δ = 0.1 needs `2^58`, and it is the
slowest of the three despite having the same dimension. 001D measured 15× for
under twice the dimension; at this size it is worse.

**UPDATE (WL-OP-001G): `cmp_split` is now certified at 92.** When this was
written the 3-hour budget had expired inside that case and the 92 rested on
floating-point Arnoldi alone. WL-OP-001G established that the stacked reachable
space factors as two copies of a spatial Krylov space, which bounds the temporal
dimension above at twice the spatial one from block equalities verified over ℚ,
while a mod-p rank of the temporal Krylov matrix bounds it below. The two bounds
meet at 92, pinning it exactly in **34.4 s** — against a 3-hour budget that was
not enough for the direct route. The same scheme re-certifies the 46 in 2.1 s
and the 84 in 5.3 s. See `bench/op_pin_temporal.py` and
`RESULTS_WL_OP_001G.md` §4.

The costs in the table above are the DIRECT temporal certificates, kept as
measured. They are what the factorization replaced.

## 11. What this does not show

- **Observable dimension is untouched.** Everything here is reachability. The
  review's §2 caveat from 001D still stands: feedback invariance does not
  transfer to observability, and nor does any of this.
- **Two subsystems, not many.** Nothing here says what happens to the
  dimension when `k` identical blocks are composed, though the mechanism
  predicts the union of excited spectra rather than the sum for every `k`.
- **The barrier is exact by construction.** A real interface between two
  molecular regions is not a zero-speed cell, and 001E2 shows the decoupled
  model degrades as soon as the barrier leaks.
- **Minimality was not proven for the 46-state rediscovered reduction** beyond
  the reachability certificate; a minimal *realization* needs observability
  too.
- **Cost still rises steeply with the dimension certified**, which remains the
  programme's open question rather than a solved part of it. At dimension 84
  a single certificate costs over an hour, against milliseconds for the
  simulation it certifies.
- ~~**P4's dimension of 92 is not certified.**~~ **Closed by WL-OP-001G**: the
  92 is pinned exactly, in 34.4 s, by the spatial factorization plus a mod-p
  lower bound. The concern was well founded — §9's over-statement is real, and
  WL-OP-001G §5 found that it survives the factorization — which is why the
  exact certificate, not the cheaper arithmetic, is what settles it.
- ~~**Why 84 and not 94** is unexplained.~~ **Explained by WL-OP-001G** §6: the
  five inaccessible spatial modes are those with a node at both the barrier and
  the MIDPOINT of the two driven cells, since
  `sin(7mπ/48) + sin(29mπ/48) = 2 sin(18mπ/48) cos(11mπ/48)` vanishes exactly
  when `8 | m`, giving m = 8, 16, 24, 32, 40 and 47 − 5 = 42 spatial, 84
  stacked. It is a property of where the inputs are, not of the perturbation.
  The single-input run that had been launched to decide this was stopped once
  the factorization answered it more cheaply and completely.
- **Only three of the eight sweep rows are certified.** The rest carry
  floating-point dimensions, which this experiment has just shown to be
  unreliable in both directions.
