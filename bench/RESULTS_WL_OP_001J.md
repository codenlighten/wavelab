# WL-OP-001J — the economics of structural reduction

`tests/unit/test_operator_economics.cpp` (12 cases, 69 assertions) and
`bench/op_economics.cpp` (the sweep). Both precisions, both green.

Nine predictions were frozen in the test header before the first run and are
left there verbatim. **Four were wrong**, two of them in this experiment's
favour. The header carries the outcome beneath them.

---

## 1. The unit of account was wrong before this experiment

Every earlier experiment in this series counted **operator applications**. That
is hardware-independent, and it is not honest: it prices one application of the
98×98 stacked operator identically whether that operator is the original sparse
stencil or the dense reduced matrix that replaced it. 001I's headline — repair
reaching dimension 94 in 92 applications against rediscovery's 94 — was
measured in a currency that cannot see the difference between the two.

This experiment counts **multiply-accumulate operations**, incremented inside
the routines that do the arithmetic rather than derived from a formula. The
cost model is verified before it is used: the sparse application reproduces the
dense one bit-exactly and charges exactly `nnz(A)`, and the priced discovery
spans the reference basis to 1.33e-15.

For this configuration (49 cells, bit-exact barrier, two sources, one probe,
horizon 400): `nnz(A) = 235`, which is **2.45 % dense**.

---

## 2. The seven methods, measured

| | method | setup (MACs) | per query (MACs) | relative error |
|---|---|---|---|---|
| J0 | native stencil | 0 | 94 000 | — (reference) |
| J1 | Krylov reduction, k = 46 | 661 854 | 883 200 | 2.11e-13 |
| J2 | spatially factored, k_s = 23 | 88 760 | 239 200 | 7.76e-15 |
| J3 | exact certified | J2 + 37.9 s | 239 200 | 7.76e-15 |
| J4 | incrementally repaired | 149 371 024 | — | 1.9e-12 |
| J5 | adjoint-corrected, k = 8 | 132 965 | 111 800 | 1.13e-04 |
| J6 | cached impulse response | 93 765 | 80 200 | 6.40e-15 |

J4's figure is not a typo. One full simulation is 94 800 MACs, so **repairing
this model costs 1 575 full simulations of the thing it exists to avoid
simulating**.

The dispatcher's choice, over the same campaign:

| queries × 400 steps | J0 | J1 | J2 | J6 | winner |
|---|---|---|---|---|---|
| 1 | 9.40e4 | 1.33e6 | 3.28e5 | 1.74e5 | **J0** |
| 10 | 9.40e5 | 9.28e6 | 2.48e6 | 8.96e5 | **J6** |
| 100 | 9.40e6 | 8.88e7 | 2.40e7 | 8.11e6 | **J6** |
| 1000 | 9.40e7 | 8.84e8 | 2.39e8 | 8.03e7 | **J6** |

**Of seven methods the two that win are the one that discovers no structure at
all and the one that discards the state space entirely.** Every method that
builds and maintains a reduced state space loses, and the most sophisticated of
them loses by the largest margin.

---

## 3. Reduction trades a sparse operator for a dense one (P1, held)

J0's step is 235 MACs. J1's, at the full reachable dimension 46, is **2208** —
9.40× more. `A` is 2.45 % dense; `A_r` is **99.0 %**. Galerkin projection
preserves the dimension count that 001C–001G worked to minimise and destroys
the sparsity that made the operator cheap in the first place. No horizon and no
number of queries repairs this: the break-even formula
`ceil(C_setup / (C_direct − C_reduced))` has no solution when the denominator
is negative.

This is the single most important correction to the earlier results. "46
dimensions instead of 98" sounds like a saving and is not one.

---

## 4. There is no accuracy–cost frontier (P4, refuted)

The prediction was that error falls monotonically as `k` grows, giving a curve
along which accuracy could be traded for cost. Measured:

| k | step (MACs) | error | relative |
|---|---|---|---|
| 1 | 3 | 16.9 | 1.00 |
| 8 | 80 | 1.36e+12 | 8.05e+10 |
| 16 | 288 | 2.11e+11 | 1.25e+10 |
| 24 | 624 | 1.31e+11 | 7.71e+09 |
| 32 | 1088 | 2.27e+03 | 1.34e+02 |
| 40 | 1680 | 4.10e+01 | 2.42 |
| 45 | 2115 | 8.03 | 0.474 |
| **46** | 2208 | **3.58e-12** | **2.11e-13** |

Worst over all `k`: **3.52e+34** against a signal of 16.9. Only the complete
basis is accurate at all. An Arnoldi compression of this non-normal stacked
operator puts Ritz values outside the unit circle, and over 400 steps the
reduced recursion diverges. **The cheap dimensions are not inaccurate — they
are unstable.** There is no accuracy to trade away.

The crossover dimension itself held: `k* = 14` against `sqrt(nnz(A)) = 15.3`
(P2), and at `k*` the relative error is 9.87e+12 (P3, held in the most extreme
way the measurement allows).

### What the factorization rescues

Chasing that refutation produced a result the predictions did not anticipate.
Truncating the **spatial** basis is stable where truncating the stacked basis
is not:

| | worst error over all truncations | against signal |
|---|---|---|
| stacked basis, k = 1…46 | 3.52e+34 | 2.08e+33× |
| spatial basis, k_s = 1…23 | 31.4 | 1.86× |

Thirty-three orders of magnitude apart. The 001G factorization buys **numerical
stability** as well as the 3.69× speed. It does not buy accuracy — nothing
below `k_s = 23` reaches 1e-6 — so the honest statement is that the factored
basis has a bounded frontier and the stacked basis has none at all.

---

## 5. The factorization spent on execution, not certification (P7, held)

001G spent `R(A,B) = K(K,b) ⊕ K(K,b)` on making certification 1 108× faster.
The same identity can be spent on execution: run the second-order recursion
`v_{t+1} = (2I + K_r) v_t − v_{t−1} + b_r u_t` in the spatial dimension `k_s`
and the dense product is `k_s²`, not `(2k_s)²`.

Measured ratio J1/J2: **3.69**, inside the predicted 3.0–4.0, with the factored
model *more* accurate (7.76e-15 against 2.11e-13) and its setup **7.5× cheaper**
(88 760 against 661 854 MACs), because discovery runs in half the dimension.

J2 still loses to J0. A 3.69× saving on a step that was 9.40× too expensive
leaves it 2.5× too expensive.

---

## 6. Incremental repair costs 56× rediscovery (P5, held, by 43× more than predicted)

001I compared repair against rediscovery in operator applications — 92 against
94 — and reported that repair's advantage had "largely evaporated". Priced
properly it never existed:

| | MACs | as full simulations |
|---|---|---|
| J4, error-aware repair to 1e-8 | 149 371 024 | 1 575 |
| rediscovery to the same dimension | 2 642 103 | 27.9 |
| ratio | **56.5×** | |

Two things 001I never charged. Each repair direction is orthogonalised against
a basis that is already 46 to 94 vectors wide, where rediscovery's early
directions are orthogonalised against almost nothing. And — the dominant term —
**the stopping rule re-assesses the entire horizon after every pass**, 24 times
here, each assessment forming the residual columns and propagating 400 steps.
The rule that 001I was right to prefer on accuracy grounds is the most
expensive object in this experiment.

---

## 7. The signed correction works, and better than predicted (P8)

The review's §4 observed that before Cauchy-Schwarz there is an identity, not
an inequality:

```
c^T e_T = sum_t [ (A^T)^{T-1-t} c ]^T R z_t
```

Two measured facts make this cheap. **R has exactly one nonzero column** at
every `k` tested — largest other column 1.4e-15 — because for a Krylov basis
`A q_j` lies in the span for every `j` but the last. So `R = r e_k^T` is rank
one, and the correction collapses to a **scalar** convolution of
`g_j = r^T (A^T)^j c` with the last reduced coordinate.

The prediction was that floating-point cancellation would ruin it, since the
correction must cancel a trajectory that has already diverged. **Wrong:**

| k | uncorrected | corrected | relative |
|---|---|---|---|
| 8 | 1.36e+12 | 1.92e-03 | 1.13e-04 |
| 16 | 2.11e+11 | 2.30e-03 | 1.36e-04 |
| 32 | 2.27e+03 | 2.27e-10 | 1.34e-11 |
| 40 | 4.10e+01 | 3.54e-12 | 2.09e-13 |
| 45 | 8.03 | 3.26e-12 | 1.93e-13 |

At `k = 8` the correction recovers about **fifteen orders of magnitude**, from a
divergent trajectory to 1.1e-04 relative. Cancellation costs a few digits, not
the answer. The review's §4 is right and more robust than expected.

It is still not economic here. The correction's per-query cost is the same
`T(T+1)/2` convolution as J6's, and J6 delivers an *exact* answer for it with no
basis at all. **J5 is dominated by J6** — which is a statement about this
configuration, not about the identity.

---

## 8. Discarding the state space entirely (P9, held, with a horizon limit)

J6 precomputes `H_j = c^T A^j B` and answers queries by convolution, never
reconstructing a state. Measured: exact to 1.08e-13, and **1.91e-13 on a second
excitation from the same cache**, so the reuse is real. Per query it costs
0.853 of a full simulation, breaking even against J0 at **6.8 queries**.

The limit, which must be stated: direct convolution costs `T(T+1)/2` against
J0's `T · nnz(A)`, so J6 wins only while **`T < 2·nnz(A) − 1 = 469`**. At the
horizon of 400 used here it wins by 17 %; at T = 1000 it loses by 2.1×. The
`O(T log T)` FFT variant would lift that limit and **is not measured here**.
J6's win is therefore narrow and horizon-bound, not general.

---

## 9. The reverse inclusion is now a theorem, with one qualification

The review supplied a proof that `R(A,B) ⊆ K(K,b) ⊕ K(K,b)` reverses, closing
001G's open question. Every step is machine-checked here, and the proof is
correct. One hypothesis needs qualifying.

| step | measured |
|---|---|
| `A = [[M, −I], [I, 0]]`, interior rows | deviation 0 |
| the same, boundary rows | deviation **1** |
| `A [0; −b] = [b; 0]`, i.e. `A⁻¹[b;0] = [0;−b]` | exact (0) |
| induction step `A[v;0] − [0;v] = [Mv;0]` | 1.11e-16 |
| `‖A k‖` for the two kernel directions | 0 |
| those directions' component in `W` | 0 |
| `dim R(A,B) = 2 dim K(K,b)` | 46 = 2 × 23 |

**On this discrete operator `A` is not invertible.** Pinning the Dirichlet ends
zeroes rows 0 and n−1 of the top block, so the `−I` there is absent — the
deviation from the block form is exactly 1 at those two rows and exactly 0 at
every other — and `ker A` contains the two previous-layer boundary directions.
`AW = W` therefore does not follow from invertibility.

What the argument needs is weaker and does hold: **`A` restricted to `W` is
injective**, because every vector of `W` has zero previous-layer entries at the
boundary, so `W ∩ ker A = {0}`. Measured: both kernel directions have exactly
zero component in `W`. With that qualification the identity is a theorem here
rather than an observation, and the temporal modular computation becomes
optional verification as the review proposed.

---

## 10. A performance defect, found by accident (P6, split)

P6 asked whether 001G's 37.9 s certification is worth more than 1e6 full steps.
The answer depends entirely on which "full step" is priced:

| | ns/step | 37.9 s is worth |
|---|---|---|
| wavelab's `FdtdCpuOmp<1>` | 965 892 | 39 238 steps |
| a serial application of the same 235 MACs | 1 357 | 2.79e+07 steps |

A factor of **712**. The stepper enters and leaves an OpenMP parallel region
every step, and at 49 cells that overhead is three orders of magnitude larger
than the arithmetic inside it. (The measurement is also noisy — a second run
gave 553 µs/step — which is itself characteristic of thread-team overhead
rather than computation.)

Two consequences. Any economic claim measured in *seconds* on this build is
measuring OpenMP overhead, which is why this experiment rests on MAC counts.
And wavelab should not open a parallel region per step at small grid sizes.
That is a real defect, and nothing in this series would have found it.

---

## 11. The sweep

`bench/op_economics.cpp`, sizes 25–385 cells, horizons 100–100 000, 1–1000
queries. MAC counts for J0, J1, J2 and J6 are **exact by construction** rather
than extrapolated — each method's per-step cost is a fixed measured count and
the total is that count times the horizon; J6's per-query cost is exactly
`T(T+1)/2`. Wall-clock is reported only for the native stepper, where it was
actually run.

### Per-step cost, and how the penalty scales

| n | nnz(A) | k (J1) | k_s (J2) | J0 step | J1 step | J2 step | J1/J0 | J2/J0 | J1 setup |
|---|---|---|---|---|---|---|---|---|---|
| 25 | 115 | 22 | 11 | 115 | 528 | 154 | 4.6× | 1.3× | 8.21e4 |
| 49 | 235 | 46 | 23 | 235 | 2 208 | 598 | 9.4× | 2.5× | 6.62e5 |
| 97 | 475 | 94 | 47 | 475 | 9 024 | 2 350 | 19.0× | 4.9× | 5.30e6 |
| 193 | 955 | 190 | 95 | 955 | 36 480 | 9 310 | 38.2× | 9.8× | 4.25e7 |
| 385 | 1 915 | 382 | 191 | 1 915 | 146 688 | 37 054 | 76.6× | 19.3× | 3.40e8 |

The penalty is not a constant — **it grows linearly in n**. With `k ≈ n` and
`nnz ≈ 5n`, the reduced step costs `k²` against `5n`, so the ratio is `≈ n/5`,
which is what the last column of ratios reproduces (385/5 = 77). Reduction does
not merely fail to pay here; it fails *worse* the larger the system gets, and
discovery cost grows as `n³` (8.2e4 → 3.4e8 across a 15× size range).

Both reduced models stay accurate at every size (J1 ≤ 9.7e-11 absolute, J2 ≤
6.9e-12, J6 ≤ 1.4e-12), so none of this is an accuracy artefact.

### Who wins, over the whole 5 × 4 × 4 grid

| horizon | 1 query | 10 | 100 | 1000 |
|---|---|---|---|---|
| 100 | J0 (5/5) | **J6** (5/5) | **J6** (5/5) | **J6** (5/5) |
| 1 000 | J0 (5/5) | J6 (2/5) | J6 (2/5) | J6 (2/5) |
| 10 000 | J0 (5/5) | J0 (5/5) | J0 (5/5) | J0 (5/5) |
| 100 000 | J0 (5/5) | J0 (5/5) | J0 (5/5) | J0 (5/5) |

**J1 and J2 never win a single cell of the eighty.** J0 takes every
single-query cell, because nothing amortises. J6 takes the repeated-query cells
exactly where the predicted law `T < 2·nnz(A)` holds — at T = 1 000 it wins for
n = 193 and 385 (nnz 955 and 1 915, so `2·nnz` = 1 910 and 3 830) and loses for
n = 25, 49 and 97 (`2·nnz` = 230, 470, 950). The law is confirmed across the
sweep, not fitted to it.

### The spatial frontier, by size

| n | k_s = 1 | 2 | 4 | 8 | 16 | 32 | full |
|---|---|---|---|---|---|---|---|
| 25 | 1.00 | 1.00 | 1.29 | 1.25 | — | — | 1.6e-14 (k_s=11) |
| 49 | 1.00 | 1.00 | 2.84 | 1.72 | 0.80 | — | 1.2e-14 (k_s=23) |
| 97 | 1.00 | 1.00 | 1.00 | 1.13 | 0.66 | 0.82 | (k_s=47) |

Relative observable error. Bounded at every truncation — the stacked basis
reaches 1e+33 on the same measure — and useless at every truncation but the
last. Stability without accuracy.

### The stepper, by size

| n | 25 | 49 | 97 | 193 | 385 |
|---|---|---|---|---|---|
| µs/step | 2 324 | 924 | 1 218 | 727 | 385 |

The per-step time **falls** as the grid grows 15×. Arithmetic cannot do that.
This is the OpenMP parallel region of §10, measured from a second direction.


---

## 12. What is not established

- **One operator family.** Everything here is the 1D wave stencil with a
  barrier. The conclusion that reduction trades sparsity for density is
  structural and should generalise to any sparse operator; the specific ratios
  are not claimed to.
- **The review's full grid is not covered.** Sizes stop at 385 cells, not 4097:
  probing the operator to extract `A` is itself O(n²) and the dense reduced
  runs are O(k²T). Damping variants (uniform, spatially varying), multiple and
  full-field observables, and the "rare / frequent" operator-change regimes are
  **not** run. J3's certification cost is imported from 001G, not re-measured.
- **Peak memory is not measured** at all, though it is one of the review's
  listed quantities, and the dense `A_r` is the obvious place it would bite.
- **FFT convolution is not implemented**, so J6's horizon limit stands as
  measured rather than as it could be.
- **The adjoint bound is not a numerical certificate.** As the review asked be
  kept explicit: the inequality is rigorous as mathematics, but its
  floating-point evaluation does not account for round-off in forming `gamma`
  or `‖R z_t‖`, for the nonzero input residual, or for initial-state error.
  Everywhere "certified" appears it means "certified by the bound as evaluated
  in double precision", which is weaker than a certificate.
- **The sweep is not covered by CI.** `WAVELAB_BUILD_BENCH` is OFF by default,
  so `bench/op_economics.cpp` is compiled only on request. It was built and run
  under both precisions locally with `-Werror`, but nothing stops it rotting.
- **J7 is a selector over four measured methods**, not an adaptive dispatcher
  that estimates costs before paying them. Deciding *without* first measuring
  is the harder problem and is untouched.

---

## 13. Reproducing

```sh
cmake -B build -DWAVELAB_DOUBLE_PRECISION=ON -DWAVELAB_BUILD_BENCH=ON
cmake --build build -j
./build/bin/wavelab_tests -tc="*001J*" -s      # 12 cases, 69 assertions
./build/bin/op_economics > bench/op_economics.csv
```
