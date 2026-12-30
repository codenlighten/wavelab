# WL-OP-001I — error-aware structural repair

Replaces incremental repair's fixed closure tolerance with a stopping condition
derived from the requested accuracy, the horizon, the input and the observable.

Implementation: [`tests/unit/test_operator_erraware.cpp`](../tests/unit/test_operator_erraware.cpp).
Nine cases, 72 assertions, both the double and the float build.

## 1. What 001F got wrong, restated precisely

001F decided whether to repair by comparing a **local** closure residual against
a fixed tolerance of `1e-8`. At a barrier leak of `1e-4` that residual is
`1.39e-09`, comfortably below the tolerance, so repair did nothing and reported
success — leaving a model whose trajectory is wrong by `1.28e-05` on a signal of
magnitude `21.7`. A small local residual is not a small accumulated error.

## 2. The recursion, and the fact that it is verified

With `V` the retained basis, `A_r = VᵀAV` and `R = AV − VA_r`, the error
`e_t = x_t − V z_t` obeys

```
e_{t+1} = A e_t + R z_t + (I − V Vᵀ) B u_t,     e_0 = 0
```

The third term is the input's own representation defect. Here it is **measured,
not assumed**: `||(I − V Vᵀ) B|| = 6.97e-32` at every leak tested, which is the
`b ∈ V` condition certified in 001C–001G showing up numerically. So it is
legitimately dropped, and

```
e_T = Σ_{t<T} A^{T−1−t} R z_t
```

The recursion is then checked against reality rather than trusted: propagating
it alongside the full and reduced runs reproduces the directly measured
difference to **6.4e-13** on a signal of `21.7`. The derivation is verified, not
merely written down.

## 3. The first bound, and why it fails

Taking norms, with Frobenius standing in for the 2-norms so that every
inequality points the safe way:

```
||e_T|| ≤ ||R||_F · Σ_t ||A^{T−1−t}||_F · ||z_t||
```

**It is valid.** Predicted ≥ measured at every leak from 0 to `1e-2`.

**It is also useless as a stopping rule**, because it is loose by a factor of
2952 to 5688, and a rule driven by it over-repairs:

| leak | ‖R‖_F | measured error | predicted | ratio |
|---|---|---|---|---|
| 0 | 2.28e-13 | 6.70e-12 | 6.25e-06 | 9.3e5 |
| 1e-12 | 2.28e-13 | 6.70e-12 | 6.25e-06 | 9.3e5 |
| 1e-6 | 2.67e-13 | 1.28e-09 | 7.31e-06 | 5688 |
| 1e-4 | 1.39e-09 | 1.28e-05 | 3.79e-02 | 2966 |
| 1e-2 | 1.39e-05 | 1.27e-01 | 3.74e+02 | 2952 |

Driven by this bound, at leak `1e-4`:

- **budget `1e-3`** — which the retained model *already meets*, its true error
  being `1.28e-05` — the rule repairs anyway, 46 → 94.
- **budget `1e-9`** the rule saturates at 94 and reports failure, while the true
  error of the basis it has just built is `4.85e-12`, well inside the budget.

001F's rule could not see an error that was there. This one cannot see that an
error is absent. Both are the same defect — a decision made on the wrong
quantity — and swapping one for the other is not progress.

## 4. Where the looseness comes from — two wrong guesses, then a measurement

**Guess 1: the Frobenius relaxation.** Wrong. A *probed* amplification,
`max_v ||A^j v||` over residual and random directions, is a **lower** bound on
the true norm and still reaches **2210** against Frobenius's **3120**. The
stacked operator genuinely amplifies in the Euclidean norm of `[u; u_prev]`, by
a factor set by the conditioning of its eigenvector basis. Changing norms cannot
recover more than ~1.4× of it.

**Guess 2: the observable projection,** `|cᵀe| ≤ ||e||`. Also wrong, and this
was the more attractive story — that the growth lives in the near-degenerate
stacked representation and never reaches the field. The state error is
`1.00e-04` against an observable error of `1.28e-05`: a ratio of **7.85**. That
step is nearly free and explains essentially nothing.

**The measurement.** Two changes separate the state-norm bound from the
observable one, and evaluating a deliberately crude hybrid isolates them:

| bound | looseness | attributed to |
|---|---|---|
| `‖R‖_F · Σ ‖A^j‖_F ‖z_t‖` | 2966× | — |
| `‖R‖_F · Σ ‖(Aᵀ)^j c‖ ‖z_t‖` | 328× | **9.04×** — the adjoint coefficient |
| `Σ ‖(Aᵀ)^j c‖ · ‖R z_t‖` | **23.4×** | **14.0×** — exact residual norms |

Neither step alone accounts for the gain, and the test asserts both from both
sides so that a regression in either is caught.

## 5. The bound the rule should have been using

```
|cᵀ e_T| = |Σ_t ((A^{T−1−t})ᵀ c)ᵀ R z_t|  ≤  Σ_t ‖(Aᵀ)^{T−1−t} c‖ · ‖R z_t‖
```

Still rigorous — Cauchy–Schwarz per term and the triangle inequality, nothing
else. And every coefficient comes from **one backward sweep** of `T` transposed
applications: no matrix powers at all, against `T` products of 98×98 matrices
for the route it replaces.

It is simultaneously **127× tighter and cheaper by a factor of the ambient
dimension**, and its looseness is remarkably stable — 25.2×, 23.4×, 23.3× across
four decades of leak.

Driven by it, at leak `1e-4`:

| budget | outcome | dimension | true error after |
|---|---|---|---|
| 1e-3 | no repair needed | 46 | 1.28e-05 ✓ inside budget |
| 1e-8 | repaired, 92 applications | 94 | 4.85e-12 ✓ inside budget |

and it is horizon-sensitive at a budget **calibrated from the operator** (two
decades inside what the un-repaired model can promise over the full horizon)
rather than chosen by hand:

| horizon | outcome | dimension |
|---|---|---|
| 25 | no repair needed | 46 |
| 100 | repaired | 92 |
| 400 | saturated | 94 |

This is the review's *observable sensitivity* made concrete. Of the six inputs
§5 asked a stopping rule to incorporate, five now enter it directly: requested
accuracy (the budget), horizon (the sweep length), input amplitude and bandwidth
(through `z_t`, and `‖R z_t‖` rather than a norm product), error amplification
(the adjoint coefficients) and observable sensitivity (the seed `c`). The sixth,
repair cost, is measured but not yet traded against them — see §7.

## 6. Two limits, recorded rather than tuned away

**Met but not certifiable.** A bound 23× loose cannot certify every accuracy the
repaired model achieves. At budget `1e-9` the repair reaches the same basis and
the same true error of `4.85e-12`, and the rule still declines to call it a
success. Between "achieved" and "provable" there is a band roughly as wide as
the bound's looseness, and nothing here closes it.

**The bound has its own floor.** On the bit-exact barrier, where `‖R‖_F` is
`2.28e-13` of pure round-off and the true error is `6.70e-12`, the bound still
promises only `8.11e-09`. Ask for anything tighter and the rule grows the basis
on an operator where there is **nothing whatever to find**. Below its floor it
cannot distinguish an exact structure from a slightly wrong one.

Both are asserted in the test suite, including the wasted work, so that a future
tightening shows up as a failure rather than passing unnoticed.

One assertion had to be withdrawn to get there, and it is worth recording why.
This first demanded that the sub-floor case then **saturate**, which held in the
local build and failed in CI on a newer compiler. The assertion was wrong: on a
bit-exact barrier every residual is pure round-off, so whether the grown basis's
bound finally drops under a tenth of the floor is decided by the arithmetic and
not by anything structural. Both branches are the same defect — work done on an
operator with nothing to find — so the test now asserts that the rule **acts**,
and reports the branch without asserting it. The first version was a prediction
about round-off dressed up as a prediction about structure.

## 7. Cost

At leak `1e-4`, budget `1e-8`, counted in operator applications:

| route | dimension | applications |
|---|---|---|
| 001F fixed tolerance | 46 | 46 — **and wrong by 1.28e-05** |
| observable-aware repair | 94 | 92 |
| rediscovery from the input | 94 | 94 |

Repair's advantage over rediscovery is now marginal — 92 against 94 — because
meeting a real accuracy budget at this leak requires nearly the whole reachable
space anyway. 001F's 21.3% saving was measured against a target the model did
not actually meet. **An honest accuracy requirement consumes most of what
incremental repair was saving**, which is a result about the economics and not a
defect in the rule. Whether repair pays at all is WL-OP-001J's question, and
this is the first measurement that bears on it.

## 8. What is not established

- The bound is **input-specific**: `z_t` and `R z_t` come from the actual
  excitation. Prediction and measurement use the same input, so what is tested
  is that the bound holds for a realised trajectory — not a worst-case guarantee
  over all inputs, which is not claimed.
- Single observable, single probe cell. A multi-output bound needs `‖(Aᵀ)^j C‖`
  and is not measured here.
- One spatial configuration (49 cells, two sources, one barrier) and one
  horizon length. The looseness constant ~23× is stable across leaks; whether it
  is stable across systems is untested.
- The floor and the certifiability gap are measured for this operator only.
- Repair cost is measured but not yet traded against accuracy, so the rule
  decides *whether* the budget is met, not whether meeting it is worth paying
  for.

## 9. Reproducing

```
cmake --build <build> --target wavelab_tests
<build>/bin/wavelab_tests -tc="WL-OP-001I*" -s
```

Both builds: 9 cases, 72 assertions, 100%. Full suites with 001I registered:
**176 cases in both**, 1792 assertions (double) and 1795 (float), 100%.
