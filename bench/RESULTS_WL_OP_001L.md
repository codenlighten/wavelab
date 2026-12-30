# WL-OP-001L — Finite-horizon transfer-function compression

**Status:** complete. 12 test cases, 68 assertions, passing in both single and
double precision; full suite **200 cases green in both** (1,929 assertions in double, 1,932 in float). Sweep over five system
sizes and six horizons in `bench/transfer_economics.csv`.

**Configuration:** 49 cells, zero-speed barrier at cell 24, sources at cells 7
and 29, probe at cell 33, `nnz(A) = 235`. Identical to WL-OP-001J, so every
cost here is directly comparable with that experiment's tables. The cost unit
is the multiply-accumulate, charged inside the arithmetic routines at the point
of execution rather than derived from a complexity formula.

---

## 1. What this experiment was for

WL-OP-001J priced seven ways of computing the same observable and only one of
them beat the native stencil: the cached impulse response, which discards the
state space entirely and answers a query by convolution. Its only limit was
arithmetic rather than structural — direct convolution costs `T(T+1)/2`
multiply-accumulates, so it wins only while `T < 2·nnz(A) − 1`, a law the 001J
sweep confirmed across five sizes rather than fitted.

This experiment attacks that one limit, with two compressions of the cached
response:

| | method | per-query cost | effect on the ceiling |
|---|---|---|---|
| L1 | direct convolution (001J's J6) | `T(T+1)/2` | the ceiling itself |
| L2 | FFT convolution | two transforms of length `N ≥ 2T` | raises it |
| L3 | the order-`r` linear recurrence | `2r` per step | would remove it |
| L3b | the same model, modal realization | `3M` per step | removes it |

L3 and L3b are the *same rational model* in two realizations. That distinction
turned out to be the whole result.

---

## 2. The headline

**L3b — a parallel bank of second-order sections, one per observable mode —
costs 63 multiply-accumulates per step against the stencil's 235, a 3.73×
saving that does not depend on the horizon, and is accurate to 1.9e-13 at
T = 400 and 7.6e-13 at T = 4000.** The ceiling is gone, not raised.

**The same model written as a fitted recurrence is worthless.** At its exact
order the relative error is 2.64 — larger than the signal. The cost prediction
held; the accuracy prediction was refuted by eight orders of magnitude on the
wrong side.

**And over 30 sweep cells, the native stencil wins nothing at all.** In 001J it
took every single-query cell and every horizon from 10,000 up. With a
compression available it is never the cheapest option, on execution cost or
amortized over a hundred queries.

---

## 3. The predictions and what they measured

Twelve predictions, frozen in the test header before the runs they describe.
P1–P8 were frozen before anything ran; P9–P12 were frozen after the companion
form was measured and before the modal realization ran. The earlier
predictions were not edited afterwards.

| | prediction | verdict |
|---|---|---|
| P1 | Hankel rank is exactly 42, derivable in advance from the gcd law | **HELD**, but only on the operator side (§5); the data side cannot resolve it |
| P2 | the far source contributes nothing to the probe | **HELD, bit-exactly** |
| P3 | L3 costs 2r = 84 per step, beating the stencil at every horizon | **HELD** (79.6 measured, the shortfall being the first r steps) |
| P4 | FFT convolution raises the ceiling by 2–3 orders but cannot remove it | **HELD** |
| P5 | fitted recurrence error between 1e-10 and 1e-2, growing with t | **REFUTED**: error 2.64, i.e. larger than the signal |
| P6 | the Hankel least-squares system has condition above 1e6 | **HELD**: 3.69e10 |
| P7 | truncation degrades gracefully rather than diverging | **HELD but useless** (§6) |
| P8 | L3 setup 1e6–1e7 MACs, break-even 10–100 queries | **HELD**: 1.39e6 MACs, 23 queries |
| P9 | the restricted operator is symmetric; 21 of 23 modes are observable | **HELD exactly** |
| P10 | modal realization costs 3 per mode per step and is usable | **HELD**: 63/step, 1.9e-13 |
| P11 | gating modes gives a monotone accuracy/cost frontier | **HELD** |
| P12 | the modal result does not generalize; a leaking barrier breaks it | **HELD**: 4.2 million times worse |

---

## 4. Why the companion form fails and the modal form does not

Both realize a transfer function of degree 42. The difference is entirely in
how the poles are represented.

The companion form recovers the denominator polynomial from the measured
impulse response by least squares on its Hankel system. The fit's own QR
reports a condition estimate of **3.69e10**, which in double precision leaves
roughly six digits in the coefficients. A degree-42 polynomial whose every
root sits on the unit circle cannot survive that: the roots move off the
circle, and a marginally-stable recurrence then amplifies the displacement
along the trace. The measurement shows exactly that shape — the worst error
over the first quarter of the trace is 1.20, over the last quarter **66.3**.

| realization | setup (MACs) | per query (MACs) | per step | relative error, T = 400 | T = 4000 |
|---|---|---|---|---|---|
| L3 companion, order 42 | 1,388,583 | 31,836 | 79.6 | **2.64** | **15.1** |
| L3b modal, 21 sections | 558,256 | 25,200 | 63.0 | **1.85e-13** | **7.64e-13** |

The modal form never forms that polynomial. The barrier is bit-exact, so the
observable region is a closed Dirichlet chain and the spatial operator
restricted to it is **exactly symmetric** (measured asymmetry: 0.0). Its
eigenvectors decouple the second-order recursion into independent sections

```
    alpha_m^{t+1} = (2 + lambda_m) alpha_m^t − alpha_m^{t−1} + w_m u_t
    y_t           = sum_m o_m alpha_m^{t+1}
```

each of which keeps its pole pair exactly where the operator put it. Three
multiply-accumulates per section per step, no polynomial anywhere, and an
error that grows by less than a factor of 5 over a tenfold horizon.

This is WL-OP-001G's spatial factorization carried one step further: 001G
showed the stacked reachable space is two copies of the spatial one; 001L
diagonalizes that spatial operator and discards the modes the probe cannot
see.

---

## 5. The order, and which side of the problem can measure it

P1 predicted 42 *before the run*, from WL-OP-001C's gcd law rather than from
data. The barrier closes the region 25..47 — a chain of 23 interior cells with
period 24 about its pinning nodes. The source sits at offset 5 from the
barrier, the probe at offset 9. A sine mode `m` is invisible to the probe when
`sin(9mπ/24) = 0`, that is when `m` is a multiple of `24/gcd(24,9) = 8`:
`m = 8` and `m = 16`, which is `gcd(24,9) − 1 = 2` modes. Each surviving mode
contributes a conjugate pole pair, so `r = 2·(23 − 2) = 42`.

**Operator side — confirmed exactly.** The two invisible modes are measured at
`m = 8` (gain 2.14e-16) and `m = 16` (gain 2.74e-17), with the other 21 modes
carrying real gain. 21 observable modes, rational degree 42.

**Data side — cannot resolve it at all.** The Hankel singular values are
obtained from the eigenvalues of `HᵀH`, and squaring costs half the available
digits. Everything below roughly 7e-9 of the leading value is destroyed:

| threshold, relative | 1e-4 | 1e-6 | 1e-8 | 1e-10 |
|---|---|---|---|---|
| counted rank (double) | 24 | 27 | 30 | 41 |
| counted rank (float) | 24 | 27 | 32 | 50 |

The count is not even stable between precisions, and not because the physics
differs — the trace is accumulated in double either way. In the double build
the tail eigenvalues come back very slightly negative and are clamped to exact
zeros, stopping the count at 41; in the float build they stay very slightly
positive and sit *at* the floor, so the same threshold counts 50. Both numbers
are the floor, rendered two ways. The experiment therefore asserts only where
the floor lies, and settles the order on the operator side.

**This generalizes across sizes.** The sweep enumerates the gcd law exactly in
integers and compares it against the measured mode count at three gates:

| cells | region | src offset | probe offset | gcd law | gate 1e-12 | gate 1e-9 | gate 1e-6 |
|---|---|---|---|---|---|---|---|
| 25 | 11 | 2 | 4 | 8 | 8 | 8 | 8 |
| 49 | 23 | 4 | 8 | 16 | 16 | 16 | 16 |
| 97 | 47 | 8 | 16 | 32 | 32 | 32 | 32 |
| 193 | 95 | 16 | 32 | 64 | **65** | 64 | 64 |
| 385 | 191 | 32 | 64 | 128 | **135** | 128 | 128 |

The law is exact at all five sizes. The two disagreements are a gate artifact,
not a counterexample: at the larger sizes the Jacobi eigenvectors' node
amplitudes no longer fall below 1e-12 of the largest gain, so near-zero modes
slip through the tightest gate. At 1e-9 and 1e-6 the counts are exactly the
law's. The extra sections cost arithmetic and contribute nothing to accuracy.

---

## 6. P7, held and useless

001J found that *every* truncation of the stacked Krylov basis diverged, the
worst by 34 orders of magnitude. P7 predicted the rational truncation would
behave better, and it does — nothing explodes:

| order | 8 | 16 | 24 | 32 | 40 | 42 | 48 |
|---|---|---|---|---|---|---|---|
| relative error | 1.15 | 1.14 | 0.89 | 1.36 | 1.17 | 2.64 | 0.25 |
| per query (MACs) | 6,336 | 12,544 | 18,624 | 24,576 | 30,400 | 31,836 | 36,096 |

But the bound it holds at is worthless. Every order lands within a factor of a
few of the signal itself, which a model that always predicted zero would also
achieve, and the error does not fall as the order rises. There is no accuracy
frontier in the companion form — only a cost ladder. The numbers also move
between precisions (the worst case is 1.36 in double, 4.50 in float), which is
what one expects of a quantity determined by round-off rather than by the
model.

The modal form does have a frontier (P11), and it is monotone:

| gate | modes | per query (MACs) | relative error |
|---|---|---|---|
| 3e-1 | 17 | 20,400 | 2.86e-2 |
| 1e-1 | 19 | 22,800 | 9.61e-3 |
| ≤ 3e-2 | 21 | 25,200 | 1.85e-13 |

Dropping the four weakest sections buys a 19% cost reduction for a 2.9e-2
error; dropping two buys 10% for 9.6e-3. Below that the model is exact to
round-off, because there is nothing left to drop.

---

## 7. Where the FFT ceiling actually lies

P4 said FFT convolution raises the ceiling without removing it, because the
stencil's cost is linear in `T` while `T log T` eventually overtakes it. Both
halves measured.

At n = 49, per query:

| T | stencil | direct conv | FFT conv |
|---|---|---|---|
| 64 | 15,040 | 2,080 | 3,336 |
| 256 | 60,160 | 32,896 | 17,416 |
| 469 | 110,215 | **110,215** | 38,920 |
| 512 | 120,320 | 131,328 | 38,920 |
| 4,096 | 962,560 | 8,390,656 | 409,608 |

Direct convolution crosses the stencil at exactly the horizon 001J's law names
— `2·nnz − 1 = 469`, where the two costs are measured as the same 110,215 —
and the ladder's next rung, 512, is the first that loses. FFT convolution is
still 2.35× ahead at 4,096 and, across the sweep, at 65,536 as well. The
crossover predicted at ~2e5 was not reached within the sweep; P4's qualitative
claim holds, its numeric estimate is untested above 65,536.

The sweep also exposes something P4 did not anticipate and that matters more
than the ceiling: **FFT convolution's per-query cost does not depend on the
system size at all.**

| cells | stencil, T = 400 | FFT, T = 400 | modal, T = 400 |
|---|---|---|---|
| 25 | 46,000 | 38,920 | 9,600 |
| 49 | 94,000 | 38,920 | 19,200 |
| 97 | 190,000 | 38,920 | 38,400 |
| 193 | 382,000 | 38,920 | 78,000 |
| 385 | 766,000 | 38,920 | 162,000 |

(The 49-cell modal figure here is 19,200 rather than the 25,200 of §8, because
the sweep places source and probe at fixed fractions of the region — offsets 4
and 8 — while the unit test uses the cells 001J fixed, offsets 5 and 9. That
geometry admits 16 observable modes instead of 21, which is the gcd law doing
its work rather than a discrepancy.)

The kernel is one number per time step whatever the grid, so L2's cost is set
by the horizon alone. The modal model's cost grows with the mode count, which
grows with the grid. They cross near n = 97, and beyond it the FFT wins on
execution — while its *accuracy* stays at 1e-13 and the modal model's drifts to
1.1e-10 at n = 385.

---

## 8. What the dispatcher now chooses

Amortized over a hundred queries — setup plus a hundred executions — across all
30 sweep cells:

| cells \\ T | 100 | 400 | 1,000 | 4,000 | 16,000 | 65,536 |
|---|---|---|---|---|---|---|
| 25 | L3b | L3b | L3b | L3b | L3b | L3b |
| 49 | L1 | L3b | L3b | L3b | L3b | L3b |
| 97 | L1 | L2 | L2 | L2 | L3b | L3b |
| 193 | L1 | L2 | L2 | L2 | L2 | L2 |
| 385 | L1 | L2 | L2 | L2 | L2 | L2 |

**L0, the stencil, wins zero cells** — on execution cost and on amortized cost
alike. In 001J it won every single-query cell and every horizon from 10,000
up. Direct convolution survives only at the shortest horizon, where no setup
has had time to pay for itself. The modal model owns the small grids and the
long horizons; the FFT owns the large grids.

At n = 49, T = 400, the single configuration all three experiments share:

| method | setup (MACs) | per query (MACs) | break-even vs stencil | relative error |
|---|---|---|---|---|
| L0 stencil | 0 | 94,000 | — | reference |
| L1 direct | 93,765 | 80,200 | 7 queries | 1.24e-14 |
| L2 FFT | 110,153 | 38,920 | **2 queries** | 1.26e-14 |
| L3 companion | 1,388,583 | 31,836 | 23 queries | 2.64 |
| L3b modal | 558,256 | 25,200 | **9 queries** | 1.85e-13 |

L3b's setup is a single 23×23 symmetric eigensolve and nothing else. It never
builds an impulse response at all, so the cached trace that L1 and L2 both
depend on is not even on its bill. That setup is `O(n³)` though, and it shows:
50,842 MACs at 25 cells, 436,592,002 at 385. For a one-shot query on a large
grid, the eigensolve is the whole cost.

---

## 9. The boundary of the result (P12)

The modal realization is not a general method, and the experiment measures
where it stops rather than claiming it does not.

Over the **whole** grid the spatial operator is not symmetric: asymmetry
**0.16**, because the barrier's row is zero while its column is not. The
symmetry the modal realization depends on is a property of the *restriction* to
the closed region, not of the operator.

Let the barrier **leak** — `c = 1e-4` instead of 0 — and the region stops being
closed. Building the same model from the same restriction gives a relative
error of **7.80e-07** against **1.85e-13** for the closed case: **4.2 million
times worse**, from a perturbation of the medium in the fourth decimal place.
The model is still 3.73× cheaper than the stencil and still far more accurate
than the companion form, but it is no longer exact, and nothing in its
construction detects that.

This is the same boundary WL-OP-001G ran into: the factorization holds for the
undamped, region-closed case and says nothing about PML, spatially varying
damping, or coupled regions. 001L adds the quantitative version — the accuracy
loss is roughly the size of the coupling the leak introduces, not a graceful
degradation.

---

## 10. Secondary results

**P2, bit-exact.** The source at cell 7 contributes *nothing* to the probe at
cell 33: the observable is identical to the last bit with that source removed,
as is the impulse response. Not "small" — zero. The 46 reachable dimensions
001J certified are therefore not all observable from this probe, which is why
the rational degree (42) is smaller than the state dimension (46). The travel
time from cell 29 to cell 33 appears as a pure 4-step delay.

**The transform is certified three ways.** The FFT used here is our own, so its
cost can be instrumented; its correctness is not taken on trust. It agrees with
the naive definition of the discrete transform to 8.3e-13, with wavelab's
PocketFFT-backed power spectrum to 9.1e-13 against a peak of 1.6e4, round-trips
to 5.0e-16, and reproduces the direct convolution to 1.3e-15 on random data
with no wave physics involved.

PocketFFT's header is not included in the test directly: instantiating its
templates in that translation unit trips `-Werror=null-dereference` on the
project's warning settings. The library is reached through wavelab's own
compiled spectral entry point instead, so the cross-check against the real
library is kept without suppressing a warning.

---

## 11. What is not established

- **Sizes stop at 385 cells and horizons at 65,536.** The FFT crossover
  predicted around 2e5 was never reached; P4's numeric estimate is untested.
- **The FFT is a complex transform on real data**, so it does twice the
  necessary work. A real-to-complex transform would roughly halve L2's cost and
  move every L2/L3b crossover. Not implemented.
- **Twiddle factors are recomputed per butterfly** with `cos`/`sin`, which are
  not charged as multiply-accumulates. L2's measured cost is therefore an
  honest count of its *multiplies* and an understatement of its real time.
- **Only one source/probe geometry per size**, chosen as fixed fractions of the
  region. The gcd law is confirmed at five geometries, not sampled broadly.
- **No damping variants.** Uniform and spatially varying damping, and PML, are
  all outside this result; P12 bounds only the leaking-barrier case.
- **Peak memory is still not measured**, in this experiment or in 001J.
- **Multiple probes and full-field observables are not run.** Everything here
  is single-input single-output; a second probe changes the observable mode
  set and the whole economics.
- **The modal setup is `O(n³)`** and uses a cyclic Jacobi solver. A tridiagonal
  eigensolver would be `O(n²)` and would change the break-even figures
  substantially; the current numbers price the solver that is there.
- `WAVELAB_BUILD_BENCH` is OFF by default, so `bench/transfer_economics.cpp` is
  **not covered by CI** — same gap as 001J's bench.

---

## 12. Reproducing

```bash
cmake -S . -B build -DWAVELAB_BUILD_TESTS=ON -DWAVELAB_BUILD_BENCH=ON
cmake --build build --target wavelab_tests transfer_economics -j
./build/bin/wavelab_tests -tc='*001L*' -s      # 12 cases, 68 assertions
./build/bin/transfer_economics > bench/transfer_economics.csv
```

The methods live in `tests/unit/transfer_compression.hpp` and the cost
instrumentation in `tests/unit/op_cost.hpp`, both shared by the test and the
bench so the two cannot drift apart. The sweep takes about 35 seconds.
