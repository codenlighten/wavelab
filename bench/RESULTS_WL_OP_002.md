# WL-OP-002A / 002B / 002C — multidimensional structure

Graph-based positive diagonal symmetrization, the analytical tensor modal
construction in two and three dimensions, and spectral degeneracy as a source
of compression.

Implementation: [`tests/unit/tensor_closure.hpp`](../tests/unit/tensor_closure.hpp),
[`tests/unit/test_tensor_closure.cpp`](../tests/unit/test_tensor_closure.cpp),
[`bench/tensor_economics.cpp`](tensor_economics.cpp), data in
[`tensor_economics.csv`](tensor_economics.csv). Predictions Q1–Q12 were frozen
in the test file's header before anything was compiled; R1–R3 were frozen after
Q1–Q12 had been measured and before any 3D code existed. Q1–Q12 were not
revised afterwards.

Everything below is double precision on GCC 13.3 unless stated. Costs are
multiply-accumulates counted inside the arithmetic routines — the unit used
since 001J — not wall-clock. Wall-clock and resident memory remain unmeasured,
as they were in 001L and 001N.

---

## 1. Headline

| | measured |
|---|---|
| Heterogeneous **2D** operator symmetrized by recovered weights | asymmetry **0.0163** → **2.78e-17**, scale 0.315 |
| Cycle-consistency residual, 2D and 3D grid graphs | **6.5e-16** and **0** |
| Independent cycles actually tested | **100** in 2D (440 directed edges, tree 120), **176** in 3D (600, tree 124) |
| 3D accessibility law, first run | **16 of 125** predicted and measured, 87.2% eliminated |
| Analytic setup against dense Jacobi, 121-cell interior | 192 vs 330,809,160 MACs — **1,722,964×** |
| Best per-step advantage over the interior stencil | **27.8×** (n=25, 3611 → 130 MACs/step) |
| Break-even | **1 query**, in every one of the 17 sweep rows |
| Accuracy, analytic vs probed stencil, T=400 | **1.0e-14 … 1.0e-13** across the sweep |

Two results that were not predicted and matter more than the speedups:

- **A direction error in my own 2D code, caught only by the heterogeneous
  case.** The weight recovery and the similarity must run in opposite senses;
  the first draft used the same one. Homogeneous and anisotropic media cannot
  detect this, because the weights are constant there and both senses reduce
  to the identity. §2.
- **Neither degeneracy rule dominates the other.** The certified arithmetic
  rule misses genuine degeneracies that a bit-exact comparison finds, and the
  bit-exact comparison misses a family the arithmetic rule proves. §5.

---

## 2. 002A — symmetrization is a graph condition, and the direction matters

001N verified the weighted similarity on a tridiagonal operator and listed the
multidimensional case as untested. The review's correction is right and is
adopted here: `S^{-1/2} K S^{1/2} = S^{1/2} L S^{1/2}` needs only a positive
diagonal `S` and symmetric `L`, in any dimension on any graph. Tridiagonality
was a property of 001N's *recovery procedure*, which walked a chain, not of
the identity.

On a graph the obstruction is the cycle product condition. Recovery here sets
weights along a BFS spanning tree from `w_j = w_i · (K_ij / K_ji)`, then
re-checks **every** edge, tree edges included, so each of the fundamental
cycles is tested.

| medium | asymmetry of `K` | cycle residual | symmetrized residual | scale |
|---|---|---|---|---|
| homogeneous | 0 | 0 | 0 | 0.320 |
| heterogeneous wave speed | **0.0163** | 6.55e-16 | **2.78e-17** | 0.315 |
| anisotropic grid (`hy = 1.6 hx`) | 0 | 0 | 0 | 0.223 |
| 3D homogeneous, 125-cell interior | 0 | 0 | — | — |

The condition is non-vacuous here in a way it cannot be in 1D. A chain has no
non-tree edges, so 001N's sequential recovery could never fail a cycle check.
The 11×11 interior has 220 undirected edges against a spanning tree of 120 —
**100 independent cycles** — and the 5×5×5 interior has 300 against 124, so
**176**. Both pass.

**The direction error.** Writing `W K = K^T W` gives `w_j / w_i = K_ij / K_ji`,
and for `K = S L` with `K_ij = s_i L_ij` that means `K_ij / K_ji = s_i / s_j`,
so `w ∝ 1/s`, not `s`. The symmetrizing similarity therefore carries
`sqrt(s_j / s_i) = sqrt(w_i / w_j)`. My first draft used `sqrt(w_j / w_i)`,
which gives `Ktil_ij / Ktil_ji = (K_ij / K_ji)²` — the asymmetry doubled
instead of cancelling. It passed the homogeneous and anisotropic cases and
failed only the heterogeneous one, at 0.0332 against a 0.315 scale. Had the
heterogeneous case not been in the frozen set, this would have shipped as a
green test.

**The test can fail.** Scaling one off-diagonal entry of the probed `K` by 1.5
breaks exactly one cycle: the worst edge residual rises to **0.5** and the
symmetrized matrix stays asymmetric at **0.026**. That is the sabotage 001F's
closure test lacked.

---

## 3. 002B — the analytical construction, in two and three dimensions

Eigenvalues add over axes and amplitudes multiply, so accessibility is
per-axis divisibility and the count is the product of the axis counts.
Measured against the operator probed out of the real stepper:

| | 2D, 13×13 grid | 3D, 7×7×7 grid |
|---|---|---|
| interior | 121 | 125 |
| accessible modes | **24** (4 × 6) | **16** (2 × 4 × 2) |
| eliminated | 80.2% | 87.2% |
| interior stencil | **803** MACs/step | **975** MACs/step |
| analytic modal | **72** MACs/step | **48** MACs/step |
| advantage | 11.2× unmerged, **23.6×** merged | **20.3×** unmerged |
| setup | **192** MACs | **192** MACs |
| relative error, T=400 | **5.1e-14** | **5.0e-14** |

The 3D predictions R1–R3 — the axis counts 2/4/2, the product 16, the
exhaustive cross-check over all 125 tensor modes, 975 MACs/step, 48 MACs/step,
tree 124, 600 directed edges, residual below 1e-14 — all held on the first
run, with no revision. The 3D figures came from the same construction with one
more axis; nothing about it was tuned.

**Against the eigensolver it replaces.** On the 121-cell interior, dense cyclic
Jacobi costs 330,809,160 MACs against the analytic 192: **1,722,964×**. At a
225-cell interior it is 2,721,600,000 against 768: **3,543,750×**. The growth
is the expected O(n³) against O(n). Break-even is **1 query** in every sweep
row — the setup is cheaper than a single step of the stencil it replaces.

**The proof, not just the 70,210 cases.** 001N verified the accessibility law
exhaustively. The review asked that exhaustive verification stay distinct from
proof. The argument is short:

> `L | m·s` iff `(L/g) | m` where `g = gcd(L,s)`, since `gcd(L/g, s/g) = 1`.
> The multiples of `L/g` in `[1, L-1]` number `g - 1`. Jointly, the condition
> is `lcm(L/g_s, L/g_p) | m`, and for divisors `a, b` of `L` one has
> `lcm(L/a, L/b) = L / gcd(a,b)` with `gcd(gcd(L,s), gcd(L,p)) = gcd(L,s,p)`,
> giving `gcd(L,s,p) - 1`. Inclusion–exclusion over the two inaccessibility
> events yields `M = L - gcd(L,s) - gcd(L,p) + gcd(L,s,p)`.

The test now checks the *steps* — both lemmas and the lcm identity they rest
on — on 2,556 pairs and 121,836 triples, rather than only the conclusion.

---

## 4. The accessibility law across the sweep

15 two-dimensional rows, five grid sizes × three geometries, plus two 3D rows.
Full data in [`tensor_economics.csv`](tensor_economics.csv).

| n | interior | geometry | accessible | eliminated | stencil | merged | advantage |
|---|---|---|---|---|---|---|---|
| 9 | 49 | (2,2)→(4,2) | 24 | 51.0% | 315 | 34 | 9.3× |
| 13 | 121 | (4,3)→(6,4) | 24 | **80.2%** | 803 | 34 | **23.6×** |
| 17 | 225 | (5,4)→(8,5) | 96 | 57.3% | 1515 | 130 | 11.7× |
| 21 | 361 | (6,5)→(10,6) | 140 | 61.2% | 2451 | 182 | 13.5× |
| 25 | 529 | (8,6)→(12,8) | 96 | **81.9%** | 3611 | 130 | **27.8×** |
| 25 | 529 | (1,2)→(3,5) | 462 | 12.7% | 3611 | 526 | 6.9× |
| 3D 7 | 125 | (2,2,3)→(3,2,2) | 16 | **87.2%** | 975 | 48 | 20.3× |
| 3D 9 | 343 | (2,2,3)→(3,2,2) | 216 | 37.0% | 2793 | 648 | 4.3× |

The geometry, not the size, decides. At n=25 the same grid gives 81.9%
elimination with offsets sharing factors with `L` and 12.7% with coprime ones —
a 4× spread in per-step cost from nothing but where the source and probe sit.
This is 001J's point about complexity being a property of the system *together
with* its inputs and outputs, now with a closed form that predicts it without
building the operator.

---

## 5. 002C — two degeneracy families, and neither rule dominates

On a square domain with `mu_x = mu_y` there are two exact families:

- **swap**, `lambda_{m,n} = lambda_{n,m}`. Exact, and bit-exact: the two sums
  differ only in the order of an IEEE addition.
- **complement**, `m + n = L`, where `lambda = -4 mu` because
  `sin²(theta) + cos²(theta) = 1`. Exact in mathematics, and *not* guaranteed
  bit-exact.

Both are integer conditions on the mode labels, so merging by them needs no
threshold anywhere — the review's objection to floating-point equality tests
is answered by not using one.

At the 13×13 geometry, 24 accessible modes collapse to:

| rule | sections | certified? |
|---|---|---|
| bit-exact comparison | 17 | no |
| **arithmetic (integer labels)** | **17** | **yes** |
| tolerance 1e-12 | 17 | no |

**Q9 was partly refuted.** The families and their counts are as predicted, but
I predicted the bit-exact test would *miss* the complement family and measure
18. It measured 17: the four complement coefficients came out bit-identical.
That is an accident of rounding at this geometry, not a property — and the
single-precision build does **not** test it, because the modal coefficients are
computed in double in both builds. Only a different compiler or libm would, so
the assertion was weakened to a bound (`bit >= arithmetic`, `bit <= 18`) and
the measured value is reported rather than pinned. 001N's FMA incident is the
standing reminder of why.

**The more interesting result is in the sweep: neither rule dominates.**

| row | modes | bit | arithmetic | tolerance | bit error | arith error |
|---|---|---|---|---|---|---|
| n=9, (2,2)→(4,2) | 24 | **18** | 17 | 17 | 9.8e-15 | 1.1e-14 |
| n=13, (1,2)→(3,5) | 90 | 55 | **59** | 53 | 1.6e-14 | 1.6e-14 |
| n=25, (1,2)→(3,5) | 462 | 250 | **263** | 245 | 1.3e-14 | 1.3e-14 |
| n=17, (5,4)→(8,5) | 96 | **66** | 65 | 65 | 4.2e-14 | 4.2e-14 |

At n=9 the arithmetic rule merges one class the bit test misses — the
complement family, exactly as designed. At n=13 and n=25 the bit test merges
**4** and **13** classes the arithmetic rule misses, and tolerance merges 2 and
5 more again. The extra merges are not rounding damage: the bit-merged
realization is accurate to **1.3e-14 … 4.2e-14**, indistinguishable from the
arithmetic one, in every row.

So the arithmetic rule is **sound but incomplete**. There exist genuine
coincidences `sin²(mπ/2L) + sin²(nπ/2L) = sin²(pπ/2L) + sin²(qπ/2L)` that are
neither swaps nor complements, and they are common at coprime geometries. This
is precisely the vanishing-sums-of-roots-of-unity territory the review pointed
at, and the measurement says it is worth entering: a dispatcher should apply
the arithmetic rule first and then test the remainder, taking the union rather
than choosing between them. The tolerance rule's extra classes are *not*
validated here — their accuracy was not measured — so they remain candidates.

---

## 6. Carried forward from 001N: isolating the companion-form failure

001N concluded that marginal stability, not fit conditioning, drives the
companion form's failure. The objection is that damping also changes the
transfer function and the fit residual, so a two-point comparison does not
isolate the cause. Sweeping the damping tests it properly:

| alpha | pole radius | relative error | condition estimate |
|---|---|---|---|
| 0.00 | 1.000 | 1.94 | 3.69e10 |
| 0.05 | 0.990 | 0.314 | 2.14e10 |
| 0.10 | 0.980 | 0.190 | **1.56e10** |
| 0.20 | 0.959 | 0.0283 | 2.16e10 |
| 0.35 | 0.927 | 0.00362 | 9.33e10 |
| 0.50 | 0.894 | **1.06e-05** | **2.01e11** |

The error falls monotonically across all six steps as the pole radius falls,
over five orders of magnitude. The condition estimate does not track it: it
falls, then rises, ending **5.4×** above where it started while the error has
improved 183,000×. Single precision gives the same shape (error 1.11 → 8.74e-06
monotone, condition 3.98e10 → 1.68e11 with a minimum at alpha = 0.1).

This supports 001N's attribution rather than refuting it, and does so on a
family of systems rather than two points. It does not prove marginal stability
is the *only* mechanism.

---

## 7. What was run

- Double build of `wavelab_tests`: RC 0, zero warnings, four rounds.
- Float build of `wavelab_tests` and `tensor_economics`: RC 0, zero warnings.
- 002 cases, round one (double): **6 cases, 4 passed / 2 failed**, 67
  assertions, 3 failed — the symmetrization direction and the two Q9 checks.
- Round two: **6/6**, 67 assertions, both precisions.
- Round three with 3D: **7/7, 84 assertions**, double. 3D passed first run.
- `tensor_economics`: RC 0, 4m28s real / 49m user, 18-line CSV.
- Full suite, double: **219/219 cases, 2,106/2,106 assertions**, RC 0.
- Full suite, float: **219/219 cases, 2,109/2,109 assertions**, RC 0.

`tensor_economics` is **not** added to the CI smoke step — at four and a half
minutes it is too slow for every push, and `damping_economics` already covers
the bench build there. It is compiled in CI (`WAVELAB_BUILD_BENCH=ON`), and the
`wltc::` routines it calls are the same ones the unit test exercises, so a
runtime break in them fails CI through the test rather than the bench.

---

## 8. What is not established

- **One geometry per size per family.** The sweep varies the source and probe,
  but only three choices per size, and the unit tests use a single geometry
  each. The 4× spread between geometries at n=25 says this matters.
- **Homogeneous media only, except where stated.** 002A's heterogeneous case is
  a single 2D medium. Heterogeneous 3D, and damping in any dimension above one,
  were not attempted. 002D onwards remain untouched.
- **No arithmetic degeneracy rule for three axes.** The rule in
  `tensor_closure.hpp` is 2D-only and is not applied to the 3D rows; those rows
  report the bit-exact count in the arithmetic column so they cannot be read as
  a certified 3D merge.
- **The tolerance rule's extra classes are unvalidated.** Their accuracy was
  not measured; only bit and arithmetic were.
- **Errors are numerical agreement, not certified bounds.** As in 001L and
  001N. A theorem about the intended operator does not certify the implemented
  floating-point one, which is why the predictions are checked against the
  operator probed out of the real stepper rather than against the model.
- **Wall-clock and peak resident memory unmeasured.** The byte counts in the
  CSV are exact lower bounds on what each representation holds, not RSS. The
  712× per-step OpenMP overhead measured in 001N still makes seconds-based
  claims on these grid sizes a measurement of that overhead.
- **The Jacobi comparison stops at a 225-cell interior.** Beyond that the dense
  eigensolve dominates the sweep's runtime; its O(n³) growth is already visible
  across the sizes shown.
- **Sizes stop at n=25 in 2D and n=9 in 3D.**
- **Sizes stop at n=25 in 2D and n=9 in 3D.**

---

## 9. 001N's +28 assertion discrepancy, explained — and it is a defect

001N §10 logged 28 assertions it could not account for. Chasing it here
produced a result more important than this experiment's own numbers.

The same binary, over the same 219 cases, reports **2,106** assertions run from
the build tree and **2,134** run from the repository root. The cause is
`locate_1ubq()` in `tests/integration/test_1ubq_pipeline.cpp` and
`test_1ubq_full_3d.cpp`, which resolves the sample structure against
`std::filesystem::current_path()`:

```cpp
if (path.empty()) {
    MESSAGE("Skipping 1ubq test: data/pdb/1ubq.pdb not found");
    return;                       // passes, having checked nothing
}
```

Run anywhere but the repository root, the file is not found and seven
integration cases return early without asserting anything, reporting as passed.
Measured attribution:

| filter | from repo root | from build tree |
|---|---|---|
| `*1ubq*`, `*binder*`, `*PDB*` | 30 | 4 |
| `*Density*` | 2 | 0 |
| **total** | **32** | **4** |

28 assertions, exactly the surplus. The mechanism is fully accounted for.

**This is not only a local-run artifact.** CI's `Test` step runs
`ctest --test-dir build`, and `tests/CMakeLists.txt` registers the suite with
`doctest_discover_tests(wavelab_tests)`, whose working directory defaults to
`CMAKE_CURRENT_BINARY_DIR` — `build/tests`. So the structure is not found under
ctest either, and **these seven cases have never run in CI**. Every green CI
badge on this branch was earned without them.

No result published in this series depended on them: they cover PDB parsing,
density splatting and the binder prototype, not the operator work of the
001 and 002 series. But the suite has been reporting 219 passing cases while
silently executing 212, and the figure 2,050 quoted in the 001N report for the
double suite was correspondingly 28 short of what that run would have checked
had the data been reachable.

This is the third silent-skip failure in this project — after the
`-tc="*pose*"` filter that quietly matched nothing and the stale binary whose
"passing validation" was a previous build — and the first one that reaches CI.
The fix is small (give `doctest_discover_tests` a `WORKING_DIRECTORY`, or make
a missing data file fail rather than return), but it will make seven never-run
cases execute in CI for the first time, so it is deliberately **not** bundled
into this commit.
