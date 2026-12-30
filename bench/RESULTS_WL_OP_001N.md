# WL-OP-001N — nonuniform damping and joint operator closure

Branch `feat/multi-probe-angular-fingerprints`. Implementation in
`tests/unit/damped_closure.hpp`, certified by
`tests/unit/test_damped_closure.cpp` (12 cases, 93 assertions, green in
single and double precision), swept by `bench/damping_economics.cpp` into
`bench/damping_economics.csv`.

All predictions P1–P16 were written into the test's header before anything
was compiled. P17 was frozen after the sweep was measured and before the case
that tests it was written; it is marked as such in the file. No earlier
prediction was revised.

---

## 1. What this experiment was for

001L found that a modal realization of the finite-horizon transfer function
is exact and three times cheaper than the stencil, and its P12 found the
edge of that result: let the barrier leak at `c = 1e-4` and the error goes
from 1.85e-13 to 7.80e-07. That measured where the method stops without
explaining what it needs. This experiment asks the general question —
**which media preserve a compressed representation, and which destroy it** —
and answers it on the probed operator rather than on a model of it.

The structural content turns out to be a pair of operators. From the damped
stencil in `src/fdtd/fdtd_cpu_omp.hpp`,

```
u[t+1][i] = (2 - a_i dt) u[t][i] - (1 - a_i dt) u[t-1][i]
            + (c_i dt)^2 (u[t][i+1] + u[t][i-1] - 2 u[t][i]) / h^2
```

the stacked operator is `A = [[M, -Bb], [I, 0]]` with `Bb = diag(1 - a_i dt)`
and `K = diag((c_i dt)^2) L`. Because `2 - a dt = 1 + (1 - a dt)`, the two
blocks are not independent:

```
M = I + Bb + K
```

so everything is determined by one diagonal damping operator and one spatial
operator. Independent scalar modal sections exist exactly when those two
share an eigenbasis, i.e. when `[K, Bb] = 0`. When they do not, the question
becomes whether a common invariant subspace exists, which is the joint
closure `V = span{ w(K, Bb) b }`.

---

## 2. The headline

**Damping does not break modal compression. Nonuniform damping does, and it
breaks it completely — not gradually.**

All from the sweep at n = 49, one geometry (23-cell region, source offset 4,
probe offset 8), so the rows are comparable with each other. The unit test
uses offsets 5 and 9 on the same grid and gives the same picture with 21
modes instead of 20 — stated separately below rather than mixed in here,
which is the confusion 001L's two figures caused.

| medium | `[K,Bb]` | joint closure | modal error, T = 400 |
|---|---|---|---|
| homogeneous, undamped | 0 exactly | 20 of 23 | 3.51e-13 |
| heterogeneous wave speed | 0 exactly | 23 of 23 | 5.30e-13 |
| uniform damping | **0 algebraically** | 20 of 23 | **3.31e-14** |
| reflection-symmetric damping | 8.35e-04 | 23 of 23 | 6.06e-02 |
| piecewise damping | 2.56e-02 | 23 of 23 | 4.94e-01 |
| random damping | 3.41e-02 | 23 of 23 | 1.52e-01 |
| PML inside the region | 7.23e-02 | 23 of 23 | 5.07e-01 |

The reflection row fills the closure because this geometry's source is
one-sided. With a reflection-symmetric source the same medium keeps **12 of
23** — see §6.

Uniform damping costs nothing, and the reason is structural rather than
numerical: `Bb` is **bit-exactly** a scalar multiple of the identity — every
off-diagonal exactly 0.0 and every diagonal exactly equal — so the two
operators commute algebraically. The commutator evaluates to 0.0 under GCC
13.3 and to 3.11e-18 under CI's GCC; that difference is FMA contraction in
the dot product, not structure, and the first draft of this experiment's test
asserted `== 0.0` and was therefore testing `-ffp-contract` rather than the
operators. The congruence `VᵀBbV` has
off-diagonal mass 8.33e-16 and the retained decays differ by 4.66e-15 —
round-off from the eigensolver, not structure. The realization stays exact at
3.66e-14 (T = 400) and 4.47e-14 (T = 4000), both at the unit test's offsets
5 and 9.

Any spatial variation in the damping destroys it. There is no useful
intermediate regime: the joint closure fills the whole region at the first
departure from uniformity, and the errors land between 6e-2 and 5e-1 — a
fraction of the signal, not a small perturbation of it.

---

## 3. Heterogeneous wave speed is the case that survives

This is the review's weighted-symmetrization track, and it works on the real
operator. With `c` varying cell to cell the restricted `K` is genuinely
nonsymmetric: largest entry 0.288464, asymmetry **0.0225676**, i.e. 7.8%. The
similarity `Ktil = S^{-1/2} K S^{1/2}`, with the weights **read off the probed
operator** from the off-diagonal ratio `K[i][i+1] / K[i+1][i]` rather than
assumed, is symmetric to **1.39e-17** — which is round-off against a scale of
0.288.

With the source and observable transformed consistently
(`win /= sqrt(s_src)`, `wout *= sqrt(s_probe)`), the modal realization
reproduces the stencil to **3.86e-13** at the unit test's offsets 5 and 9,
and 5.30e-13 at the sweep's 4 and 8. Heterogeneous wave speed therefore
costs no accuracy at all. Note why this works and uniform damping also works:
diagonal matrices commute with the diagonal weighting, so the two tracks
compose — a heterogeneous, uniformly damped medium is still exactly
compressible.

### P7 was refuted, and the refutation is more interesting than the prediction

I predicted that heterogeneity leaves no exact nodes, so all 23 modes would
carry gain and no dimension would be eliminated. Measured: **20 modes**, with
three dropped even at a gate of 1e-12. The three smallest gains are

```
4.21e-26    4.15e-20    2.91e-14        (largest gain: 0.155)
```

Keeping them is measured rather than argued: with the gate set to exactly
zero, all 23 modes are retained and the error is 4.40e-13 — slightly *worse*
than 3.86e-13, which is the round-off cost of the extra terms. The three
modes carry nothing.

So heterogeneity does eliminate dimensions; it just does not do so by exact
divisibility. A consistent explanation, which this experiment did not test
directly and which is therefore offered as such: the `m`-th eigenvector of a
symmetric tridiagonal matrix with positive off-diagonals has exactly `m-1`
sign changes (Sturm oscillation), so nodes exist whatever the medium —
heterogeneity moves them between cells rather than abolishing them, and a
node can still land almost exactly on the probe. That would explain a gain of
4e-26 as a near-node rather than an accident.

---

## 4. The analytical construction: setup cost essentially disappears

The review's section 3 is right, and the measured saving is larger than it
predicted. For the homogeneous pinned chain no eigensolver is needed:
`lambda_m = -4 mu sin^2(m pi / 2L)` and `phi_m(j) = sqrt(2/L) sin(m j pi / L)`,
evaluated only at the source and probe.

| n | region | law | analytic modes | analytic setup | Jacobi setup | ratio |
|---|---|---|---|---|---|---|
| 25 | 11 | 8 | 8 | 48 | 50,820 | 1,059× |
| 49 | 23 | 16 | 16 | 96 | 557,796 | 5,810× |
| 97 | 47 | 32 | 32 | 192 | 5,477,286 | 28,528× |
| 193 | 95 | 64 | 64 | 384 | 48,332,010 | 125,865× |
| 385 | 191 | 128 | 128 | 768 | 436,490,772 | **568,347×** |

The sweep above uses the bench geometry (s = 4, p = 8 at 49 cells, so 16
modes and 96 MACs); this experiment's own geometry is s = 5, p = 9, so 21
modes and 126 MACs. Both follow the accessibility law below.

The analytic setup is exactly `6 × modes` MACs and doubles with the region:
48, 96, 192, 384, 768. That is O(n) against the Jacobi path's O(n³), measured
rather than asserted.

At the experiment's own geometry the analytic construction retains 21 modes
and reproduces the stencil to **5.52e-14** from a setup of **126 MACs**.
Against 001L's 558,256-MAC Jacobi setup that is a **4,430×** reduction, and it
moves the break-even from 29 queries to **one**.

### The analytic construction has a precision boundary of its own

In double precision the analytic model reproduces the stepper to 5.52e-14. In
a single-precision build it reproduces it only to **2.77e-05** — while the
eigensolver path, on the same single-precision build, stays at **2.95e-14**.

The gap is not the model's error. The analytic eigenvalues are exact
mathematics; the eigensolver reads its eigenvalues off the probed operator,
which in a float build carries float round-off, so it tracks that operator
closely *because* it inherited its errors. The analytic construction instead
disagrees with the float stepper by the float stepper's own departure from
the exact chain.

This is a real cost of the shortcut and is worth stating plainly: the
analytic construction is a model of the intended system, the eigensolver is a
model of the realized one, and in reduced precision those are not the same
system. Which should be treated as the reference is a question this
experiment does not settle.

**Exact integer selection removes the gate artifact.** 001L reported mode
counts exceeding the law at 193 and 385 cells and diagnosed a 1e-12 gain
gate. The sweep now shows both behaviours side by side: at n = 193 the
eigensolver path counts **65** modes where the law says **64**, while the
analytic path counts exactly 64 at every size. The artifact is a property of
the threshold, and divisibility has no threshold to misfire.

### The accessibility law is an identity

The closed form

```
M = L - gcd(L,s) - gcd(L,p) + gcd(L,s,p)
```

was checked against exhaustive divisibility counting for every `(L, s, p)`
with `2 <= L <= 60` and `1 <= s, p < L`: **70,210 triples, all equal**. This
is integer arithmetic, so within that box it is a proof rather than evidence.
It also reconciles the two numbers 001L reported for the same 49-cell grid:
`s=5, p=9` gives 21 and `s=4, p=8` gives 16, which was geometry rather than a
discrepancy.

(The test's first draft asserted that 35,990 triples would be checked. The
correct count is 70,210 — an arithmetic slip in the test's own bookkeeping,
not in the law, which agreed on every triple.)

---

## 5. Correcting 001L's baseline, and 001L's diagnosis

Two corrections to my own previous report.

### The baseline was too generous

001L compared the modal realization against a stencil stepping the **whole
grid**, including the left region the observable cannot see. The honest
baseline is a stencil restricted to the closed region, and it costs **113
MACs per step** at 49 cells, not 235.

| claim | 001L | corrected |
|---|---|---|
| stencil cost per step | 235 | 113 |
| undamped modal advantage | 3.73× | **1.79×** |
| uniform-damped modal advantage | — | 1.35× (84 MACs/step) |

The advantage is real and it survives in every case, but it is roughly half
what 001L reported. The 001L sweep's conclusion that the native stencil wins
none of the 30 amortized cells was measured against the same inflated
baseline and should be read with this correction applied; the FFT and modal
methods there still win, but by less.

### The diagnosis was right for the wrong reason

001L attributed the companion form's failure to the least-squares condition
number, 3.69e10. This experiment tested that attribution directly, because
damping moves every pole from the unit circle to radius `sqrt(1 - a dt)` =
0.894. If marginal stability was the cause, damping is the cure.

| | relative error | fit condition | fit residual |
|---|---|---|---|
| undamped, order 42 | **3.049** | 3.69e10 | 5.08e-11 |
| uniformly damped, order 42 | **1.59e-05** | **2.01e11** | 5.48e-14 |

The accuracy prediction held, by a factor of about 190,000. **The
conditioning prediction was refuted, in the opposite direction**: accuracy
improved by five orders of magnitude while the reported condition number
*rose* by 5.4×. So the conditioning of the fit is not what governs the
recursion's accuracy — the pole radius is, and the condition number was a
coincidental correlate in 001L's single measurement. The fit residual, which
measures how well the model reproduces the kernel it was fitted to, does
improve (5.08e-11 → 5.48e-14) and is the honest correlate.

This matters beyond bookkeeping: a dispatcher that rejected a companion form
on its condition number would reject exactly the case where it works.

---

## 6. What the joint closure measured

`dim R(A,B) <= 2 dim V` held in every case, with **equality** wherever it was
checked: at the piecewise case the measured reachable dimension of the
stacked restricted operator is **46** and `2 dim V` is **46**.

The closure is also what distinguishes the cases, and the distinction is not
the damping's magnitude but its **symmetry**:

- **Reflection-symmetric damping.** `K` and a reflection-symmetric `Bb` do not
  commute with each other (commutator 8.35e-04), but both commute with the
  reflection, so the even and odd sectors stay jointly invariant. From a
  reflection-symmetric source the closure occupies **12 of 23** dimensions;
  from the one-sided source of this geometry it fills all **23**. Structure
  survives only when the excitation respects the same symmetry — which is a
  statement about experiment design, not about the medium.
- **Piecewise damping.** The commutator is extremely localized: with two
  damping values on a step, `[K,Bb]_{ij} = K_{ij}(d_j - d_i)` is nonzero only
  where `K` couples and `d` differs, which is **exactly 2 entries out of
  529**. The closure is nevertheless full, because a polynomial in `Bb`
  isolates the step's projector and the Laplacian connects the whole chain.
  This **refutes the review's N5 hypothesis** that partial structure may
  remain: two damping values are enough to destroy all of it.
- **Random damping.** Closure 23, reached from 46 operator words.
- **PML.** A PML stamped 6 cells deep reaches cells 43–48, inside the region
  (`alpha` = 0, 0.019, 0.148, 0.5, 1.185, 2.315, 4 at cells 42–48). Closure
  23, modal error 0.421: **no surviving structural block**, which is N7's
  answer. The complementary half held exactly — a PML confined to the far
  side of the barrier changes the region's operators by **0.0**, bit for bit,
  so absorbing boundaries are free as long as they stay outside what the
  observable can reach.

---

## 7. Is the commutator a usable dispatcher feature? Within a family, yes

Across five damping contrasts at a fixed geometry the modal error tracks the
commutator almost exactly:

| contrast | commutator | modal error |
|---|---|---|
| 1e-06 | 6.4e-08 | 1.81e-05 |
| 1e-05 | 6.4e-07 | 1.81e-04 |
| 1e-04 | 6.4e-06 | 1.80e-03 |
| 1e-03 | 6.4e-05 | 1.76e-02 |
| 1e-02 | 6.4e-04 | 1.42e-01 |

log–log slope **0.978**, correlation **0.99981** — proportional over four
decades.

**Across medium families it collapses.** Over the 16 sweep rows with a
nonzero commutator the slope falls to **0.372** and the correlation to
**0.777**, and the ratio error/commutator spans **4.1 to 414** — a factor of
100. Two families invert: piecewise damping has a *smaller* commutator than
random damping at the same size (2.56e-02 vs 3.31e-02) and a *larger* error
(0.42 vs 0.13). The piecewise case has the most localized commutator of all —
two entries — and among the worst errors.

That is P17, and it is the honest answer to the review's question about
whether the commutator's magnitude and structure predict the cost of
maintaining a reduced representation: **magnitude alone does not transfer.** A
dispatcher may use the commutator to rank media of the same kind and must not
use it to rank media of different kinds. Structure, not size, is what the
error follows — which is the same lesson 001L taught about representations.

---

## 8. Costs, memory and break-even

At 49 cells, 23-cell region, 21 modes, T = 400:

| method | setup (MACs) | per step | memory (bytes) | break-even |
|---|---|---|---|---|
| restricted stencil | 0 | 113 | 2,176 | — |
| modal, Jacobi setup | 558,279 | 64–84 | 768 | 29 queries |
| modal, analytic setup | 126 | 63 | 768 | **1 query** |
| full-grid stencil (001L's baseline) | 0 | 235 | — | — |

Memory is counted bytes of the doubles each representation must hold — an
exact lower bound on working set, not a measurement of the process. Resident
set size is still unmeasured, as it was in 001J and 001L.

**An honest pricing detail worth naming.** The eigensolver path pays 4 MACs
per mode per step on an undamped system where the analytic path pays 3. The
reason is that `VᵀBbV` returns a diagonal of `1 ± 1e-16` rather than exactly
1, so the code cannot prove the decay multiply is unnecessary and charges for
it. That is a 33% execution penalty on an identical system, incurred purely
because the numerical path cannot certify a structure the analytic path knows
exactly. It is a small instance of the larger point: knowing the structure is
cheaper than measuring it.

---

## 9. CI

The bench executables were outside CI until this experiment. The workflow now
configures with `-DWAVELAB_BUILD_BENCH=ON` in both precisions, so all three
benches are compiled under `-Werror`, and smoke-runs `damping_economics`
(about 12 seconds) checking its header and row count. The 001J and 001L
benches are minutes-scale and are built but not run.

---

## 10. What is not established

- **N9 (incremental closure repair) and N10 (multidimensional grids) were not
  run.** Nothing here is evidence about either.
- Sizes stop at 193 cells in the sweep and 385 in the analytic comparison.
- One source/probe geometry per size. The reflection result shows the
  geometry can matter more than the medium, so this is a real limitation.
- The weighted symmetrization was verified on a tridiagonal 1D operator. Its
  extension to 2D/3D, where the Laplacian is not tridiagonal, is untested.
- The Sturm-oscillation explanation of the heterogeneous near-nodes in §3 is
  an explanation consistent with the measured gains, not something this
  experiment tested.
- The modal error figures are **numerical agreement** with the stencil, not
  certified bounds. 001I's distinction between what is met and what is
  certifiable applies unchanged.
- Wall-clock time is still not measured anywhere in this line of work. The
  OpenMP-per-step overhead 001J found in `FdtdCpuOmp<1>` means seconds-based
  claims on this build would measure that overhead, so none are made.
- Peak resident memory remains unmeasured.
- **An unexplained assertion count.** Run with this experiment's 12 cases
  excluded, the other 200 report 1,957 assertions in double and 1,960 in
  single, where the 001L session recorded 1,929 and 1,932 for what should be
  the same 200 cases. `git diff` shows no existing test source was modified
  by this change, every one of the 212 cases passes in both precisions, and
  the same +28 appears in both, so it is deterministic rather than flaky. I
  could not account for it and am recording it rather than guessing. A
  related trap did turn up while chasing it: `-tc="*001L*"` now matches 13
  cases, because one 001N case has "001L" in its name, so per-experiment
  counts taken with name filters are not reliable on their own.
- Bit-exact zero is not portable where it depends on floating-point
  contraction. One assertion in this experiment's first commit asserted a
  commutator of exactly 0.0, which held on GCC 13.3 and failed on CI's GCC at
  3.11e-18. Structural claims are now asserted on the operator's entries,
  which are contraction-free, and arithmetic claims are bounded against the
  operands. Other `== 0.0` assertions here compare probed operator entries
  directly and carry no such dependence.
- The Hankel-rank question from 001L (`HᵀH` versus a direct SVD or an exact
  algebraic rank) is untouched here.

---

## 11. Reproducing

```
cmake -S . -B build -DWAVELAB_DOUBLE_PRECISION=ON -DWAVELAB_WERROR=ON \
      -DWAVELAB_BUILD_BENCH=ON
cmake --build build -j
./build/bin/wavelab_tests -tc="*001N*"
./build/bin/damping_economics > bench/damping_economics.csv
```

Verified: 12 cases / 93 assertions green in double and in single precision.
Full suite 212 cases green in both precisions — 2,050 assertions in double,
2,053 in single — with zero warnings under `-Werror`. The damping sweep runs in
about 12 seconds and exits 0 in both builds.
