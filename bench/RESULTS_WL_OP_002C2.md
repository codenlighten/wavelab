# WL-OP-002C2 — exact cyclotomic spectral compression and cancellation

Replacing floating-point degeneracy detection with a decision procedure in
integer arithmetic, and measuring a third elimination mechanism that 002C did
not have.

Implementation: [`tests/unit/cyclotomic.hpp`](../tests/unit/cyclotomic.hpp),
[`tests/unit/test_cyclotomic.cpp`](../tests/unit/test_cyclotomic.cpp).
Predictions E1–E14 were frozen in the test file's header before it was
compiled. Double precision on GCC 13.3 unless stated; costs are
multiply-accumulates counted inside the arithmetic routines, the unit used
since 001J. Wall-clock and resident memory remain unmeasured.

**Provenance.** Before writing any C++ I checked the mathematics with an
independent exact-integer prototype in Python. Predictions marked
*[reproduction]* below were obtained there first — passing them shows the C++
agrees with an independent implementation, not that the result was predicted
blind. Predictions marked *[blind]* were written before compiling and had not
been computed anywhere. Three of the blind ones were refuted.

---

## 1. Headline

| | measured |
|---|---|
| Exact degeneracies **beyond** swap and complement, 29×29 | **38** classes the 002C rule cannot prove |
| Sections at the 002 geometry, C0 → C5 | 24 → 17 → **14** |
| Classes removed by exact **cancellation** there | **3**, predicted 0 |
| Cost of that, in accuracy | **3.1023e-14** against 3.11337e-14 without — free |
| Per-step cost against the interior stencil | 803 → **28** MACs/step, **28.6786×** (measured) |
| Exact setup | **1,368** MACs; dense Jacobi on the same interior is 330,809,160 — **241,820×** |
| Conductor cost | deg Φ₂₄ = **8**, deg Φ₄₈ = **16**, deg Φ₁₂ = **4** |
| Coprime geometry, 90 modes | arithmetic 59 → bit 55 → **exact 53** → **52** with cancellation |
| The bit-exact rule's answer at one geometry | **53, 55 and 56** across two compilers and two precisions; the exact rule is **53** in every one |

The two results that matter most are both refutations of my own predictions,
and both go the same way: **there is more exploitable structure than I
expected, and the certified method finds it.**

---

## 2. The method

With `zeta = exp(i*pi/L)`, a primitive `2L`-th root of unity,

```
lambda_{m,n} / mu  =  zeta^m + zeta^-m + zeta^n + zeta^-n - 4
```

so every eigenvalue is an integer Laurent polynomial evaluated at `zeta`.
Because the minimal polynomial of `zeta` over the rationals is the cyclotomic
polynomial `Phi_{2L}`, two modes carry the same eigenvalue **exactly** when

> `Phi_{2L}(x)` divides `P_1(x) - P_2(x)` in `Z[x]`,

equivalently when their remainders modulo `Phi_{2L}` agree. That is a decision
procedure: integer arithmetic throughout, no tolerance, and a proof rather
than the evidence a bit-exact comparison provides. For axes of different
length the exponents are carried into a common conductor
`Q = lcm(2L_x, 2L_y, ...)`.

`Phi_n` is built from `x^n - 1 = prod_{d|n} Phi_d(x)` by exact division. E1
held: degree equals `phi(n)` at n = 8, 12, 16, 24, 36, 48, 60, the polynomial
is monic with `Phi_n(0) = 1`, and `Phi_24 = x^8 - x^4 + 1` exactly.

**The degeneracy a bit test cannot see** (E2, reproduction). At `L = 12`, modes
`(1,6)` and `(3,5)` both reduce to `-x^7 + x^3 + x - 4`. Their double-precision
eigenvalues differ by **4.44e-16** — one bit. The identity behind it is
`cos(pi/12) + cos(6pi/12) = cos(3pi/12) + cos(5pi/12)`, which is neither a
swap nor a complement.

---

## 3. How incomplete the 002C rule was

Distinct eigenvalues among **all** `(L-1)^2` spatial modes of a square grid,
before any source or probe filtering (E3, reproduction; E4, blind):

| interior | modes | exact classes | reduction | swap + complement | **extra proven** | deg Φ_Q |
|---|---|---|---|---|---|---|
| 7×7 | 49 | 25 | 49.0% | 25 | **0** | 8 |
| 11×11 | 121 | 55 | 54.5% | 61 | **6** | 8 |
| 17×17 | 289 | 133 | 54.0% | 145 | **12** | 12 |
| 23×23 | 529 | 247 | 53.3% | 265 | **18** | 16 |
| 29×29 | 841 | 383 | 54.5% | 421 | **38** | 16 |

All five counts reproduce the independent prototype exactly. Two things stand
out. At 7×7 (`L = 8`) the 002C rule is complete — which is why 002C's unit-test
geometry showed the exact and arithmetic rules agreeing, and why I wrongly
generalized from it. From `L = 12` onward it is not, and the shortfall **38 at
29×29** is not growing linearly in `L`; my prototype stopped at 23×23 and I had
no reason to expect the jump.

E4 held: the exact rule is a refinement of the 002C rule on all five grids —
every swap pair and every complement pair lands inside one exact class, so the
exact count never exceeds the arithmetic one. The arithmetic rule was sound.
It was just blind to most of the structure.

E5 held: the grouping can fail. Adding 1 to a single coefficient of one mode's
polynomial moves it out of its class and raises the count from 55 to **56**.

**Cost.** `deg Phi_Q` is what this method actually pays, and it stays at 8, 8,
12, 16, 16 while the mode count runs to 841. At the 002 geometry the entire
exact setup is **1,368 MACs** against the 330,809,160 a dense Jacobi
eigensolve costs on the same 121-cell interior — **241,820×**. The conductor
is the thing to watch on rectangular lattices, not the grid size.

---

## 4. The third mechanism: exact cancellation

Grouping modes that share an eigenvalue is not the end of it. A whole class
can contribute nothing even when its members individually contribute a lot:

```
g_lambda = sum over m with lambda_m = lambda  of  (c^T phi_m)(phi_m^T b)
```

can vanish. Because `sin(a*pi/L) = (zeta^a - zeta^-a)/(2i)` and a product of
four sines carries the positive constant `(2i)^-4`, the sign and the vanishing
of that sum are decided by an integer polynomial as well — so cancellation is
provable, not merely observable.

**E6 held** (reproduction). On a 3×3 interior with source `(1,1)` and probe
`(1,2)`, the class `{(1,3), (2,2), (3,1)}` shares one eigenvalue; two of its
three members have individually nonzero gain (`±(4x - 4x^3)` modulo `Phi_8`);
and the combined gain is **exactly the zero polynomial**. Numerically the sum
is **1.67e-16** — indistinguishable from rounding noise, so no threshold can
make this call honestly in either direction.

**E7 was refuted, and this is the experiment's main result.** I predicted zero
cancellations at the 002 geometry, reasoning that accessibility filtering had
already removed the modes with vanishing gain. That was wrong, and the error
is instructive: accessibility removes modes whose **individual** gain is zero
and says nothing whatever about a class whose members' gains **sum** to zero.
Three classes cancel exactly at the very geometry 002B and 002C used:

| rule | sections | per-step MACs | advantage over the 803-MAC stencil |
|---|---|---|---|
| C0 none | 24 | 72 | 11.2× |
| C1 tolerance 1e-12 | 17 | 34 | 23.6× |
| C2 bit-identical | 17 | 34 | 23.6× |
| C3 swap + complement | 17 | 34 | 23.6× |
| C4 **cyclotomic** | 17 | 34 | 23.6× |
| C5 **cyclotomic + cancellation** | **14** | **28** | **28.7×** |

A further 18% off a representation that was already merged, from a mechanism
that did not exist before this experiment.

**And it is free.** The check that mattered was missing from the frozen set
precisely because I had predicted nothing would be dropped, so it was added
once E7 failed: the C5 realization reproduces the probed stencil to
**3.1023e-14**, marginally *better* than C4's 3.11337e-14 rather than worse.
Dropping a provably cancelling class costs exactly nothing, which is what the
algebra says should happen.

---

## 5. Where exactness and compression coincide

002C measured the three rules disagreeing at a coprime geometry (13×13, source
`(1,2)`, probe `(3,5)`, 90 accessible modes) and could not say which was
right. The exact method settles it:

| rule | sections | status |
|---|---|---|
| swap + complement | 59 | sound, misses 6 |
| bit-identical | 55 | misses 2 genuine degeneracies |
| tolerance 1e-12 | 53 | correct here, uncertified |
| **cyclotomic** | **53** | **proven** |
| **cyclotomic + cancellation** | **52** | **proven** |

### The bit-exact rule gives a different answer in every build

This was measured, not predicted, it surfaced twice, and it is the sharpest
evidence in the experiment. First the float suite failed on
`c2.sections == 55`. Then, after that was recorded as a precision effect, CI
failed on the precision-aware version too — with a third value.

| rule | GCC 13.3 float | GCC 13.3 double | CI GCC double | why |
|---|---|---|---|---|
| swap + complement | 59 | 59 | **59** | integer test on mode labels |
| bit-identical | **53** | **55** | **56** | depends on the build |
| tolerance 1e-12 | 53 | 53 | 53 | depends on the threshold |
| **cyclotomic** | **53** | **53** | **53** | a proof |

One geometry, one piece of mathematics, and the bit-exact rule reports three
different counts. Nothing about the modes changes between the three — the
modal coefficients are computed in double in every build — but `mu` derives
from `dt`, which is `Real`, and the compiler is free to contract and
reassociate, so *which eigenvalues land on identical bits is a property of the
build rather than of the system.* The same effect appeared at the 002
geometry, where the bit rule gives 17 on GCC 13.3 and 18 on CI's GCC.

The bit count is therefore **reported, not asserted**, in the test: it is not
a property of the mathematics, and pinning it would be pinning the toolchain.
The two rules that never move are the two that test integers.

This also corrects 002C. That experiment reported the bit rule finding 13
degeneracies the arithmetic rule missed at a coprime geometry and concluded
"neither rule dominates". The first half stands — there really are
degeneracies beyond swap and complement, as the exact method now proves. The
conclusion does not: the bit rule was never a competing rule, it was a reading
of the toolchain.

**E11 held**: exact ≤ bit (53 ≤ 55) and exact < arithmetic (53 < 59). Relative
error **1.69e-14**, unchanged by cancellation.

**E12 was refuted.** I predicted exact > 53 — that the 1e-12 tolerance had
merged more than is provable. It had not: exact and tolerance agree exactly.
At this geometry the threshold found precisely the provable classes. That is
luck rather than a guarantee, since a threshold carries no certificate either
way and 002C already measured it over-merging elsewhere, but the specific
prediction that it over-merged **here** was simply wrong.

This vindicates the review's instruction not to take the union of the
floating-point and integer rules, and more strongly than the review put it. In
double the union would have given 55 locally and 56 in CI — both *wrong*, and
wrong by different amounts. The exact method gives 53 with a proof, in every
build.

---

## 6. Other lattices

**E13 held.** A rectangular 13×9 grid (`L_x = 12`, `L_y = 8`) needs the common
conductor `Q = lcm(24,16) = 48` with `deg Phi_48 = 16`. 28 accessible modes
reduce to **24** exact classes, and the merged realization reproduces the
probed stencil to **6.73e-14**. The conductor's degree, not the grid, is the
cost: `phi(48) = 16` here against `phi(24) = 8` for the square case.

**E14 held.** On the 7×7×7 cube of 002B the exact method gives **10** classes,
matching the bit-exact count 002C measured, with conductor 12 and
`deg Phi_12 = 4`. No class cancels there. Error **3.83e-14**. So 002C's 3D
figure was right, and now it has a certificate — but three dimensions provided
no extra compression beyond what the bit test had already found.

---

## 7. What was run

- Double and float builds of `wavelab_tests`: RC 0, zero warnings. Two build
  errors on the way, both fixed rather than suppressed: an unused variable,
  and `-Werror=null-dereference` on `cyclotomic()`'s indexing, guarded with a
  real check against `n == 0` and `n + 1` wrapping (the same CI-only diagnostic
  that caught 001L's eigensolver).
- 002C2 cases, round one: **6 cases, 4 passed / 2 failed**, 76 assertions, 3
  failed — E7, E8's C5 row, and E12.
- Round two, after recording the refutations and adding the missing C5
  accuracy check: **6/6, 80 assertions** in double; float then failed on
  `c2.sections == 55`, which is the precision-dependence result in §5.
- Round three, after recording that and measuring C5's per-step cost rather
  than inferring it from the section count: **6/6, 84 assertions**, both
  precisions.
- C5's per-step cost, measured: **28 MACs/step against the stencil's 803 —
  28.6786×**.
- One CI build failure on the way, fixed not suppressed:
  `-Werror=null-dereference` on `p[2]` in the sabotage case, which GCC 13.3
  does not reproduce locally.
- Round four, after CI rejected the precision-aware pin on the bit count with
  a third value: the bit count is now reported rather than asserted. **6/6,
  85 assertions**, both precisions.
- Full suite, double: **225/225 cases, 2,226/2,226 assertions**, RC 0.
- Full suite, float: **225/225 cases, 2,229/2,229 assertions**, RC 0.
- CI, both jobs green on `887803f`, with the new guards reporting
  `executed 225 test cases; assertions: root=2229 build=2229` and
  `exit without the fixture: 1`.

---

## 8. The CI fixture defect, fixed

002C2 also carries the fix for the defect 002 §9 reported. `locate_1ubq()`
resolved the sample structure against `std::filesystem::current_path()`, and a
miss became a silent early return in seven integration cases — passing, having
asserted nothing. Under `ctest`, whose `doctest_discover_tests` working
directory is `build/tests`, those seven had **never run in CI**.

Both halves are closed:

- Fixtures resolve from `WAVELAB_SOURCE_DIR`, baked in by CMake, which does
  not depend on where the process was started.
- A missing mandatory fixture is now a hard failure. `require_1ubq()` replaces
  all seven silent returns with a `REQUIRE` carrying a diagnostic.

Measured:

| run | test cases | assertions |
|---|---|---|
| before, from the build tree | 219 | 2,106 |
| before, from the repository root | 219 | 2,134 |
| **after the fix, from either** | **219** | **2,141** |
| after the fix, float, from either | 219 | **2,144** |
| with 002C2 added, double | **225** | **2,226** |
| with 002C2 added, float | 225 | **2,229** |
| with 002C2 added, CI double | 225 | **2,229** |

2,106 + 28 skipped + 7 new `REQUIRE`s = 2,141, exactly accounted for. **No
newly exposed failures**: the seven cases that had never run pass in both
precisions.

With the fixture moved aside the suite exits **1** with
`FATAL ERROR: REQUIRE( !p.empty() )` and the diagnostic, in both files — so the
guard itself is tested rather than assumed.

Three CI steps enforce this going forward: the suite is run from the
repository root as well as the build tree, both must execute the **same**
number of assertions, the count is printed rather than left implicit in "all
tests passed", and a step hides the fixture and requires a non-zero exit. This
adds one full suite run to each CI job.

---

## 9. What is not established

- **Square and rectangular grids with rational spacing ratios only.** The
  method needs `mu_x / mu_y` rational to share a conductor. Irrational ratios
  are outside it, and were not attempted.
- **Homogeneous, undamped media only.** Heterogeneous media and damping break
  the tensor eigenstructure the whole construction rests on; 001N already
  showed spatial damping destroys it. Nothing here bears on 002D or 002E.
- **No arithmetic degeneracy rule for three axes**, and 3D cancellation was
  measured at one geometry only, where it fired on nothing.
- **The conductor's cost is measured, not bounded.** `deg Phi_Q` stayed at 4–16
  here. For a lattice whose axis lengths are coprime and large, `Q` and
  `phi(Q)` grow, and the economics could invert. That threshold was not found.
- **Gain cancellation is tested for a single source and a single probe.** The
  review's `r = 2 * sum rank(C P_lambda B)` for multisource and multiprobe
  systems is the natural generalization and is **not** implemented or tested.
  Rank, not vanishing, is the right object there.
- **Errors are numerical agreement, not certified bounds.** The degeneracy and
  cancellation certificates are exact statements about the intended analytical
  operator. Agreement with the probed floating-point stencil is measured
  separately and is not implied by them — the distinction the review asked be
  preserved, and the reason every claim above is checked against the operator
  probed out of the real stepper.
- **Wall-clock and peak resident memory unmeasured**, as in 001L, 001N and 002.
  Every speedup quoted is an arithmetic-operation comparison against dense
  Jacobi, not a demonstrated wall-clock win against the strongest available
  solver.
- **One merged section takes its coefficient from the first class member.**
  Within a class the members' floating-point coefficients can differ in the
  last bit despite being provably equal, so that choice is arbitrary to within
  one ulp.
- **The 29×29 jump to 38 extra classes is unexplained.** The growth of
  provable-but-not-arithmetic degeneracies in `L` is not characterized.
- **A three-assertion count difference remains, and predates this work.** The
  float suite has consistently reported 3 more assertions than the double one
  (2,050/2,053, then 2,141/2,144, now 2,226/2,229), and CI's double job
  reports 2,229 — the float figure. Unlike 001N's +28, which this experiment
  traced to the fixture lookup and fixed, these three are not accounted for.
  They are not precision-conditional tolerances, which do not change counts;
  the likely class is a convergence loop that emits an assertion per iteration
  and terminates a step earlier or later. It is logged, not closed.

  **Updated at 002G, and the update corrects the sentence above.** At commit
  `67f62b4` the same CI workflow reported 2,670 -- the DOUBLE figure -- where
  at `887803f` it reported the float one, with nothing in that region of the
  suite changed in between. So the three assertions do not track precision at
  all; CI simply landed on the other side of the same build-sensitive branch,
  presumably after a runner image moved. That makes "CI reports the float
  figure" wrong as a general statement, and makes the toolchain, not the
  precision, the thing the branch depends on -- the same lesson as the
  53/55/56 bit-count result above. Still not localized to a specific case. The new CI
  guard checks that the count agrees between working directories, which is the
  property it was written to protect; it does not check agreement across
  builds, and after this result that would be the wrong thing to assert.
