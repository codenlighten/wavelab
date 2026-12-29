# WL-OP-001 — Controlled Operator Interrogation

Tests: [`tests/unit/test_operator_identity.cpp`](../tests/unit/test_operator_identity.cpp).
Runs in CI, both precisions. 128 float / 127 double tests pass.

**Scope: WL-OP-001A and the operator identity itself. No reduction, closure
or equivalence claim is made.**

---

## The question

Everything in the transfer-operator framing assumes that wavelab's time
stepping *is* a linear time-invariant operator:

    x_{t+1} = A x_t,  x_t = [u^t ; u^{t-1}],  H(z) = C(zI − A)^{-1}B

That is an assumption about the implementation, not a theorem about the wave
equation, and nothing in the repository tested it.

**A is obtained by probing the real stepper with unit basis vectors**, never
by re-deriving the stencil in the test. A hand-written copy of the update
would test the file against itself — the defect that made three earlier tests
in this project unable to fail.

## Results

### 1. One step is exactly linear

Superposition `A(x+y) = Ax + Ay` and homogeneity `A(−37.5x) = −37.5·Ax` hold
to < 1e-6 (float). A zero state stays **exactly** zero, so no constant term
hides in the stencil.

### 2. Stepping is time-invariant

The same state stepped at t = 0 and after the clock has advanced 17 steps
gives identical results to **< 1e-12**.

### 3. A travelling wave obeys the exact discrete dispersion relation

Ground truth independent of this codebase:

    sin(ω·dt/2) = λ·sin(k·dx/2),   λ = c·dt/dx

| points per wavelength | relative error after 30 steps |
|---:|---:|
| 40 | 7.79e-06 |
| 16 | 6.94e-06 |
| 8 | **5.12e-06** |

Agreement at float precision, and **it does not degrade as sampling
coarsens** — because the discrete relation, not the continuum one, is what
the stencil actually obeys. The test also checks the relation is not
vacuous: at 8 points per wavelength the continuum frequency ω = ck is
**0.204** off, i.e. 4×10⁴ times worse than the discrete prediction. This is
the quantitative form of the dispersion correction WL-POSE-002 needed and
WL-DISP-001 was going to measure.

### 4. `C(zI − A)^{-1}B` equals the impulse response series

The resolvent is computed by dense complex solve on the 48×48 extracted
operator; the series `Σ h[j] z^{-j}` is accumulated from a 4000-step impulse
response produced by the real stepper. Over a contour of eight frequencies:

| build | worst absolute gap | relative to \|H\| scale 2.33 |
|---|---:|---:|
| float | 3.29e-05 | 1.4e-05 |
| **double** | **3.23e-14** | **1.4e-14** |

**In double the identity holds to machine precision.** The float gap is the
precision of the *record*, not a modelling discrepancy: the response is
stored in `Real` and the series sums 4000 such samples, so the floor is about
`√horizon · ε(Real) · max|h|` ≈ 5e-06. The tolerance is tied to
`sizeof(Real)` for that reason, so the double build verifies the identity six
orders finer than the float build can see, rather than both being judged
against an invented constant.

**This is the result the operator programme needed**: wavelab's stepper is
exactly the LTI system its framing assumes, verified against an independently
computed resolvent rather than against another wavelab run.

## Your §2 qualification, measured

> the normalized finite-record response is an estimate of the underlying
> transfer function, not necessarily its exact value

Confirmed, and the first version of this test fell into exactly that trap. It
demanded 1e-3 *relative* agreement at every frequency and failed at one where
**|H| = 1.11e-06** — a near-null — with an absolute gap of 1.2e-07, at the
float noise floor. The threshold was wrong, not the code.

Agreement is now judged in two parts: absolute, against the record's own
precision, everywhere on the contour; and relative, only where |H| is above
1e-3 of its scale. The test additionally **requires** the contour to visit at
least one near-null, so the relative clause cannot be satisfied by choosing
only comfortable frequencies.

This is the same rule the reader applies when it marks a bin `UNAVAILABLE`
rather than zero.

## Prerequisite defect found and fixed first

Before any of the above could be trusted, two defects in the recorded source
signal had to go — both corrupting exactly the quantity this work depends on:

- `step()` calls `inject_sources_(t_ + dt_)`, so the value written on step *s*
  belongs to time *(s+1)·dt*. `main.cpp` recorded `sin(ω·s·dt)` — **off by
  exactly one sample**, confirmed by measurement: the corrected record matches
  `sin(ω·(s+1)·dt)` to 1.1e-05 and differs from the old form by 8.5e-02. A
  one-sample shift multiplies S(f) by a pure phase ramp, so `|S|` and every
  power result are untouched, but every transfer **phase** carried a spurious
  **0.0847 rad (4.9°)** delay at the resolved driven frequency.
- With `--pulse` the record was identically **zero**, so `Y/S` was undefined
  for the one source form a broadband transfer measurement wants.

Also recorded in meta, because any `H(z)` comparison must model it: **both
source forms are hard** (`u_next(src) = value`). The excitation *overwrites*
the source cell rather than adding to it, so **B is a Dirichlet lift, not an
additive input**.

**Consequence for existing data:** the 452 dumps on disk were written with the
old record. Their probe series are unaffected, so every published power
result stands. Any `Y/S` phase taken from them is wrong by one sample —
exactly characterized, so correctable, but re-running is cleaner where phase
matters.

## Defect injection

Four deliberate errors, each caught:

| injection | assertions that fail |
|---|---:|
| perturb A by 1 part in 10⁶ | 1 |
| wrong z convention (drop factor z) | 5 |
| zero one column of A | 5 |
| wavenumber off by 1e-4 in the dispersion test | 3 |

The first matters most: the identity is sensitive to a **one-part-per-million**
error in the operator, so it is a real constraint and not a formality.

## What is NOT established

- **No reduction.** `AV = VA_r`, observable closure, Hankel rank, Krylov
  reduction — none attempted. This establishes only that the operator the
  reduction theory would act on is the operator wavelab actually runs.
- **1D only, 24–400 cells, uniform medium.** The CLI accepts `--dim 2` or `3`
  only, so 1D is reachable from the library but not from `wavecli`; these
  tests use the library directly.
- **No heterogeneous or PML case.** PML damping is linear, so the framing
  should survive, but it is untested here. The damped case used uniform
  `alpha = 0.05` purely to pull the spectral radius inside the unit circle.
- Remaining items WL-OP-001B through H.

## Next

- **001B** (resonant modes): a closed 1D box has exactly known mode
  frequencies through the same dispersion relation; recover them from probe
  responses.
- **001C** (reachable/observable dimension): the 48×48 operator is small
  enough for exact rank computation, so controllability and observability
  Gramians can be compared against the Hankel rank directly.
- Extend the identity to a heterogeneous medium and to a PML-terminated
  domain, which is where molecular runs actually live.
