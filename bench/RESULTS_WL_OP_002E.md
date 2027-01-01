# WL-OP-002E — Localized damping as a low-rank interaction

Plus the minimality theorem's consequence, tested and confirmed (002G second
round).

Build: GCC 13.3.0, `-Werror` with the project's full warning set, double and
single precision.

## Part 1 — minimality is now measured, not just argued

The review supplied the residue argument for

```
r_min = 2 * sum over lambda of rank(C P_lambda B).
```

Its premises were checked against the operator this project builds, and its
consequence — that the McMillan degree is that number, and so is the rank of
the block Hankel matrix of the Markov parameters — was tested from the
**stencil's own impulse response**, with no reference to the modal realization.

- **M1 held.** Every accessible eigenvalue lies in [-0.629, -0.0109], strictly
  inside (-4, 0), so every pole pair is distinct and on the unit circle.
- **M3 held.** The smallest residue scalar modulus is **0.2086**, nonzero, so
  `rank(residue) = rank(G_lambda)` exactly.
- **M2 held.** 17 distinct eigenvalues among 24 accessible modes, closest pair
  **0.0143** apart.
- **M4 held, twice.**

| geometry | 2 Σ rank | measured Hankel rank | σ at the cliff | ratio |
|---|---|---|---|---|
| 1×1, 13×13 | 28 | **28** | 3.306 → 9.12e-14 | **3.6e13** |
| 2×2, 9×9 | 74 | **74** | 1.68e-05 → 3.02e-14 | **5.6e08** |
| 2×2, 13×13 | 148 | 112 | 2.36e-15 → 2.34e-15 | 1.007 |

The first two confirm minimality independently of my construction. The third is
a **horizon limit, not a refutation**, and the experiment shows why: the same
1×1 case measured rank 20 at 78 samples and 28 at 800. The closest distinct
eigenvalue pair, 0.0143 apart, maps to a pole-angle spacing near 0.069 radians
and needs more than 91 samples before the two modes are distinguishable at all.
Below that the Hankel matrix genuinely has lower rank.

**Getting M4 to say anything at all required replacing the instrument.** Taken
through `HᵀH`, as this project's symmetric eigensolver requires, the 1×1 cliff
read σ[27] = 2.00e-08 and σ[28] = 1.92e-08 — a ratio of 1.04 — because forming
the normal equations squares the condition number and floors the smallest
resolvable singular value near `sqrt(eps)·σ₁`, about 5e-08 here. The cliff
being measured was *below the floor*. A one-sided Jacobi SVD, which never forms
`HᵀH`, resolves to ~1e-16 and the cliff appears. The prediction was not changed
when the instrument was.

## Part 2 — 002E

### The identity

For the damped update the FDTD kernel actually performs,

```
u_{t+1} = (2I + K - D) u_t - (I - D) u_{t-1} + b u_t^in,
Q(z) = z^2 I - z (2I + K - D) + (I - D),
Q(z) = Q_0(z) + (z - 1) U Delta U^T.
```

- **P1 held.** Identity residual **1.79e-15** relative, across all six
  configurations (k = 1, 2, 5, 8, 11, 40) and four frequencies.
- **P2 REFUTED by exactly one ulp.** I predicted `K` would be *bit-identical*
  with and without damping, since damping only moves the two diagonal
  coefficients. Measured **1.11e-16**, half an ulp at scale 1. `K` is computed
  as `M - I - Bb`, and `2 - a dt` and `1 - a dt` round independently, so the
  cancellation is not exact in floating point. The smallest possible instance
  of the distinction the reviews keep insisting on: a theorem about the
  intended model does not certify the realized operator.
- **P3 held, and corrects the review.** The review writes
  `H(z) = z C Q(z)^-1 B`. For the realized operator the correct power is
  **z²**, because the input enters before the update and the output is read
  after it. Against the measured impulse-response series the z² form is off by
  **3.41e-13** and the z¹ form by **1.28** — not a close call. The related
  identity `cᵀ(zI−A)⁻¹b = z cᵀQ(z)⁻¹b` was also verified directly, residual
  ~2e-15, which is what links the spatial and stacked formulations.

### The two competing corrections

Both are correct to ~1e-15. The spatial route wins decisively on cost.

| | spatial pencil | stacked operator |
|---|---|---|
| matrix factored | n × n (121) | 2n × 2n (242) |
| worst error over E1–E6 | **1.77e-15** | **4.17e-15** |
| base cost, E1 | 769,120 MACs | 16,648,xxx MACs |
| **base cost ratio** | — | **21.65×** |

- **P5's lower bound held, its upper bound REFUTED.** I predicted 6–10×, from
  dense cubic scaling. Measured **21.65×**. Both pencils are sparse and the LU
  skips zero multipliers, and the stacked operator's extra identity blocks
  generate fill-in the spatial one does not have. The advantage is larger than
  dense scaling predicts, for a reason dense scaling cannot see.

My first stacked implementation was wrong twice — it computed
`cᵀM₀⁻¹M₀⁻¹E`, one inverse too many, and was compared against the wrong power
of z. It showed up as a relative error near 1 while the spatial route sat at
5e-16, which is how it was caught.

### Cost per update, against a direct re-solve

| case | cells k | per update | direct solve | update/direct | break-even |
|---|---|---|---|---|---|
| E1 single cell | 1 | **4** | 355,520 | 1.1e-05 | 3 |
| E2 two separated | 2 | 20 | 355,520 | 5.6e-05 | 3 |
| E3 compact cluster | 5 | 220 | 355,520 | 6.2e-04 | 3 |
| E4 random sparse | 8 | 816 | 355,520 | 2.3e-03 | 4 |
| E5 damping strip | 11 | 2,024 | 355,520 | 5.7e-03 | 4 |
| E6 whole boundary | 40 | 88,560 | 355,520 | 0.249 | 12 |

- **P6 held** on every configuration.
- **P8 held in part, and P8's boundary prediction was wrong in the useful
  direction.** I predicted the direct solve would win outright for the whole
  boundary ring (k = 40 of 121). It does not: the update is still 4× cheaper
  than re-solving and breaks even at 12 perturbations. The interaction is a
  third of the volume and the correction still pays. That is the first
  quantitative evidence for the boundary-to-volume idea, at one small grid.
- **P9 held.** Six successive changes to the same 5 cells cost **1,320 MACs**
  of updates against **2,133,120** for direct solves — a ratio of **6.2e-04**,
  with the base paid once. Worst error 1.24e-15.
- **P10 held.** Across a damping sweep to 0.4 the k×k system's growth factor
  rises only from 1.003 to 1.016 and the error stays at ~1e-15.
- **E8 held.** A simultaneous wave-speed and damping change is still one rank-k
  update with the *same* left factor, because scaling `c` on a cell scales that
  row of `K`: `dK = U Gamma (UᵀK)`. The general rank-3 correction cost
  **296 MACs** against a 355,520-MAC direct solve, error 5.54e-16, reusing the
  same cached base.

### P7 — not established, and the instrument is why

The headline claim was that one damped cell drives the reachable dimension to
full while the interaction rank stays 1. It is **not established here**, and
the reason is worth more than the claim would have been.

> **Settled in [WL-OP-002E2](RESULTS_WL_OP_002E2.md), and P7 is refuted.** The
> exact dimensions over `F_p` are **102** undamped and **128** for one damped
> cell — not the full 242. Localized damping does not maximize state
> complexity. Two figures in this section were also wrong: the "exact
> undamped" column below gave 144, which is the accessible *mode* count
> doubled and only bounds the dimension; the 72 modes collapse to 51 distinct
> eigenvalues, so the answer is 102.

| krylov tolerance | undamped | damped | mode-count bound | exact (002E2) |
|---|---|---|---|---|
| 1e-8 | 228 | 228 | 144 | **102** |
| 1e-6 | 218 | 218 | 144 | **102** |
| 1e-4 | 204 | 218 | 144 | **102** |
| 1e-2 | 196 | 210 | 144 | **102** |

The numerical Krylov probe over-counts the undamped answer at **every**
tolerance and never recovers it. A probe wrong by more than 120 dimensions
where the truth is known cannot carry a claim where it is not.

This is the **third** instrument limitation in this round, after the squaring
floor and the Hankel horizon. The pattern is the argument for the exact methods
002C2 and 002G built: a numerical rank or dimension is only as good as the
scale information and resolution behind it.

What survives on the state-versus-interaction question rests on 001N instead:
nonuniform damping destroys the joint operator closure, so no modal reduction
exists — and every cost measurement above shows the correction tracking k, not
n, regardless.

## Verification

- 002E alone: **8/8 cases, 920 assertions**, both precisions, RC 0.
- Full suite, double: **240/240 cases, 3,632 assertions**, RC 0, on three
  consecutive runs (the flakiness below was found exactly this way).
- Full suite, float: **240/240 cases, 3,635 assertions**, RC 0.
- P2's result is identical in both precisions: **0.5 ulp of the working
  precision** (1.11e-16 in double, 5.96e-08 in float), which is why the
  assertion is written against the working ulp rather than a fixed constant.
- Zero warnings at the project's full `-Werror` set in both builds. One new
  `-Werror=null-dereference` site in the complex LU, fixed the way the
  existing eigensolver documents (construct, do not `resize`).

## A flaky pre-existing assertion, found and fixed

Running the full suite repeatedly under load (three consecutive runs while
other builds were competing for cores) exposed a **flaky** assertion in
001J's economics case, `test_operator_economics.cpp`: one failure in three.

`CHECK(equiv < 1e6)` is really the claim that wavelab's stepper takes longer
than 37.9 microseconds per step, since `equiv = 37.9 / per_step` with
`per_step` a measured wall-clock time. On a quiet machine that can go either
way. Its partner `CHECK(equiv_serial > 1e6)` has the same defect.

Both are now **reported, not asserted**. The underlying finding -- that at 49
cells wavelab's per-step OpenMP region overhead is orders of magnitude larger
than the arithmetic inside it -- is unchanged and still printed. The
deterministic MAC-count versions of the same comparison, in
`test_damped_closure.cpp` and `test_tensor_closure.cpp`, are untouched and
still asserted.

This was introduced in 001J and would have failed in CI eventually, at random.
It is the same class as the 002C2 bit-count and the 002 timing claims: pin what
the mathematics decides, report what the machine decides.

## What is not established

- **P7 — now closed, by refutation.** WL-OP-002E2 did the exact reachability
  computation this section called for. One damped cell gives 128 of 242, the
  dimension depends on position (102 to 196) and is not monotone in k, and the
  state complexity is bounded by the damped cells' own accessibility rather
  than by n. What remains open there: what `dim R / 2` is when the 001N bound
  is strict, and whether `dim R` is always even under localized damping.
- Minimality is confirmed at two geometries and is **horizon-limited** at the
  third. It remains conditional on simple poles, zero initial conditions and
  exact spectral arithmetic, as the review states; degenerate poles and damped
  systems are untouched.
- 2D only, 13×13 (and 9×9 for one Hankel case), one source/probe pair for 002E,
  homogeneous base medium, no PML.
- All costs are MAC counts. No wall-clock, no peak memory. The break-even
  columns are arithmetic break-evens.
- Time-domain recovery from a corrected transfer function is not implemented;
  only the frequency-domain response is corrected and verified.
- The boundary result (E6) is one ring on one small grid. `N_boundary = O(n^2)`
  against `O(n^3)` is geometry, not a measured scaling, and a fixed *physical*
  thickness under refinement does not obey it.
- The small system's conditioning is reported as an LU pivot growth factor,
  which is a hint and not a condition number.
