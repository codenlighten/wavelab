# Phase 9.8 — damped-wave stability (review issue 1)

**Verdict: the defect is real. The CFL guard checked only the undamped
bound and accepted timesteps that diverge to NaN. No shipped
configuration was affected — every caller sits inside the correct bound —
so this was a latent trap, not a live corruption of any published result.
Now derived, measured and enforced.**

This was the last of the external review's six issues left unverified.

## The scheme

`fdtd_cpu_omp.hpp` integrates the damped wave equation
`u_tt + α u_t = c²∇²u` as

```
u^{n+1} = (2 − B) u^n − (1 − B) u^{n−1} + c²Δt²∇²u^n,     B = α·Δt
```

which is a **first-order backward** difference on the damping term (the
centered alternative would need a division by `1 + αΔt/2`; this form is
fully explicit).

## The bound

Von Neumann with `u^n = g^n e^{ikx}`, writing `Λ = c²Δt²·|∇² eigenvalue|`:

```
g² − (2 − B − Λ) g + (1 − B) = 0
```

Jury conditions for both roots in the closed unit disk:

```
B < 2          and          Λ < 4 − 2B
```

At `α = 0` this is the familiar `Λ < 4`, i.e. `Δt ≤ h/(c√D)`. For `α > 0`
**every unit of αΔt costs two units of the Laplacian budget** — damping
*tightens* the bound. Solving `A·Δt² + 2α·Δt − 4 < 0` with
`A = 4c²Σ_d h_d⁻²` gives the implemented bound:

```
Δt_max = (√(α² + 4A) − α) / A
```

which reduces to `h/(c√D)` exactly at `α = 0`, so it is a strict
generalization of `cfl_dt_max`, not a separate rule.

## What the old guard let through

`cfl_satisfied()` accepted any `Δt ≤ 0.999·cfl_dt_max`, with no α term at
all. Since `PmlSpec` sets `α_max = factor·c/dx` and
`Δt = safety·dx/(c√D)`, we get `B = factor·safety/√D` and
`Λ_max = 4·safety²` — so **D = 1 is the exposed case**, and with the
default `factor = 4` it needs `safety ≤ √2 − 1 ≈ 0.414`.

## Measured against the real solver

1D, 400 cells, 20-cell PML, m = 3, pulse in the interior, 8000 steps.
`max|u|` at checkpoints (the rise from 1 to ~15 early on is the `u_prev = 0`
velocity kick, not instability — what matters is the late-time trend):

| factor | safety | B | Λ | 4−2B | predicted | 1k | 2k | 4k | 8k |
| ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 2.0 | 0.40 | 0.800 | 0.640 | +2.400 | stable | 6.15 | 4.56 | 3.53 | 3.02 |
| 2.0 | 0.50 | 1.000 | 1.000 | +2.000 | stable | 12.0 | 12.4 | 2.67 | 2.38 |
| 2.0 | 0.60 | 1.200 | 1.440 | +1.600 | stable | 10.4 | 2.62 | 2.14 | 1.98 |
| 2.0 | 0.95 | 1.900 | 3.610 | +0.200 | **UNSTABLE** | NaN | NaN | NaN | NaN |
| 4.0 | 0.40 | 1.600 | 0.640 | +0.800 | stable | 7.93 | 6.27 | 4.66 | 3.79 |
| 4.0 | 0.50 | 2.000 | 1.000 | +0.000 | **UNSTABLE** | 11.4 | 2.2e9 | 1.8e30 | NaN |
| 4.0 | 0.60 | 2.400 | 1.440 | −0.800 | **UNSTABLE** | NaN | NaN | NaN | NaN |
| 4.0 | 0.95 | 3.800 | 3.610 | −3.600 | **UNSTABLE** | NaN | NaN | NaN | NaN |

**Prediction and behaviour agree on every row.** Every configuration the
old guard accepted and the criterion rejects does in fact blow up; every
one it admits decays.

> A false start worth recording: the first harness reported `max|u| = 0`
> for the divergent rows. Its `max_abs` used `v > m`, which is false for
> NaN, so a fully NaN field scored zero. Comparisons involving NaN need an
> explicit `isnan` test; without one a diverged run reads as a quiet one.

## The fix

* `Medium<D>::max_alpha()` — the damping counterpart of `max_c()`.
* `damped_dt_max<D>(grid, c_max, alpha_max)` and
  `damped_cfl_satisfied<D>(...)` in `fdtd/stability.hpp`. The latter also
  enforces `B < 2` separately, which the Δt bound alone does not imply on
  a very coarse grid with strong damping.
* `FdtdCpuOmp`'s constructor now applies it whenever `α_max > 0`, and
  throws with a message naming the remedy (reduce `dt`, or reduce
  `PmlSpec::alpha_max_factor`).

`damped_dt_max` sums `1/h_d²` per axis rather than using
`min_spacing()/√D`, so it is correct rather than merely conservative on
anisotropic grids.

## Nothing published changes

Every call site passes `alpha_max_factor = 2.0` (the `4.0` default is
never used), with `safety` 0.4–0.5. `view_1d`, the one place using
`safety = 0.5`, does not apply a PML at all. The whole existing suite
passes unchanged — **101/101 float, 100/100 double** — and a 3D wavecli
run has 4.8× margin against the damped bound (`B = 0.462`, `Λ = 0.64`,
limit `3.08`). So this fixes a trap for future configurations, not a bug
in any number reported so far.

## Tests

`tests/unit/test_damped_stability.cpp`, eight cases: the α = 0 reduction
in 1D/2D/3D, monotone tightening in α, the accept/reject gap between the
two bounds, the `B ≥ 2` condition in isolation, constructor rejection of
the four measured-divergent configurations, continued acceptance of the
four measured-stable ones, and a sweep asserting the guard's verdict
matches the integrator's behaviour.

That last pair matters together: a guard that rejected everything would
satisfy the rejection test alone. Verified by disabling the guard — the
two wiring tests fail and the six pure-predicate tests still pass, which
is the expected split.

## Reproduce

```sh
cmake --build build -j && ctest --test-dir build -R damped
```
