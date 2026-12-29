# WL-INV-002 — Results

Protocol: [`WL_INV_002_PROTOCOL.md`](WL_INV_002_PROTOCOL.md), frozen before
any run. 112 float runs + 28 double runs, dx ∈ {1.10, 0.85, 0.60, 0.30} Å, matched
domain, matched physical duration, matched absorbing-layer depth.

Runner: `bench/inv_experiment.py`. Analysis: `bench/inv_analysis.py`.

---

## Headline

**The rotation artifact is not a mesh-resolution problem, and refining the
grid will not fix it.** It has two causes, in order of size:

1. **The probe array never rotated with the structure** (≈60% of it). This
   is not a discretization effect at all — it means the two fingerprints
   being compared were different *measurements*, not different structures.
2. **The source frequency is above what the grid can propagate, at every
   spacing tested.** The probes have been measuring the source's switch-on
   transient, not the driven wave. This is the deeper finding and it was
   not on the protocol's list of four candidate causes.

Mesh anisotropy — the explanation the previous write-up assumed — is not
demonstrated by these data.

---

## Gate 1 — numerical validity: PASS

106 runs: **0** with probes inside the PML, **0** with silent probes, **0**
warnings, **0** non-finite scalars.

## Continuity with the published configuration: exact

Condition A at dx = 0.85 with the original fixed corner source reproduces
the WL-POSE-001 joint-rotation figure to six digits:

| | 1 − cos at θ = 90° |
|---|---|
| WL-POSE-001, published | 0.229 |
| This harness, legacy source | **0.229358** |

So the new runner measures the same thing the old one did, and the results
below are not an artifact of the rewrite.

---

## The artifact table

`A_X(θ, dx) = 1 − cos(F_X(θ), F_X(0))`, compared within each (condition, dx).

**Condition A** — probes fixed in the lab frame, nearest cell *(the published setup)*

| θ | dx=1.10 | dx=0.85 | dx=0.60 | dx=0.30 |
|---:|---:|---:|---:|---:|
| 15° | 8.83e-2 | 1.01e-1 | 7.14e-2 | — |
| 45° | 1.22e-1 | 1.82e-1 | 1.38e-1 | 1.56e-1 |
| 90° | 1.74e-1 | 1.82e-1 | 1.55e-1 | **1.67e-1** |
| 180° | 1.66e-1 | 2.01e-1 | 1.95e-1 | — |

**Condition B** — probes co-rotated, nearest cell

| θ | dx=1.10 | dx=0.85 | dx=0.60 |
|---:|---:|---:|---:|
| 15° | 5.52e-2 | 5.82e-2 | 4.66e-2 |
| 45° | 8.98e-2 | 6.18e-2 | 7.56e-2 |
| 90° | 6.88e-2 | 7.32e-2 | 5.11e-2 |
| 180° | 6.75e-2 | 9.10e-2 | 5.40e-2 |

**Condition C** — probes co-rotated, multilinear sampling

| θ | dx=1.10 | dx=0.85 | dx=0.60 | dx=0.30 |
|---:|---:|---:|---:|---:|
| 15° | 4.77e-2 | 4.36e-2 | 4.62e-2 | — |
| 45° | 6.36e-2 | 5.95e-2 | 6.47e-2 | 7.54e-2 |
| 90° | 3.94e-2 | 6.24e-2 | 4.63e-2 | **2.15e-2** |
| 180° | 4.41e-2 | 7.95e-2 | 5.33e-2 | — |

The dx = 0.30 row covers θ ∈ {45°, 90°} in conditions A and C only, as the
protocol's stretch goal specified (419–582 s and ~1 GB per run). Condition C
at 90° is the lowest figure anywhere in the table; at 45° it is the highest
in its row. Two angles are not enough to call that a trend, and it is not
claimed as one.

Condition D (probes fixed, multilinear) sits between A and B, confirming the
two effects are separable and that placement is the larger one.

---

## Hypotheses, against their frozen pass marks

### H-INV-1 (convergence) — **FAIL**

Pass mark: `A_A(90°, 0.60) < 0.5 · A_A(90°, 1.10)`.

| dx | cells | A_A(90°) |
|---|---|---|
| 1.10 | 88³ | 0.173804 |
| 0.85 | 112³ | 0.181851 |
| 0.60 | 160³ | 0.155387 |
| 0.30 | 320³ | 0.167174 |

Measured **0.155387**, pass mark **0.086902**. Not even monotone. Log–log
slope 1.10 → 0.60: **0.185**; over the full range 1.10 → 0.30: **0.030**
(first order would be 1.0).

**Refining from 1.10 Å to 0.30 Å — a 49× increase in cell count — changed
the 90° artifact by 4%.** At 45° it got slightly *worse* (0.122 → 0.156,
slope −0.192). Resolution is not the binding constraint, and that is now
measured across a 3.7× range in spacing rather than inferred from three
neighbouring points.

### H-INV-2 (measurement placement) — **PASS**

Pass mark: `A_B(90°, 0.85) < 0.5 · A_A(90°, 0.85)`.

- `A_A(90°, 0.85)` = 0.181851
- `A_B(90°, 0.85)` = 0.073158 → **59.8% reduction**

Co-rotating the probe array removes most of the artifact. Decomposition at
dx = 0.85:

| θ | A | B | C | placement (A−B) | sampling (C−B) |
|---:|---:|---:|---:|---:|---:|
| 15° | 1.01e-1 | 5.82e-2 | 4.36e-2 | **+4.26e-2** | −1.46e-2 |
| 45° | 1.82e-1 | 6.18e-2 | 5.95e-2 | **+1.21e-1** | −2.28e-3 |
| 90° | 1.82e-1 | 7.32e-2 | 6.24e-2 | **+1.09e-1** | −1.08e-2 |
| 180° | 2.01e-1 | 9.10e-2 | 7.95e-2 | **+1.10e-1** | −1.15e-2 |

Arbitrary-axis rotations at θ = 60° agree: condition A mean 1.87e-1,
condition C mean 9.98e-2 — co-rotation roughly halves it for general axes too.

### H-INV-3 (probe sampling) — **FAIL**

Pass mark: `A_C(45°, 0.85) < 0.75 · A_B(45°, 0.85)`.
Measured 5.95e-2 vs 6.18e-2 — a **3.7% reduction**, against a required 25%.

Multilinear sampling helps consistently but marginally (1–15% across the
table). Nearest-cell snapping was not a major contributor.

### H-INV-4 (exact lattice symmetry) — **FAIL as written; the metric was wrong**

The frozen pass mark was "relative difference < 1e-3" on `regional_energy`.
Measured: **0.17 to 0.52**. Taken literally, that is a failure indicating
cause C4, a coordinate-mapping defect.

**It is not a coordinate-mapping defect, and I chose a bad metric.**
`regional_energy` is ≈ 7e-6 in absolute terms against a `total_energy` of
37.5 — about 2e-7 of the field. A relative threshold of 1e-3 on a quantity
that small sits far below its own numerical floor.

The field integrals that carry real magnitude *are* invariant at exactly
90°, condition C, dx = 0.85:

| scalar | θ = 0 | θ = 90° | rel. diff |
|---|---|---|---|
| `total_energy` | 3.750221e+01 | 3.749366e+01 | **2.3e-4** |
| `focus_score` | 9.926962e-01 | 9.927928e-01 | **9.7e-5** |
| `angular_entropy` | 3.128211e+00 | 3.129401e+00 | **3.8e-4** |
| `regional_energy` | 6.953641e-06 | 8.251096e-06 | 1.9e-1 |

Reported as a failure anyway, because that is what the frozen criterion says
and the criterion was mine.

> **This section's original conclusion — "cause C4 is ruled out" — was
> wrong.** Inferring field equivariance from aggregated scalars is not
> sound: two different fields can produce nearly identical global sums. The
> direct test is in § "Addendum", and C4 is **confirmed**.

### H-INV-5 (precision) — **PASS**

| condition | θ | float | double | diff |
|---|---:|---:|---:|---:|
| A | 90° | 1.818513e-01 | 1.818140e-01 | 0.02% |
| A | 180° | 2.006335e-01 | 2.005920e-01 | 0.02% |
| C | 90° | 6.236029e-02 | 6.235008e-02 | 0.02% |
| C | 180° | 7.951319e-02 | 7.953370e-02 | 0.03% |

Round-off is irrelevant at this scale. The artifact is a property of the
representation, not of the arithmetic.

---

## The finding that was not on the list

H-INV-1's flatness has a cause, and it is not subtle.

The default source is harmonic at `--freq 2.0` with `c = 1.0`, so its
wavelength is **λ = c/f = 0.5 Å**. The coarsest structure a grid can
propagate is 2 cells, i.e. a maximum spatial frequency of `c/(2·dx)`:

| dx (Å) | cells per wavelength | grid max frequency | source frequency |
|---:|---:|---:|---:|
| 1.10 | 0.45 | 0.455 | 2.0 |
| 0.85 | 0.59 | 0.588 | 2.0 |
| 0.60 | 0.83 | 0.833 | 2.0 |
| 0.30 | 1.67 | 1.667 | 2.0 |

**The driven frequency is 2.4–4.4× above the grid's limit at every spacing
in the sweep, including the dx = 0.30 stretch row.** There is no propagating
mode at 2.0. Less than one cell per wavelength is not an accuracy problem,
it is an absence of the wave.

The measured spectra confirm this directly. Mean probe power by band at
dx = 0.85:

| band | centre freq | share of power |
|---:|---:|---:|
| 0 | 0.115 | 31.1% |
| 1 | 0.154 | 35.7% |
| 2 | 0.205 | 23.6% |
| 3 | 0.274 | 7.7% |
| 4 | 0.365 | 1.9% |
| 5–11 | 0.487–2.74 | 0.05% total |
| 12–15 | 3.65–8.66 | **exactly 0** |

**98.1% of the power sits in bands 0–3, all below the grid's limit of
0.588.** The band containing the nominal source frequency carries **0.01%**.

What the probes measure is therefore the **broadband switch-on transient**
of the harmonic source — the only content the grid can carry — not the 2.0
wave interacting with the molecule. That transient has λ ≈ 3.3–9 Å, i.e.
4–10 cells at dx = 0.85: coarse, but resolvable.

This explains the flatness. Refining dx never approaches a continuum limit
for the frequency actually being driven, because that frequency is
non-propagating on every one of these grids.

### Two consequences for the fingerprint itself

**The band range is hardcoded and dx-dependent in effect.** `f_min = 0.1`
and `f_max = 10.0` are fixed constants, while the temporal Nyquist frequency
`1/(2·dt)` moves with dx. So the number of structurally empty bands changes
with resolution:

| dx | dt | temporal Nyquist | bands identically zero | bands carrying >1% |
|---:|---:|---:|---:|---:|
| 1.10 | 0.2540 | 1.97 | 5 (11–15) | 4 |
| 0.85 | 0.1963 | 2.55 | 4 (12–15) | 5 |
| 0.60 | 0.1386 | 3.61 | 3 (13–15) | 6 |
| 0.30 | 0.0693 | 7.22 | 1 (15) | 8 |

At dx = 0.85, **104 of the 416 fingerprint components are identically zero
by construction**, and only ~130 carry more than 1% of a probe's power.
Within-dx comparisons (everything above) are unaffected, but *cross-dx*
cosine comparisons would be comparing vectors with different numbers of
structural zeros, and are not valid.

**This independently explains the WL-POSE-001 rank result.** That experiment
found an effective rank of 27 for 90% of the energy in a 129 × 416 matrix
and reported it as "not low rank". With only 4–6 informative bands per probe
and 26 probes, the achievable rank was never 416. The compressibility gate
was measured against the wrong ceiling.

---

## The voxelization floor

With **no rotation at all** — the lattice phase shifted by a fraction of a
cell and nothing else changed:

| condition | offset | 1 − cos |
|---|---:|---:|
| A | 0.25·dx | 2.36e-2 |
| A | 0.50·dx | 3.59e-2 |
| A | 0.75·dx | 2.92e-2 |
| D | 0.25·dx | 1.61e-2 |
| D | 0.50·dx | 2.64e-2 |
| D | 0.75·dx | 1.42e-2 |

Simply moving the grid relative to a *fixed* molecule changes the
fingerprint by 0.014–0.036. Condition C's residual artifact at 90° is 0.062
— only about twice that floor. So after removing the probe-placement
artifact, most of what remains is atoms re-landing between grid points, not
anything orientation-specific.

---

## Revised cause attribution

| Cause | Verdict |
|---|---|
| C1 mesh anisotropy | **Not demonstrated.** Artifact flat in dx (slope 0.185). |
| C2 measurement placement | **Confirmed, dominant.** ≈60% of the artifact; fixed by `--probe-rotate`. |
| C3 probe sampling phase | **Confirmed, minor.** 1–15%; fixed by `--probe-interp`. |
| C4 coordinate-mapping bug | **CONFIRMED** (see Addendum). Source and probes are resolved on a lattice half a cell off the medium's. Direct field test: 1.2% non-equivariance, falling to 3e-7 once the lattices agree. |
| **C5 unresolvable spectral content** *(new)* | **Confirmed, governing.** Driven frequency non-propagating at every dx; 98% of measured power is switch-on transient. |

---

## What this does and does not license

**Does not** rescue the rotation half of WL-POSE-001. With the probes
co-rotated the artifact drops to ≈0.06 at 90°, while the ligand-only
rotation signal at 90° was 0.186 — so signal now exceeds artifact by ~3×,
where before it was *below* it. That is a real improvement, but those
ligand-only numbers were measured with fixed probes and are not directly
comparable; the rotation experiment must be re-run under condition C before
any orientation claim is made. **Not done here.**

**Does not** validate the engine's spectral fingerprints as frequency-domain
measurements. They are measurements of a transient, in ~4 usable bands.

**Does** establish that single vs double precision is irrelevant, that the
probe array's lab-frame placement was a genuine and now-fixed methodological
error, and — per the Addendum — that there *is* a coordinate-mapping defect,
in source and probe resolution rather than in splatting.

## Outstanding

- **Re-run the rotation arm of WL-POSE-001 under condition C.** The only way
  to get a comparable signal-vs-artifact ratio.
- **Choose a source frequency the grid can carry.** At dx = 0.85, 10 cells
  per wavelength means λ = 8.5 Å, f ≈ 0.118 — close to where the transient
  power already sits. Every published Phase 8/9 number used f = 2.0.
- **Tie `f_min`/`f_max` to `dt`**, or at least refuse bands above the
  temporal Nyquist instead of emitting structural zeros.
- **Re-assess compressibility** against the achievable rank, not 416.
- Unchanged from WL-POSE-001: H4 generalization, Vina baseline,
  symmetry-corrected RMSD, phase preservation, cross-entry receptor
  alignment, heterogeneous-media and CUDA checks on the damping guard.


---

# Addendum — direct field equivariance, and a real coordinate-mapping defect

H-INV-4 above inferred equivariance from `total_energy` and `focus_score`.
That inference was challenged on the grounds that two different fields can
agree on global scalars, and the challenge was correct. This addendum tests
the field itself:

    eps_R = || u_R - P_R u ||_2 / max(|| u ||_2, eps)

over the interior, with `P_R` the exact index permutation for an exact
cubic-lattice symmetry. Scripts: `bench/field_equivariance.py` (wave field)
and `bench/medium_equivariance.py` (medium only).

Note that a 90° or 180° rotation about this pocket centre is *exactly*
representable in the `%8.3f` PDB fields (x' = 18.234 - y and so on), so the
intermediate geometry files contribute no error at all to these numbers.

## What the direct test found

| configuration | eps_R (z090) | reading |
|---|---:|---|
| as published, float | 1.189e-2 | not round-off |
| as published, **double** | 1.222e-2 | **not round-off** — round-off would have vanished |
| symmetric domain (odd n, node-centred origin) | 1.188e-2 | the domain off-by-one is not the cause |
| **lattices unified** (`--cell-centred`, half-integer source offset) | **4.8e-7** | round-off; equivariance restored |

1.2% survived a double-precision build unchanged. That ruled out arithmetic
and left a structural cause.

## The defect

**wavelab uses two incompatible grid conventions.**

- `splat_density` evaluates each atom's Gaussian at **cell centres**,
  `origin + (i + 0.5)*h` — consistent with `Grid::cell_center`. The medium,
  and therefore the physics, lives on this lattice.
- `make_probe_array` and `resolve_source` resolved a world position with
  `round((w - origin)/h)`, which treats cell `i` as sitting at
  `origin + i*h` — the **node** lattice.

The two differ by half a cell in every axis: **0.425 Å per axis at
dx = 0.85, 0.736 Å along the 3D diagonal.** Consequences:

1. Every probe sampled the field half a cell away from the medium feature it
   was meant to measure. At a probe radius of 7 Å that is a ~10% radial
   error, systematic rather than random, and it applies to every Phase 8/9
   measurement.
2. An exactly rotated world position resolves to a cell that is *not* the
   exact rotation of the original cell — off by one. Exact lattice symmetry
   was therefore structurally unattainable, which is what the 1.2% measures.
3. `--probe-interp` was correcting sub-cell sampling while this systematic
   half-cell offset remained underneath it.

A related subtlety: on a cell-centred lattice the representable offsets from
the grid centre are *half*-integer multiples of dx. The WL-INV-002 runs
snapped the source to a whole number of cells — a node-convention habit — so
even with the lattices unified the source had to be re-snapped to
`(p + 0.5)*dx` before the rotation could map it exactly. Both corrections
are needed; either alone leaves the artifact.

## Isolating it

Splatting itself is clean. With the medium dumped and compared directly:

| medium test | eps_R (z090) | max abs delta c |
|---|---:|---:|
| receptor + ligand | 2.02e-8 | 5.96e-7 |
| ligand only (49 atoms, fully interior) | 2.02e-8 | 5.96e-7 |

One float ulp. The Gaussian splat is exactly rotation-equivariant, and
boundary clipping of the receptor is not a factor.

**An earlier run of that same medium test reported eps_R = 2.4e-2 to 3.9e-2
and appeared to find a splatting defect. That was my error**: the test used
the node-centred permutation `i -> n - j`, while the medium is sampled at
cell centres where the correct map is `i -> (n-1) - j`. A one-cell error in
the comparison manufactured the asymmetry it seemed to detect. The
misdirection was itself diagnostic — working out why the permutation was
wrong is what located the real defect — but the intermediate claim was
false and is recorded here as such.

## Status of the fix

`--cell-centred` puts the source and probes on the medium's lattice. It is
**opt-in, and off by default**, so no previously published number silently
changes; the correct default is a separate decision from diagnosing the bug.
Four regression tests in `tests/unit/test_grid_convention.cpp` pin the
behaviour, including the exact index permutation on the medium's lattice.

**Any future pose or orientation experiment should run with
`--cell-centred`.** Without it the measurement apparatus is half a cell away
from the thing being measured.

---

# Addendum 2 — local points per wavelength

The main text quoted points per wavelength in the **background** medium.
That overstates the resolution, because the synthetic medium slows the wave:
`n(x) = n0 + beta_rho*rho(x)` clipped at `n_max`, and `c(x) = c0/n(x)`, so
the figure that matters is

    N_lambda(x) = c(x) / (f * dx)

evaluated where the wave actually has to resolve something — not `c0/(f*dx)`.

`wavecli` now records the interior wave-speed distribution and both figures
(`c_min_interior`, `c_p01_interior`, `ppw_background`, `ppw_min_local`,
`ppw_p01_local`). Measured for 1HXB + ROC at dx = 0.85, `--beta-rho 0.3`:

| quantity | value |
|---|---|
| `c_min_interior` | 0.350 |
| `c_p01_interior` | 0.403 |
| `c_p50_interior` | 1.000 |
| effective `n_max` reached | **2.856** (the clip is 5.0) |

So the local wavelength is up to **2.86× shorter** than the background one.
The median is 1.000 — the molecule occupies a minority of the interior — but
resolution is governed by the minimum, not the median.

**This refutes the frequency figure proposed at the end of WL-INV-002.**
That write-up suggested f ≈ 0.118 on the grounds that it gives ~10 cells per
wavelength at dx = 0.85. In the background medium it does. Locally it gives

| | points per wavelength |
|---|---|
| background | 9.97 |
| **minimum local** | **3.49** |
| 1st percentile local | 4.02 |

3.5 cells per local wavelength is not resolved. The proposal was wrong by
the factor 2.86, and the correction is to pick `f` from `c_min`, not `c0`.

## Frequency ladder on local wavelength

`f = c_min / (N_local * dx)`, with `c_min = 0.350` and dx = 0.85:

| target N_local | f | λ background (Å) | λ local (Å) | background ppw |
|---:|---:|---:|---:|---:|
| 2 | 0.2059 | 4.9 | 1.7 | 5.7 |
| 4 | 0.1030 | 9.7 | 3.4 | 11.4 |
| 6 | 0.0686 | 14.6 | 5.1 | 17.1 |
| 8 | 0.0515 | 19.4 | 6.8 | 22.9 |
| 10 | 0.0412 | 24.3 | 8.5 | 28.6 |
| 20 | 0.0206 | 48.6 | 17.0 | 57.1 |

## The tension this exposes

Resolution and structural sensitivity pull in opposite directions at this
spacing:

- To get 10 cells per *local* wavelength, λ_local must be ≥ 8.5 Å, which
  forces λ_background ≥ 24.3 Å.
- A 24 Å wave is **larger than the ligand** (ROC spans ~15 Å). That is the
  long-wavelength regime, where scattering responds mainly to gross volume
  and far less to shape — which is precisely the size-dominance failure
  Phase 9.7 already diagnosed.

At dx = 0.85 these two requirements meet exactly at the boundary, with no
margin: λ_local = 8.5 Å is simultaneously the shortest resolvable local
wavelength and roughly the ligand's own cross-section. Buying margin on both
sides requires a finer grid, not a different frequency.

Any claim that a given excitation is "resolved" should quote
`ppw_min_local`, and state `beta_rho` and the effective `n_max` with it,
since both move the number.
