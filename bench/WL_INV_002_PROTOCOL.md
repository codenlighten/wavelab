# WL-INV-002 — Coordinate Representation and Rotational Convergence

**Status: FROZEN before any result was observed.** Committed prior to the
first run of `bench/inv_experiment.py`. Metrics, directions, pass marks and
known limitations are all fixed below.

Predecessor: `bench/RESULTS_WL_POSE_001.md`, whose crux finding this
experiment exists to diagnose — at every tested angle the whole-system
rotation control produced a *larger* fingerprint change than the
ligand-only rotation it was supposed to bound:

| θ | ligand-only 1−cos (signal) | joint 1−cos (artifact) |
|---:|---:|---:|
| 15° | 0.0606 | 0.0911 |
| 45° | 0.1320 | 0.1850 |
| 90° | 0.1860 | 0.2290 |
| 180° | 0.1760 | 0.3090 |

No orientation claim is measurable until that artifact is understood.

---

## 1. What the artifact could be

Four candidate causes, which the published setup cannot distinguish:

| # | Cause | Distinguishing prediction |
|---|---|---|
| C1 | **Mesh anisotropy** — the cubic lattice does not represent a rotated structure identically | Shrinks as dx → 0; absent at exact 90°/180° about a lattice axis |
| C2 | **Measurement placement** — the golden-angle probe array is fixed in the lab frame, so after rotating the structure each probe samples a *different direction of it* | Independent of dx; removed by co-rotating the probes |
| C3 | **Probe sampling phase** — nearest-cell snapping displaces each probe by up to dx·√3/2 (0.74 Å at dx = 0.85), and the displacement pattern changes with orientation | Shrinks with dx; largely removed by multilinear sampling |
| C4 | **Coordinate-mapping error** — an outright bug in how geometry, source or probes are transformed | Survives at exact 90°/180° even with everything co-rotated |

C2 is not a discretization effect at all. If C2 dominates, the artifact is
not telling us the mesh is too coarse; it is telling us we compared two
different measurements.

## 2. Factorial design

Per grid spacing, a 2 × 2 of **probe frame** × **sampling**:

| Condition | Probe frame | Sampling | Isolates |
|---|---|---|---|
| **A** | fixed in lab frame | nearest cell | the published setup (Phase 9.7 / WL-POSE-001) |
| **B** | co-rotated with the structure | nearest cell | A − B = C2, the placement artifact |
| **C** | co-rotated | multilinear | C − B = C3, the sampling artifact |
| **D** | fixed | multilinear | cross-check that C3 is separable from C2 |

Rotations are applied jointly to receptor, ligand **and source**, about the
pocket centre. Angles θ ∈ {0, 15, 45, 90, 180} about **z**; θ ∈ {15, 45, 90,
180} about **x** for conditions A and C only.

The artifact at angle θ in condition X is

    A_X(θ, dx) = 1 − cos( F_X(θ, dx), F_X(0, dx) )

compared **within** a (condition, dx) cell, so the θ = 0 reference carries
the same domain, step count and spectral grid as the rotated runs.

## 3. Grid sweep — what is held constant

Resolution is the variable; everything physical is matched. **nx is even in
every row**, which places the pocket centre exactly on a grid node — the
precondition for §5's exact-symmetry test.

| dx (Å) | n | domain (Å) | PML cells | PML depth (Å) | steps | interior aperture (Å) |
|---:|---:|---:|---:|---:|---:|---:|
| 1.10 | 88 | 96.8 | 15 | 16.5 | 927 | 63.8 |
| 0.85 | 112 | 95.2 | 20 | 17.0 | 1200 | 61.2 |
| 0.60 | 160 | 96.0 | 28 | 16.8 | 1700 | 62.4 |
| 0.30 | 320 | 96.0 | 57 | 17.1 | 3400 | 61.8 |

`steps ∝ 1/dx` because `dt = 0.4 · CFL ∝ dx`, so every row integrates the
same physical duration. Domains agree to 1.7% and interior apertures to 4%;
this residual mismatch is **not** matched exactly and is recorded as a
limitation, not claimed as controlled.

dx = 0.30 is a **stretch goal** (~570 s and ~1 GB per run): if it runs, only
θ ∈ {0, 45, 90} about z in conditions A and C.

### Two defects in the published configuration, fixed here

1. **The source was a fixed *cell*, not a fixed position.** `wavecli`
   defaults to cell (25,25,25), so across the dx sweep the source would move
   from 27.5 Å to 7.5 Å from the grid origin — and at dx = 0.30 it would sit
   *inside* the 57-cell PML. Every run here passes `--source-at` in world
   coordinates, snapped to an integer number of cells at that dx.
2. **The source never co-rotated.** With the source fixed in the corner, a
   90° rotation of the molecule is not a symmetry of the problem even in
   principle. Conditions B and C rotate it with everything else.

Consequently **these runs are not bit-comparable to the published Phase 9.7
numbers.** Condition A at dx = 0.85 is re-run with the original corner
source as a separate continuity check, to confirm the previously reported
artifact magnitude is reproduced.

Source position: offset 24 Å from the pocket centre along (2,1,2)/3 —
deliberately neither axis-aligned nor diagonal, so rotations genuinely move
it — snapped to whole cells per dx.

## 4. Hypotheses, frozen

- **H-INV-1 (convergence).** In condition A, A_A(90°, dx) decreases
  monotonically with dx.
  **Pass:** A_A(90°, 0.60) < 0.5 · A_A(90°, 1.10).
  *If the artifact is flat in dx, resolution is not the problem and no
  amount of refinement will fix it.*
- **H-INV-2 (placement).** Co-rotating the probes removes most of it.
  **Pass:** A_B(90°, 0.85) < 0.5 · A_A(90°, 0.85).
- **H-INV-3 (sampling).** Multilinear sampling reduces the residual.
  **Pass:** A_C(45°, 0.85) < 0.75 · A_B(45°, 0.85).
- **H-INV-4 (exact symmetry).** See §5. **Pass:** relative difference
  < 1e-3 on the rotation-invariant field integrals.
- **H-INV-5 (precision).** Single vs double precision changes the artifact
  by < 10% of its own magnitude, i.e. discretization error dominates
  round-off. Measured at dx = 0.85, θ ∈ {0, 90}, conditions A and C.

Only H-INV-1's direction (decreasing) and H-INV-2/3's direction (reducing)
are predicted. H-INV-4 is two-sided: a *large* discrepancy indicates a bug
and is the more informative outcome.

## 5. The exact-symmetry test (the sharpest one)

With nx even and `--grid-center` at the pocket centre, that centre lies
exactly on a grid node. A rotation of 90° or 180° about a Cartesian axis
through a node maps the lattice onto itself. If geometry, source and probes
are all transformed by that same rotation, the discrete problem after
rotation is the *same* discrete problem relabelled — so the fingerprint
should agree to round-off, not merely approximately.

- Conditions **B** and **C** at θ ∈ {90°, 180°}: expect near-exact agreement.
- Condition **A** at the same angles: expect a large difference, entirely
  attributable to the probes not having been transformed.

A discrepancy in B or C at exactly 90°/180° cannot be mesh anisotropy — the
mesh is invariant there. It would mean C4, a coordinate-mapping or
splatting bug, and would take priority over everything else in this document.

Reported on the rotation-invariant field integrals (`regional_energy`,
`focus_score`), which do not depend on probe layout, as well as on cos.

## 6. Additional measurements

- **Arbitrary-axis rotations.** 6 seeded random axes at θ = 60°,
  conditions A and C, dx = 0.85. Seed 20261229.
- **Sub-cell grid offsets.** The *unrotated* system with `--grid-center`
  displaced by {0, 0.25, 0.5, 0.75}·dx in x, both samplers, dx = 0.85.
  Measures voxelization sensitivity with no rotation involved at all, which
  bounds how much of any rotation effect is just re-voxelization.
- **Precision.** Float vs double binaries, as in H-INV-5.

## 7. What this experiment does NOT do

- It does not test binding, ranking, or any biological quantity.
- It does not preserve phase. Fingerprints remain **power** spectra, so the
  complex response `ΔY_δ(ω)` is unavailable here. Deferred to WL-SPEC-001.
- It does not implement spherical-harmonic decomposition. Deferred to
  WL-HARM-001, deliberately *after* this diagnosis: an invariant
  representation adopted now would conceal the artifact rather than explain
  it.
- It does not re-test H3 from WL-POSE-001. The stronger six-descriptor
  control becomes a frozen primary test in a future experiment; it does not
  retroactively replace the original protocol. Both outcomes stay in the
  record.
- Cross-entry receptor alignment, heterogeneous-medium stability and CUDA
  parity remain outstanding and are not addressed here.

## 8. Reporting rule

Every hypothesis above is reported with its measured value and its frozen
pass mark, whether it passed or failed, including H-INV-4 should it reveal
a bug in code committed earlier in this branch.

---

## Amendment 1 — source frame, recorded before any run

**Made before `bench/inv_experiment.py` was executed; no result from this
experiment existed when it was written.** §3 and §2 were mutually
inconsistent: §2 said rotations are applied jointly to "receptor, ligand and
source", while §3 said only conditions B and C rotate the source. Settling it
the other way changes what the design measures, so it has to be explicit.

**Resolution: the source always co-rotates with the structure, in every
condition.** The source is part of the physical configuration, not part of
the measurement apparatus. Conditions therefore differ in the *probe frame
and sampling only*:

| Condition | structure | source | probes | sampling |
|---|---|---|---|---|
| A | rotated | rotated | **fixed** | nearest |
| B | rotated | rotated | **co-rotated** | nearest |
| C | rotated | rotated | **co-rotated** | multilinear |
| D | rotated | rotated | **fixed** | multilinear |

Rationale: with the source held fixed while the structure rotates, the
difference A − B would mix the probe-placement artifact with a
source-placement artifact, and neither §5's exact-symmetry test nor H-INV-2
would mean what it claims. With the source co-rotated throughout, A − B is
attributable to the probe array alone.

This makes condition A differ from the published Phase 9.7 setup in two
ways rather than one (co-rotated source, world-coordinate source position).
The separate continuity check in §3 — condition A at dx = 0.85 with the
original fixed corner source — is what ties the new numbers back to the
published ones, and is reported alongside them.
