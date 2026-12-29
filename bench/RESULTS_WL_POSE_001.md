# WL-POSE-001 — results

Protocol: [`WL_POSE_001_PROTOCOL.md`](WL_POSE_001_PROTOCOL.md), frozen in
commit `b0df717` and amended in `3325268`, **both before any result
existed**. Engine commit `81ba398`. 147 runs, 112³ grid, dx 0.85 Å, 1200
steps, 26 probes, float build, 12 threads.

Receptor 1HXB apo (1514 heavy atoms), ligand saquinavir (49 heavy atoms,
alt-loc A). Every run clean: **0/130 had probes in the PML or silent
probes**.

## Headline

**Translation: real, well-controlled sensitivity. Rotation: the signal is
smaller than the engine's own mesh artifact, so it proves nothing.
Information beyond classical descriptors: essentially none.**

The engine responds to where a ligand is. It does not demonstrably know
anything about pose that a contact count does not already know.

## Gate table

| gate | verdict | evidence |
| --- | --- | --- |
| Numerical validity | **pass** | 0 PML contamination; thread spread exactly 0.0; translation invariance ≤1.4e-6 |
| H1 sensitivity | **pass (translation)** / **unproven (rotation)** | translation ρ up to 0.96; rotation signal under artifact floor |
| H2 specificity | **pass (translation)** / **fail (rotation)** | floors differ by 5 orders of magnitude vs 0 |
| H3 information | **fail** | residual |ρ| ≤ 0.12 after all six classical descriptors |
| H4 generalization | **not tested** | one receptor, one ligand |
| Compressibility | **not demonstrated** | held-out capture 0.59 at k=10 |
| Computational advantage | not tested | out of scope here |

## The three noise floors

Establishing these first is what makes the rest interpretable.

| floor | magnitude | meaning |
| --- | --- | --- |
| Thread replicates (1/4/12) | **exactly 0.0**, all scalars and all 416 bins | the `Accum = double` change made runs bit-identical; thread noise is not a factor |
| **Joint translation** (true invariance) | ΔR_E ≤ **1.4e-6** rel, cos = **1.000000**, Δaniso = 0 | receptor+ligand+grid+region all shifted together; genuine invariance, and it **passes** |
| **Joint rotation** (mesh anisotropy) | ΔR_E up to **0.36** rel, cos down to **0.771** | receptor+ligand rotated together about the pocket; physically the same system |

Joint translation was tested at lattice-aligned shifts (0.85, 1.70 Å) and
sub-cell shifts (0.40, 1.00 Å) and diagonally; all were invariant to
~1e-6. That is a real and good result: the measurement is not an artifact
of where atoms land between grid points.

Joint rotation is **not** an invariance test, as recorded in the amendment
before running: the FDTD grid is Cartesian and the probe array is laid out
by golden angle in grid coordinates, so neither rotates with the molecule.
It measures how much the answer depends on the molecule's orientation
relative to the mesh — and the answer is: a great deal.

## The crux: rotation signal vs mesh artifact

Same quantity, ligand rotated alone versus the whole system rotated
(which must be physically identical):

| θ | ligand-only ΔR_E | **joint ΔR_E** | ligand-only 1−cos | **joint 1−cos** |
| ---: | ---: | ---: | ---: | ---: |
| 15° | 4.01e-2 | **1.18e-1** | 6.06e-2 | **9.11e-2** |
| 45° | 9.34e-2 | **2.70e-1** | 1.32e-1 | **1.85e-1** |
| 90° | 1.45e-1 | **3.60e-1** | 1.86e-1 | **2.29e-1** |
| 180° | 4.23e-2 | **4.15e-1** | 1.76e-1 | **3.09e-1** |

**At every angle the artifact exceeds the signal.** The rotation-only
subset looks impressive in isolation — `cos_v2` ρ = −0.871, p < 1e-4 — but
that correlation cannot be separated from the grid's own orientation
dependence. H2 fails for rotation, exactly as the amendment predicted it
might.

This does not mean the engine is insensitive to orientation. It means
**this grid cannot be used to measure it**. A rotationally converged test
needs a finer mesh, or orientation-averaged probes, or both; the right
diagnostic is to re-run the joint-rotation control at several dx and show
the artifact shrinking.

## Correlations with RMSD

Primary (all 129 perturbed poses) and the two clean subsets. `partial`
controls for clash and contacts, which is what the frozen protocol
specified.

| metric | all ρ | p | partial | translation ρ | partial | rotation ρ | partial |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `R_E` | 0.517 | <1e-4 | 0.033 | 0.913 | 0.584 | 0.286 (p=0.107) | −0.166 |
| `cos_v2_to_native` | **−0.844** | <1e-4 | −0.381 | **−0.957** | −0.623 | −0.871 | −0.669 |
| `angular_anisotropy` | 0.741 | <1e-4 | 0.345 | 0.896 | 0.658 | 0.724 | 0.222 |
| `angular_entropy_norm` | −0.752 | <1e-4 | −0.335 | −0.902 | −0.627 | −0.717 | −0.178 |
| `spectral_centroid_spread` | 0.757 | <1e-4 | 0.111 | **0.959** | 0.698 | 0.685 | −0.062 |

The `cos_v2` direction is **negative as predicted** — the one
direction the protocol committed to in advance.

Random rigid poses (n=30) are the weakest set: `R_E` ρ = 0.254, p = 0.17;
anisotropy p = 0.42. Mixing rotation into every pose injects the mesh
artifact as noise, which is consistent with the crux above.

## H3: does any of it beat a contact count?

This is where the result turns. The frozen criterion controlled for
`clash` and `contacts` only, and by that criterion translation **passes**
(partial ρ 0.58–0.70). But the amendment added four more classical
descriptors, and the best single one already reaches **|ρ| = 0.941** with
RMSD on the translation set. Regressing out all six:

| metric | translation ρ_res | p | rotation ρ_res | p | all ρ_res | p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `R_E` | 0.144 | 0.33 | −0.033 | 0.82 | −0.034 | 0.67 |
| `cos_v2_to_native` | −0.100 | 0.38 | −0.256 | 0.030 | −0.120 | 0.037 |
| `angular_anisotropy` | 0.253 | 0.056 | 0.082 | 0.27 | 0.110 | 0.038 |
| `angular_entropy_norm` | −0.237 | 0.075 | −0.045 | 0.38 | −0.101 | 0.047 |
| `spectral_centroid_spread` | 0.144 | 0.26 | −0.005 | 0.93 | 0.001 | 0.47 |

Nothing survives on the invariance-clean translation set. The few p < 0.05
entries carry effect sizes around 0.1, and the rotation column is
mesh-confounded anyway.

**I am reporting this as a failure of H3 even though the pre-registered
criterion passes.** The frozen criterion controlled for two of six
descriptors, which was too weak a control — the stronger test is the
better science, and the pre-registration being satisfied is not a reason
to prefer the flattering answer. Recording the weakness of my own frozen
criterion rather than hiding behind it.

## Differential response structure

`dY = Y_pose − Y_native` over 129 perturbations × 416 bins.
**Fingerprints are power spectra — phase is discarded upstream**, so this
is the rank of magnitude responses only; the complex response the review
asked for is not available.

* Normalized singular values: 1.000, 0.396, 0.368, 0.321, 0.307, 0.267, …
* Effective rank: **27** for 90% of energy, **66** for 99%, out of 129.
* Held-out capture (basis fitted on half, measured on the other half):
  k=1 → 0.319, k=2 → 0.358, k=3 → 0.404, k=5 → 0.477, k=10 → 0.593.

**This is not a low-rank response.** The spectrum falls off slowly after
the first value and ten basis vectors capture under 60% of held-out
energy. On this evidence there is no empirical case yet for localized
operator updates or reduced-order computation — the compressibility gate
is not met. Part of that is surely the discarded phase and part is the
rotation artifact injecting high-rank noise, both of which are fixable;
but as measured, the hypothesis is unsupported.

## Native pose rank

Per the protocol, reported as an observation and not as a pass criterion —
the crystallographic pose is a reference, not a presumed global minimum.

Native is **rank 21/130** on `R_E` (not extremal), **1/130** on
`spectral_centroid_spread` (the minimum), 8/130 on anisotropy. The
classical descriptors place it 129/130 on `min_dist` and 124/130 on
`shape_comp` — i.e. near-maximal separation without interpenetration,
which is what a good crystal pose should look like.

## What this does and does not support

Supports: the engine is translation-invariant to ~1e-6, is numerically
reproducible to the bit across thread counts, and its regional and angular
features vary smoothly and strongly with ligand displacement.

Does not support: that it senses orientation (mesh-confounded), that it
adds information over classical steric descriptors (it does not, on the
clean subset), or that its response is low-rank (it is not).

The reviewer's framing — "whether the information in a system depends on
the relationships between its components, independently of the components
themselves" — is the right question. This run answers the *position* half
cleanly and the *orientation* half not at all, because the mesh gets in
the way first.

## Outstanding, not settled by this run

* **Rotational convergence.** Re-run the joint-rotation control at dx
  0.6 / 0.85 / 1.1 Å. Until the artifact shrinks with dx, no orientation
  claim is measurable.
* **H4.** One receptor, one ligand. Nothing here generalizes.
* **Vina baseline.** Still unavailable (no passwordless sudo). The
  review's docked-pose comparison is not run.
* **Symmetry-corrected RMSD.** Not implemented; plain all-heavy-atom RMSD
  is used, which over-penalizes near-symmetric arms.
* **Phase.** Needed for the differential-response analysis the review
  actually specifies.
* Cross-entry receptor alignment, heterogeneous-medium stability and CUDA
  parity remain open, as the reviewer notes — a passing regression suite
  does not settle them.

## Reproduce

```sh
python3 bench/pose_experiment.py --max-seconds 500   # resumable; rerun until COMPLETE
python3 bench/pose_analysis.py
```
