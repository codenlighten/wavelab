# WL-POSE-001 — pre-registered protocol

**Written and committed BEFORE any result was generated.** Commit this file
first; the numbers go in `RESULTS_WL_POSE_001.md`. Nothing below may be
changed once results exist — if the design turns out flawed, that is
recorded as a flaw, not edited away.

Rationale for pre-registration: Phase 9.1 reported `AUC_R_E = 1.000` and
Phase 9.7 showed it was ligand size. The defence against a repeat is to
fix the metric, the direction and the pass mark in advance.

## Question

Does the wave response distinguish a **correct** ligand pose from an
**incorrect** one, for the same molecule in the same receptor?

This is the sharpest available test because rotating or translating a
rigid ligand holds **atom count, elemental composition, internal
conformation and molecular identity exactly constant**. Size — the
confound that destroyed the Phase 9.1 result — cannot explain any signal.
Only geometry varies.

## Setup (fixed)

* Receptor: `data/pdb/apo/1HXB_apo.pdb` (HIV-1 protease).
* Ligand: `data/ligands/extracted/1HXB_ROC.pdb` (saquinavir), the pose
  from **this receptor's own co-crystal**, so native coordinates are
  meaningful here (measured 1.85 Å from the pocket centre).
* Engine config, identical to the Phase 9.7 published runs:
  `--nx/--ny/--nz 112 --dx 0.85 --steps 1200 --probes 26
  --probe-radius 7.0 --probe-normalize --bands 16 --no-hydrogens
  --grid-center 18.257,-0.023,11.416 --region 18.257,-0.023,11.416,7.0`
* Apo reference run: identical, with no ligand.

**Geometry is generated in Python**, which writes a perturbed ligand PDB;
wavecli is then run with `--pose-mode keep`. Python therefore owns the
ground-truth coordinates and RMSD cannot disagree with what was
simulated. A cross-check subset re-runs the same perturbations through
wavecli's own `--pose-rotate` / `--pose-translate` and requires the
fingerprints to agree.

## Pose sets

RMSD is all-heavy-atom RMSD from the native pose, no realignment.

1. **native** — unperturbed (1 pose).
2. **rotation** — about the ligand centroid, θ ∈ {10, 20, 30, 45, 60, 90,
   120, 150, 180}° about each of x, y, z (27 poses). Centroid fixed, so
   the ligand stays in the pocket.
3. **translation** — ±x, ±y, ±z by d ∈ {0.5, 1, 1.5, 2, 3, 4, 6, 8} Å
   (48 poses). Large d walks the ligand out of the pocket and into the
   protein, generating clashes.
4. **random rigid** — 30 seeded random rotation+translation pairs
   (seed fixed at 20261228), translation magnitude ≤ 6 Å.
5. **replicates** — the native pose re-run at thread counts {1, 4, 12}
   to establish the numerical noise floor (3 runs).

Total: 109 wavecli runs plus 1 apo.

## Metrics

Wave metrics, from the fingerprint:

* `R_E` — regional energy ratio (complex ÷ apo). **Primary.**
* `cos_v2` — cosine similarity of the 26-probe normalized spectral
  fingerprint to the **native** pose's fingerprint.
* `anisotropy`, `entropy_norm`, `spectral_centroid_spread`.

Classical baselines, computed in Python from coordinates alone, with no
wave simulation:

* `clash` — receptor/ligand heavy-atom pairs closer than 3.0 Å.
* `contacts` — pairs within 4.5 Å.
* `lj` — soft 12-6 steric sum over pairs within 8 Å.

## Frozen analysis

* **Primary test**: Spearman ρ between RMSD and `R_E` over all
  non-replicate perturbed poses, two-sided, α = 0.05. The **sign is not
  predicted** — whether packing raises or lowers regional energy is not
  obvious a priori, so a one-sided claim would be fitted after the fact.
  The sign will be reported as observed and labelled exploratory.
* **Secondary test**: ρ between RMSD and `cos_v2`. Here the direction
  **is** predicted: **negative** (more displacement → less similar
  fingerprint). A positive result fails this test regardless of
  magnitude.
* **Rank test**: the rank of the native pose among all poses for each
  metric, reported as-is.
* **Baseline control**: partial Spearman of each wave metric against
  RMSD, controlling for `clash` and `contacts`. Also the plain ρ between
  each wave metric and `clash` / `contacts`.
* **Rotation-only subset**: analysed separately. At small θ the contact
  count barely moves, so signal there is the cleanest geometric evidence.
* **Noise floor**: max spread across the three replicates. Any effect
  smaller than this is noise, whatever its p-value.

## Pass mark (frozen)

The engine is **pose-sensitive** only if BOTH hold:

1. |ρ| ≥ 0.5 with p < 0.05 between RMSD and at least one wave metric, and
   the effect exceeds the replicate noise floor; **and**
2. it survives the baseline control with |ρ_partial| ≥ 0.3 after
   removing `clash` and `contacts`.

Outcomes if it does not:

* (1) holds, (2) fails → the wave score is **a steric-clash proxy**: it
  works, but adds nothing over a contact count that costs no simulation.
* (1) fails → **pose-insensitive** on this target.

A pass on this test is *not* evidence of binding-affinity prediction. It
would show only that the response depends on pocket geometry rather than
on mass alone — a necessary condition, not a sufficient one.

## Known limitations, stated in advance

* **One receptor, one ligand.** Nothing here generalizes; it is a
  mechanism test, not a benchmark.
* **No docking baseline.** AutoDock Vina is not installed and cannot be
  (no passwordless sudo in this environment), so "top Vina pose vs
  lower-ranked Vina poses" from the review is **not** run. The
  rigid-perturbation ladder substitutes for it, with the classical steric
  scores as the comparison. This is a real gap, not a solved one.
* **Rigid ligand.** No torsional relaxation, so large translations give
  physically absurd clashed poses rather than what a docking program
  would return.
* **RMSD is a crude pose coordinate.** A 180° rotation of a roughly
  symmetric arm can give a large RMSD with a similar shape footprint.

---

# Amendment 1 — written before any result existed

**Status when this amendment was written: zero result files.** The first
launch of `bench/pose_experiment.py` was backgrounded with `nohup` inside a
transient `wsl.exe` invocation and was killed when WSL tore down at the end
of the tool call; it wrote no fingerprints and no log. Checked and
confirmed (`fp_*.json` count 0, `poses/*.pdb` count 0) before amending.
So nothing below is fitted to observed data — had any result existed, the
protocol above would have been left frozen and these additions recorded as
a separate follow-up experiment instead.

Added on reviewer request. The original design is unchanged; this widens
it.

## Hypotheses, separated

The original protocol conflated these. They are now scored separately,
and passing one does not imply passing another.

| | question | status in this run |
| --- | --- | --- |
| **H1 sensitivity** | does the response change with controlled geometry? | tested |
| **H2 specificity** | is that change distinguishable from numerical artifact? | tested, via the noise floors below |
| **H3 information** | does it add anything over classical descriptors? | tested, via partial correlation |
| **H4 generalization** | does it transfer to unseen receptor-ligand systems? | **NOT tested** — one system only |

## Finer perturbation schedule

* Translation: 0.25, 0.5, 1, 2, 4 Å added to the original ladder
  (so 0.25 … 8 Å).
* Rotation: 5° and 15° added (so 5 … 180°).
* Combined: 12 controlled rotation+translation pairs at fixed magnitudes,
  distinct from the seeded random set.

## Invariance controls, and what they actually measure

Two were requested. They are **not equivalent**, and the difference is the
point:

1. **Joint translation** — receptor, ligand, `--grid-center` and
   `--region` all shifted by the same vector. The physical system is
   unchanged, so the response should be unchanged up to grid alignment.
   This is a genuine invariance test and a second noise floor.
2. **Joint rotation** — receptor and ligand rotated together about the
   pocket centre, with the grid and probe array left as they are. This is
   **not** an invariance test of the physics: the FDTD grid is Cartesian
   and the probe array is generated by golden angle in grid coordinates,
   so neither rotates with the molecule. What it measures is
   **discretization anisotropy** — how much the answer depends on the
   molecule's orientation relative to the mesh. It is reported as such.

Crucially, test 2 bounds the artifact floor for the rotation experiment
itself: a rotational signal smaller than the joint-rotation spread is mesh
orientation dependence, not geometry sensing. This is a stricter floor
than the thread replicates and is likely to dominate them.

## Additional classical baselines

Added: `min_dist` (closest receptor-ligand heavy-atom distance),
`shape_comp` (a contact-shell complementarity proxy: pairs in the 3.3-5.0 Å
favourable shell divided by pairs closer than 3.3 Å, so good packing
without interpenetration scores high), and `coulomb` (a distance-dependent
screened electrostatic sum over the parsed pseudo-charges).

**AutoDock Vina remains unavailable** (no passwordless sudo), so
"unmodified Vina-generated candidates" and Vina scoring are still not run.
Symmetry-corrected RMSD is also not implemented; plain all-heavy-atom RMSD
is used and its weakness on near-symmetric arms stands as stated.

## Differential response structure

For each pose, the differential spectral response
`dY = Y_pose − Y_native` is formed over the 416-bin probe spectra. The
singular values of the stacked `dY` matrix are computed (Jacobi
eigendecomposition of the Gram matrix; there is no numpy here) and
reported as a normalized spectrum with the effective rank needed for 90%
and 99% of the energy, plus a **held-out check**: singular vectors fitted
on a random half of the poses, energy capture measured on the other half,
seed fixed. A low rank that only holds in-sample is overfitting, not
compressibility.

WaveLab's fingerprints are **power spectra — phase is discarded** before
anything reaches this analysis. The requested complex response with
amplitude and phase is therefore not available, and any rank found here is
a rank of magnitude responses only. Recording this as a limitation rather
than quietly computing the weaker thing.

## Note on the native pose

Per the reviewer: the native crystallographic pose is treated as an
experimental reference point, **not** as a presumed global energy minimum.
No pass criterion requires native to be extremal; its rank is reported as
an observation.
