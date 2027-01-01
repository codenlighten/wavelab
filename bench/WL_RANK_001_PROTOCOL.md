# WL-RANK-001 — Cross-Ligand Ranking Beyond Size

**FROZEN before any result.** Committed before `bench/rank001_experiment.py`
was first run.

## Why this experiment

WL-INFO-001 returned a clean negative: against ligand RMSD, with six steric
descriptors in the model, the fingerprint adds nothing. But RMSD is a
geometric quantity and the descriptors are geometric measures — they explain
77% of its rank variance, so there was almost no headroom to begin with.

Cross-ligand ranking is the target with headroom. It is also where Phase 9.7
found the project's most damaging result: **every feature that separated
actives from decoys was a size proxy, and every size-decoupled feature failed
to separate.**

| Phase 9.7, 1HXB, 3 actives + 5 decoys | AUC | ρ with heavy-atom count |
|---|---:|---:|
| regional R_E | 1.000 | **+0.976** |
| spectral_centroid_spread | 1.000* | **−0.905** |
| cosine v2 (26 probes) | 0.667 | +0.262 |
| angular_entropy_norm | 0.667* | +0.119 |
| angular_anisotropy | 0.533* | +0.095 |

`*` direction-fitted on the evaluation set in 9.7 — an optimistic upper
bound, not measured skill.

Those numbers were taken at a **non-propagating excitation** (WL-INV-002) and
through probes **half a cell off the medium's lattice**. This experiment asks
whether a resolved, correctly sampled interrogation separates binders from
size — the question 9.7 could not fairly answer.

## Design

Target **1HXB** (HIV-1 protease) only. It is the one target with three
distinct active scaffolds; 3PTB and 1STP have a single active each, which
makes cosine AUC tautological, and 9.7 already showed their angular features
flip sign against 1HXB.

**Candidates: 43.**
- 3 actives: saquinavir (49 heavy atoms), indinavir (45), XK263 (46).
- 40 decoys: the 35-molecule PubChem pool plus the 5 in-repo decoys.

Every candidate — active and decoy alike — is placed at the pocket centroid
(`--pose-mode center`). The pool decoys have no docked pose, so giving the
crystal actives their native pose would hand them an advantage unrelated to
the fingerprint. This repeats the 9.7 choice deliberately.

**"Decoy" means "not a known inhibitor of this target"** — drugs and natural
products with unrelated primary targets. None is a confirmed inactive.
Property-matched confirmed inactives (LIT-PCBA) remain the stronger design
and are still future work.

**Three excitations**, corrected harness throughout (`--cell-centred`,
`--probe-interp`, harmonic source at half-integer cell offsets,
`--band-range` f/4…4f):

| label | N_local | f |
|---|---:|---:|
| legacy | — | 2.0000 (non-propagating; control) |
| N06 | 6 | 0.06865 |
| N08 | 8 | 0.05148 |

The legacy row is **not** a bit-exact reproduction of 9.7, which used a pulse
source. It is the same *frequency* under the same corrected harness, so that
excitation and harness are not confounded.

## The size-matched set

Decoys within **±3 heavy atoms** of any active, i.e. 42–52: etoposide (42),
diosmin (43), ergotamine (43), hesperidin (43), irinotecan (43), rutin (43),
acarbose (44), cefoperazone (44), novobiocin (44), reserpine (44),
stachyose (45), itraconazole (49) — **12 decoys**, 3 actives, 36 pairs.

**Recorded in advance: the pool has a size gap.** There is no molecule
between 25 and 41 heavy atoms. So the full 43-candidate set is bimodal, and
a correlation with size computed across it is inflated by that gap. The
full-set correlation is therefore a *diagnostic*, not the test; the
size-matched subset is the test.

## Features

`regional_energy`, `cos_v2_to_native`, `angular_anisotropy`,
`angular_entropy_norm`, `spectral_centroid_spread`, `focus_score`,
`total_energy`, `entropy` — the same eight as WL-INFO-001.

`cos_v2_to_native` here means cosine to the **saquinavir** fingerprint, so
saquinavir itself is excluded from any AUC involving that feature (its value
is 1 by construction).

## Direction handling

Phase 9.7 fitted feature directions on its own evaluation set, which inflates
AUC. This experiment does not repeat that. The statistic is

    AUC_2 = max(AUC, 1 - AUC)

and the **permutation null takes the same maximum**, so the cost of choosing
a direction is paid inside the null distribution rather than ignored.
Exact permutation over all C(15,3) = 455 label assignments on the matched
set; Holm correction across the eight features.

## Frozen pass marks

- **R1 (separation).** Some feature, on the **size-matched** set, at N06 or
  N08, with **AUC_2 ≥ 0.75** and **Holm-adjusted exact p < 0.05**.
- **R2 (not size).** That same feature has **|ρ with heavy-atom count| ≤ 0.50**
  on the full 43-candidate set.

Both are required. A feature that passes R1 by being size in disguise fails
R2, which is exactly the trap 9.7 fell into.

## Secondary, also frozen

- **S1 (resolution).** Whether N06/N08 differ from the legacy f = 2.0 control.
- **S2 (full set).** AUC_2 on all 43 candidates, reported with the size-gap
  caveat.
- **S3 (descriptor control).** Partial correlation of each feature with the
  active/decoy label controlling heavy-atom count and the six steric
  descriptors. With 3 actives this is badly underpowered; it is reported as
  descriptive and cannot carry a pass.
- **S4 (frequency agreement).** Whether N06 and N08 agree, as in WL-INFO-001,
  where they did not.

## Reporting rule

Every feature's AUC_2, exact p, Holm p and ρ with size is reported at all
three excitations, pass or fail. If R1 passes and R2 fails, the result is
reported as **"size in disguise, again"**, not as a success.

## Not addressed

Other targets. Docked rather than centroid-placed poses. Confirmed inactives.
Affinity values — the label is binary and literature-derived. Phase. Whether
`--cell-centred` becomes the default.
