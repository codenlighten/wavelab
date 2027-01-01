# Phase 9.9 — pose handling (review issue 5)

**Verdict: confirmed, and broader than reported. Relocation was
unconditional — there was no way to add a ligand at its own coordinates at
all. Now four explicit modes, recorded in every result file, with a
warning whenever a pose is replaced.**

This closes the last of the external review's six issues.

## The defect

```cpp
Vec<3> target = a.place_at;
if (!a.place_at_set) { target = receptor centroid; }   // no opt-out
shift = target - ligand_centroid;                       // always applied
```

The review described `--place-at` as relocating docked poses. It is worse
than that: there was **no path that preserved input coordinates**. Without
`--place-at` the ligand was moved to the *receptor centroid* — for a
protein, buried in the core rather than in any pocket. So a docked pose or
a ligand taken from its own co-crystal could only ever contribute its
internal conformation, and nothing in the output recorded that.

## How much it mattered, measured

`--place-at` displacement for the three 1HXB benchmark actives:

| active | source entry | displacement |
| --- | --- | ---: |
| saquinavir | 1HXB_ROC — **native to this receptor** | **1.85 Å** |
| indinavir | 1HSG_MK1 — different entry | 23.81 Å |
| XK263 | 1HVR_XK2 — different entry | 35.78 Å |

This cuts both ways, and the second row is why the benchmark was not
simply wrong:

* For the **native** ligand, relocation perturbed a pose that was already
  essentially correct, by 1.85 Å. Small, but it did overwrite real
  crystallographic placement with an approximation.
* For the **cross-entry** ligands, the coordinates are in their own
  entries' frames, 24–36 Å away. Honouring them would drop the ligand
  outside the pocket — possibly outside the grid. **Centering was the only
  available option**, and remains correct until the receptors are
  superposed into a common frame.

So the benchmark's choice was defensible; what was wrong was that it was
unavoidable, unrecorded and silent. The published numbers do not change —
the same placement is still used, now declared explicitly.

## The four modes

| mode | behaviour | use |
| --- | --- | --- |
| `--pose-mode keep` | coordinates untouched | native crystal pose |
| `--pose-mode keep` | coordinates untouched | docked (e.g. Vina) pose |
| `--pose-mode center` | centroid moved to `--place-at` | cross-entry ligands with no shared frame |
| `keep` + `--pose-rotate` / `--pose-translate` | controlled perturbation | pose-sensitivity experiments |

Native and docked are the same mechanism — honour the file — which is why
there are three flags rather than four modes.

Every fingerprint now records `pose_mode`, `pose_shift_A`,
`pose_rotate_deg` and `pose_translate_A`, so a result file always states
whether its pose was honoured or replaced.

Other behaviour:

* Any relocation over 1 Å prints a warning naming the displacement and
  `--pose-mode keep`.
* `--pose-mode keep` together with `--place-at` is **rejected** (exit 2)
  rather than silently resolved one way — they are contradictory
  instructions. The message points at `--region` for setting the focus.
* Rotation is about the atoms' own centroid, so orientation changes
  without translation; placement happens first, then perturbation.

The logic moved out of `wavecli` into `src/molecule/pose.hpp` so it could
be unit-tested — the same reason `drop_hydrogens` was moved to
`molecule/scene.hpp`.

## Tests

`tests/unit/test_pose.cpp`, twelve cases covering the reviewer's list:
coordinates preserved bit-exactly in keep mode; centering reproduces the
requested centroid; the no-target fallback is flagged; the
receptor-ligand relative frame survives keep mode; rotation is rigid and
centroid-preserving; 360° is the identity; two different perturbations
stay distinguishable; perturbation composes with centering in a defined
order; empty input is a no-op with no NaN centroid; and apo/bound grid
geometry.

Verified by reintroducing the defect (making relocation unconditional
again): **five cases fail**, including both load-bearing ones — "keep mode
preserves every imported coordinate exactly" and "keep mode preserves the
receptor-ligand coordinate frame".

> A verification error worth recording: the first check of this used
> `-tc="*pose*"`, which does **not** match "keep mode **preserves** every
> imported coordinate" — there is no "pose" substring in that name. The
> filter silently skipped the most important test and reported 3 failures
> instead of 5. Running the full suite is the reliable check; a name
> filter has to be verified to select what you think it selects.

## On apo/bound grid geometry

`R_E` divides a bound run by an apo one, so they must share a grid.
wavecli derives the origin from the atom bounding box **unless
`--grid-center` is given**, and adding a ligand changes that box — so
without an explicit centre the two runs can use different grids and the
ratio is not well defined. The benchmark passes `--grid-center` for every
run, so its numbers are safe; the test states the relationship, and the
flag's necessity is now documented rather than incidental.

## Not done: receptor superposition

The real fix for cross-entry ligands is to superpose the source receptors
onto the target and carry the ligand coordinates through that transform —
then `keep` would be correct for all three actives and the poses would be
real. That needs structural alignment (Kabsch on matched Cα atoms), which
is a separate piece of work and is not in this change.

## Reproduce

```sh
ctest --test-dir build -R pose

# native pose honoured
wavecli --dim 3 --pdb data/pdb/apo/1HXB_apo.pdb \
  --add-pdb data/ligands/extracted/1HXB_ROC.pdb --include-hetatm \
  --pose-mode keep --region 18.257,-0.023,11.416,7.0 ...

# deliberate centering, with the displacement reported
wavecli ... --pose-mode center --place-at 18.257,-0.023,11.416
```
