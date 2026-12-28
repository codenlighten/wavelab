# Phase 8.3b — multi-probe angular fingerprints (Fingerprint v2)

**Headline: the deferred multi-probe hypothesis does not rescue binding
discrimination, and we can now say so with a control rather than a
suspicion. The features that discriminate are size proxies; the features
that are not size proxies do not discriminate.**

This closes the "multi-probe spectra" direction named three times as
future work in `RESULTS_PHASE8.md` (8.3b, and again under both the 9.2
and 9.4 follow-ups).

## What was built

`src/score/probe_array.hpp` — an array of probes on a Fibonacci sphere
(3D) or circle (2D) about the pocket, with features designed to be
**invariant under uniform attenuation**, since uniform attenuation is
exactly the atom-count signal that swamped Phases 8–9:

| feature | definition | invariant under E → αE |
| --- | --- | --- |
| `angular_anisotropy` | std(E_p) / mean(E_p) | yes |
| `angular_entropy` / `_norm` | −Σ q ln q, q = E/ΣE (÷ ln n) | yes |
| `spectral_centroid_spread` | std over probes of Σf·P/ΣP | yes |
| `angular` vector | E_p / mean(E) | yes |

Fingerprint schema bumped to **v2**: `spectral` may now hold `n_probes ×
n_bands` per-probe spectra laid out probe-major, described by a `probes`
block. v1 files still parse (no `probes` block → single-probe layout),
so existing prototypes remain usable.

Invariance is unit-tested, not merely asserted: scaling every probe's
energy by 1e-3 … 1e3 leaves each feature unchanged, and two scenes
differing only by a global factor of 1000 produce *identical* per-probe
normalized fingerprints.

## Method

Every candidate runs through BOTH configurations on identical geometry,
so only the measurement differs:

* **v1** — `--probes 1` (historical single probe)
* **v2** — `--probes 26 --probe-normalize`

Grid 112³, dx 0.85 Å, 1200 steps, pulse source, β_rho 0.5, β_q 0.5,
region half-width 7 Å, probe radius 7 Å, grid centered on the pocket.

Poses: every candidate — active and decoy — placed at the binding-site
centroid. **No docking.** This differs deliberately from the Phase 8.6
benchmark, which Vina-docked the decoys. It removes docking as a
confound, at the cost of realism, so absolute numbers here are NOT
comparable to 8.6/9.1 — only the v1-vs-v2 contrast within this run is.

## Two geometry bugs found by running it

### Probes (and pockets) were sitting inside the PML

The grid origin was the scene bounding-box minimum, so the pocket landed
wherever the protein's extent put it. With a 20-cell PML the 64³/0.85 Å
box has only a **20.4 Å undamped interior**, and measurements landed in
the absorbing sponge:

| target | protein atoms in PML | probes in PML (r = 7 Å, n = 26) |
| --- | --- | --- |
| 1HXB | 76.9% | 9/26 |
| 3PTB | 76.4% | 4/26 |
| 1STP | 72.1% | **18/26, plus the pocket center itself** |

**A first run of this benchmark at 64³ was invalidated by this and its
numbers are withdrawn.** It reported 1HXB cosine AUC improving 0.200 →
0.733 from v1 to v2; on clean geometry that improvement is 0.600 → 0.667,
i.e. one pair in fifteen. The apparent win was mostly PML contamination.

Fixed by `--grid-center X,Y,Z`, which centers the domain on the pocket.
At 112³ centered this way, ~100% of protein atoms are in the clean
interior with 0% outside the grid (64³: 20–35% clean). `wavecli` now
counts `probes_in_pml` and `probes_silent` and warns on both.

### Probes the wave never reached

At the Phase 9.4 setting of 150 steps, **16 of 26 probes recorded exactly
zero** — the wavefront had not arrived. The angular features were
measuring wavefront arrival, which looks entirely plausible in the
output. All probes are live from ~300 steps; features converge by ~1200.
Now counted and warned about rather than silently believed.

## Results (clean geometry, 0 silent probes, 0 probes in PML)

### 1HXB / HIV-1 protease — the only non-tautological target

3 actives (saquinavir, indinavir, XK263), 5 decoys, 15 pairs.
AUC resolution is 1/15 = 0.067.

| kind | candidate | lig. atoms | cos_v1 | cos_v2 | R_E | anis | H_norm | spread |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ACTIVE | XK263 | 46 | 0.551 | 0.925 | 0.305 | 3.602 | 0.300 | 0.0596 |
| decoy | caffeine | 24 | 0.550 | 0.907 | 0.431 | 2.504 | 0.486 | 0.0677 |
| decoy | acetaminophen | 20 | 0.642 | 0.900 | 0.517 | 2.429 | 0.504 | 0.0682 |
| ACTIVE | indinavir | 45 | 0.967 | 0.894 | 0.326 | 2.489 | 0.508 | 0.0642 |
| decoy | aspirin | 21 | 0.589 | 0.891 | 0.451 | 2.606 | 0.499 | 0.0649 |
| ACTIVE | saquinavir | 49 | 0.943 | 0.886 | 0.133 | 1.324 | 0.804 | 0.0269 |
| decoy | glucose | 24 | 0.580 | 0.886 | 0.449 | 2.464 | 0.488 | 0.0681 |
| decoy | benzene | 12 | 0.991 | 0.884 | 0.611 | 2.456 | 0.491 | 0.0687 |

| metric | AUC | ρ with ligand atom count |
| --- | ---: | ---: |
| cosine v1 (single probe) | 0.600 | −0.214 |
| cosine v2 (26 probes) | 0.667 | +0.262 |
| regional R_E | **1.000** | **+0.976** |
| angular_anisotropy | 0.533* | +0.095 |
| angular_entropy_norm | 0.667* | +0.119 |
| spectral_centroid_spread | **1.000*** | **−0.905** |

`*` direction-fitted on the evaluation set — an optimistic upper bound,
not measured skill.

### The central finding

Read the two columns together. **Every feature that separates actives
from decoys is strongly rank-correlated with ligand size, and every
feature that is size-decoupled fails to separate.**

* `R_E` scores a perfect AUC 1.000 with ρ = **+0.976**. Phase 9.1's
  headline "AUC_R_E 1.000" is, to within one swapped pair, a ranking of
  the candidates by atom count. The suspicion recorded in 9.1/9.2/9.4 is
  now a measurement.
* `spectral_centroid_spread` also scores 1.000 — and is ρ = **−0.905**
  with size. It is size in disguise, not a new observable.
* `angular_anisotropy` is genuinely size-decoupled (ρ = +0.095) — the
  design goal was met — and its AUC is 0.533, i.e. chance.

The angular features also flip sign between targets: on 3PTB
ρ(anisotropy, size) = −0.886 while on 1HXB it is +0.095, and
ρ(H_norm, size) is +0.943 on 3PTB against +0.119 on 1HXB. A feature
tracking a consistent binding property would not do that.

### 3PTB and 1STP

Both have a single active, so the prototype IS that active and both
cosine AUCs are 1.000 by construction. They carry no information and are
reported only for completeness. Worth noting: on 3PTB `R_E` scores
**0.000** — benzamidine, the real inhibitor, perturbs the pocket *least*
of all six candidates, being also the smallest at 9 atoms. Same mechanism
as above, with the sign that happens to be unflattering.

## What this rules out, and what is left

Ruled out: **more probes are not the answer.** The angular pattern of the
scattered field, measured over 26 directions at the pocket boundary with
the current chemistry (density + per-element pseudo-charges), does not
contain actives-vs-decoys information at this grid and source
configuration. Adding probes to a measurement that lacks the physics does
not create it.

What the evidence actually points at: the engine's *chemistry*, not its
*measurement geometry*. Phases 8–9 have now varied source position,
resolution, region, and probe count, and every configuration reduced to
atom density. The remaining untested lever is the one the engine has
never had — real partial charges (Gasteiger or QM) in place of
per-element pseudo-charges, so polarity can distinguish "amidine that
protonates and hydrogen-bonds to Asp189" from "benzene that does not".
Until then, hydrogen-bond geometry, π-stacking, and shape
complementarity are simply absent from the medium, and no fingerprint
can report what the medium does not encode.

**Any future wavelab feature should be reported with its ρ against atom
count beside its AUC.** On this evidence an AUC without that control
cannot be interpreted.

## Reproduce

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DWAVELAB_BUILD_GUI=OFF
cmake --build build -j
python3 bench/angular_benchmark.py --root . \
  --nx 112 --ny 112 --nz 112 --dx 0.85 --steps 1200 --probes 26
```

~40 min for all three targets on 12 CPU threads (60 wavecli runs).
Pass `--no-grid-center` to reproduce the withdrawn PML-contaminated
geometry.

## Caveats

* 3 actives × 5 decoys = 15 pairs on one informative target. AUC
  resolution 0.067. These are small-sample results and the
  direction-fitted columns are upper bounds, not skill estimates.
* Decoys are generic small molecules, not property-matched inactives.
  A size-matched decoy set would test the size-proxy conclusion far
  more sharply and is the obvious next benchmark.
* Centroid placement, not docked poses (see Method).
* Numbers produced with the CPU 3D backend before the anisotropic-spacing
  stencil fix landed; `dx` is uniform throughout, where that fix is
  mathematically a no-op (verified by a cubic-grid regression test).
