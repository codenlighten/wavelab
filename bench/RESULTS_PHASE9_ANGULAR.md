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

---

# Phase 9.5 — the size-matched control test

**Headline: on an unmatched decoy set the only features that reach
statistical significance are the size-correlated ones — and ligand size
itself is significant. On a size-matched set nothing reaches significance,
including size. There is no demonstrated discrimination beyond molecular
size. The design is also only powered to detect near-perfect separation,
which is its own finding.**

This is the WL-012 experiment ("compare wave descriptors against atom
count") run directly, after Phase 8.3b found ρ(R_E, size) = +0.976.

## Two methodology bugs fixed first

### Hydrogens were only on one side

Ligands extracted from PDB co-crystals carry **no hydrogens**. PubChem 3D
conformers are **45–50% hydrogen by atom count**:

| ligand | source | total atoms | heavy | H |
| --- | --- | ---: | ---: | ---: |
| benzene | SDF decoy | 12 | 6 | 6 |
| glucose | SDF decoy | 24 | 12 | 12 |
| caffeine | SDF decoy | 24 | 14 | 10 |
| saquinavir | PDB active | 49 | 49 | 0 |
| benzamidine | PDB active | 9 | 9 | 0 |

The medium is built by splatting atom density, so every active-vs-decoy
comparison in Phases 7–9 gave decoys substantially more splatted material
per heavy atom. `--no-hydrogens` drops Z == 1 at parse time, before
centroid math, so `--place-at` centers the heavy-atom centroid.

### The decoy set could not be size-matched at all

The in-repo decoys span 6–14 heavy atoms; the actives span 9–49. For HIV-1
protease (45–49) the nearest available decoy was ~30 atoms away.
`bench/fetch_decoys.py` builds a 35-compound pool (7–49 heavy) from PubChem
with unrelated primary targets, and the matcher counts atoms from the
downloaded files rather than trusting any expected value.

| target | active (heavy) | matched decoys (heavy) | mean size gap |
| --- | --- | --- | ---: |
| 3PTB | benzamidine (9) | benzamide (9), benzoic acid (9), nicotinamide (9) | **0.00** |
| 1STP | biotin (16) | ibuprofen (15), naproxen (17), tryptophan (15) | 0.33 |
| 1HXB | saquinavir (49), indinavir (45), XK263 (46) | itraconazole (49), stachyose (45), acarbose (44), cefoperazone (44), novobiocin (44), reserpine (44), diosmin (43) | 1.95 |

3PTB is the sharpest control available: **benzamide is benzamidine's
scaffold with the charged amidine replaced by a neutral amide** — same
ring, same atom count, no Asp189 salt bridge.

## Exact permutation test

With 3 actives and 7 decoys, AUC moves in steps of 1/21 and an AUC alone
means little. `bench/permutation_test.py` enumerates all C(10,3) = 120
label assignments and reports an exact p-value. Direction-fitted features
use max(AUC, 1−AUC) for both the observed value and the null, so fitting
the direction inflates neither preferentially. **Ligand heavy-atom count
is carried as a control metric**: on a properly matched set it should be
indistinguishable from chance.

### 1HXB — unmatched decoys (the historical setup)

> **Superseded in Phase 9.7.** This table was produced *before*
> `--no-hydrogens` existed, while the size-matched table below was
> produced after it. The two therefore differed in hydrogen handling as
> well as in size matching, which confounds exactly the comparison the
> section is making. Phase 9.7 re-ran both under identical settings; the
> corrected table is there. The conclusions are unchanged — the
> significant features are still only the size-correlated ones, and the
> control is still significant — but read the Phase 9.7 table, not this
> one.

| metric | AUC | p_exact | |
| --- | ---: | ---: | --- |
| cos_v1 | 0.600 | 0.393 | |
| cos_v2 | 0.667 | 0.286 | |
| regional R_E | 1.000 | **0.018** | significant |
| angular_anisotropy | 0.533 | 1.000 | |
| angular_entropy_norm | 0.667 | 0.571 | |
| spectral_centroid_spread | 1.000 | **0.036** | significant |
| **lig_atoms (CONTROL)** | **1.000** | **0.036** | **significant** |

Exactly two features clear α = 0.05 — and **ligand atom count clears it
too**. The features that "work" are the features that track the control.

### 1HXB — size-matched decoys

| metric | AUC | p_exact | |
| --- | ---: | ---: | --- |
| cos_v1 | 0.524 | 0.500 | |
| cos_v2 | 0.762 | 0.133 | |
| regional R_E | 0.810 | 0.092 | |
| angular_anisotropy | 0.571 | 0.833 | |
| angular_entropy_norm | 0.667 | 0.517 | |
| spectral_centroid_spread | 0.810 | 0.183 | |
| **lig_atoms (CONTROL)** | 0.857 | 0.108 | |

Nothing is significant. Significance was *attainable* — the smallest
reachable p on this design is 0.0083 — so this is a real negative, not a
test that could never have fired.

Rank correlation with ligand size collapsed as intended:

| metric | ρ unmatched | ρ matched |
| --- | ---: | ---: |
| regional R_E | +0.976 | **+0.091** |
| cos_v2 | +0.714 | +0.055 |
| spectral_centroid_spread | −0.905 | −0.103 |

## Reading it honestly

1. **The prior "AUC 1.000" results are explained by size.** On the
   unmatched set, size itself separates actives from decoys significantly,
   and the only significant features are the size-correlated ones. Remove
   the size difference and R_E drops 1.000 → 0.810 and stops being
   significant.

2. **No signal beyond size has been demonstrated.** R_E at p = 0.092 and
   cos_v2 at p = 0.133 are suggestive, not significant. Both could still
   be residual size: matching left the actives slightly larger (46.7 vs
   44.7 mean heavy atoms) and the control still sits at AUC 0.857,
   p = 0.108. Until the control is flat, nothing above it can be
   attributed to chemistry.

3. **This design can only detect a near-perfect separator — that is the
   binding limitation.** With 3 actives, p ≤ 0.05 requires AUC ≳ 0.95. A
   genuine moderate effect (AUC 0.7–0.8) is *undetectable here no matter
   how many decoys are added*. The constraint is the number of actives,
   i.e. co-crystal structures per target, not decoys or compute. 3PTB and
   1STP have one active each, where the smallest attainable p is 0.25 —
   those targets cannot produce evidence at all in this framework.

## What would actually move this

* **More actives per target.** 8–10 known inhibitors with distinct
  scaffolds per target would bring the detectable effect size down to
  something a real descriptor might plausibly achieve. This is a
  data-acquisition task (PDBbind / BindingDB / ChEMBL), not an engine task,
  and it gates every discrimination claim wavelab can make.
* **Confirmed inactives, not assumed ones.** These decoys are "not known
  inhibitors of this target", which is weaker than experimentally
  confirmed inactive. LIT-PCBA or DUD-E property-matched sets would fix
  both this and the matching tolerance.
* **Real partial charges.** Still the untested chemistry lever. Note the
  engine barely separates benzamide from benzoic acid (cos_v1 0.906903 vs
  0.906899, a 4e-6 difference) — an N→O swap with identical geometry. With
  per-element pseudo-charges that is close to the expected behaviour, and
  it is exactly the kind of distinction binding specificity depends on.

## Reproduce

```sh
python3 bench/fetch_decoys.py --out data/ligands/pool
python3 bench/angular_benchmark.py --root . \
  --nx 112 --ny 112 --nz 112 --dx 0.85 --steps 1200 --probes 26 \
  --match-size --match-tol 3 --match-per-active 3 \
  --json-out /tmp/matched.json
python3 bench/permutation_test.py /tmp/matched.json --target 1HXB
```

`--keep-hydrogens` reproduces the hydrogen-biased comparison;
omit `--match-size` for the unmatched decoy set.

---

# Phase 9.6 — thread determinism (review issue 3)

**Verdict: the defect is real, the diagnosis was backwards, and it does not
affect any conclusion in this document.**

The review predicted that OpenMP reductions make entropy thread-dependent.
Tested directly: one scene (1HXB apo + itraconazole, 112³, 1200 steps,
26 probes) run at `OMP_NUM_THREADS` ∈ {1, 2, 3, 4, 6, 8, 12}.

## It is real

No two thread counts produce byte-identical output. Relative spread across
thread counts, against float epsilon ≈ 1.2e-07:

| scalar | max relative drift |
| --- | ---: |
| `focus_score` | 9.29e-04 |
| `total_energy` | 8.74e-04 |
| `entropy` | 1.25e-04 |
| `regional_energy` | 8.96e-07 |
| `angular_anisotropy` | **0** |
| `angular_entropy`, `angular_entropy_norm` | **0** |
| `spectral_centroid_spread` | **0** |
| full 416-value spectral vector | **0** |

All four nonzero entries are orders of magnitude above float epsilon, so
this is accumulated reduction error, not last-bit rounding.

## The diagnosis was backwards

It is not a race, and the parallel results are not the corrupted ones. A
double-precision reference build (`-DWAVELAB_DOUBLE_PRECISION=ON`) agrees
to every printed digit between 1 and 12 threads.

> **Corrected in Phase 9.7.** This section originally called the double
> build "perfectly thread-stable — every scalar agrees to 0.000e+00".
> That was read off wavecli's JSON, which carries ~9 significant digits.
> Unit tests that compare in-memory values show the double build still
> drifts by ~5e-12 relative, because when `Real` is already `double`
> there is no headroom left for a wider accumulator. Thread-stable to
> printed precision, not bit-exact.

Measuring each float thread count against that reference:

| scalar | err at T=1 | best T | err at best T |
| --- | ---: | --- | ---: |
| `total_energy` | 6.22e-04 | T=2 | 6.31e-05 |
| `focus_score` | 9.85e-04 | T=6 | 5.52e-05 |
| `entropy` | 1.33e-04 | T=6 | 7.38e-06 |

**Single-threaded is the least accurate configuration in every case**, by
up to 10×. Serial summation accumulates error over 1.4M float additions;
an OpenMP reduction forms a tree of partial sums, which is numerically
*better*. So the "nondeterminism" is a set of answers that are all closer
to the truth than the serial one.

`regional_energy` behaves differently: every thread count sits at
~3.32e-04 from the reference. That error is float-vs-double representation
of a small-region sum, essentially independent of thread count — which is
why its thread drift (8.96e-07) is three orders below its precision bias.

## Why it changes nothing here

Every feature used for discrimination is either bit-identical across
thread counts (all angular features, the whole spectral vector, hence
every cosine) or drifts far below the gaps it must resolve:

| feature | thread drift | relative active/decoy gap | drift as fraction of gap |
| --- | ---: | ---: | ---: |
| `angular_anisotropy` | 0 | 2.50e-01 | 0 |
| `angular_entropy_norm` | 0 | 4.53e-01 | 0 |
| `regional_energy` | 8.96e-07 | 4.20e-02 | 2.1e-05 |

The angular features are immune because `score/probe_array.hpp` is
deliberately serial. The AUCs and p-values in Phase 9.5 are reproducible
regardless of thread count.

## Fix found along the way

`-DWAVELAB_DOUBLE_PRECISION=ON` **did not compile at all**, so the option
was unusable and untested:

* `apps/wavecli/main.cpp` parsed coordinates with `sscanf("%g")` into
  `Real*` at four sites. `%g` writes a `float`; when `Real` is `double`
  that is undefined behaviour. Now parsed as `double` with `%lf` and
  narrowed explicitly. Three sites predate this work; `--grid-center` was
  added by it, copying the existing pattern.
* `tests/unit/test_similarity.cpp` hardcoded `Field<float,2>` while
  passing it to `Real`-typed functions. Now follows `Real`.
  (`test_field.cpp` instantiates both precisions on purpose — left alone.)

Both builds now compile clean under `-Werror` and pass: 88/88 float,
87/87 double (the difference is `wavelab_python_smoke`, which only the
float build was configured with, not a precision effect).

## Fixed in Phase 9.7

The reductions now accumulate in `Accum` (always `double`). See below.

## Reproduce

```sh
C=18.257,-0.023,11.416
for T in 1 2 4 8 12; do
  OMP_NUM_THREADS=$T ./build/bin/wavecli --dim 3 \
    --pdb data/pdb/apo/1HXB_apo.pdb --region $C,7.0 --grid-center $C \
    --add-sdf data/ligands/pool/itraconazole.sdf --place-at $C \
    --no-hydrogens --probes 26 --pulse --beta-rho 0.030 --beta-q 0.015 \
    --nx 112 --ny 112 --nz 112 --dx 0.85 --freq 2.0 --steps 1200 \
    -o /tmp/t$T.json
done
```

---

# Phase 9.7 — double accumulators, and a clean re-run

Implements the Phase 9.6 recommendation and corrects two errors it exposed
in what was written above.

## The change

`Accum` (in `core/types.hpp`) is now the type of every whole-field
reduction in `score/` — 13 sites across `energy.hpp`, `entropy.hpp` and
`similarity.hpp`. It is **always `double`**, even when `Real` is `float`.
The fields themselves stay `Real`, so memory traffic and cache behaviour
do not change; only the running total is widened.

Result, on the Phase 9.6 scene:

| scalar | drift before | drift after |
| --- | ---: | ---: |
| `focus_score` | 9.29e-04 | **0** |
| `total_energy` | 8.74e-04 | **0** |
| `entropy` | 1.25e-04 | **0** |
| `regional_energy` | 8.96e-07 | **0** |

Every scalar, and the whole 416-value spectral vector, is now
byte-identical across 1–12 threads in the default build. Accuracy against
the double-precision reference improved too: `entropy` 14× closer,
`focus_score` 14× closer, `total_energy` 2× closer. `regional_energy` is
unchanged at ~3.3e-04 from the reference — its error is float
representation of the field, which no accumulator can fix.

## Correction 1: the predicted table churn did not happen

Phase 9.6 declined to make this change because it "shifts every published
scalar at the ~1e-4 level, which means regenerating the results tables".
Re-running the size-matched benchmark under identical settings with only
`Accum` changed:

* largest relative change in **any** per-candidate feature: **3.19e-07**
* AUCs changed on any target: **none**
* p-values changed: **none**

The ~1e-4 figure applied to `total_energy`, `entropy` and `focus_score` —
whole-field sums that the benchmark does not use for discrimination. The
features it does use come from 26 probe time series and a 7 Å regional
box, which are far too small to accumulate that error. The caution was
mis-aimed; the tables stand unchanged.

## Correction 2: the unmatched table was hydrogen-biased

More serious, and a flaw in Phase 9.5 rather than in the engine. Its
"unmatched decoys" table came from a run made *before* `--no-hydrogens`
existed; the size-matched table came from a run made after. So that
comparison differed in hydrogen handling as well as in size matching —
the exact confound Phase 9.5 was written to remove.

Both re-run under identical settings (`--no-hydrogens`, 112³, 1200 steps,
26 probes), 1HXB:

| metric | unmatched AUC | p | matched AUC | p |
| --- | ---: | ---: | ---: | ---: |
| cos_v1 | 0.467 | 0.607 | 0.524 | 0.500 |
| cos_v2 | 0.667 | 0.286 | 0.762 | 0.133 |
| regional R_E | 1.000 | **0.018** | 0.810 | 0.092 |
| angular_anisotropy | 0.600 | 0.786 | 0.571 | 0.833 |
| angular_entropy_norm | 0.600 | 0.786 | 0.667 | 0.517 |
| spectral_centroid_spread | 1.000 | **0.036** | 0.810 | 0.183 |
| **lig_atoms (CONTROL)** | **1.000** | **0.036** | 0.857 | 0.108 |

**The conclusion is unchanged and now rests on a clean comparison.** On
unmatched decoys the only significant features are the two size-correlated
ones, and ligand atom count is itself significant. Size-match the decoys
and nothing is significant, including the control. Removing the hydrogen
bias moved three non-significant features (`cos_v1` 0.600 → 0.467,
`angular_anisotropy` 0.533 → 0.600, `angular_entropy_norm` 0.667 → 0.600)
and left every significant result where it was.

## Correction 3: the double build is not bit-exact

Phase 9.6 called the double-precision build "perfectly thread-stable —
every scalar agrees to 0.000e+00". That was read off wavecli's JSON, which
prints ~9 significant digits. Comparing in-memory values in unit tests
shows it still drifts by ~5e-12 relative: when `Real` is already `double`,
`Accum` cannot be wider, so summation order still perturbs the last bits.
Thread-stable to printed precision, not bit-exact. The default float build
*is* bit-exact, because there the accumulator has ~29 bits of headroom
over the result.

## Regression tests

`tests/unit/test_reduction_determinism.cpp`: five reductions, each run at
1/2/3/5/8 threads, asserting agreement — bit-exact where `Accum` is wider
than `Real`, within 1e-9 where it is not.

Two notes on building a test that can actually fail, since the first two
attempts could not:

* **A pseudo-random field does not work.** Values spread over 1e-6..1e1
  are lost whatever the grouping, so order stops mattering; that version
  passed with the bug deliberately reintroduced. The tests now use the
  textbook worst case — one huge value among a sea of equal small ones —
  where a serial loop discards every small term and a parallel one does
  not.
* **Derived quantities need the derived value to be adversarial.** Filling
  the input field that way leaves `total_energy_3d` summing ~0 everywhere
  but one cell, and sends `shape_complementarity`'s leading term to ~3e17
  where the rest vanish regardless. Both passed with the bug present until
  the fields were reshaped so the per-cell quantity carried the structure.

Each test was verified to **fail** against a build with `Accum = Real`
(and `-DWAVELAB_WERROR=OFF`, since the narrowed accumulator trips
`-Werror=double-promotion`) and to pass with the fix, in both precisions.

Suite: 94/94 float, 93/93 double, all passing.
