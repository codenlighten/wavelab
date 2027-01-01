# WL-RANK-001 — Results

Protocol: [`WL_RANK_001_PROTOCOL.md`](WL_RANK_001_PROTOCOL.md), frozen before
any run. 129 runs (43 candidates × 3 excitations), all clean. Exact
permutation over all 455 label assignments on the size-matched set.
Full output: `bench/wl_rank_001_analysis.txt`.

---

## Verdict: FAIL — size in disguise, again

| mark | requirement | result |
|---|---|---|
| **R1** (separation) | AUC₂ ≥ 0.75, Holm p < 0.05, matched set | **PASS** — `total_energy`, N08, AUC₂ = **1.000**, Holm p = 0.035 |
| **R2** (not size) | \|ρ with heavy-atom count\| ≤ 0.50 | **FAIL** — ρ = **+0.751** |

A wave feature achieves *perfect* separation of the three actives from all
twelve size-matched decoys. It is also the feature most strongly correlated
with ligand size. The protocol's reporting rule names this outcome exactly:
R1 without R2 is "size in disguise, again", not a success.

## A correction to my own harness, first

**The first 129 runs of this experiment were discarded.** `--pose-mode center`
without `--place-at` sends the added atoms to the **receptor centroid**, which
for 1HXB sits **5.37 Å from the pocket centre** — away from the probe sphere,
away from the scoring region, and away from the position at which the
classical descriptors were being computed. Every candidate was displaced
identically, so the comparison was internally consistent, but it was not a
measurement of the pocket, and the wave features and the control descriptors
described geometries 5.37 Å apart.

Phase 9.7's benchmark passed `--place-at` correctly
(`bench/angular_benchmark.py:334`). The omission was mine, introduced in this
runner. All results below are from the corrected re-run.

## Results

**The classical descriptors separate this set well, and cheaply:**

| descriptor | AUC₂ (matched) | exact p |
|---|---:|---:|
| coulomb_crude | **0.972** | 0.0088 |
| shape_comp | **0.944** | 0.0176 |
| **heavy-atom count** | **0.917** | 0.0374 |
| clash | 0.861 | 0.0703 |
| contacts | 0.833 | 0.1011 |
| min_dist | 0.583 | 0.7341 |
| lj | 0.528 | 0.9451 |

**Wave features, size-matched set:**

| feature | legacy | N06 | N08 | ρ(size), full set |
|---|---:|---:|---:|---:|
| total_energy | 0.556 | 0.944 | **1.000** | **+0.751** |
| regional_energy | 0.806 | 0.861 | 0.889 | **+0.928** |
| angular_anisotropy | 0.611 | 0.889 | 0.639 | +0.453 |
| angular_entropy_norm | 0.611 | 0.889 | 0.667 | −0.341 |
| cos_v2_to_native | 0.542 | 0.875 | 0.500 | −0.107 |
| focus_score | 0.556 | 0.694 | 0.611 | +0.697 |
| entropy | 0.528 | 0.694 | 0.611 | +0.159 |
| spectral_centroid_spread | 0.528 | 0.611 | 0.583 | −0.196 |

Only `total_energy` at N08 survives the Holm correction (p = 0.035); every
other exact p is ≥ 0.048 raw and ≥ 0.14 adjusted.

## Why the size matching did not work

**The matched set is still separated by raw atom count at AUC₂ = 0.917,
exact p = 0.037.** Matching to ±3 heavy atoms was supposed to remove size as
a discriminator and did not, because the pool cannot supply the needed
decoys: the actives are at 45, 46 and 49 heavy atoms, while eleven of the
twelve matched decoys are at 42–45 and the twelfth is at 49. The actives sit
at the top of the matched range, so size still orders the set.

This is a **design limitation discovered by the experiment, not a result
about the engine**. A fair test needs decoys at 45–50 heavy atoms — the pool
has exactly one — and ideally confirmed inactives rather than
"not a known inhibitor". The frozen protocol recorded the pool's size gap
(nothing between 25 and 41 heavy atoms) in advance; it did not anticipate
that the gap would also hollow out the matched window itself.

So R2's full-set correlation is not the only problem. Even inside the matched
set, where size was supposed to be controlled, it is not.

## What did change with resolution

`total_energy` rises **monotonically** with resolution — 0.556 → 0.944 →
1.000 across legacy, N06, N08 — and `regional_energy` does the same, 0.806 →
0.861 → 0.889. This is the **first monotone resolution effect measured
anywhere in this project**; WL-INV-002 found none under grid refinement and
WL-INFO-001's two excitations disagreed outright.

It is a genuine observation and it is also not evidence of chemistry: the
feature it strengthens is the one most confounded with size. The most
economical reading is that a resolved wave measures ligand volume *better*
than an unresolved one, which is progress in metrology and not in
discrimination.

The two resolved excitations also agree much better here than in
WL-INFO-001: Spearman +0.630 across the eight features, against +0.167 there.

## Honest limits on the headline number

- **Three actives.** AUC₂ = 1.000 means three molecules beat twelve. One
  swapped pair drops it to 0.972. The exact p of 0.0044 is 2/455 — the
  smallest attainable value is 1/455 = 0.0022, so this is near the floor of
  what the design can resolve, not a strong p.
- **Direction was not fitted**, unlike Phase 9.7: the statistic is
  max(AUC, 1−AUC) and the permutation null takes the same maximum, so
  choosing a direction is paid for inside the null. This is why several
  features that 9.7 reported at 1.000 sit near 0.6 here.
- **`coulomb_crude` beats every wave feature except one**, at a lower p
  (0.0088 vs 0.0044 — comparable), for a few microseconds of arithmetic
  against ~20 seconds of simulation per candidate.
- **Centroid placement discards pose** for every candidate, actives included.
  The actives arrive from three different PDB entries and only saquinavir
  shares a frame with this receptor, so honouring their coordinates would put
  two of them outside the pocket. Fixing this needs receptor superposition
  (Kabsch on matched Cα), still outstanding.
- One target, one pocket, one placement rule, power spectra only.

## S3 (descriptive, underpowered)

Partial correlation of each feature with the active/decoy label, controlling
heavy-atom count *and* the six steric descriptors: best is `regional_energy`
at N08, partial ρ = −0.427. With three actives among 43 candidates this
cannot support a claim either way, and no permutation p is quoted for it.

## Where this leaves the project

Four experiments, each narrowing the claim:

- **WL-INV-002** — the published Phase 8/9 numbers were measured at a
  non-propagating excitation, through probes half a cell off the medium's
  lattice.
- **WL-POSE-002** — with both corrected, orientation signal exceeds
  measurement artifact, inside a narrow window.
- **WL-INFO-001** — inside that window, the fingerprint adds nothing to six
  steric descriptors for predicting pose error.
- **WL-RANK-001** — on cross-ligand ranking, the one feature that separates
  actives from decoys is the one that measures size, as in Phase 9.7, and a
  crude Coulomb sum does nearly as well for free.

Resolution improved the measurement and did not change the conclusion. The
binding claim is not supported at any excitation tested.

**What would actually move this forward**, in order of expected value:

1. **A decoy set that can be size-matched.** The present pool cannot separate
   size from activity in the range the actives occupy. Confirmed inactives
   property-matched at 45–50 heavy atoms (LIT-PCBA) are the prerequisite for
   any further ranking claim, and no amount of simulation substitutes for it.
2. **Receptor superposition**, so poses can be honoured instead of discarded.
3. **Phase.** Raw probe series and the injected source are on disk for all
   129 runs here and all 260 of WL-INFO-001; the complex response has never
   been examined.
