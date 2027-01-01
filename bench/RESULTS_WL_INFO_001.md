# WL-INFO-001 — Results

Protocol: [`WL_INFO_001_PROTOCOL.md`](WL_INFO_001_PROTOCOL.md), frozen before
any run. 260 runs (130 poses × 2 excitations), all clean — 0 probes in PML,
0 silent, 0 warnings. 20 000 permutations per feature.
Full output: `bench/wl_info_001_analysis.txt`.

---

## Verdict: FAIL

**At a resolved excitation, with all six classical descriptors regressed out,
wavelab's fingerprint does not carry usable additional information about
ligand pose.**

The protocol named this outcome in advance as the more important one, so it
is reported as the headline rather than buried.

| mark | requirement | result |
|---|---|---|
| **P1** | some feature with \|partial ρ\| ≥ 0.40 and Holm p < 0.05 | **FAIL** — best 0.237 |
| **P2** | that feature cuts residual variance ≥ 10% | **FAIL** — best 5.6% |

This was the test WL-POSE-001 could not run, because it ran at a
non-propagating frequency. It has now been run inside the resolved window
WL-POSE-002 established, and the answer is negative.

## The numbers

**Control headroom.** The six coordinate-only descriptors already track RMSD
closely, leaving little for anything else to explain:

| descriptor | ρ with RMSD |
|---|---:|
| clash | +0.846 |
| min_dist | −0.836 |
| contacts | +0.830 |
| shape_comp | −0.818 |
| lj | +0.763 |
| coulomb_crude | −0.197 |

The six-descriptor model leaves **23.2%** of RMSD rank variance unexplained.
That 23.2% is the entire space available to the wave features.

**N06** (f = 0.0686, λ_local 5.1 Å), pooled, all six controls removed:

| feature | raw ρ | partial ρ | perm p | Holm p | ΔVar |
|---|---:|---:|---:|---:|---:|
| focus_score | +0.405 | **+0.237** | 0.0049 | **0.039** | 0.056 |
| entropy | −0.405 | −0.237 | 0.0068 | 0.048 | 0.056 |
| cos_v2_to_native | −0.757 | −0.180 | 0.040 | 0.237 | 0.033 |
| total_energy | −0.219 | −0.109 | 0.219 | 1.000 | 0.012 |
| spectral_centroid_spread | +0.172 | −0.080 | 0.366 | 1.000 | 0.006 |
| regional_energy | +0.059 | +0.068 | 0.445 | 1.000 | 0.005 |
| angular_anisotropy | +0.120 | +0.037 | 0.677 | 1.000 | 0.001 |
| angular_entropy_norm | −0.233 | −0.002 | 0.978 | 1.000 | 0.000 |

**N08** (f = 0.0515, λ_local 6.8 Å): **nothing is significant at all.** The
largest partial correlation is 0.122 (total_energy) at Holm p = 1.000.

## Reading it honestly

**The one survivor is marginal and does not replicate.** `focus_score` at N06
reaches partial ρ = +0.237 with Holm p = 0.039 — real, but well under the
frozen 0.40 mark, and it removes only 5.6% of the residual variance when the
mark was 10%. At N08 the same feature falls to ρ = +0.050, p = 0.57.

**The two excitations disagree.** Across the eight features, the rank
correlation between the N06 and N08 partial-ρ profiles is **+0.167**, with
sign agreement **4 of 8** — a coin flip. A real effect should not reorder
itself between two neighbouring frequencies that WL-POSE-002 placed inside
the same usable window.

**Calibration of the noise floor.** On synthetic data with the same design
(n = 130, six controls), a feature constructed as a pure function of the
controls — carrying no independent information by construction — still shows
\|partial ρ\| ≈ 0.13. So N08's best value of 0.122 is indistinguishable from
nothing, and N06's 0.237 is only modestly above the floor. (Validation in
the commit history; the same check confirmed that a feature carrying genuine
independent information retains partial ρ ≈ 0.50 and ΔVar ≈ 0.25.)

**`focus_score` and `entropy` are not two results.** Their correlations are
exact mirrors (+0.405/−0.405, +0.237/−0.237, ΔVar identical) because they are
algebraically the same quantity. The eight features are not eight independent
tests, so the Holm correction over eight is conservative in a direction that
does not rescue the result.

## Secondary findings (S1, pre-registered, reported as they fell)

Within single perturbation types the correlations are larger, but they do not
survive across frequency:

| subset | n | best feature | partial ρ | Holm p |
|---|---:|---|---:|---:|
| rotation, N06 | 33 | entropy | −0.608 | 0.0012 |
| rotation, N08 | 33 | total_energy | −0.263 | 1.000 |
| translation, N06 | 54 | cos_v2_to_native | −0.401 | 0.020 |
| translation, N08 | 54 | cos_v2_to_native | −0.472 | 0.0024 |

The rotation subset is the interesting one — WL-POSE-002 said rotation should
no longer be artifact-dominated, and at N06 it produces the largest partial
correlation anywhere in this experiment. But it vanishes at N08, on the same
33 poses, which is the behaviour of a fluctuation rather than a finding. It
is recorded as a lead for a properly powered test, not as evidence.

`cos_v2_to_native` is the one feature that holds up on translations at both
frequencies (−0.40, −0.47). It is also the feature the protocol flagged in
advance as **partly definitional** — it measures distance from the native
pose in fingerprint space — so it is the least surprising thing on this page
and cannot carry a claim on its own.

## What this does and does not establish

**Does:** against RMSD, with six cheap geometric descriptors in the model, the
engine's power-spectrum fingerprint adds nothing worth having, at two
excitations inside the resolved window, on this system. The earlier
WL-POSE-001 failure of H3 was not an artifact of the broken excitation — it
survives the fix.

**Does not:**
- It does not show the wave field carries no information about structure.
  It shows that *these eight scalars*, derived from *power spectra only*, add
  nothing beyond steric descriptors *for predicting RMSD*.
- **RMSD may be the wrong target.** The descriptors explain 77% of its rank
  variance precisely because RMSD is a geometric quantity and they are
  geometric measures. A target they do not already capture — binding affinity,
  or ranking across different ligands — leaves far more headroom, and this
  experiment says nothing about it.
- Phase was discarded. Raw probe series and the injected source signal are on
  disk for all 260 runs, so complex and source-normalized fingerprints can be
  tested without re-simulating.
- One receptor, one ligand, one spacing, one probe radius.

## Where this leaves the project

Three experiments have now narrowed the claim considerably:

- **WL-INV-002**: the published Phase 8/9 numbers were measured at a
  non-propagating frequency, through probes half a cell off the medium's
  lattice.
- **WL-POSE-002**: with both fixed, the orientation signal does exceed the
  measurement artifact — inside a narrow window, bounded by discretization
  below and by the wave outgrowing the ligand above.
- **WL-INFO-001**: inside that window, the signal still does not beat a clash
  count.

The honest summary is that the engine is now *correct* and *resolved*, and
that neither was sufficient. The remaining avenues are a target the
descriptors do not already saturate, and a richer observable than a power
spectrum — not more resolution.
