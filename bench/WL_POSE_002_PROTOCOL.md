# WL-POSE-002 — Resolved Geometric Interrogation

**FROZEN before any result.** Committed before `bench/pose002_experiment.py`
was first run.

Re-runs the rotation arm of WL-POSE-001 under a measurement configuration
that WL-INV-002 showed to be necessary. WL-POSE-001's rotation result was
uninterpretable because the artifact exceeded the signal at every angle;
WL-INV-002 found three reasons, all corrected here.

## What changed since WL-POSE-001

| Correction | Why | Flag |
|---|---|---|
| Probes co-rotate with the structure | The golden-angle array was fixed in the lab frame, so each probe sampled a different direction of a rotated molecule. Worth ~60% of the artifact. | `--probe-rotate` |
| Probes sampled multilinearly | Nearest-cell snapping displaces a probe by up to dx·√3/2. | `--probe-interp` |
| Source and probes on the medium's lattice | They were resolved at nodes while the medium is splatted at cell centres — half a cell out in every axis. | `--cell-centred` |
| Source co-rotates, at half-integer cell offsets | A cell-centred lattice only admits (p+0.5)·dx offsets; integer-cell offsets cannot be mapped exactly by a rotation. | runner |
| Band window follows the source frequency | `[0.1, 10.0]` was hardcoded; four of the six ladder frequencies fall *below* 0.1 and would be invisible. | `--band-range` |

Together these took field equivariance at exactly 90° from 1.2e-2 to 4.8e-7.

## The frequency ladder

Resolution is set by the **local** wavelength, not the background one.
Measured for this system at `--beta-rho 0.3`: `c_min = 0.350`, i.e. an
effective `n_max` of 2.856, so λ_local is up to 2.86× shorter than λ_bg.
`f = c_min / (N_local · dx)` at dx = 0.85:

| N_local | f | λ bg (Å) | λ local (Å) | band window |
|---:|---:|---:|---:|---|
| (legacy) | 2.0000 | 0.5 | 0.17 | f/4 … 4f |
| 2 | 0.2059 | 4.9 | 1.7 | f/4 … 4f |
| 4 | 0.1030 | 9.7 | 3.4 | f/4 … 4f |
| 6 | 0.0686 | 14.6 | 5.1 | f/4 … 4f |
| 8 | 0.0515 | 19.4 | 6.8 | f/4 … 4f |
| 10 | 0.0412 | 24.3 | 8.5 | f/4 … 4f |
| 20 | 0.0206 | 48.6 | 17.0 | f/4 … 4f |

The band window is a fixed *relative* window (f/4 to 4f) so that spectra at
different excitation frequencies are compared over the same fractional
bandwidth. All of them stay below the temporal Nyquist 1/(2·dt) = 2.547.

f = 2.0 is carried as the legacy baseline: it is the frequency every
published Phase 8/9 number used, and it is non-propagating on this grid.

## Design

Fixed engine: dx 0.85, 112³, PML 20 cells, 1200 steps, 26 probes at radius
7 Å, 16 bands, `--no-hydrogens`, `--pose-mode keep`, pocket centre
(18.257, −0.023, 11.416), which is a grid node for even n.

Per frequency, 9 runs:

- **reference**: θ = 0.
- **signal** — ligand rotated alone about its own centroid, θ ∈ {15, 45, 90,
  180}. Receptor, source and probes unmoved. This is a genuine change of
  relative pose, and it is what WL-POSE-001 called the signal.
- **artifact** — receptor, ligand, source *and* probes all rotated together
  about the pocket centre, same angles. Physically the same configuration,
  so any fingerprint change is measurement artifact.

Primary quantity, per (f, θ):

    SAR(f, θ) = (1 - cos)_signal / (1 - cos)_artifact

## Hypotheses, frozen

- **H1 (the WL-POSE-001 failure is fixed).** `SAR(f, θ) > 1` for every
  θ ∈ {15, 45, 90, 180} at some resolved frequency (N_local ≥ 8).
  WL-POSE-001 measured SAR < 1 at all four angles.
- **H2 (resolution matters).** SAR at N_local ≥ 8 exceeds SAR at the legacy
  f = 2.0, at θ = 90°.
- **H3 (monotone in resolution).** SAR at θ = 90° is non-decreasing in
  N_local over the ladder. Two-sided: a *decrease* would mean long
  wavelengths wash out orientation, which is the competing prediction.

H3 is expected to be in tension with H1: λ_local = 8.5 Å at N_local = 10
forces λ_bg = 24.3 Å, which is larger than the ~15 Å ligand, i.e. the
long-wavelength regime where scattering tracks gross volume rather than
shape. **If both H1 and H3 pass, the usable window is narrow and should be
reported as such rather than as a success.**

## What is recorded

Raw probe time series and the injected source signal are dumped for every
run (`--dump-probes`), so complex spectra, phase, and source-normalized
transfer can be derived later without re-simulating. This experiment itself
reports power spectra only; phase analysis is WL-SPEC-001.

## Not addressed here

Binding, ranking, affinity. Generalization to other systems. Docked poses.
Symmetry-corrected RMSD. Cross-entry receptor alignment. Whether
`--cell-centred` should become the default. The compressibility re-analysis
against the achievable rank.
