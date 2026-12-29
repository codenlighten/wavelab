# WL-POSE-002 — Results

Protocol: [`WL_POSE_002_PROTOCOL.md`](WL_POSE_002_PROTOCOL.md), frozen before
any run. 63 runs, all clean (0 probes in PML, 0 silent, 0 warnings).
Full output: `bench/wl_pose_002_analysis.txt`.

---

## Headline

**For the first time in this project, the orientation signal exceeds the
measurement artifact** — by about 10× at the best setting, against WL-POSE-001
where it was *below* the artifact at every angle.

But the window is narrow and bounded on both sides, and the frozen primary
metric turned out to be degenerate at half its angles. Both are reported.

## The corrections worked at exact lattice symmetries

At θ = 90° and 180° — exact symmetries of the cubic lattice — the artifact is
now round-off:

| θ | WL-POSE-001 artifact | WL-POSE-002 artifact (N_local = 8) |
|---:|---:|---:|
| 90° | 2.29e-1 | **5.2e-12** |
| 180° | 3.09e-1 | **9.6e-12** |

Roughly **ten orders of magnitude**. This is the `--cell-centred` +
co-rotated-probe + half-integer-source fix from the WL-INV-002 addendum,
confirmed end-to-end on the actual experiment rather than on a synthetic
field test.

**It also makes the frozen metric degenerate at those angles.** SAR =
signal / artifact becomes a division by round-off and reads ~1e9, which says
nothing about orientation sensitivity. H1–H3 all key on θ = 90°, so their
verdicts below must be read with that in mind.

## Frozen hypotheses

- **H1** (SAR > 1 at every θ for some N_local ≥ 8): **PASS**. N08 min SAR
  4.707, N10 min 4.195. Legitimate, but it passes partly because the
  artifact vanished at 90°/180° rather than because the signal grew there.
- **H2** (resolved beats legacy at θ = 90°): **PASS**, and meaningless — both
  sides are divisions by round-off.
- **H3** (SAR at θ = 90° non-decreasing in N_local): **FAIL**, non-monotone.
  Also uninformative for the same reason. The *substantive* version of H3 is
  answered below, and the competing prediction wins.

## The informative measurement: generic angles

15° and 45° are not lattice symmetries, so the artifact there is a genuine
discretization effect, not round-off.

| f | N_local | artifact(15°) | artifact(45°) | SAR(15°) | SAR(45°) |
|---:|---:|---:|---:|---:|---:|
| 2.00000 | *(legacy)* | 3.445e-2 | 3.104e-2 | **0.662** | **0.779** |
| 0.20594 | 2 | 6.827e-2 | 7.381e-2 | **0.594** | **0.602** |
| 0.10297 | 4 | 1.587e-2 | 1.830e-2 | 1.357 | 1.797 |
| 0.06865 | 6 | 1.103e-3 | 3.201e-3 | **9.624** | **13.850** |
| 0.05148 | 8 | 1.132e-3 | 1.514e-3 | 4.707 | **19.523** |
| 0.04119 | 10 | 3.660e-3 | 9.038e-3 | 6.575 | 4.195 |
| 0.02059 | 20 | 3.976e-3 | 4.350e-3 | **0.338** | 1.695 |

**Usable window: N_local ≈ 4 to 10, best at 6.** Outside it the experiment
fails, in two different ways:

- **Below** (legacy f = 2.0, and N_local = 2): the artifact dominates, SAR
  < 1 at both angles. The legacy row reproduces the WL-POSE-001 failure
  under the corrected harness — so that failure was not a harness bug, it
  was the excitation.
- **Above** (N_local = 20): the *signal* collapses, to 1.3e-3 at 15°. A
  48.6 Å background wavelength cannot see the orientation of a ~15 Å ligand.

The mesh artifact at 45° falls from 3.10e-2 (legacy) to 1.51e-3 (N_local = 8),
a 20× reduction, then rises again — consistent with the signal and artifact
both shrinking into the noise at long wavelength.

## The predicted tension, confirmed

The protocol said: *"If both H1 and H3 pass, the usable window is narrow and
should be reported as such rather than as a success."* H3 failed in the
direction the protocol named as the competing prediction — long wavelengths
wash out orientation. So:

- Resolution demands λ_local ≥ ~8.5 Å ⇒ λ_background ≥ 24 Å.
- Shape sensitivity demands λ ≲ the ligand's ~15 Å extent.

At dx = 0.85 these meet with no margin, and the measured optimum sits at
N_local = 6 (λ_local 5.1 Å, λ_bg 14.6 Å) — i.e. *below* the nominal
10-points-per-wavelength rule, trading some discretization error for retained
shape sensitivity. Buying margin on both sides requires a finer grid, not a
different frequency.

## What this does and does not show

**Does:** the engine's angular fingerprint responds to ligand orientation
more strongly than to its own discretization, inside a measurable excitation
window. That was the precondition WL-POSE-001 failed, and it is now met.

**Does not:**
- It does not show the signal carries pose information *beyond classical
  steric descriptors*. That was WL-POSE-001's H3, which failed, and nothing
  here re-tests it. A signal that merely tracks contact count would score
  exactly the same SAR.
- One receptor, one ligand, one rotation axis, one grid spacing. No
  generalization claim.
- Power spectra only. Raw probe series and the injected source signal are
  dumped for every run (`bench/pose002_experiment.py --dump-probes`), so
  complex and source-normalized fingerprints can be derived without
  re-simulating, but that analysis is WL-SPEC-001.

## Outstanding

- **Re-test incremental information** at N_local = 6–8 against all six
  classical descriptors, as a frozen primary test. This is the test that
  matters and it has never been run at a resolved frequency.
- Re-run the compressibility analysis against the achievable rank, not 416.
- Whether `--cell-centred` should become the default.
- WL-DISP-001: validate the resolution ladder against the discrete dispersion
  relation rather than the continuum λ = c/f used here.
- Generalization, phase preservation, cross-entry alignment, CUDA parity —
  all unchanged from WL-POSE-001.
