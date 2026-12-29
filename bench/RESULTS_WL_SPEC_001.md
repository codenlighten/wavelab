# WL-SPEC-001 — Complex-Spectrum Reader

Reader: [`probe_reader.py`](probe_reader.py).
Validation suite: [`test_probe_reader.py`](test_probe_reader.py), output in
`bench/wl_spec_001_validation.txt`.

**Status: built and validated. No predictive claim is made here.**

---

## What it is

`wavecli --dump-probes` writes every probe's raw time series together with
the injected source signal. The committed fingerprint is a lossy projection
of that record: it keeps `|X(f)|²`, collapsed into 16 log-spaced bins, and
discards the phase entirely. The reader recovers the full record.

Observables exposed, all from the same bytes:

| observable | method |
|---|---|
| complex spectrum `Y(ω)` | `complex_spectrum(p)` |
| magnitude \|Y\| | `magnitude(p)` |
| power \|Y\|² | `power(p)` |
| phase `arg Y` | `phase(p)` |
| source-normalized `Y/S` | `transfer(p)` |
| relative probe phase `arg(Y_i Y_j*)` | `relative_phase(i, j)` |
| differential response `Y_bound − Y_apo` | `differential_response(a, b, p)` |
| cross-probe matrix | `cross_probe_matrix(k)` |

`WLPROBE1` carries `dt`, `n_probes` and `n_steps`, so the frequency axis and
probe ordering are preserved exactly. It does **not** carry probe coordinates
or the source position; those live in the run JSON and are attached by
`attach_meta`. **A format revision should embed the probe coordinates** —
until then probe ordering is positional and its geometric meaning is only
recoverable from the companion JSON.

No numpy is available here, so the transform is an exact mixed-radix
Cooley-Tukey. A radix-2 FFT would not do: the runs use 1200 steps
(2⁴·3·5²), and zero-padding to 2048 would change the spectrum relative to
what wavecli computed, making the reproduction check below meaningless.

## Validation — 37 checks, all passing

**1. Known phases recovered.** Manufactured cosines at an exact bin return
their amplitude and phase to < 1e-9, with no leakage into other bins.

**2. wavecli's own fingerprint reproduced, on every dump in the repository's
experiments:**

| experiment | dumps | worst relative L2 |
|---|---:|---:|
| WL-POSE-002 | **63/63** | 3.44e-06 |
| WL-INFO-001 | **260/260** | 8.01e-08 |
| WL-RANK-001 | **129/129** | 6.62e-06 |

452 of 452. The ~1e-6 cases are all `legacy` f = 2.0 runs, where the bands
are nearly empty and float cancellation dominates; the resolved runs sit at
1e-8, i.e. float round-off. This is the check that makes everything else
trustworthy: an error in the transform, the frequency axis, the bin edges or
the per-probe normalisation would otherwise be invisible.

**3. Delay theorem.** A shift of m samples reproduces `X[k]·e^(−2πikm/N)` to
2e-13 for m ∈ {1, 5, 17}. Separately, `arg(Y_i Y_j*)` is invariant under a
shift applied to both probes (8.97e-14) — the relative phase does not depend
on the time origin, which is why it is the more robust observable.

**4. Malformed records refused.** Mismatched `dt`, `n_steps` or `n_probes`
between two records; bad magic; truncated, header-only and impossible
`sizeof(Real)`. Combining records that disagree on the frequency axis would
silently compare different frequencies to each other — the same class of
error as WL-INV-002 — so it raises instead.

**5. Near-zero source amplitudes identified.** With a single-tone source and
a probe carrying only 1e-12 noise, exactly 1 of 129 bins is marked reliable.
Masked, the transfer is exactly zero outside it; **unmasked, the same ratio
reaches 4.34e+04 against a true driven value of 2.59e-14** — nine orders of
magnitude of pure noise that would have looked like signal. Phase near a
spectral zero is not weak data, it is fabricated data.

**6. The complex response is rotationally equivariant.** WL-POSE-002 rotated
receptor, ligand, source and probes together at exactly 90°/180°, a lattice
symmetry, and found the *power* artifact collapse to ~1e-12. Phase follows:

| comparison | complex relative difference | worst phase error |
|---|---:|---:|
| N06_ref vs N06_art_090 | 5.26e-06 | 4.07e-04 rad |
| N06_ref vs N06_art_180 | 5.73e-06 | 5.15e-04 rad |
| N08_ref vs N08_art_090 | 4.58e-06 | 7.64e-04 rad |

So the power agreement was not luck, and the coordinate fix of WL-INV-002
holds for the full complex field, not just its magnitude. **This is the one
new measurement on this page**, and it is a property of the harness, not a
claim about molecules.

**7. Sabotage.** Every check is re-run against four deliberately broken
readers. All four are caught:

| sabotage | checks that catch it |
|---|---:|
| conjugate the spectrum (phase sign flipped) | 7 |
| discard phase (magnitude only) | 7 |
| off-by-one frequency index | 11 |
| forward instead of inverse exponent | 3 |

This test exists because three of nine tests written earlier in this project
could not fail — they compared a quantity against itself. A check that
survives every sabotage is not testing anything.

## Phase is not empty

On a resolved run (N06, native pose) the source spectrum peaks exactly at the
driven frequency (bin 16, |S| = 570). Across the 26 probes the transfer phase
spans the full ±π, with circular coherence

    |mean_p e^{i φ_p}| = 0.073

Coherence near 1 would mean phase is constant across directions and carries
nothing. 0.073 means there is substantial angular phase structure that the
power fingerprint discards. **That is a statement about information present,
not about information being useful.**

## What is deliberately NOT done here

No phase-derived predictive claim. The 452 existing dumps are development
data: features and evaluation criteria must be frozen before any claim, and
tested on held-out systems, exactly as the power-spectrum experiments were.
Mining the same runs that produced four negative results until phase looks
good would be the least trustworthy thing available.

Two further requirements are recorded for the comparison experiment:

- **Pose families are not independent.** The 130 WL-INFO-001 poses are
  perturbations of one complex; the 43 WL-RANK-001 candidates are distinct
  molecules. Analysis must group by family rather than treat each run as an
  independent sample.
- **Four representations** should be compared on equal terms: classical
  descriptors, spectral magnitude, phase-sensitive complex response, and
  classical + complex combined — the last being the incremental-information
  test that WL-INFO-001 ran for magnitude alone.

## Next

The reader is the interface the structural track needs. It exposes `Y(ω)` per
probe with the source divided out, which is the measured transfer
`H(z) = C(zI − A)^{-1}B` restricted to the probe set — so controlled
operator experiments on structures with exactly known answers can proceed
without waiting on molecular binding results.
