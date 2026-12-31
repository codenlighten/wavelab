# wavelab

Wave-based molecular geometry engine. Treats a protein pocket as an
optical medium and probes it with a simulated light field (FDTD) to
extract geometric, energetic, and spectral features for docking.

See [`overview.md`](overview.md) for the full equation map.

## Status

**Phase 9 / 8.3b.** 1D–3D FDTD (CPU+OpenMP, CUDA 3D backend built but not
yet wired into `wavecli`), PDB/SDF parsers, density + pseudo-charge +
hydrophobicity media, harmonic/pulse/impulse sources, PML, FFT spectral
fingerprints, multi-probe angular fingerprints (Fingerprint v2), CLI, GUI,
Python bindings, and 85 tests.

**Scientific status: the engine does physics, not yet biology.** Across
Phases 8–9 every discriminator that separates known binders from decoys
turns out to be rank-correlated with ligand atom count; the features that
are provably size-independent score at chance. Read these before trusting
any AUC in this repo:

- [`bench/RESULTS.md`](bench/RESULTS.md) — ligand-family benchmarks
- [`bench/RESULTS_PHASE8.md`](bench/RESULTS_PHASE8.md) — multi-target, real co-crystals
- [`bench/RESULTS_PHASE9_ANGULAR.md`](bench/RESULTS_PHASE9_ANGULAR.md) — multi-probe angular fingerprints, and the size-matched control test
- [`bench/RESULTS_PHASE9_DAMPING.md`](bench/RESULTS_PHASE9_DAMPING.md) — damped-wave stability: why a CFL check that ignores damping is not sufficient
- [`bench/RESULTS_PHASE9_POSE.md`](bench/RESULTS_PHASE9_POSE.md) — pose handling: the four placement modes, and what centering costs
- [`bench/RESULTS_WL_POSE_001.md`](bench/RESULTS_WL_POSE_001.md) — **WL-POSE-001**: translation sensitivity is real and controlled; rotation is confounded (cause identified in WL-INV-002, not the mesh); no information beyond classical steric descriptors
- [`bench/RESULTS_WL_INV_002.md`](bench/RESULTS_WL_INV_002.md) — **WL-INV-002**: the rotation artifact was the probe array never rotating with the structure, not the mesh — and the source frequency is above what the grid can propagate at every spacing tested
- [`bench/RESULTS_WL_POSE_002.md`](bench/RESULTS_WL_POSE_002.md) — **WL-POSE-002**: with the measurement corrected, the orientation signal exceeds the artifact for the first time — inside a narrow excitation window (4–10 points per *local* wavelength), bounded below by discretization and above by the wave outgrowing the ligand
- [`bench/RESULTS_WL_INFO_001.md`](bench/RESULTS_WL_INFO_001.md) — **WL-INFO-001**: *negative result.* With all six classical descriptors regressed out at a resolved excitation, the fingerprint adds nothing usable about pose — best partial ρ 0.237 against a 0.40 mark, 5.6% variance reduction against 10%, and the two excitations disagree. Correct and resolved was not sufficient.
- [`bench/RESULTS_WL_RANK_001.md`](bench/RESULTS_WL_RANK_001.md) — **WL-RANK-001**: *negative result.* On cross-ligand ranking the one feature that separates actives from size-matched decoys (AUC₂ 1.000) is also the one most correlated with ligand size (ρ +0.751), as in Phase 9.7 — and a crude Coulomb sum reaches 0.972 for free. Resolution improved the measurement, monotonically, without changing the conclusion.
- [`bench/RESULTS_WL_SPEC_001.md`](bench/RESULTS_WL_SPEC_001.md) — **WL-SPEC-001**: the complex-spectrum reader. Recovers phase, source-normalized transfer `Y/S` and relative probe phase from the raw dumps; 37 validation checks including sabotage, and wavecli's own fingerprint reproduced on 452/452 dumps. Establishes that the **complex** response is rotationally equivariant (5e-06), not just its magnitude. No predictive claim.
- [`bench/RESULTS_WL_OP_001.md`](bench/RESULTS_WL_OP_001.md) — **WL-OP-001A**: wavelab's stepper is verified to be exactly the LTI operator the transfer-function framing assumes. `C(zI−A)⁻¹B` matches the impulse-response series to **3.2e-14** in double, with `A` probed from the real stepper; a travelling wave obeys the exact discrete dispersion relation. No reduction or closure claim.
- [`bench/RESULTS_WL_OP_001C.md`](bench/RESULTS_WL_OP_001C.md) — **WL-OP-001C**: reachable dimension follows a closed-form law (24 of 50 states for a centred interrogation, 46 for a generic one), certified in **exact `GF(p)` arithmetic** because floating point cannot determine the Hankel rank here. An exact reduction tracks a 600-step unseen excitation to **4.15e-12**.
- [`bench/RESULTS_WL_OP_001D.md`](bench/RESULTS_WL_OP_001D.md) — **WL-OP-001D/D2**: exact structural complexity jumps at an asymmetry of **1e-12** (24 → 46 states, certified over ℚ) while the effective reduction degrades only as **1.13·ε**. Symmetric controls do not move the dimension; the hard source is shown to be state feedback. Corrects 001C's exactness claim.
- [`bench/RESULTS_WL_OP_001E.md`](bench/RESULTS_WL_OP_001E.md) — **WL-OP-001E/E2**: composing two independently certified reductions preserves validity and destroys minimality. Two identical subsystems driven by one input need **46 states, not 92** (certified over ℚ) because they share a spectrum; separating the spectra restores addition. A zero-speed cell is shown to be a **bit-exact** barrier, and a leaking barrier costs error **∝ δ²**. Also finds that floating-point Arnoldi can **over-state** a dimension by ten, refuting this experiment's own frozen prediction.
- [`bench/RESULTS_WL_OP_001F.md`](bench/RESULTS_WL_OP_001F.md) — **WL-OP-001F**: incremental repair has two regimes and no way to tell them apart. Below its breakdown tolerance it silently does nothing and leaves a model wrong by **1.8e-6**; above it, repair is cheaper than rediscovery *and lands on the dimension certified over ℚ* where rediscovery over-states by ten. Also delimits what "certified" has meant: the dimension is exact, the float basis is **not** an exact invariant subspace (12 → 20 on closure).
- [`bench/RESULTS_WL_OP_001G.md`](bench/RESULTS_WL_OP_001G.md) — **WL-OP-001G**: the stacked reachable space factors into two copies of a SPATIAL Krylov space, verified exactly against the real stepper and reproducing every certified dimension. Certifying spatially is **~1000× cheaper** — the case that timed out at 3 hours in 001E is pinned at 92 in **34 s** — and the unexplained 84 is explained: five modes have a node at both the barrier and the midpoint of the driven cells. Spatially varying damping (hence PML) breaks the factorization.
- [`bench/RESULTS_WL_OP_001I.md`](bench/RESULTS_WL_OP_001I.md) — **WL-OP-001I**: replaces repair's fixed tolerance with an accumulated-error bound, then finds the obvious bound is the wrong one. Bounding `||e||` is valid but **2952–5688×** loose, and a rule driven by it *over*-repairs as surely as 001F's under-repaired. Bounding the observable instead, `|cᵀe| ≤ Σ ‖(Aᵀ)^j c‖‖R z_t‖`, is **127× tighter and cheaper by a factor of the ambient dimension** — one backward sweep, no matrix powers — and the rule then decides correctly across budgets and horizons. Two limits recorded: a 23× bound cannot certify every accuracy it achieves, and below the bound's own floor it cannot tell an exact structure from a slightly wrong one.
- [`bench/RESULTS_WL_OP_001J.md`](bench/RESULTS_WL_OP_001J.md) — **WL-OP-001J**: prices seven methods in multiply-accumulates instead of operator applications, and the earlier results do not survive the change. Galerkin reduction trades a **2.45 %**-dense operator for a **99.0 %**-dense one, so the reduced step costs **9.4×** the full step and no horizon makes it pay; every truncation of the stacked basis *diverges* (worst 3.5e+34 on a signal of 16.9), so there is no accuracy–cost frontier at all, while the **spatial** basis of 001G truncates stably — 33 orders of magnitude apart. Repair costs **56×** rediscovery once the stopping rule's own assessments are charged: 1 575 full simulations. The winners are the method that discovers no structure (below 7 queries) and the one that **discards the state space entirely** (above it). Also: the reverse inclusion proved, with the qualification that `A` here is *singular*; and a 712× per-step OpenMP overhead in the stepper, found by accident.
- [`bench/RESULTS_WL_OP_001L.md`](bench/RESULTS_WL_OP_001L.md) — **WL-OP-001L**: lifts 001J's one remaining ceiling, and finds that *which realization* of a transfer function you choose matters more than its order. The same degree-42 model, fitted as a recurrence, is wrong by **more than the signal** (relative error 2.64, condition 3.7e10); realized as **21 decoupled second-order sections** from the operator's own symmetric eigenbasis it costs **63 MACs per step against the stencil's 235** and is accurate to **1.9e-13 at T = 400 and 7.6e-13 at T = 4000** — the horizon ceiling removed, not raised. The predicted order **42 = 2·(23 − 2)** follows from 001C's gcd law and is confirmed at five sizes (8/16/32/64/128 modes), but only on the *operator* side: squaring in the Hankel SVD puts the data-side rank below the noise floor, where it is not even stable between precisions. FFT convolution raises the ceiling past 65,536 and, unpredicted, costs the **same per query at every system size**. Across 30 sweep cells the native stencil now wins **nothing**. Boundary measured: let the barrier leak at 1e-4 and the modal error degrades **4.2 million×**.
- [`bench/RESULTS_WL_OP_001N.md`](bench/RESULTS_WL_OP_001N.md) — **WL-OP-001N**: asks which media keep a compressed representation. **Uniform** damping is free — `[K,Bb]` is *exactly* zero and the modal error stays at **3.7e-14** — and so is **heterogeneous wave speed**, where the weighted similarity `S^{-1/2}KS^{1/2}` symmetrizes the probed operator to **1.4e-17** and the error to **3.9e-13**. Any *spatial variation in damping* destroys it outright, with no useful intermediate regime: two damping values on a step give a commutator with **2 nonzero entries out of 529** and still fill the joint closure completely (`dim R = 2 dim V = 46`, equality measured), refuting the hypothesis that partial structure survives. Only **symmetry** saves anything — a reflection-symmetric medium *and* source keeps 12 of 23 dimensions. The **analytical** modal construction removes the eigensolver: O(n) setup, **568,347×** cheaper at 385 cells, break-even **1 query**, and exact integer mode selection kills 001L's gate artifact (65 modes → exactly 64 at n=193). Two corrections to 001L: its stencil baseline double-counted the unreachable region (**235 → 113** MACs/step, so 3.73× → **1.79×**), and its condition-number diagnosis was wrong — damping cuts the companion form's error **190,000×** while the condition number *rises*. The commutator predicts accuracy within one medium family (slope 0.978, r 0.9998) and **not** across families (0.372, 0.777).
- [`bench/RESULTS_WL_OP_002.md`](bench/RESULTS_WL_OP_002.md) — **WL-OP-002A/B/C**: takes the 1D results into two and three dimensions. Weighted symmetrization is a **graph** condition, not a tridiagonal one: the recovered weights symmetrize a heterogeneous 2D operator from **0.0163 to 2.78e-17**, with **100** independent cycles actually tested in 2D and **176** in 3D, and a one-entry sabotage drives the residual to **0.5**. A direction error in my own code (`w ∝ 1/s`, so the similarity and the recovery run in opposite senses) was caught *only* by the heterogeneous case — homogeneous and anisotropic media cannot detect it. The accessibility law multiplies over axes: **16 of 125** in 3D (87.2% eliminated), every 3D prediction holding on the first run, and the analytic setup beats dense Jacobi **1,722,964×** at a 121-cell interior with break-even at **1 query** in all 17 sweep rows. Geometry, not size, decides — the same 25×25 grid eliminates **81.9%** or **12.7%** depending only on where the source and probe sit. Spectral degeneracy has **two** exact families, and **neither merge rule dominates**: the certified integer rule misses **13** genuine degeneracies the uncertified bit-exact test finds at one geometry, while finding one the bit test misses at another — both accurate to ~1e-14. The gcd law is now **proved**, not only verified on 70,210 cases.
- [`bench/RESULTS_WL_OP_002C2.md`](bench/RESULTS_WL_OP_002C2.md) — **WL-OP-002C2**: replaces floating-point degeneracy detection with a decision procedure. Since `λ/μ = ζ^m+ζ^-m+ζ^n+ζ^-n-4` at a primitive 2L-th root of unity, two modes are degenerate **exactly** when `Φ_{2L}` divides the difference of two integer polynomials — no threshold, and a proof rather than evidence. 002C's integer rule turns out to miss **38** provable degeneracies at 29×29. A third mechanism appears: a whole spectral class can have combined gain **exactly zero** while its members individually do not, and contrary to my prediction this fires on **3** classes at the 002 geometry, cutting 17 sections to **14** (803 → **28** MACs/step, **28.7×**) at **no** accuracy cost — 3.1023e-14 against 3.11337e-14. Setup is **1,368** MACs against dense Jacobi's 330,809,160. Sharpest result: at one geometry the bit-exact rule reports **53, 55 and 56** across two precisions and two compilers, while the integer rule (59) and the exact rule (53) never move — so a bit-identical value really is evidence, not proof, and 002C's “neither rule dominates” is corrected: the bit rule was never a rule, it was a reading of the toolchain. Also fixes the CI defect found in 002: seven integration cases resolved a fixture against the working directory and **had never run in CI**; they now run, fail loudly when the fixture is missing, and are guarded by three CI steps. 2,141 → 2,226 assertions (2,229 in float), no new failures.
- [`bench/RESULTS_WL_OP_002G.md`](bench/RESULTS_WL_OP_002G.md) — **WL-OP-002G**: generalizes 002C2 from cancellation to **rank**. For `p` sources and `q` probes the object is `rank(C P_λ B)`, decided exactly by whether minors of an integer polynomial matrix vanish mod `Φ_Q` — rank 0 *is* 002C2’s cancellation, and the single-pair case reproduces its **3** cancelled and **14** surviving classes identically. The same exact pivots give a working realization: `rank` second-order sections per class reproduce the stencil at **every** source/probe pair to **5.45e-14**. Two refutations. Numerical rank needed **two** pieces of outside knowledge to agree at all — a self-relative threshold can never report rank 0 (wrong on **66** of 197 classes) and `GᵀG` squares the condition number, so the largest singular value that had to be rejected was **3.66e-10**, above a “conservative” 1e-9 (wrong on **56**). And the modal advantage **erodes** with channel count — **19.1×, 4.34×, 3.37×** at 1×1, 2×2 and 3×3 — because more channels make more modes accessible (24 → 88 → 120) while the stencil baseline grows only linearly. I predicted above 20× at 2×2. The representation is worth most for **few** channels, not many.
- [`bench/RESULTS_WL_OP_002E.md`](bench/RESULTS_WL_OP_002E.md) — **WL-OP-002E**: localized damping as a low-rank interaction, plus the minimality theorem tested. **Minimality confirmed twice** from the stencil’s own impulse response, independent of the modal construction: block Hankel rank **28 == 28** with a cliff of **3.6e13**, and **74 == 74** at 5.6e8. For 002E the spatial quadratic pencil satisfies `Q(z) = Q₀(z) + (z−1)UΔUᵀ` to **1.79e-15** for k = 1…40 modified cells, and beats Woodbury on the stacked 2n×2n operator by **21.6×** — not the 6–10× dense scaling predicts, because sparsity and fill-in differ. A single damped cell costs **4 MACs** per update against a 355,520-MAC re-solve; six changes to the same five cells cost **6.2e-04** of direct solves. Even the **whole absorbing boundary** (40 of 121 cells) still pays, breaking even at 12 perturbations — I predicted it would not. A combined wave-speed and damping change is still one rank-k update with the same left factor (**296 MACs**, 5.5e-16). Three refutations: `K` is damping-independent only to half an ulp, not bit-exactly; the review’s `H(z) = zCQ⁻¹B` is **z²** for the realized operator (z¹ is off by 1.28); and the reachable-dimension claim is **not established** here, because the numerical Krylov probe returns the same value for the damped and undamped operators at every tolerance (settled exactly in 002E2, which also corrects the undamped figure this bullet once gave as 144). Also fixes a **flaky wall-clock assertion** from 001J, caught by running the suite three times under load.
- [`bench/RESULTS_WL_OP_002E2.md`](bench/RESULTS_WL_OP_002E2.md) — **WL-OP-002E2**: settles 002E's P7 by computing the reachable dimension over **F_p**, where Krylov termination is an exact predicate and no tolerance appears anywhere. **P7 is refuted.** One damped cell gives **128 of 242**, not the predicted full 242, and across positions the dimension ranges **102 to 196** and never reaches 242 — damping the *source cell* adjoins nothing at all (102, exactly the undamped value). It is also **not monotone in k**: five damped cells give a smaller space (146) than two (168). So the headline inverts — **the localization that makes the interaction rank-k also keeps the state space small**, bounded by `2(dim K(K,e_s) + Σ dim K(K,e_c))`, which grows with the damped cells and never with `n`. A second refutation is of my own arithmetic: the undamped dimension is **102**, not the 144 that P7 quoted, because 72 accessible modes collapse to **51 distinct eigenvalues** — confirmed by an independent cyclotomic computation over `Z[x]/Φ₂₄`. Two structural relations turned out to be **inequalities**, each with a counterexample: 001N's `dim R ≤ 2 dim V` is strict for the 5-cell cluster (146 vs 206) and the boundary ring (182 vs 242), and the span law fails for a symmetric strip (89 vs 101) — because `Dv` is one *combination* of the damped indicators, not each separately. That predicted distinct damping values would close the gap, and they do, exactly (**89 → 101**). The rational model sits **0.75 ulp** from the operator the stepper actually produces, so these are claims about an operator that close to the realized one, not about it.
- [`bench/RESULTS_WL_OP_002E3.md`](bench/RESULTS_WL_OP_002E3.md) — **WL-OP-002E3**: three results that let structural growth be predicted *before* a modification is applied. **Source-aligned feedback invariance confirmed at the strongest level**: damping the source cell is `A = A₀ + BF`, a feedback through the input direction — verified symbolically over ℚ, then on the real operator (**58,564 entries, 0 mismatched**), and the two reachable spaces are shown to be the *same subspace* (identical RREF), which a dimension count cannot establish. So adding the source cell to **any** damping pattern is free (128/168/146/234/178/182, all unchanged), while all 24 sampled non-source cells do move the dimension. **The spectral interaction bound `Σ_λ rank(P_λ J)` is exact** in every pattern over four split primes (`p ≡ 1 mod 168`, so `ζ_Q` really exists in `F_p`) and far sharper than summing individual Krylov dimensions — **121 against 2,171** at the boundary ring — though its cost *erodes with k* and it loses to the direct route at 40 cells. **The certification gap is closed where it can be**: an independent rational implementation agrees with the modular rank on all 9 feasible cases, and the undamped 13×13 figure is certified over ℚ exactly (upper bound 2×51 meets the modular 102). The damped 13×13 figures remain honest lower bounds, and the annihilating-polynomial certificate is not implemented.
- [`bench/RESULTS_WL_OP_002E4.md`](bench/RESULTS_WL_OP_002E4.md) — **WL-OP-002E4**: every reachable dimension this program has reported on the 13×13 grid is now a **certified rational dimension**, not a modular lower bound. Because `M = 50A` is an integer matrix, its monic input-dependent minimal polynomial has integer coefficients, so it can be discovered mod many primes, reconstructed by CRT against a reserved **witness prime**, and verified exactly by integer Horner — *modular lower bound + exact annihilating relation = certified dimension*. **All 7 configurations certified**: degrees 102 / 128 / 168 / 146 / 234 / 178 / 182 of 242, using 19–43 primes with coefficients up to **1,323 bits**, in 6,843 s total and **16.7 MiB peak RSS** — the method never builds a dense rational basis. **No reported dimension changed.** Against direct `Fraction` elimination on the same nine cases it agrees **9/9** but is only **1.4×–4.6×** faster; the value is feasibility at 242 dimensions, not raw speed. Corrupted and truncated certificates are rejected **10/10** per pattern in C++ and 9/9 in Python. One prediction of mine was **refuted**: the realized float operator is *not* bit-exactly `cdt2·L` — it is `cdt2·L + εI` (ε = −0.25 ulp), a **uniform** shift, which is why the exact dimensions survive the move from the rational model to the realized doubles; that argument does not survive a heterogeneous medium. The review's "both strict gaps equal 60" observation was **not** investigated.

Report any new feature's rank correlation with atom count alongside its
AUC, and an exact p-value from `bench/permutation_test.py`; on current
evidence an AUC without those cannot be read. Note that with 3 actives per
target the benchmark can only detect a near-perfect separator — more
co-crystal actives, not more decoys or compute, is what gates every
discrimination claim here.

The phased implementation plan lives at
`~/.claude/plans/composed-snuggling-corbato.md`.

## Building

### Prerequisites

- CMake ≥ 3.24
- C++20 compiler (GCC 13+, Clang 16+, MSVC 19.30+)
- For the GUI app on Linux/X11 (skip with `-DWAVELAB_BUILD_GUI=OFF`):

```sh
sudo apt install libgl1-mesa-dev libx11-dev libxrandr-dev \
    libxinerama-dev libxcursor-dev libxi-dev libxkbcommon-dev
```

### Configure + build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Headless / core-only build (no X11 deps required):

```sh
cmake -S . -B build -DWAVELAB_BUILD_GUI=OFF
cmake --build build -j
```

### Run

```sh
./build/bin/wavecli            # headless smoke test
./build/bin/wavelab            # GUI window (Phase 0: ImGui hello)
```

## Build options

| Option                       | Default | Effect                                       |
| ---------------------------- | ------- | -------------------------------------------- |
| `WAVELAB_BUILD_TESTS`        | ON      | Compile + register unit tests with CTest     |
| `WAVELAB_BUILD_GUI`          | ON      | Compile `wavelab` (raylib + ImGui)           |
| `WAVELAB_BUILD_CLI`          | ON      | Compile `wavecli` (headless runner)          |
| `WAVELAB_BUILD_BENCH`        | OFF     | Compile benchmark harness                    |
| `WAVELAB_DOUBLE_PRECISION`   | OFF     | Field scalar = `double` instead of `float`   |
| `WAVELAB_USE_OPENMP`         | ON      | Link OpenMP for parallel kernels             |
| `WAVELAB_SANITIZE`           | OFF     | Enable ASan + UBSan in Debug builds          |
| `WAVELAB_WERROR`             | ON      | Treat warnings as errors                     |

## Layout

```
src/      core/, fdtd/, medium/, source/, molecule/, score/, io/, viz/
apps/     wavelab/ (GUI), wavecli/ (headless)
tests/    unit/, integration/
bench/    perf harness
data/     configs/, pdb/, synthetic/
```
