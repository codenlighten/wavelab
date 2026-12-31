# WL-OP-002G — Multisource and multiprobe observable closure

Spectral-projector rank as the exact generalization of 002C2's cancellation
test, with a working multichannel realization.

Build: GCC 13.3.0, `-Werror` with the project's full warning set, double and
single precision. All five cases pass in both.

## The question

002C2 answered a yes/no question: for one source and one probe a degenerate
spectral class either contributes or cancels exactly. The review asked for the
general object, for `p` sources and `q` probes:

```
G_lambda = C P_lambda B,     r = 2 * sum over lambda of rank(G_lambda)
```

where `P_lambda` projects onto one eigenvalue's eigenspace. Rank 0 is exactly
002C2's cancellation, so that experiment should fall out as the `p = q = 1`
case — and **G1 confirms it does, identically**.

## Exactness carries over

Every entry of `G_lambda` is a sum of products of four sines. Up to the
positive constant `4/(Lx Ly) / 16`, which cannot change a rank, the matrix lies
over `Z[x]/Phi_Q`. Rank is the largest `k` with a nonvanishing `k x k` minor
there, and determinants over that ring need no division, so cofactor expansion
decides it with no threshold at all.

The pivot rows `R` and columns `C` from that computation also give the
realization. When `rank(G) = k`,

```
G = G[:,C] * (G[R,C])^-1 * G[R,:]
```

exactly, so the class is realized by `k` scalar second-order sections sharing
its coefficient, with input map `V = (G[R,C])^-1 G[R,:]` and output map
`U = G[:,C]`. The pivots are exact; only the small `k x k` inverse is numerical.

## Results, 13x13 interior (121 cells, Lx = Ly = 12)

| sources x probes | accessible modes | classes | sum of ranks | max rank | transfer dim |
|---|---|---|---|---|---|
| 1 x 1 | 24 | 17 | **14** | 1 | 28 |
| 2 x 1 | 48 | 41 | 40 | 1 | 80 |
| 1 x 2 | 54 | 33 | 32 | 1 | 64 |
| 2 x 2 | 88 | 51 | 74 | 2 | 148 |
| 3 x 3 | 120 | 55 | 102 | 3 | 204 |

- **G1 held exactly.** At the 002 geometry with one source (4,3) and one probe
  (6,4): 24 modes, 17 classes, **3 of rank 0 and 14 of rank 1**, no class of
  higher rank, transfer dimension 28. Those are the same 3 and 14 that 002C2's
  cancellation test produced. The generalization reproduces the special case
  identically, not approximately.
- **G2 held.** `rank(G_lambda) <= min(p, q, |class|)` on all 197 classes
  compared. A single-mode class never carries two independent channels.
- **G4 held.** `sum of ranks < min(p,q) * classes` in every multichannel
  configuration, so classes do not all carry full rank.
- **G5 held — the realization works.** Running `rank(G_lambda)` sections per
  class reproduces the probed 2D stencil at **every** source/probe pair:
  worst relative error **5.45e-14** over all four pairs at 2x2, T = 400. This
  is the load-bearing result; a dimension count that cannot be realized proves
  nothing. It is also independent evidence that the exact ranks are correct,
  since a wrong rank would break the skeleton factorization.
- **G6 held.** Perturbing one entry of a rank-deficient class's exact gain
  matrix by 1 raises its rank from 1 to 2. The computation can fail.

## G3 — what numerical rank costs, measured

The comparison against numerically computed rank failed on 67 assertions on
the first run, in a way that turned out to be the most useful part of the
experiment. Two distinct effects, both measured over 197 classes:

| threshold rule | classes where it disagrees with the exact rank |
|---|---|
| relative to the matrix's own norm, 1e-9 | **66** |
| absolute, 1e-9 of the global scale | **56** |
| absolute, 1e-6 of the global scale | **0** |

1. **A self-relative threshold can never report rank 0.** A class that cancels
   exactly still has entries around 1e-16, and all of its singular values are
   then comparable to its own largest, so the matrix looks full rank. Detecting
   a zero matrix requires scale information from outside it.
2. **Forming `G^T G` squares the condition number**, flooring the smallest
   singular value near `sqrt(eps) * s_1`. The largest singular value this
   experiment had to reject was **3.66e-10** — above a 1e-9 absolute threshold
   that looks conservative. This is the same squaring floor measured in 001L.

The working threshold, 1e-6 of the global scale, clears the largest rejected
singular value by **87x**. But it was chosen knowing both the global scale and
the floor. The exact method needs neither.

## G7 — REFUTED, and the refutation is the finding

I predicted the 2x2 multichannel realization would beat the honest baseline —
the interior stencil rerun once per independent source — by more than 20x.
Measured: **4.34x**.

| sources x probes | stencil MACs/step | modal MACs/step | advantage |
|---|---|---|---|
| 1 x 1 | 803 | 42 | **19.1x** |
| 2 x 2 | 1,606 | 370 | **4.34x** |
| 3 x 3 | 2,409 | 714 | **3.37x** |

The advantage **erodes as channels are added**, strictly and measurably. The
reason is structural: a mode is accessible if SOME source reaches it and SOME
probe sees it, so adding channels grows the accessible set — 24 modes to 88 to
120 — while the stencil baseline grows only linearly in the number of sources.
Spectral merging cannot keep up, because merging is capped by the class count
while rank per class rises toward `min(p,q)`.

This matters for the dispatcher. The modal representation is most valuable for
FEW channels, which is the opposite of the intuition that more observables
mean more to amortize over. Setup is **107,195 MACs**, of which 103,055 are
the exact polynomial work, so break-even is still a single query — but the
per-step advantage, not the setup, is what a many-channel problem erodes.

## Verification

- 002G alone: **5/5 cases, 444 assertions**, both precisions, RC 0.
- Full suite, double: **230/230 cases, 2,670 assertions**, RC 0.
- Full suite, float: **230/230 cases, 2,673 assertions**, RC 0.
- CI, both jobs green on `67f62b4`, its guard reporting
  `executed 230 test cases; assertions: root=2670 build=2670` and
  `exit without the fixture: 1`.
- Exactly +5 cases and +444 assertions over 002C2's 225 / 2,226, so nothing
  else moved. The standing 3-assertion gap, logged as open in 002C2 and
  predating this work, is unchanged in size -- but CI has switched sides:
  it reported the float figure at `887803f` and the double figure here, with
  nothing in that region changed. 002C2's open item is corrected accordingly:
  the gap tracks the toolchain, not the precision.
- Zero warnings at the project's full `-Werror` set in both builds.

## What is not established

- **`2 * sum of ranks` is shown sufficient, not minimal.** The realization
  achieves that dimension; nothing here proves no smaller one exists.
- Two dimensions only, undamped, homogeneous, one grid size (13x13), at most
  3 sources and 3 probes. No 3D, no damping, no heterogeneous media.
- The erosion is measured at one geometry over three channel counts. Whether
  it continues, flattens or reverses at larger `p`, `q` or `L` is unmeasured,
  and three points do not establish a rate.
- All costs are MAC counts. No wall-clock, no resident memory. The 19.1x and
  4.34x are arithmetic-operation ratios against an unoptimized sparse
  reference, not demonstrated speedups against a strong solver.
- The `k x k` pivot inverse is numerical. For `k <= 3` with partial pivoting
  this was harmless at 5e-14, but no bound is proved, and a nearly singular
  pivot block would show up as realization error rather than as a rank error.
- The float build exercises the realization but not the exact arithmetic: the
  modal coefficients are computed in double in both builds.
