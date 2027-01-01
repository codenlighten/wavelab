# WL-OP-002E4B — Berlekamp–Massey discovery of the reachability certificates

Protocol frozen before measurement: [`WL_OP_002E4B_PROTOCOL.md`](WL_OP_002E4B_PROTOCOL.md).

002E4 certified all seven 13×13 configurations but spent 6,843 s doing it, of
which **98.9% was discovery** — the dense Krylov elimination — against 1.1% for
the exact verification that is the only part which certifies anything. The
review proposed replacing discovery with a Wiedemann-style projected Krylov and
Berlekamp–Massey recurrence discovery. That is what this does, and it works:
**19.1× on matched per-prime discovery, 16.2× end to end, with every certified
degree, prime count and coefficient bit length unchanged.**

## The route, and why its output is still exact

For a projection `u`, the sequence `s_j = u^T M^j b` is linearly recurrent, and
its minimal recurrence `L_u` divides the input-dependent minimal polynomial
`p_b`: if `p_b(M)b = 0` the sequence obeys that recurrence, so the shortest one
divides it. The `lcm` over several projections is still a divisor. The
candidate is then checked by `p(M)b == 0` over `F_p`, and **a divisor of `p_b`
that annihilates `b` is `p_b`**.

That last step is what keeps this from being a probabilistic method with a
probabilistic answer. An unlucky projection yields a proper divisor, the check
fails, and the routine pays for another projection. It never returns a wrong
degree. Nothing probabilistic survives into the output.

Everything downstream is 002E4's, untouched: CRT across primes, a reserved
witness prime, the symmetric lift, and exact integer Horner. **This experiment
changes how the candidate is found, not how it is proved.**

Berlekamp–Massey is online, so early termination costs nothing: the pass stops
as soon as the recurrence has settled and the candidate verifies. Measured
matrix-vector products come to exactly `2r + 8` — twice the degree plus the
slack the settling rule asks for — so a degree well below the ambient dimension
costs proportionally fewer matvecs.

## W1 — Berlekamp–Massey on known recurrences

Both implementations (`bench/op_certify_reach.py`, `tests/unit/wiedemann.hpp`)
recover **6 of 6** synthetic sequences of known minimal polynomial, degrees 1
through 8, exactly. The zero sequence correctly yields degree 0, which the
discovery routine refuses as an answer.

The divisor mechanism is tested directly rather than assumed: a sequence built
from `a = x+3` returns `a`, which is a **proper** divisor of `a·b` for
`b = x²+2x+5`, and the `lcm` of the two separately discovered factors rebuilds
the product exactly. That is the case the `lcm` exists for.

## W2/W3 — the answer is identical, not merely equal in degree

`p_b` is unique, so agreement with the dense route is required, not hoped for.
Across 7 configurations × 2 primes in C++ at 13×13, 7 × 1 prime in Python at
13×13, 5 × 2 at 9×9 and 2 × 2 at 7×7: **every degree agrees and every
coefficient vector is identical entry for entry**. One projection sufficed in
every case (prediction P2).

## W4 — matched cost, same process, same primes

Modular multiplications, counted exactly by the instrumented arithmetic, so
this number does not depend on machine load:

| configuration | degree | matvecs | BM mulmod | dense mulmod | ratio |
|---|---|---|---|---|---|
| undamped | 102 | 212 | 246,445 | 1,625,219 | 6× |
| one damped cell | 128 | 264 | 318,283 | 3,163,318 | 9× |
| two separated | 168 | 344 | 436,723 | 5,843,533 | 13× |
| cluster of 5 | 146 | 300 | 370,393 | 4,753,691 | 12× |
| strip of 11 | 178 | 364 | 467,833 | 6,561,439 | 14× |
| boundary ring | 182 | 372 | 480,445 | 7,632,841 | 15× |
| sparse of 8 | 234 | 476 | 653,137 | 13,172,082 | 20× |

The ratio grows with degree, which is the `O(r²·dim)` against
`O(r·dim + r²)` prediction behaving as stated.

Wall-clock, one process, same model, same prime, 13×13:

| configuration | degree | dense s | Berlekamp–Massey s | speedup |
|---|---|---|---|---|
| undamped | 102 | 3.78 | 0.35 | 10.88× |
| one damped cell | 128 | 6.53 | 0.67 | 9.78× |
| two separated | 168 | 12.76 | 0.60 | 21.36× |
| cluster of 5 | 146 | 8.72 | 0.58 | 15.10× |
| strip of 11 | 178 | 12.02 | 0.61 | 19.54× |
| boundary ring | 182 | 16.20 | 0.72 | 22.42× |
| sparse of 8 | 234 | 25.23 | 0.93 | 27.07× |
| **total** | | **85.2** | **4.5** | **19.12×** |

Wall-clock beats the modular-multiplication ratio (27× against 20× at the
largest degree) because the dense route also pays for list traversal and
additions that the mulmod counter does not count. Both numbers are reported
rather than the flattering one alone.

Smaller grids, same comparison: **7.56×** at 98 ambient dimensions, and only
**2.03×** at 50. The advantage is a function of degree, and at small sizes the
`2r` matvecs are not yet worth their fixed cost. Two grid sizes and one
dimension do not establish a scaling law.

## W5/W6 — the full certification, unchanged output

| configuration | degree | primes | max \|a_j\| bits | discovery | reconstruct | verify |
|---|---|---|---|---|---|---|
| undamped | 102 | 19 | 577 | 16.8 s | 0.07 s | 4.05 s |
| one damped cell | 128 | 24 | 724 | 32.8 s | 0.13 s | 7.68 s |
| two separated | 168 | 31 | 950 | 51.7 s | 0.21 s | 11.70 s |
| cluster of 5 | 146 | 27 | 825 | 44.0 s | 0.13 s | 9.51 s |
| sparse of 8 | 234 | 43 | 1,323 | 110.3 s | 0.45 s | 22.83 s |
| strip of 11 | 178 | 33 | 1,006 | 52.6 s | 0.18 s | 10.19 s |
| boundary ring | 182 | 34 | 1,025 | 37.0 s | 0.17 s | 9.13 s |

**Total 422.4 s against 002E4's 6,843 s — 16.2×.** Every degree, every prime
count and every coefficient bit length is identical to 002E4's table. Peak RSS
**14,944 kB (14.6 MiB)** against 16.7 MiB.

Discovery alone went 6,768 s → 345.2 s, **19.6×**, which agrees with the
matched per-prime 19.1× measured independently.

## W7 — corrupted certificates

Still rejected: **9/9** in Python (single-coefficient perturbations at three
positions × three deltas) and **9/9** in C++ against the freshly discovered
certificate. The verification path did not change, so this is a regression
check rather than a new result.

## Frozen predictions

| | prediction | outcome |
|---|---|---|
| P1 | ≥ 5× per-prime discovery at dim 242 | **confirmed** — 19.1× |
| P2 | one projection everywhere | **confirmed** — 1 in every case measured |
| P3 | degrees and coefficients unchanged | **confirmed** — identical, including prime counts and bit lengths |
| P4 | peak RSS below 16.7 MiB | **confirmed, but barely** — 14.6 MiB |
| P5 | total under 1,400 s | **confirmed** — 422.4 s |

P4 deserves the qualification. I predicted the memory would drop because the
dense `r × dim` basis disappears; it did drop, but only by 1.8 MiB, because
that basis was never the dominant allocation — Python's integer objects and the
model's sparse rows were. The prediction was right for a reason that turns out
to be a small part of the total.

## What this shifted, and what it did not

The cost balance has moved. In 002E4 discovery was 98.9% of the total and exact
verification 1.1%; it is now **81.7% and 17.8%**. Further work on discovery has
much less headroom than it had this morning — the worst case is 110 s of
discovery against 23 s of verification, not 3,045 s against 25 s.

A pool-size defect showed up on the first full run and is worth recording: with
`--primes 40` the pool minus the reserved witness is 39, and "sparse of 8"
needs 43, so it reported `NOT certified within 39 primes (rank 234)`. The
degree was found correctly; the CRT reconstruction simply ran out of primes.
That is a driver argument, not a method failure, and the rerun with
`--primes 50` certified it with the same 43 primes and the same 1,323 bits as
002E4.

## What this does not establish

- **No new mathematical claim.** Every certified dimension was already
  certified in 002E4. This is a cost result.
- **Discovery is still over `F_p`.** An unlucky prime can understate a degree;
  that is why the modular run is a lower bound and the integer Horner check is
  the certificate. Unchanged from 002E4.
- **Single input only.** `p_b` belongs to one `b`. Block Wiedemann for several
  inputs is not implemented.
- **No asymptotic scaling law.** Three grid sizes, one spatial dimension.
- **The projections are a deterministic xorshift**, which makes runs
  reproducible, not adversarially safe. A deliberately chosen `u` could force
  extra passes; it could not force a wrong answer, because of the annihilation
  check.
- **The 6,843 s baseline was measured in 002E4's own run**, not side by side
  with this one. The side-by-side measurement is the per-prime table above; the
  two agree (19.1× and 19.6×), which is corroboration, not proof.

## Test and suite state

`tests/unit/test_wiedemann.cpp`, three cases: Berlekamp–Massey against known
recurrences, exact agreement with dense elimination on all 7 configurations ×
2 primes, and the perturbation control. Run alone: **3 passed, 113
assertions**.

Full suites: **264/264, 4,784 assertions** (double) and **4,787** (float) --
the same three-assertion toolchain gap carried since 001N -- with no warnings
under the project's `-Werror` set, GCC 15's `-Werror=null-dereference`
included.
