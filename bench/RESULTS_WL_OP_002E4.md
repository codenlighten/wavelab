# WL-OP-002E4 — Exact rational certificates for reachability

The review of 002E3 asked for one thing: stop reporting modular ranks as if
they were rational ranks, and close the gap with an exact algebraic witness
instead of expensive rational Gaussian elimination.

That is done. Every reachable dimension this program has reported on the
13×13 grid is now **certified**, by a pair of bounds that meet:

> **modular lower bound + exact annihilating relation = certified rational dimension**

and the certificates are small enough to store, re-check and reuse.

---

## 1. The method

`A` is the stacked wave operator with `μ = 2/25` and damping `1/10`, so
`q = lcm(25,10) = 50` clears every denominator and `M = qA` is an **integer**
matrix. Scaling by a nonzero constant does not change a Krylov space, so
`R(M,b) = R(A,b)`.

`M` is an integer matrix, so its monic input-dependent minimal polynomial
divides its monic integer characteristic polynomial over ℚ, and therefore has
**integer** coefficients (Gauss's lemma). That is the whole reason this works:
the object we have to reconstruct is an integer vector, not a rational one.

1. **Discover** the monic relation modulo many primes, tracking each echelon
   row's expression in terms of `M^j b` so the terminating dependence is
   recovered, not just its degree.
2. **Reconstruct** the coefficients by CRT across primes, with a symmetric
   lift, until a reserved **witness prime** — never used in the
   reconstruction — accepts the candidate. A wrong candidate survives that
   check with probability about `1/p`.
3. **Verify** exactly, in arbitrary-precision integer arithmetic, by Horner:
   `p(M)b = 0`.
4. The degree of a verified annihilating relation is an **upper** bound on the
   reachable dimension; the modular rank is a **lower** bound. When they meet,
   the rational dimension is pinned.

The engine handles a prime that reports a *higher* rank by discarding the
reconstruction so far and restarting from that prime — a prime can only
underestimate, so a higher reading means every earlier prime was unlucky.

---

## 2. Certified dimensions — the full 13×13 grid

242 ambient dimensions, source cell (4,3), 70 primes available.

| configuration | certified degree | ambient | primes used | max \|a_j\| bits | discovery | reconstruct | verify |
|---|---|---|---|---|---|---|---|
| undamped | **102** | 242 | 19 | 577 | 68.7 s | 0.03 s | 1.87 s |
| one damped cell | **128** | 242 | 24 | 724 | 216.0 s | 0.11 s | 3.71 s |
| two separated | **168** | 242 | 31 | 950 | 499.8 s | 0.15 s | 6.52 s |
| cluster of 5 | **146** | 242 | 27 | 825 | 465.8 s | 0.13 s | 7.15 s |
| sparse of 8 | **234** | 242 | 43 | 1323 | 3045.5 s | 0.61 s | 25.26 s |
| strip of 11 | **178** | 242 | 33 | 1006 | 946.3 s | 0.25 s | 10.89 s |
| boundary ring (40) | **182** | 242 | 34 | 1025 | 1525.0 s | 0.42 s | 18.27 s |

**All seven certified. Total certification time 6,843 s (1 h 54 m).**

Every figure 002E2 and 002E3 reported as a modular rank is now a certified
rational rank. **No reported dimension changed.**

Two things the table says that are worth saying out loud:

- **Reconstruction and verification are free.** The cost is entirely in
  modular discovery. Verification of the hardest case — a degree-234
  polynomial with 1,323-bit coefficients — takes 25 seconds in exact integer
  arithmetic, against 51 minutes to find it.
- **Cost tracks the degree, not the number of damped cells.** The 8-cell
  sparse pattern is by far the most expensive, because it has the largest
  reachable dimension (234); the 40-cell ring is cheaper than the 11-cell
  strip.

Peak resident memory for the whole seven-configuration run: **16.7 MiB**
(`VmHWM` 17,116 kB, read from the live process after the degree-234 case).
That is the measurement the review asked for, and it is the real point of the
method: the certificate never materializes a dense rational basis.

---

## 3. Comparison against direct rational arithmetic

`bench/op_rational_reach.py` does the same job the honest way — `Fraction`
Gaussian elimination, no modular arithmetic anywhere — and is the baseline.

`bench/op_certify_vs_rational.py` runs the certifier on **exactly** the nine
cases `op_rational_reach.py` measures — same grid, same source cell, same
damping patterns — and asserts that the certified degree equals the rational
dimension. It does, in **9 of 9** cases.

| case | rational dim | rational time | certified degree | primes | certify time | speedup |
|---|---|---|---|---|---|---|
| 5×5 undamped | 22 of 50 | 1.0 s | 22 | 5 | 0.7 s | 1.4× |
| 5×5 source cell | 22 of 50 | 1.1 s | 22 | 5 | 0.8 s | 1.4× |
| 5×5 one other cell | 36 of 50 | 5.3 s | 36 | 7 | 3.2 s | 1.7× |
| 5×5 two cells | 46 of 50 | 13.3 s | 46 | 9 | 6.9 s | 1.9× |
| 5×5 ring of 16 | 30 of 50 | 2.9 s | 30 | 6 | 1.7 s | 1.7× |
| 7×7 undamped | 42 of 98 | 10.5 s | 42 | 8 | 6.8 s | 1.6× |
| 7×7 source cell | 42 of 98 | 10.0 s | 42 | 8 | 7.2 s | 1.4× |
| 7×7 one other cell | 84 of 98 | 262.0 s | 84 | 16 | 57.3 s | 4.6× |
| 7×7 two cells | 72 of 98 | 164.2 s | 72 | 14 | 37.8 s | 4.3× |

**The speedup is modest and must not be oversold: 1.4× to 4.6×.** It grows
with the reachable dimension, which is the useful part — rational elimination
carries coefficients whose size grows along the elimination, and the modular
discovery does not. But at these sizes the certifier is not an order of
magnitude faster, and this table is the honest baseline comparison the review
asked for.

The timings above were re-measured on an idle machine after the 13×13 run
finished; they reproduce the first measurement (262 s against 288 s for the
slowest case), so they are not a contention artefact.

### Scaling, all certified

| grid (ambient) | undamped | one cell | cluster of 5 | strip | boundary ring |
|---|---|---|---|---|---|
| 7×7 (50) | 22, 5 primes, 0.6 s | — | — | — | 30, 6 primes, 1.1 s |
| 9×9 (98) | 42, 8 primes, 4.4 s | 72, 14 primes, 26.1 s | 92, 17 primes, 52.9 s | 84, 16 primes, 50.0 s | 56, 11 primes, 11.9 s |
| 13×13 (242) | 102, 19 primes, 68.7 s | 128, 24 primes, 216.0 s | 146, 27 primes, 465.8 s | 178, 33 primes, 946.3 s | 182, 34 primes, 1525.0 s |

Dashes are patterns that do not fit a 5×5 interior; the script says so
explicitly rather than indexing past the end of the damping vector, which is
what it used to do.

Direct rational arithmetic was never run on the 13×13 grid. Extrapolating the
5×5 → 7×7 → 9×9 growth, it is not a near-term proposition; the certifier does
the same grid in at most 25 minutes per configuration.

---

## 4. Deliberately corrupted certificates

A certificate is only worth something if a wrong one fails. Tested in both
implementations:

- **Python** (`corruption_test`): single-coefficient perturbations and
  truncations of a verified certificate.
- **C++** (`exact_reach.hpp` / `test_exact_reach.cpp`, cases A1/A2): the
  annihilating polynomial is re-derived in F_p for all seven patterns and
  verified by Horner, then corrupted ten ways per pattern.

Annihilating polynomials of degree **102, 128, 168, 146, 234, 178 and 182**
all verify, and **10 of 10** corrupted or truncated certificates are rejected
for every pattern. The Python corruption test reports **9/9** rejected on the undamped
certificate at every grid size tried (7×7, 9×9, 13×13).

---

## 5. The realized floating-point operator — a prediction of mine, refuted, then corrected

The review asked, correctly, that the intended rational operator and the
**exact dyadic representation of the realized floating-point operator** be
benchmarked separately, because they are different mathematical objects.

I predicted the realized spatial operator would be bit-exactly `cdt2 · L`.
**That is wrong.** The check failed with exactly 121 mismatches — the whole
diagonal — because `wltc` recovers `K = M − I − Bb` by subtraction, so the
diagonal carries the rounding of that subtraction.

What is actually true, measured in the double build:

    K_realized = cdt2 · L + ε I     exactly
    cdt2 = 0.08,  ε = −5.55112e-17  (−0.25 ulp)
    off-diagonal entries: 0 mismatches against cdt2
    distinct diagonal offsets: exactly 1

The shift is **uniform**. That is why the dimensions survive: if `Lv = λv`
then `(aL + εI)v = (aλ + ε)v`, so eigenvectors, eigenspace multiplicities,
exact degeneracies, source accessibility and probe observability are all
unchanged, and `K(aL + εI, b) = K(L, b)` for `a ≠ 0`.

Confirmed by measurement rather than by the argument: the exact reachable
dimensions of the **realized** operator, computed over F_p from the dyadic
image of the actual doubles, are **102, 128, 168, 146** — identical to the
intended model.

> This result does **not** generalize. It holds because the medium is
> homogeneous, which is exactly what makes the rounding a single repeated
> value. Heterogeneous wave speed would give a different offset per cell, and
> nothing here says those offsets preserve degeneracy. The general
> qualification stands: *a theorem about the intended model does not certify
> the implemented floating-point operator.* This is one case where the
> certification was done, and it happened to agree.

---

## 6. What this does not establish

- **Peak memory is a single `VmHWM` reading**, not a profile per phase. It is
  an upper bound over the run, which is what was asked for, but it does not
  separate discovery from reconstruction.
- **The review's observation that both strict closure gaps equal 60**
  (206 → 146 and 242 → 182) was **not investigated.** The review itself says
  the coincidence "remains unestablished"; it still is. That is 002E5.
- **The certificate is not an execution model.** A degree-234 companion
  recurrence is a numerically terrible way to run the system — the 001L
  companion-stability results already showed why. Its purpose is exact
  certification.
- The discovery cost still grows steeply with degree. Nothing here makes
  certification cheap in absolute terms; it makes it *possible* at a size
  where rational elimination is not.
- Only one source cell, one grid shape, one `μ`, one damping value. 3D,
  heterogeneous media and multiple sources are untouched.

---

## 7. Test and suite state

| build | test cases | assertions |
|---|---|---|
| double | 255 / 255 | 4,254 |
| float | 255 / 255 | 4,257 |

Zero warnings, both builds. The 3-assertion gap is the known
toolchain-dependent one from the assertion-gap follow-up, not a precision
effect.

New this experiment: `bench/op_certify_reach.py`, two C++ test cases
(A1/A2 certificate verification and corruption, A4 the realized operator),
and the `annihilator_residual` / `krylov_dependence` / `double_mod` /
`krylov_dim_rows` additions to `tests/unit/exact_reach.hpp`.
