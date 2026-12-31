#!/usr/bin/env python3
"""WL-OP-002E4B -- Berlekamp-Massey discovery against 002E4's dense elimination.

Both routines live in op_certify_reach.py and are called here in one process on
the same model, the same source, the same primes.  p_b is unique, so agreement
is required: the degrees AND the coefficient vectors must be identical, not
merely close.

W1  Berlekamp-Massey on sequences of known minimal polynomial.
W2  degree and coefficients agree with dense elimination, every configuration.
W3  how many projections were needed.
W4  matched per-prime discovery timing.

Run:  python3 bench/op_wiedemann_compare.py [--grid 9] [--primes 3]
"""

import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from op_certify_reach import (                      # noqa: E402
    berlekamp_massey, build_M, modular_krylov, poly_lcm, poly_mul, poly_trim,
    primes_below, wiedemann_krylov,
)


def w1_synthetic(p):
    """Sequences built from a known monic recurrence must come back exactly."""
    def seq_from(L, n):
        d = len(L) - 1
        s = [pow(7, i + 1, p) for i in range(d)]
        while len(s) < n:
            nxt = 0
            for k in range(d):
                nxt = (nxt - L[k] * s[len(s) - d + k]) % p
            s.append(nxt)
        return s

    cases = [[3, 1], [5, 2, 1], [1, 0, 0, 1], [p - 1, 4, 7, 2, 1],
             [2, 3, 5, 7, 11, 13, 1], [1, 1, 1, 1, 1, 1, 1, 1, 1]]
    ok = 0
    for coeffs in cases:
        L = poly_trim(coeffs, p)
        if berlekamp_massey(seq_from(L, 4 * len(L) + 8), p) == L:
            ok += 1
    # A sequence whose minimal recurrence is a PROPER divisor of a product:
    # one projection can only ever see a divisor, which is why lcm exists.
    a, b = poly_trim([3, 1], p), poly_trim([5, 2, 1], p)
    prod = poly_mul(a, b, p)
    got_a = berlekamp_massey(seq_from(a, 40), p)
    divisor_seen = (got_a == a and got_a != prod)
    lcm_recovers = (poly_lcm(got_a, berlekamp_massey(seq_from(b, 40), p), p)
                    == prod)
    print(f"W1  minimal polynomials recovered {ok}/{len(cases)}; "
          f"proper divisor observed {divisor_seen}; "
          f"lcm of two divisors rebuilds the product {lcm_recovers}")
    return ok == len(cases) and divisor_seen and lcm_recovers


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid", type=int, default=9)
    ap.add_argument("--primes", type=int, default=3)
    args = ap.parse_args()

    nside = args.grid - 2
    ncell = nside * nside
    pool = primes_below(2 ** 31 - 1, args.primes)

    def cell(i, j):
        return (i - 1) * nside + (j - 1)

    src = cell(4, 3)
    configs = [
        ("undamped", []),
        ("one damped cell", [cell(6, 6)]),
        ("two separated", [cell(3, 3), cell(9, 9)]),
        ("cluster of 5", [cell(6, 6), cell(5, 6), cell(7, 6),
                          cell(6, 5), cell(6, 7)]),
        ("strip", [cell(6, j) for j in range(1, nside + 1)]),
        ("boundary ring", [cell(i, j) for i in range(1, nside + 1)
                           for j in range(1, nside + 1)
                           if i in (1, nside) or j in (1, nside)]),
        ("sparse of 8", sorted({cell(1 + (3 * t + 1) % 11, 1 + (7 * t + 2) % 11)
                                for t in range(8)})),
    ]

    print(f"WL-OP-002E4B -- {args.grid}x{args.grid} grid "
          f"({2 * ncell} ambient), {len(pool)} primes", flush=True)
    all_ok = w1_synthetic(pool[0])

    print("\n| configuration | p | degree | agree | coeffs equal | proj | "
          "dense s | BM s | speedup |")
    print("|---|---|---|---|---|---|---|---|---|")
    rows_out = []
    for name, cells in configs:
        if cells and max(cells) >= ncell:
            print(f"| {name} | - | - | SKIPPED (does not fit) | | | | | |")
            continue
        _n, rows = build_M(nside, cells)
        for p in pool:
            t0 = time.time()
            r_d, c_d = modular_krylov(rows, src, p)
            t_dense = time.time() - t0
            t0 = time.time()
            r_w, c_w, nproj = wiedemann_krylov(rows, src, p)
            t_bm = time.time() - t0
            agree = (r_d == r_w)
            same = (c_d == c_w)
            all_ok = all_ok and agree and same
            rows_out.append((t_dense, t_bm))
            print(f"| {name} | {p} | {r_d} | "
                  f"{'yes' if agree else 'NO ' + str(r_w)} | "
                  f"{'yes' if same else 'NO'} | {nproj} | "
                  f"{t_dense:.2f} | {t_bm:.2f} | "
                  f"{t_dense / t_bm if t_bm else 0:.2f}x |", flush=True)

    td = sum(a for a, _ in rows_out)
    tb = sum(b for _, b in rows_out)
    print(f"\nW4  totals: dense {td:.1f}s, Berlekamp-Massey {tb:.1f}s, "
          f"{td / tb if tb else 0:.2f}x")
    print("W2/W3 " + ("all degrees and coefficient vectors identical"
                      if all_ok else "MISMATCH -- see the table"))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
