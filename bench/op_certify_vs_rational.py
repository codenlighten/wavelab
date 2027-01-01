"""WL-OP-002E4 -- certifier against direct rational elimination, same cases.

op_rational_reach.py measures exact reachable dimensions by Fraction Gaussian
elimination.  This driver runs the 002E4 certifier on *exactly* the same nine
configurations so the two costs are comparable, and checks that the certified
degree equals the rational dimension in every case.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import op_certify_reach as cert      # noqa: E402
import op_rational_reach as rat      # noqa: E402

# (label, nside, name, damped cells, source) -- copied from op_rational_reach.
CASES = [
    ("5x5", 5, "undamped", [], 2 * 5 + 1),
    ("5x5", 5, "source cell", [2 * 5 + 1], 2 * 5 + 1),
    ("5x5", 5, "one other cell", [3 * 5 + 3], 2 * 5 + 1),
    ("5x5", 5, "two cells", [1 * 5 + 1, 4 * 5 + 4], 2 * 5 + 1),
    ("5x5", 5, "ring of 16", [i * 5 + j for i in range(5) for j in range(5)
                              if i in (0, 4) or j in (0, 4)], 2 * 5 + 1),
    ("7x7", 7, "undamped", [], 3 * 7 + 2),
    ("7x7", 7, "source cell", [3 * 7 + 2], 3 * 7 + 2),
    ("7x7", 7, "one other cell", [4 * 7 + 4], 3 * 7 + 2),
    ("7x7", 7, "two cells", [1 * 7 + 1, 5 * 7 + 5], 3 * 7 + 2),
]


def main():
    pool = cert.primes_below(2 ** 31 - 1, 40)
    print("| case | rational dim | rational time | certified degree | "
          "primes | certify time | speedup |")
    print("|---|---|---|---|---|---|---|")
    agree = 0
    for label, nside, name, cells, src in CASES:
        n, K, d = rat.model(nside, cells)
        t0 = time.time()
        dim_q = rat.krylov_dim_Q(n, K, d, src)
        t_rat = time.time() - t0

        t0 = time.time()
        r = cert.certify(f"{label} {name}", nside, cells, src, pool,
                         verbose=False)
        t_cert = time.time() - t0

        ok = r.get("certified") and r.get("degree") == dim_q
        agree += 1 if ok else 0
        print(f"| {label} {name} | {dim_q} of {2 * n} | {t_rat:.1f} s | "
              f"{r.get('degree')} | {r.get('primes')} | {t_cert:.1f} s | "
              f"{t_rat / t_cert:.1f}x |" + ("" if ok else "  **MISMATCH**"))
    print(f"\nagreement: {agree} of {len(CASES)}")
    return 0 if agree == len(CASES) else 1


if __name__ == "__main__":
    sys.exit(main())
