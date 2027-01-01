#!/usr/bin/env python3
"""WL-OP-001C -- finite-field rank certificate for the extracted operator.

SUPERSEDED IN PART: this script's claim of an exact upper bound relied on a
floating-point Arnoldi breakdown, which certifies nothing over Q. Use
bench/op_exact_certify.py, which verifies invariance and source containment
in exact rational arithmetic and bounds the dimension from both sides. The
finite-field ranks computed here remain valid as exact LOWER bounds.

Floating point cannot settle the Hankel rank for this system: the estimate
slides from 24 to 40 purely with the cutoff and the separation margin never
exceeds ~1.8 (see tests/unit/test_operator_dimension.cpp). This script
settles it exactly instead.

float64 values are dyadic rationals, so the operator wavelab stored can be
re-encoded with NO loss: multiply every entry by a common 2^E and the matrix
becomes integral. Ranks are then computed over GF(p) for several primes.

What that does and does not prove, stated precisely:

  * rank over GF(p) <= rank over Q, always. So a mod-p rank is a certified
    LOWER bound on the rational rank.
  * The reachable dimension (Arnoldi, well-conditioned, exact integer) is a
    certified UPPER bound on the McMillan degree.
  * When the two coincide the rank is pinned exactly, with no appeal to
    agreement between primes.
  * Agreement across independent primes is corroboration, not proof, since
    only finitely many primes can drop the rank.

As the review notes: the exact rational model of the stored coefficients and
the rounded floating-point evolution are not the same mathematical object.
This certifies the former. The latter is what 001A measured.
"""
from fractions import Fraction
import sys

PRIMES = [(1 << 31) - 1, 2147483647 - 60, 1000003, 999999937]
PRIMES = [2147483647, 2147483629, 2147483587, 1000000007]


def read_matrix(path):
    with open(path) as fh:
        n = int(fh.readline().strip())
        rows = []
        for _ in range(n):
            rows.append([float.fromhex(tok) for tok in fh.readline().split()])
    assert all(len(r) == n for r in rows), "ragged operator file"
    return rows


def to_integer_matrix(A):
    """Exact: every float64 is m * 2^e. Scale by 2^E, E = -min(e)."""
    fracs = [[Fraction(v) for v in row] for row in A]
    E = 0
    for row in fracs:
        for f in row:
            d = f.denominator
            assert d & (d - 1) == 0, "not a dyadic rational"
            E = max(E, d.bit_length() - 1)
    scale = 1 << E
    ints = [[int(f * scale) for f in row] for row in fracs]
    # verify the scaling is lossless
    for i, row in enumerate(fracs):
        for j, f in enumerate(row):
            assert Fraction(ints[i][j], scale) == f
    return ints, E


def rank_mod(M, p):
    M = [[x % p for x in row] for row in M]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return r


def matvec_mod(A, x, p):
    return [sum(a * b for a, b in zip(row, x)) % p for row in A]


def controllability(A, s, p, n):
    """[B, AB, ..., A^{n-1}B] with B = e_s, columns mod p."""
    cols = []
    v = [0] * n
    v[s] = 1
    for _ in range(n):
        cols.append(v)
        v = matvec_mod(A, v, p)
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def observability(A, r, p, n):
    """[C; CA; ...; CA^{n-1}] with C = e_r^T, rows mod p."""
    At = [[A[j][i] for j in range(n)] for i in range(n)]
    rows = []
    w = [0] * n
    w[r] = 1
    for _ in range(n):
        rows.append(list(w))
        w = matvec_mod(At, w, p)
    return rows


def matmul_mod(X, Y, p):
    cols = len(Y[0])
    Yt = [[Y[i][j] for i in range(len(Y))] for j in range(cols)]
    return [[sum(a * b for a, b in zip(row, col)) % p for col in Yt]
            for row in X]


def main(path):
    A = read_matrix(path)
    n = len(A)
    Ai, E = to_integer_matrix(A)
    print("operator %dx%d, scaled by 2^%d (lossless)" % (n, n, E))
    print()
    print("%-6s %-10s %-10s %-10s %-10s" %
          ("cell", "rank R", "rank O", "rank H=O*R", "primes agree"))
    results = {}
    for s in (12, 8, 6, 5, 4):
        per_prime = []
        for p in PRIMES:
            R = controllability(Ai, s, p, n)
            O = observability(Ai, s, p, n)
            H = matmul_mod(O, R, p)
            per_prime.append((rank_mod(R, p), rank_mod(O, p), rank_mod(H, p)))
        agree = len(set(per_prime)) == 1
        rR, rO, rH = per_prime[0]
        print("%-6d %-10d %-10d %-10d %-10s" % (s, rR, rO, rH, agree))
        results[s] = (rR, rO, rH, agree, per_prime)
    print()
    print("law 2*#{m in 1..23 : 24 does not divide m*s}:")
    for s in sorted(results):
        law = 2 * sum(1 for m in range(1, 24) if (m * s) % 24)
        rR, rO, rH, agree, per_prime = results[s]
        verdict = "EXACT" if (rH == law and rR == law) else "MISMATCH"
        print("  s=%-3d law=%-3d rank R=%-3d rank H=%-3d  %s"
              % (s, law, rR, rH, verdict))
        if not agree:
            print("    per-prime: %s" % (per_prime,))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "wl_op_A.hex"))
