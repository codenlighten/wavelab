#!/usr/bin/env python3
"""Pin a TEMPORAL reachable dimension exactly, using the spatial factorization.

WL-OP-001E certified temporal dimensions by building a rational Krylov basis in
the stacked 2N space. That cost 111 s at dimension 46, 2050 s at 84, and
exceeded a three-hour budget at 92 without finishing. WL-OP-001G establishes
that for this undamped, additively driven stepper

    A = [[2I+K, -I], [I, 0]],   B = [b ; 0]

so that V (+) V is A-invariant and contains B, where V = K(K,b) is the SPATIAL
Krylov space. This script turns that into a certificate that is exact on both
sides and cheap:

  UPPER BOUND, proved rather than measured. If
      (a) A's interior rows satisfy A[i][j] = 2*delta_ij + K[i][j],
      (b) A's previous-field block is exactly -I on interior rows,
      (c) A's lower blocks are exactly I and 0,
      (d) A's pinned rows are exactly zero, and so are K's,
      (e) every basis vector of V is exactly zero on the pinned cells,
  then for x, y in V the step A[x;y] = [2x + Kx - y ; x] lies in V (+) V,
  because V is K-invariant and a subspace, and the pinned entries are zero on
  both sides. Hence R(A,B) is contained in V (+) V and
      dim R(A,B) <= 2 dim V.
  Every one of (a)-(e) is checked here as an exact equality over Q.

  LOWER BOUND, independent of all of the above: the rank of the temporal
  Krylov matrix [B, AB, A^2 B, ...] over GF(p) is a lower bound on its rank
  over Q, for any p where the reduction is valid.

  If the two bounds meet, the temporal dimension is PINNED EXACTLY, with no
  rational Krylov basis in 2N dimensions built at any point.

This is the scheme WL-OP-001H asks for, in the one case it already covers.
It does NOT apply to spatially varying damping, where WL-OP-001G measured the
factorization failing (temporal 46 against 2*12); check (b) is what fails there,
and this script refuses rather than reporting a bound.

Usage:  op_pin_temporal.py <temporal.hex> <spatial.hex>
"""

import sys
import time
from fractions import Fraction

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from op_exact_certify import Echelon, PRIMES                       # noqa: E402
from op_compose_certify import read_op, to_integer, matvec_frac    # noqa: E402
from op_compose_certify import crosscheck_mod                      # noqa: E402


def check_blocks(A, K):
    """Verify (a)-(d) as exact equalities over Q. Returns (ok, report)."""
    two_n = len(A)
    n = len(K)
    if two_n != 2 * n:
        return False, "temporal operator is %d x %d, spatial is %d x %d" % (
            two_n, two_n, n, n)

    fails = []
    pinned = (0, n - 1)
    for i in range(n):
        interior = i not in pinned
        for j in range(n):
            d_ij = 1 if i == j else 0
            if interior:
                if Fraction(A[i][j]) != 2 * d_ij + Fraction(K[i][j]):
                    fails.append("top-left [%d][%d]" % (i, j))
                if Fraction(A[i][n + j]) != -d_ij:
                    fails.append("previous-field [%d][%d]" % (i, j))
            if Fraction(A[n + i][j]) != d_ij:
                fails.append("lower-left [%d][%d]" % (i, j))
            if Fraction(A[n + i][n + j]) != 0:
                fails.append("lower-right [%d][%d]" % (i, j))
        if not interior:
            for j in range(two_n):
                if Fraction(A[i][j]) != 0:
                    fails.append("pinned row [%d][%d]" % (i, j))
            for j in range(n):
                if Fraction(K[i][j]) != 0:
                    fails.append("pinned K row [%d][%d]" % (i, j))
        if fails[:1]:
            break
    if fails:
        return False, "%d block equalities failed, first: %s" % (
            len(fails), fails[0])
    return True, "all block equalities exact"


def spatial_basis(Ki, srcs, n):
    """Exact K(K,b) as an echelon basis, with b = sum_s e_s."""
    b = [0] * n
    for s in srcs:
        b[s] = 1
    basis = Echelon(n)
    v = b
    r = 0
    while r < n:
        if not basis.add(v):
            break
        r += 1
        v = [sum(a * c for a, c in zip(row, v) if c) for row in Ki]
    invariant = all(basis.contains(matvec_frac(Ki, row))
                    for _, row in list(basis.rows))
    contains_b = basis.contains([Fraction(x) for x in b])
    return r, invariant, contains_b, basis


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    A, srcs_t = read_op(argv[1])
    K, srcs_s = read_op(argv[2])
    n = len(K)
    print("temporal %s  (%d x %d)" % (argv[1].rsplit("/", 1)[-1],
                                      len(A), len(A)))
    print("spatial  %s  (%d x %d)   sources %s"
          % (argv[2].rsplit("/", 1)[-1], n, n,
             ",".join(str(s) for s in srcs_s)))
    if srcs_t != srcs_s:
        print("REFUSED: the two files name different inputs, %s and %s"
              % (srcs_t, srcs_s))
        return 1
    print()

    t0 = time.time()
    ok, report = check_blocks(A, K)
    print("block structure over Q : %s   (%.1fs)" % (report, time.time() - t0))
    if not ok:
        print()
        print("REFUSED: the factorization does not hold for this operator, so "
              "no upper bound follows from it. (Spatially varying damping "
              "fails here; see WL-OP-001G.)")
        return 1

    Ki, Ek = to_integer(K)
    t0 = time.time()
    d, invariant, has_b, basis = spatial_basis(Ki, srcs_s, n)
    t_sp = time.time() - t0
    # (e): the basis must vanish on the pinned cells, or the step above can
    # leave V (+) V through them.
    clean = all(row[0] == 0 and row[n - 1] == 0 for _, row in basis.rows)
    print("spatial exact dim      : %d   invariant %s  b in V %s  "
          "pinned-clean %s   (%.1fs, scaling 2^%d)"
          % (d, invariant, has_b, clean, t_sp, Ek))
    if not (invariant and has_b and clean):
        print()
        print("REFUSED: the spatial certificate itself did not close.")
        return 1

    upper = 2 * d
    print("UPPER BOUND            : dim R(A,B) <= %d" % upper)

    Ai, Ea = to_integer(A)
    t0 = time.time()
    mods = [crosscheck_mod(Ai, srcs_t, p) for p in PRIMES]
    t_mod = time.time() - t0
    lower = max(mods)
    print("mod-p temporal ranks   : %s   (%.1fs, scaling 2^%d)"
          % (",".join(str(x) for x in mods), t_mod, Ea))
    print("LOWER BOUND            : dim R(A,B) >= %d" % lower)
    print()

    total = t_sp + t_mod
    if lower == upper:
        print("PINNED EXACTLY: dim R(A,B) = %d, in %.1fs total, with no "
              "rational Krylov basis built in %d dimensions."
              % (upper, total, len(A)))
        return 0
    print("NOT PINNED: bounds %d <= dim <= %d do not meet. The dimension is "
          "somewhere between; neither bound is wrong." % (lower, upper))
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
