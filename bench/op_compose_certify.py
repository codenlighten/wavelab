#!/usr/bin/env python3
"""Exact rational reachability certificates for the WL-OP-001E compositions.

op_exact_certify.py certifies R(A, e_s) for a SINGLE unit input. 001E drives
two cells from one input, so the Krylov vector is b = sum_s e_s, and the
operator files carry their source list in the header. This script does that
case.

WHAT IS CERTIFIED, and how the claim is bounded from both sides:

  * the dimension is at least r, because r independent vectors are exhibited
    in reduced row-echelon form over Q;
  * it is at most r, because span(V) is verified A-invariant -- A*v reduces to
    exactly zero against the basis for EVERY basis vector v, not merely for
    the A^r b that ended the iteration -- and b is verified to lie in V.

Floating-point Arnoldi gives neither bound: a residual of 1e-16 is not a
residual of zero. This matters concretely in 001E2, where the floating-point
dimension at delta = 0.1 reads 84 and at delta = 1e-4 reads 94. At most one of
those can be a property of the operator.

SCALING. Every entry is a float64, hence a dyadic rational. Multiplying the
whole operator by 2^E, with E the largest denominator exponent present, makes
it an INTEGER matrix. Scaling by a nonzero constant leaves span{b, Ab, ...},
its invariance and the membership of b all unchanged, so a certificate for
2^E A is a certificate for A -- and the Krylov vectors stay exact integers
instead of fractions whose denominators compound over 94 steps. The scaling is
verified lossless entry by entry before anything else happens.

mod-p ranks are reported as an independent cross-check. They bound the
rational rank from below only; the claim above does not rest on them.
"""

import sys
import time
from fractions import Fraction

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from op_exact_certify import Echelon, PRIMES, rank_mod   # noqa: E402


def read_op(path):
    """Read the 001E export: 'm k', k source indices, then m rows of hex."""
    with open(path) as fh:
        head = fh.readline().split()
        m, k = int(head[0]), int(head[1])
        srcs = [int(x) for x in fh.readline().split()]
        if len(srcs) != k:
            raise ValueError("%s: header promises %d sources, lists %d"
                             % (path, k, len(srcs)))
        rows = [[float.fromhex(t) for t in fh.readline().split()]
                for _ in range(m)]
    if any(len(r) != m for r in rows):
        raise ValueError("ragged operator file: %s" % path)
    return rows, srcs


def to_integer(A):
    """Scale the dyadic-rational operator to integers. Verified lossless."""
    E = 0
    for row in A:
        for v in row:
            f = Fraction(v)
            d = f.denominator
            if d & (d - 1):
                raise ValueError("entry is not a dyadic rational: %r" % v)
            E = max(E, d.bit_length() - 1)
    scale = 1 << E
    Ai = []
    for row in A:
        irow = []
        for v in row:
            f = Fraction(v) * scale
            if f.denominator != 1:
                raise ValueError("scaling by 2^%d did not clear %r" % (E, v))
            irow.append(int(f))
        Ai.append(irow)
    return Ai, E


def matvec_int(A, x):
    return [sum(a * b for a, b in zip(row, x) if b) for row in A]


def matvec_frac(A, x):
    return [sum((Fraction(a) * b for a, b in zip(row, x) if b), Fraction(0))
            for row in A]


def exact_reachable(Ai, srcs):
    """Exact dim of R(Ai, b) with b = sum_s e_s, plus both certificates."""
    n = len(Ai)
    b = [0] * n
    for s in srcs:
        b[s] = 1

    basis = Echelon(n)
    v = b
    r = 0
    filled = False
    while r < n:
        if not basis.add(v):
            break
        r += 1
        v = matvec_int(Ai, v)
    else:
        filled = True

    if filled:
        # The basis spans the whole space; invariance is then automatic.
        return n, True, True

    # Invariance, verified directly on every basis vector. This is stronger
    # than, and independent of, the fact that the iteration terminated.
    invariant = True
    for _, row in list(basis.rows):
        if not basis.contains(matvec_frac(Ai, row)):
            invariant = False
            break

    contains_b = basis.contains([Fraction(x) for x in b])
    return r, invariant, contains_b


def crosscheck_mod(Ai, srcs, p):
    """Rank of [b, Ab, ...] over GF(p): an independent LOWER bound."""
    n = len(Ai)
    v = [0] * n
    for s in srcs:
        v[s] = 1
    cols = []
    for _ in range(n):
        cols.append(v)
        v = [sum(a * b for a, b in zip(row, v)) % p for row in Ai]
    return rank_mod([[cols[j][i] for j in range(n)] for i in range(n)], p)


def certify(path, override=None):
    A, srcs = read_op(path)
    if override is not None:
        srcs = override
    Ai, E = to_integer(A)
    t0 = time.time()
    r, invariant, has_b = exact_reachable(Ai, srcs)
    dt = time.time() - t0
    t1 = time.time()
    mods = [crosscheck_mod(Ai, srcs, p) for p in PRIMES]
    dtm = time.time() - t1
    ok = invariant and has_b and all(mm == r for mm in mods)
    name = path.rsplit("/", 1)[-1]
    print("  %-26s m %-4d srcs %-12s 2^%-3d exact dim %-4d invariant %-5s "
          "b in V %-5s mod-p %-14s %7.1fs (+%.1fs) %s"
          % (name, len(A), ",".join(str(s) for s in srcs), E, r,
             invariant, has_b, ",".join(str(x) for x in mods),
             dt, dtm, "CERTIFIED" if ok else "FAILED"), flush=True)
    return ok


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    print("WL-OP-001E exact rational reachability certificates")
    print("(invariance and source containment over Q; mod-p is an "
          "independent cross-check, not the basis of the claim)")
    print(flush=True)
    allok = True
    override = None
    paths = []
    for a in argv[1:]:
        if a.startswith("--srcs="):
            # Certify the SAME operator under a different input. The header's
            # source list is metadata; the matrix is the whole system.
            override = [int(x) for x in a.split("=", 1)[1].split(",")]
        else:
            paths.append(a)
    for p in paths:
        allok = certify(p, override) and allok
    print()
    print("ALL CERTIFIED" if allok else "SOME FAILED", flush=True)
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
