#!/usr/bin/env python3
"""Exact rational certification of reachable dimension for a wavelab operator.

WHY THIS EXISTS, AND WHAT IT FIXES
----------------------------------
WL-OP-001C certified reachable dimensions by combining a finite-field rank
(a LOWER bound on the rational rank) with a floating-point Arnoldi breakdown
(used as an UPPER bound) and called the result "pinned exactly".

That was over-stated, and the review is right to reject it: a floating-point
Arnoldi termination is not a certificate of anything over the rationals. A
residual of 1e-16 is not a residual of zero, and no amount of agreement
between primes supplies the missing upper bound.

This script removes the gap. It works in exact rational arithmetic
end-to-end and produces a genuine invariant-subspace certificate:

    Let V = span{b, Ab, ..., A^(r-1) b}, built with exact Fractions and kept
    in reduced row-echelon form. If A^r b reduces to EXACTLY the zero vector
    against that basis, then

        (i)  A V is contained in V          -- invariance, since A A^j b is
                                               A^(j+1) b, in V for j < r-1,
                                               and A^r b is in V by the test
        (ii) b is in V                      -- it is the first basis vector
        (iii) the r basis vectors are independent over Q, by construction

    (i) and (ii) make V an A-invariant subspace containing the source, so it
    contains the reachable subspace; (iii) and b in V make the reachable
    subspace contain V. Hence dim R(A, b) = r EXACTLY, with both bounds
    established over Q and no appeal to floating point or to primes.

float64 values are dyadic rationals, so re-encoding wavelab's stored
operator with Fraction loses nothing. As the review notes, this certifies
the exact rational model of the stored coefficients, which is NOT the same
mathematical object as the rounded floating-point evolution WL-OP-001A
measured. Both statements are needed and neither substitutes for the other.

The finite-field rank is retained only as an independent cross-check of the
rational answer, never as the basis for the claim.
"""
from fractions import Fraction
import sys
import time

PRIMES = [2147483647, 2147483629, 1000000007]


def read_matrix(path):
    with open(path) as fh:
        n = int(fh.readline().strip())
        rows = [[float.fromhex(t) for t in fh.readline().split()]
                for _ in range(n)]
    if any(len(r) != n for r in rows):
        raise ValueError("ragged operator file: %s" % path)
    return rows


def to_fractions(A):
    out = []
    for row in A:
        frow = []
        for v in row:
            f = Fraction(v)
            d = f.denominator
            if d & (d - 1):
                raise ValueError("entry is not a dyadic rational")
            frow.append(f)
        out.append(frow)
    return out


def matvec(A, x):
    return [sum((a * b for a, b in zip(row, x) if b), Fraction(0))
            for row in A]


class Echelon:
    """Reduced row-echelon basis over Q, with exact membership testing."""

    def __init__(self, n):
        self.n = n
        self.rows = []     # (pivot_index, vector)

    def reduce(self, v):
        v = list(v)
        for p, r in self.rows:
            if v[p]:
                f = v[p]
                for i in range(self.n):
                    if r[i]:
                        v[i] -= f * r[i]
        return v

    def add(self, v):
        """Reduce v; if nonzero, normalise and insert. Returns True if added."""
        v = self.reduce(v)
        p = next((i for i in range(self.n) if v[i]), None)
        if p is None:
            return False
        inv = Fraction(1) / v[p]
        v = [x * inv if x else x for x in v]
        self.rows.append((p, v))
        return True

    def contains(self, v):
        return not any(self.reduce(v))

    def __len__(self):
        return len(self.rows)


def exact_reachable(Af, s, verbose=False):
    """Exact dim R(A, e_s) plus the invariance certificate."""
    n = len(Af)
    b = [Fraction(0)] * n
    b[s] = Fraction(1)

    basis = Echelon(n)
    v = b
    r = 0
    while r < n:
        if not basis.add(v):
            break
        r += 1
        v = matvec(Af, v)
    else:
        # Filled the whole space; invariance is trivial.
        return n, True, True

    # v is A^r b, and basis.add returned False for it: it reduced to exactly
    # zero. Re-verify independently rather than trusting the loop.
    invariant = basis.contains(v)

    # Source containment, checked rather than assumed.
    contains_b = basis.contains(b)

    # Full invariance, verified directly on every basis vector (a stronger
    # check than the A^r b argument, and independent of it).
    for _, row in list(basis.rows):
        if not basis.contains(matvec(Af, row)):
            invariant = False
            break

    return r, invariant, contains_b


def rank_mod(M, p):
    M = [[x % p for x in row] for row in M]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] % p), None)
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
    return r


def crosscheck_mod(A, s, p):
    """Finite-field rank of [B, AB, ...], as an independent lower bound."""
    n = len(A)
    fr = to_fractions(A)
    E = 0
    for row in fr:
        for f in row:
            E = max(E, f.denominator.bit_length() - 1)
    scale = 1 << E
    Ai = [[int(f * scale) for f in row] for row in fr]
    cols = []
    v = [0] * n
    v[s] = 1
    for _ in range(n):
        cols.append(v)
        v = [sum(a * b for a, b in zip(row, v)) % p for row in Ai]
    return rank_mod([[cols[j][i] for j in range(n)] for i in range(n)], p)


def certify(path, cells=(12,), quiet=False):
    A = read_matrix(path)
    Af = to_fractions(A)
    out = []
    for s in cells:
        t0 = time.time()
        r, invariant, has_b = exact_reachable(Af, s)
        dt = time.time() - t0
        mods = [crosscheck_mod(A, s, p) for p in PRIMES]
        ok = invariant and has_b and all(mm == r for mm in mods)
        out.append((s, r, invariant, has_b, mods, dt, ok))
        if not quiet:
            print("  %-22s cell %-3d exact dim %-3d  invariant %-5s  "
                  "b in V %-5s  mod-p %s  %5.1fs  %s"
                  % (path.split("/")[-1], s, r, invariant, has_b,
                     ",".join(str(x) for x in mods), dt,
                     "CERTIFIED" if ok else "FAILED"))
    return out


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    cells = (12,)
    paths = []
    for a in argv[1:]:
        if a.startswith("--cells="):
            cells = tuple(int(x) for x in a.split("=", 1)[1].split(","))
        else:
            paths.append(a)
    print("exact rational reachable-dimension certificates")
    print("(invariance and source containment verified over Q; mod-p is an "
          "independent cross-check, not the basis of the claim)")
    print()
    allok = True
    for p in paths:
        for rec in certify(p, cells):
            allok = allok and rec[6]
    print()
    print("ALL CERTIFIED" if allok else "SOME FAILED")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
