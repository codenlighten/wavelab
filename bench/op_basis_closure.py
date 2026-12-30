#!/usr/bin/env python3
"""What is a floating-point reduced basis, taken literally as a subspace of Q^n?

WL-OP-001C through 001F certify DIMENSIONS exactly: the reachable dimension is
computed as the Krylov space of an exact integer vector under an exact integer
matrix, with invariance and source containment verified over Q. That claim is
sound and this script does not touch it.

But every reduced MODEL those experiments actually ran -- the V in A V = V A_r,
the basis repair extends -- is a set of float64 vectors produced by
Gram-Schmidt. Its escape is ~1e-13, which the tests report as invariance. This
script asks the different question: is that float basis an invariant subspace
over Q at all?

It is not, and the gap is total rather than marginal. The script computes, for
a small system exported by WL-OP-001F:

  1. the exact reachable dimension, from the integer unit input (the certified
     quantity);
  2. the exact dimension of the Q-span of the float basis vectors;
  3. the exact dimension of the CLOSURE of that span under the operator.

(1) and (2) agree. (3) need not: for a reachable space that is a proper,
non-coordinate-aligned subspace, closing the float span grows it well beyond
the certified dimension. A residual of 1e-17 is not zero, and over Q nothing
distinguishes it from a residual of 1.

ONE CASE WHERE IT IS INVARIANT, and why that case proves nothing. When the
reachable space happens to BE a coordinate subspace -- as it is on this grid
for a source offset coprime with the period, where every interior cell is
reachable -- floating-point arithmetic cannot introduce a nonzero entry on the
excluded coordinates, so the float basis lies in it exactly. WL-OP-001F exports
both that case and a proper-subspace case, because the first on its own is a
question that cannot be answered no.

The honest reading, which the results documents now carry: these experiments
certify the DIMENSION of a reachable space exactly, and exhibit a float basis
that approximates it to ~1e-13 in the only sense a float basis can. They do not
certify the float basis itself as an exact invariant subspace, and no amount of
reorthogonalisation would make them.

Usage:  op_basis_closure.py wl_op_small_A.hex wl_op_small_V.hex
"""

import sys
import time
from fractions import Fraction

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from op_exact_certify import Echelon                      # noqa: E402
from op_compose_certify import read_op, to_integer, matvec_frac   # noqa: E402


def read_basis(path):
    with open(path) as fh:
        rows, cols = (int(x) for x in fh.readline().split())
        V = [[float.fromhex(t) for t in fh.readline().split()]
             for _ in range(rows)]
    if any(len(r) != cols for r in V):
        raise ValueError("ragged basis file: %s" % path)
    return V


def span_dim(vectors, n):
    E = Echelon(n)
    r = 0
    for v in vectors:
        if E.add([Fraction(x) for x in v]):
            r += 1
    return r, E


def closure_dim(Ai, vectors, n, cap=None):
    """Exact dimension of the smallest A-invariant subspace containing them."""
    E = Echelon(n)
    pending = []
    for v in vectors:
        fv = [Fraction(x) for x in v]
        if E.add(fv):
            pending.append(fv)
    seen = 0
    while seen < len(pending):
        w = matvec_frac(Ai, pending[seen])
        seen += 1
        if E.add(w):
            pending.append(w)
        if cap is not None and len(E) >= cap:
            break
    return len(E)


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    A, srcs = read_op(argv[1])
    V = read_basis(argv[2])
    Ai, Eexp = to_integer(A)
    n = len(A)

    print("ambient dimension      : %d  (integer scaling 2^%d)" % (n, Eexp))
    print("float basis vectors    : %d" % len(V))

    # 1. the certified quantity: exact Krylov space of the integer input.
    b = [0] * n
    for s in srcs:
        b[s] = 1
    t0 = time.time()
    kry = closure_dim(Ai, [b], n)
    print("exact reachable dim    : %d        (%.1fs)" % (kry, time.time() - t0))

    # 2. the Q-span of the float basis.
    t0 = time.time()
    d_span, _ = span_dim(V, n)
    print("exact dim of float span: %d        (%.1fs)"
          % (d_span, time.time() - t0))

    # 3. its closure under the operator.
    t0 = time.time()
    d_clos = closure_dim(Ai, V, n)
    print("exact dim of ITS CLOSURE: %d       (%.1fs)"
          % (d_clos, time.time() - t0))
    print()

    ok = True
    if d_span != kry:
        print("UNEXPECTED: the float basis does not even span the right "
              "dimension (%d vs %d)" % (d_span, kry))
        ok = False
    if d_clos == d_span:
        print("The float span IS exactly A-invariant over Q. That would be a "
              "surprise; check the arithmetic before believing it.")
    else:
        print("The float span is NOT A-invariant over Q: closing it grows "
              "%d -> %d, i.e. to %s of the ambient space."
              % (d_span, d_clos, "all" if d_clos == n else "part"))
        print("Whatever escape the test measured for it is invariance in "
              "floating point and nothing at all over Q.")
    print()
    print("The certified claim -- the exact reachable DIMENSION -- is "
          "unaffected: %d." % kry)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
