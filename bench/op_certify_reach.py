#!/usr/bin/env python3
"""WL-OP-002E4 -- exact integer-polynomial certification of reachable dimension.

002E2 computed reachable dimensions over F_p.  Modular rank is a LOWER bound on
rational rank, so those figures were evidence, not certificates.  002E3 closed
the gap by direct rational arithmetic only on small grids (the 7x7 single-cell
case already took 80 s) and, at full size, only for the undamped case.

This removes the rational-arithmetic bottleneck entirely.  With q a common
denominator and M = qA an INTEGER matrix, R(M,B) = R(A,B) because scaling does
not change a Krylov space.  The monic input-dependent minimal polynomial of M
divides M's monic integer characteristic polynomial, so by Gauss's lemma it has
INTEGER coefficients -- which can be reconstructed by CRT from modular runs and
then verified exactly with integer arithmetic alone.

    modular lower bound  +  exact annihilating relation  =  certified dimension

The verification is r sparse matrix-vector products by Horner.  No dense
rational basis is ever built.

Run:  python3 bench/op_certify_reach.py [--grid 13] [--quick]
"""

import argparse
import sys
import time
from fractions import Fraction as F

# The intended model: h = 1, c = 1, dt = 0.4*cfl_dt_max = 0.4/sqrt(2), so
# mu = (c dt/h)^2 = 2/25 exactly; damping d = alpha*dt = 1/10.
MU = F(2, 25)
DAMP = F(1, 10)
Q_SCALE = 50          # lcm(25, 10): makes qA an integer matrix


# ---------------------------------------------------------------------------
# Primes
# ---------------------------------------------------------------------------
def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_below(start, count):
    out, n = [], start
    while len(out) < count:
        if is_prime(n):
            out.append(n)
        n -= 2
    return out


# ---------------------------------------------------------------------------
# The integer operator M = q*A, stored sparsely by row.
# ---------------------------------------------------------------------------
def build_M(nside, damped):
    """Rows of M = Q_SCALE * A as lists of (column, integer coefficient)."""
    n = nside * nside
    d = [F(0)] * n
    for c in damped:
        d[c] = DAMP

    rows = [[] for _ in range(2 * n)]
    for i in range(nside):
        for j in range(nside):
            c = i * nside + j
            acc = {}
            # K = mu * L, the 5-point Dirichlet Laplacian on the interior.
            acc[c] = -4 * MU
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                a, b = i + di, j + dj
                if 0 <= a < nside and 0 <= b < nside:
                    nb = a * nside + b
                    acc[nb] = acc.get(nb, F(0)) + MU
            acc[c] = acc[c] + (2 - d[c])
            for col, val in acc.items():
                v = val * Q_SCALE
                assert v.denominator == 1, "q does not clear the denominators"
                if v:
                    rows[c].append((col, int(v)))
            v = -(1 - d[c]) * Q_SCALE
            assert v.denominator == 1
            if v:
                rows[c].append((n + c, int(v)))
            rows[n + c].append((c, Q_SCALE))
    return n, rows


def matvec_mod(rows, v, p):
    out = [0] * len(rows)
    for i, row in enumerate(rows):
        acc = 0
        for col, val in row:
            if v[col]:
                acc += val * v[col]
        out[i] = acc % p
    return out


def matvec_int(rows, v):
    out = [0] * len(rows)
    for i, row in enumerate(rows):
        acc = 0
        for col, val in row:
            if v[col]:
                acc += val * v[col]
        out[i] = acc
    return out


# ---------------------------------------------------------------------------
# Modular discovery: rank, and the dependence that terminates it.
# ---------------------------------------------------------------------------
def modular_krylov(rows, src, p):
    """Return (r, coeffs) with coeffs[j] = a_j mod p for j < r, where
    M^r b + sum_j a_j M^j b = 0.  Exact over F_p; no tolerance."""
    dim = len(rows)
    basis, pivots, expr = [], [], []
    v = [0] * dim
    v[src] = 1
    t = 0
    while True:
        w = list(v)
        c = [0] * (t + 1)
        c[t] = 1
        for i, pc in enumerate(pivots):
            f = w[pc]
            if f:
                bi = basis[i]
                for k in range(dim):
                    if bi[k]:
                        w[k] = (w[k] - f * bi[k]) % p
                ei = expr[i]
                for k in range(len(ei)):
                    if ei[k]:
                        c[k] = (c[k] - f * ei[k]) % p
        pc = next((k for k in range(dim) if w[k]), None)
        if pc is None:
            # sum_j c_j M^j b = 0 with c_t == 1: a monic dependence of degree t.
            return t, [c[j] % p for j in range(t)]
        inv = pow(w[pc], p - 2, p)
        w = [(x * inv) % p for x in w]
        c = [(x * inv) % p for x in c]
        for i in range(len(basis)):
            f = basis[i][pc]
            if f:
                bi = basis[i]
                for k in range(dim):
                    if w[k]:
                        bi[k] = (bi[k] - f * w[k]) % p
                ei = expr[i]
                ei.extend([0] * (len(c) - len(ei)))
                for k in range(len(c)):
                    if c[k]:
                        ei[k] = (ei[k] - f * c[k]) % p
        basis.append(w)
        pivots.append(pc)
        expr.append(c)
        v = matvec_mod(rows, v, p)
        t += 1


# ---------------------------------------------------------------------------
# WL-OP-002E4B: Wiedemann-style discovery.  Same output, no dense basis.
#
# s_j = u^T M^j b is linearly recurrent; its minimal recurrence L_u divides the
# input-dependent minimal polynomial p_b.  Berlekamp-Massey recovers L_u in
# O(r^2) from 2*dim terms.  The lcm over several projections is still a divisor
# of p_b, and a divisor that annihilates b IS p_b -- checked over F_p, so the
# modular degree remains exact and a bad projection costs time, never accuracy.
# ---------------------------------------------------------------------------
def poly_trim(a, p):
    a = [x % p for x in a] or [0]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_mul(a, b, p):
    if a == [0] or b == [0]:
        return [0]
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return poly_trim(out, p)


def poly_divmod(a, b, p):
    a = poly_trim(list(a), p)
    b = poly_trim(list(b), p)
    assert b != [0], "division by the zero polynomial"
    if len(a) < len(b):
        return [0], a
    inv = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1] * inv % p
        q[k] = c
        if c:
            for j, bj in enumerate(b):
                a[k + j] = (a[k + j] - c * bj) % p
    return poly_trim(q, p), poly_trim(a, p)


def poly_gcd(a, b, p):
    a, b = poly_trim(list(a), p), poly_trim(list(b), p)
    while b != [0]:
        a, b = b, poly_divmod(a, b, p)[1]
    if a != [0]:
        inv = pow(a[-1], p - 2, p)
        a = [x * inv % p for x in a]
    return a


def poly_lcm(a, b, p):
    g = poly_gcd(a, b, p)
    if g == [0]:
        return [0]
    return poly_divmod(poly_mul(a, b, p), g, p)[0]


class _BM:
    """Berlekamp-Massey, fed one term at a time.  The algorithm is already
    online, so early termination costs nothing: after n terms the current
    degree L is the shortest recurrence consistent with everything seen, and
    once n >= 2L the sequence has supplied enough evidence to pin it."""

    def __init__(self, p):
        self.p = p
        self.s = []
        self.c = [1]          # connection polynomial, c[0] == 1
        self.b = [1]
        self.ll = 0
        self.m = 1
        self.bconst = 1
        self.stable = 0       # updates since L last changed

    def update(self, value):
        p = self.p
        n = len(self.s)
        self.s.append(value % p)
        d = self.s[n]
        c, s = self.c, self.s
        for i in range(1, self.ll + 1):
            if i < len(c) and c[i]:
                d = (d + c[i] * s[n - i]) % p
        if d == 0:
            self.m += 1
            self.stable += 1
            return
        coef = d * pow(self.bconst, p - 2, p) % p
        shifted = [0] * self.m + [coef * x % p for x in self.b]
        if len(shifted) > len(c):
            c = c + [0] * (len(shifted) - len(c))
        new = list(c)
        for i, x in enumerate(shifted):
            new[i] = (new[i] - x) % p
        if 2 * self.ll <= n:
            prev = c
            self.c = new
            self.ll, self.b, self.bconst, self.m = n + 1 - self.ll, prev, d, 1
            self.stable = 0
        else:
            self.c = new
            self.m += 1
            self.stable += 1

    def settled(self, slack=8):
        """Enough terms to trust the current degree."""
        return (self.ll > 0 and len(self.s) >= 2 * self.ll + slack
                and self.stable >= slack)

    def poly(self):
        """Minimal polynomial, MONIC in ascending powers: the reciprocal of the
        connection polynomial."""
        c = (self.c + [0] * (self.ll + 1))[:self.ll + 1]
        return poly_trim(list(reversed(c)), self.p)


def berlekamp_massey(s, p):
    """Minimal polynomial of the linearly recurrent sequence s over F_p,
    monic in ascending powers: L[-1] == 1 and sum_k L[k]*s[j+k] == 0."""
    bm = _BM(p)
    for x in s:
        bm.update(x)
    return bm.poly()


def wiedemann_krylov(rows, src, p, projections=1, max_rounds=5, seed=None):
    """Same contract as modular_krylov: (r, [a_0..a_{r-1}]) for the monic
    p_b(x) = x^r + sum a_j x^j with p_b(M)b == 0 over F_p, plus the number of
    projections used.

    The Krylov vectors are STREAMED -- only the current one is held -- so the
    memory is O(dim) whatever the degree.  Several projections ride along in
    the same pass, because the matvecs, not the dot products, are the cost.
    The pass stops as soon as the recurrences have settled and their lcm is
    verified to annihilate b, so a degree far below dim costs proportionally
    fewer matrix-vector products."""
    dim = len(rows)
    nproj = projections
    for _round in range(max_rounds):
        rng = _Rng(0x9E3779B97F4A7C15 ^ (p & 0xFFFFFFFF) ^ (nproj << 40)
                   if seed is None else seed + nproj)
        us = [[rng.next() % p for _ in range(dim)] for _ in range(nproj)]
        bms = [_BM(p) for _ in range(nproj)]
        v = [0] * dim
        v[src] = 1
        for step in range(2 * dim):
            for u, bm in zip(us, bms):
                bm.update(sum(ui * vi for ui, vi in zip(u, v)) % p)
            if step + 1 < 2 * dim:
                v = matvec_mod(rows, v, p)
            if all(bm.settled() for bm in bms):
                cand = [1]
                for bm in bms:
                    cand = poly_lcm(cand, bm.poly(), p)
                r = len(cand) - 1
                if r and _annihilates_mod(rows, src, cand, p):
                    return r, [cand[j] % p for j in range(r)], nproj
        nproj *= 2
    raise RuntimeError(f"no annihilating polynomial after {max_rounds} rounds "
                       f"at p={p}")


def _annihilates_mod(rows, src, poly, p):
    """poly(M)b == 0 over F_p, poly monic in ascending powers."""
    dim = len(rows)
    v = [0] * dim
    v[src] = 1
    for a in reversed(poly[:-1]):
        v = matvec_mod(rows, v, p)
        v[src] = (v[src] + a) % p
    return not any(v)


class _Rng:
    """xorshift64*, so the projections are reproducible without numpy."""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF or 0x2545F4914F6CDD1D

    def next(self):
        x = self.s
        x ^= (x >> 12) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 25) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 27) & 0xFFFFFFFFFFFFFFFF
        self.s = x & 0xFFFFFFFFFFFFFFFF
        return (self.s * 0x2545F4914F6CDD1D) & 0xFFFFFFFFFFFFFFFF


# ---------------------------------------------------------------------------
# CRT and exact verification
# ---------------------------------------------------------------------------
def crt_pair(r1, m1, r2, m2):
    g = pow(m1, -1, m2)
    return (r1 + m1 * ((r2 - r1) * g % m2)) % (m1 * m2), m1 * m2


def symmetric(x, m):
    return x - m if 2 * x > m else x


def precheck_mod(rows, src, coeffs, p):
    """Cheap rejection: p(M)b mod p, with p NOT among the reconstruction
    primes.  A wrong candidate survives this with probability about 1/p, so it
    filters nearly everything before the expensive exact check is attempted.
    Passing it is not a certificate -- verify_annihilator still has to run."""
    dim = len(rows)
    v = [0] * dim
    v[src] = 1
    for a in reversed(coeffs):
        v = matvec_mod(rows, v, p)
        v[src] = (v[src] + a) % p
    return not any(v)


def verify_annihilator(rows, src, coeffs):
    """Exact integer Horner: p(M)b with p monic of degree len(coeffs).
    Returns True iff p(M)b is the zero vector over Z."""
    dim = len(rows)
    b = [0] * dim
    b[src] = 1
    v = list(b)                      # the leading monic 1
    for a in reversed(coeffs):       # a_{r-1} down to a_0
        v = matvec_int(rows, v)
        v[src] += a                  # + a * b, and b is a unit vector
    return not any(v)


# ---------------------------------------------------------------------------
# The certificate
# ---------------------------------------------------------------------------
def certify(name, nside, damped, src, prime_pool, verbose=True,
            method="krylov"):
    n, rows = build_M(nside, damped)
    res = {"name": name, "ambient": 2 * n}

    witness = prime_pool[-1]
    prime_pool = prime_pool[:-1]
    best_rank, acc, mod, used = 0, None, 1, 0
    t_disc = t_recon = t_ver = 0.0
    max_proj = 0
    for p in prime_pool:
        t0 = time.time()
        if method == "wiedemann":
            r, coeffs, nproj = wiedemann_krylov(rows, src, p)
            max_proj = max(max_proj, nproj)
        else:
            r, coeffs = modular_krylov(rows, src, p)
        t_disc += time.time() - t0
        used += 1
        if r < best_rank:
            continue                 # this prime underestimates the rank
        if r > best_rank:
            best_rank, acc, mod = r, None, 1
        t0 = time.time()
        if acc is None:
            acc, mod = list(coeffs), p
        else:
            new = []
            for j in range(best_rank):
                x, _ = crt_pair(acc[j], mod, coeffs[j], p)
                new.append(x)
            acc, mod = new, mod * p
        t_recon += time.time() - t0

        cand = [symmetric(x, mod) for x in acc]
        t0 = time.time()
        # Witness prime, reserved and never used for reconstruction.
        ok = precheck_mod(rows, src, cand, witness) \
            and verify_annihilator(rows, src, cand)
        t_ver += time.time() - t0
        if ok:
            bits = max((abs(c).bit_length() for c in cand), default=0)
            res.update(primes=used, degree=best_rank, max_bits=bits,
                       certified=True, t_discovery=t_disc,
                       t_reconstruct=t_recon, t_verify=t_ver,
                       coeffs=cand, method=method, projections=max_proj)
            if verbose:
                print(f"  {name}: CERTIFIED degree {best_rank} of {2*n}, "
                      f"{used} primes, max |a_j| {bits} bits, "
                      f"discovery {t_disc:.1f}s reconstruct {t_recon:.2f}s "
                      f"verify {t_ver:.2f}s", flush=True)
            return res
    res.update(primes=used, degree=best_rank, certified=False,
               t_discovery=t_disc, t_reconstruct=t_recon, t_verify=t_ver)
    if verbose:
        print(f"  {name}: NOT certified within {used} primes "
              f"(rank {best_rank})", flush=True)
    return res


def corruption_test(rows, src, coeffs):
    """A certificate that is wrong must fail. Perturb single coefficients."""
    fails = 0
    trials = 0
    for j in (0, len(coeffs) // 2, len(coeffs) - 1):
        for delta in (1, -1, 2 ** 64):
            bad = list(coeffs)
            bad[j] += delta
            trials += 1
            if not verify_annihilator(rows, src, bad):
                fails += 1
    return fails, trials


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid", type=int, default=13)
    ap.add_argument("--primes", type=int, default=40)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--method", choices=("krylov", "wiedemann"),
                    default="krylov",
                    help="discovery routine: 002E4's dense elimination, or "
                         "002E4B's Berlekamp-Massey on a projected sequence")
    args = ap.parse_args()

    nside = args.grid - 2
    pool = primes_below(2 ** 31 - 1, args.primes)

    def cell(i, j):
        return (i - 1) * nside + (j - 1)

    src = cell(4, 3)
    strip = [cell(6, j) for j in range(1, nside + 1)]
    ring = [cell(i, j) for i in range(1, nside + 1)
            for j in range(1, nside + 1)
            if i in (1, nside) or j in (1, nside)]
    sparse = sorted({cell(1 + (3 * t + 1) % 11, 1 + (7 * t + 2) % 11)
                     for t in range(8)})
    cluster = [cell(6, 6), cell(5, 6), cell(7, 6), cell(6, 5), cell(6, 7)]

    configs = [
        ("undamped", []),
        ("one damped cell", [cell(6, 6)]),
        ("two separated", [cell(3, 3), cell(9, 9)]),
        ("cluster of 5", cluster),
    ]
    if not args.quick:
        configs += [
            ("sparse of 8", sparse),
            ("strip of 11", strip),
            ("boundary ring", ring),
        ]

    print(f"WL-OP-002E4 -- certifying a {args.grid}x{args.grid} grid "
          f"({2 * nside * nside} ambient dimensions), "
          f"{len(pool)} primes available, discovery = {args.method}",
          flush=True)
    results = []
    total0 = time.time()
    ncell = nside * nside
    for name, cells in configs:
        # The damping patterns below are written for the 11x11 interior of a
        # 13x13 grid.  On a smaller grid they fall outside the interior; say so
        # instead of indexing past the end of the damping vector.
        if cells and max(cells) >= ncell:
            print(f"  {name}: SKIPPED -- pattern does not fit a "
                  f"{nside}x{nside} interior", flush=True)
            continue
        results.append(certify(name, nside, cells, src, pool,
                               method=args.method))
    print(f"total {time.time() - total0:.1f}s", flush=True)

    # Deliberately corrupted certificates must be rejected.
    for r in results:
        if not r.get("certified"):
            continue
        n, rows = build_M(nside, dict(configs)[r["name"]])
        fails, trials = corruption_test(rows, src, r["coeffs"])
        print(f"  {r['name']}: corrupted certificates rejected "
              f"{fails}/{trials}", flush=True)
        break

    print("\n| configuration | degree | ambient | primes | max |a_j| bits | "
          "certified |")
    print("|---|---|---|---|---|---|")
    for r in results:
        print(f"| {r['name']} | {r.get('degree')} | {r['ambient']} | "
              f"{r.get('primes')} | {r.get('max_bits', '-')} | "
              f"{'yes' if r.get('certified') else 'NO'} |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
