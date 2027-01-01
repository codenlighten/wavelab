# WL-OP-002E3 -- rational certification of the modular reachable dimensions.
#
# rank over F_p <= rank over Q, so the modular figures are lower bounds. This
# recomputes the SAME dimensions over Q with exact Fraction arithmetic on
# grids where that is feasible, and compares. Nothing here is modular.
from fractions import Fraction as F
import sys, time

MU = F(2, 25)
D  = F(1, 10)

def model(nside, damped):
    n = nside * nside
    K = [[F(0)] * n for _ in range(n)]
    for i in range(nside):
        for j in range(nside):
            c = i * nside + j
            K[c][c] = -4 * MU
            for di, dj in ((1,0),(-1,0),(0,1),(0,-1)):
                a, b = i + di, j + dj
                if 0 <= a < nside and 0 <= b < nside:
                    K[a * nside + b][c] += MU
    d = [F(0)] * n
    for c in damped: d[c] = D
    return n, K, d

def apply_stacked(n, K, d, x):
    out = [F(0)] * (2 * n)
    for i in range(n):
        acc = (2 - d[i]) * x[i]
        Ki = K[i]
        for j in range(n):
            if Ki[j]: acc += Ki[j] * x[j]
        acc -= (1 - d[i]) * x[n + i]
        out[i] = acc
        out[n + i] = x[i]
    return out

def krylov_dim_Q(n, K, d, src):
    rows, piv = [], []
    v = [F(0)] * (2 * n); v[src] = F(1)
    while True:
        w = v[:]
        for r, pc in enumerate(piv):
            if w[pc]:
                f = w[pc]; rr = rows[r]
                for c in range(2 * n):
                    if rr[c]: w[c] -= f * rr[c]
        pc = next((c for c in range(2 * n) if w[c]), None)
        if pc is None: break
        inv = 1 / w[pc]
        w = [x * inv if x else x for x in w]
        for r in range(len(rows)):
            f = rows[r][pc]
            if f:
                rr = rows[r]
                for c in range(2 * n):
                    if w[c]: rr[c] -= f * w[c]
        rows.append(w); piv.append(pc)
        v = apply_stacked(n, K, d, v)
    return len(rows)

def run(nside, label, patterns):
    for name, cells, src in patterns:
        n, K, d = model(nside, cells)
        t0 = time.time()
        dim = krylov_dim_Q(n, K, d, src)
        print(f"{label} {name}: dim_Q = {dim} of {2*n}  ({time.time()-t0:.1f}s)",
              flush=True)

def main():
    # 5x5 interior (7x7 grid), source at interior (2,1); L = 6
    run(5, "5x5 interior", [
    ("undamped", [], 2*5+1),
    ("source cell", [2*5+1], 2*5+1),
    ("one other cell", [3*5+3], 2*5+1),
    ("two cells", [1*5+1, 4*5+4], 2*5+1),
    ("ring of 16", [i*5+j for i in range(5) for j in range(5)
                    if i in (0,4) or j in (0,4)], 2*5+1),
])
    # 7x7 interior (9x9 grid), source at interior (3,2); L = 8
    run(7, "7x7 interior", [
    ("undamped", [], 3*7+2),
    ("source cell", [3*7+2], 3*7+2),
    ("one other cell", [4*7+4], 3*7+2),
    ("two cells", [1*7+1, 5*7+5], 3*7+2),
])


if __name__ == "__main__":
    main()
