#!/usr/bin/env python3
"""WL-INFO-001 analysis against the frozen pass marks.

Pure stdlib: no numpy, no scipy. Ranks, multiple regression by Gaussian
elimination on the normal equations, Pearson on rank-space residuals,
permutation p-values, Holm correction.
"""
import json, math, random, sys
from pathlib import Path

PERM = 20000
PERM_SEED = 20261230
RHO_MARK = 0.40
VAR_MARK = 0.10


def ranks(xs):
    """Average ranks, ties shared."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    out = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = r
        i = j + 1
    return out


def solve(a, b):
    """Gaussian elimination with partial pivoting; None if singular."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[p][c]) < 1e-12:
            return None
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r == c:
                continue
            f = m[r][c] / m[c][c]
            for k in range(c, n + 1):
                m[r][k] -= f * m[c][k]
    return [m[i][n] / m[i][i] for i in range(n)]


def residuals(y, xcols):
    """Residuals of y after OLS on xcols (intercept added)."""
    n = len(y)
    cols = [[1.0] * n] + [list(c) for c in xcols]
    p = len(cols)
    ata = [[sum(cols[i][k] * cols[j][k] for k in range(n)) for j in range(p)]
           for i in range(p)]
    atb = [sum(cols[i][k] * y[k] for k in range(n)) for i in range(p)]
    beta = solve(ata, atb)
    if beta is None:
        return None
    fit = [sum(beta[i] * cols[i][k] for i in range(p)) for k in range(n)]
    return [y[k] - fit[k] for k in range(n)]


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sa = math.sqrt(sum((x - ma) ** 2 for x in a))
    sb = math.sqrt(sum((x - mb) ** 2 for x in b))
    if sa <= 0 or sb <= 0:
        return float("nan")
    return sum((a[i] - ma) * (b[i] - mb) for i in range(n)) / (sa * sb)


def spearman(a, b):
    return pearson(ranks(a), ranks(b))


def partial(y, w, ctrls):
    """Partial Spearman of w with y controlling ctrls, in rank space."""
    ry, rw = ranks(y), ranks(w)
    rc = [ranks(c) for c in ctrls]
    ey, ew = residuals(ry, rc), residuals(rw, rc)
    if ey is None or ew is None:
        return float("nan"), None, None
    return pearson(ey, ew), ey, ew


def var(xs):
    n = len(xs)
    m = sum(xs) / n
    return sum((x - m) ** 2 for x in xs) / n


def holm(pairs):
    """pairs: [(name, p)] -> {name: adjusted p}"""
    s = sorted(pairs, key=lambda t: t[1])
    n = len(s)
    out, prev = {}, 0.0
    for i, (name, p) in enumerate(s):
        adj = min(1.0, max(prev, (n - i) * p))
        out[name] = adj
        prev = adj
    return out


def feature_value(r, name):
    if name == "cos_v2_to_native":
        return r.get("cos_v2_to_native", float("nan"))
    return r["scalars"].get(name, float("nan"))


def analyse(recs, controls, features, label, rng):
    """Returns rows of per-feature statistics."""
    y = [r["rmsd"] for r in recs]
    ctrls = [[r["classical"][c] for r in recs] for c in controls]
    ry = ranks(y)
    rc = [ranks(c) for c in ctrls]
    base_res = residuals(ry, rc)
    base_var = var(base_res) if base_res else float("nan")

    rows = []
    for fname in features:
        w = [feature_value(r, fname) for r in recs]
        if any(v != v for v in w) or len(set(w)) < 3:
            rows.append({"feature": fname, "rho": float("nan"), "p": 1.0,
                         "dvar": float("nan"), "raw": float("nan")})
            continue
        rho, ey, ew = partial(y, w, ctrls)
        raw = spearman(y, w)

        # incremental variance: add the wave feature to the control model
        full = residuals(ry, rc + [ranks(w)])
        dvar = (float("nan") if (full is None or base_var != base_var
                                 or base_var <= 0)
                else (base_var - var(full)) / base_var)

        # permutation on the wave feature's residuals, controls intact
        if rho == rho and ey is not None:
            obs = abs(rho)
            cnt = 0
            perm = list(ew)
            for _ in range(PERM):
                rng.shuffle(perm)
                v = pearson(ey, perm)
                if v == v and abs(v) >= obs - 1e-15:
                    cnt += 1
            p = (cnt + 1) / (PERM + 1)
        else:
            p = 1.0
        rows.append({"feature": fname, "rho": rho, "p": p, "dvar": dvar,
                     "raw": raw})

    adj = holm([(r["feature"], r["p"]) for r in rows])
    for r in rows:
        r["holm"] = adj[r["feature"]]
    return rows, base_var


def print_table(rows, title):
    print("\n%s" % title)
    print("  feature                    raw rho   partial rho   perm p    "
          "Holm p    dVar")
    for r in sorted(rows, key=lambda t: -abs(t["rho"] if t["rho"] == t["rho"]
                                             else 0)):
        f = lambda v, w=9, d=4: ("%*s" % (w, "--") if v != v
                                 else "%*.*f" % (w, d, v))
        print("  %-24s %s  %s  %s  %s  %s"
              % (r["feature"], f(r["raw"], 8), f(r["rho"], 11),
                 f(r["p"], 8), f(r["holm"], 8), f(r["dvar"], 7, 3)))


def main():
    d = json.loads(Path(sys.argv[1]).read_text())
    controls = d["controls"]
    features = d["wave_features"]
    runs = list(d["runs"].values())
    labels = [l for l, _ in d["ladder"]]

    print("=" * 84)
    print("WL-INFO-001 -- Incremental Information at a Resolved Excitation")
    print("=" * 84)
    print("runs: %d/%d  complete=%s  poses=%d  permutations=%d"
          % (d["cached_jobs"], d["expected_jobs"], d["complete"],
             d["n_poses"], PERM))

    bad = sum(1 for r in runs
              if r["scalars"].get("probes_in_pml", 0)
              or r["scalars"].get("probes_silent", 0) or r["warnings"])
    print("validity: %s (%d problem runs)" % ("PASS" if bad == 0 else "FAIL", bad))

    # headroom: how well the controls alone track RMSD
    print("\n--- Control headroom: classical descriptors vs RMSD (pooled) ---")
    sub = [r for r in runs if r["freq_label"] == labels[0]]
    y = [r["rmsd"] for r in sub]
    best = None
    for c in controls:
        v = spearman(y, [r["classical"][c] for r in sub])
        print("  %-16s rho = %s" % (c, "--" if v != v else "%+.4f" % v))
        if v == v and (best is None or abs(v) > abs(best[1])):
            best = (c, v)
    if best:
        print("  best single descriptor: %s, |rho| = %.4f" % (best[0], abs(best[1])))
    ry = ranks(y)
    rc = [ranks([r["classical"][c] for r in sub]) for c in controls]
    br = residuals(ry, rc)
    if br:
        print("  six-descriptor model leaves %.1f%% of RMSD rank variance"
              % (100.0 * var(br) / var(ry)))

    verdicts = {}
    for flab in labels:
        sub = [r for r in runs if r["freq_label"] == flab]
        if len(sub) < 20:
            continue
        rng = random.Random(PERM_SEED)
        rows, bv = analyse(sub, controls, features, flab, rng)
        print_table(rows, "--- %s (n=%d), pooled, all six controls regressed out ---"
                    % (flab, len(sub)))
        verdicts[flab] = rows

        print("  S1 subsets:")
        for kind in ("translation", "rotation"):
            ss = [r for r in sub if r["kind"] == kind]
            if len(ss) < 12:
                continue
            rngk = random.Random(PERM_SEED + 1)
            rk, _ = analyse(ss, controls, features, kind, rngk)
            top = max(rk, key=lambda t: abs(t["rho"]) if t["rho"] == t["rho"]
                      else -1)
            print("    %-12s n=%-3d best: %-22s rho=%+.4f  Holm p=%.4f"
                  % (kind, len(ss), top["feature"], top["rho"], top["holm"]))

    # P1 / P2
    print("\n" + "-" * 84)
    print("FROZEN PASS MARKS")
    print("  P1: some feature with |partial rho| >= %.2f and Holm p < 0.05"
          % RHO_MARK)
    print("  P2: that same feature reduces residual variance by >= %.0f%%"
          % (100 * VAR_MARK))
    p1 = []
    for flab, rows in verdicts.items():
        for r in rows:
            if r["rho"] == r["rho"] and abs(r["rho"]) >= RHO_MARK \
                    and r["holm"] < 0.05:
                p1.append((flab, r))
    if not p1:
        print("\n  P1: FAIL -- no feature clears both at either frequency.")
        for flab, rows in verdicts.items():
            top = max(rows, key=lambda t: abs(t["rho"]) if t["rho"] == t["rho"]
                      else -1)
            print("      %s best: %-22s |rho|=%.4f  Holm p=%.4f"
                  % (flab, top["feature"], abs(top["rho"]), top["holm"]))
        print("  P2: not evaluated (P1 failed).")
        print("\n  VERDICT: FAIL")
    else:
        print("\n  P1: PASS")
        for flab, r in p1:
            print("      %s  %-22s rho=%+.4f  Holm p=%.4f  dVar=%+.3f"
                  % (flab, r["feature"], r["rho"], r["holm"], r["dvar"]))
        ok = [(f, r) for f, r in p1
              if r["dvar"] == r["dvar"] and r["dvar"] >= VAR_MARK]
        if ok:
            print("  P2: PASS")
            for f, r in ok:
                print("      %s  %-22s dVar = %+.3f" % (f, r["feature"], r["dvar"]))
            print("\n  VERDICT: PASS")
        else:
            print("  P2: FAIL -- correlation present, no material variance "
                  "reduction.")
            print("\n  VERDICT: FAIL (per the protocol's reporting rule: P1 "
                  "without P2 is a failure)")

    # S3
    print("\n--- S3 frequency agreement ---")
    if len(verdicts) == 2:
        a, b = labels[0], labels[1]
        ra = {r["feature"]: r["rho"] for r in verdicts[a]}
        rb = {r["feature"]: r["rho"] for r in verdicts[b]}
        common = [f for f in features
                  if ra.get(f, float("nan")) == ra.get(f, float("nan"))
                  and rb.get(f, float("nan")) == rb.get(f, float("nan"))]
        if len(common) >= 3:
            print("  rho(%s) vs rho(%s) across %d features: Spearman %+.4f"
                  % (a, b, len(common),
                     spearman([ra[f] for f in common], [rb[f] for f in common])))
            agree = sum(1 for f in common
                        if (ra[f] >= 0) == (rb[f] >= 0))
            print("  sign agreement: %d/%d" % (agree, len(common)))
    print("=" * 84)
    return 0


if __name__ == "__main__":
    sys.exit(main())
