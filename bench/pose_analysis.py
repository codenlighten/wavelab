#!/usr/bin/env python3
"""WL-POSE-001 analysis. Implements exactly the tests frozen in
bench/WL_POSE_001_PROTOCOL.md -- no metric is added after seeing results.

Pure Python: Spearman via average ranks, p-values by permutation with a
fixed seed, partial correlation by the recursive formula on ranks.
"""
import json, math, random, sys
from pathlib import Path

PERMS = 20000
SEED = 20261228

WAVE = ["R_E", "cos_v2_to_native", "angular_anisotropy",
        "angular_entropy_norm", "spectral_centroid_spread"]
BASE = ["clash", "contacts", "lj", "min_dist", "shape_comp",
        "coulomb_crude"]


def ranks(v):
    n = len(v)
    idx = sorted(range(n), key=lambda i: v[i])
    r = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and v[idx[j + 1]] == v[idx[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = math.sqrt(sum((a - mx) ** 2 for a in x))
    syy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def spearman(x, y):
    return pearson(ranks(x), ranks(y))


def perm_p(x, y, rho, perms=PERMS):
    """Two-sided permutation p for Spearman. Shuffles rank labels."""
    if math.isnan(rho):
        return float("nan")
    rx, ry = ranks(x), ranks(y)
    n = len(rx)
    mx, my = sum(rx) / n, sum(ry) / n
    cx = [a - mx for a in rx]
    cy = [b - my for b in ry]
    dx = math.sqrt(sum(a * a for a in cx))
    dy = math.sqrt(sum(b * b for b in cy))
    if dx == 0 or dy == 0:
        return float("nan")
    denom = dx * dy
    obs = abs(sum(a * b for a, b in zip(cx, cy)) / denom)
    rng = random.Random(SEED)
    hits = 0
    pool = list(cy)
    for _ in range(perms):
        rng.shuffle(pool)
        if abs(sum(a * b for a, b in zip(cx, pool)) / denom) >= obs - 1e-15:
            hits += 1
    return (hits + 1) / float(perms + 1)


def partial(x, y, z):
    """rho(xy . z) on ranks."""
    rxy, rxz, ryz = spearman(x, y), spearman(x, z), spearman(y, z)
    d = math.sqrt(max(0.0, (1 - rxz ** 2) * (1 - ryz ** 2)))
    return (rxy - rxz * ryz) / d if d > 1e-12 else float("nan")


def partial2(x, y, z, w):
    """rho(xy . zw): remove z, then w."""
    def p1(a, b):
        return partial(a, b, z)
    rxy, rxw, ryw = p1(x, y), p1(x, w), p1(y, w)
    d = math.sqrt(max(0.0, (1 - rxw ** 2) * (1 - ryw ** 2)))
    return (rxy - rxw * ryw) / d if d > 1e-12 else float("nan")


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else str(Path.home() / "wlpose/wl_pose_001.json")
    D = json.loads(Path(src).read_text())
    apo_re = D["apo"]["regional_energy"]

    rows = []
    for r in D["records"]:
        s = r["scalars"]
        row = {"name": r["name"], "kind": r["kind"], "rmsd": r["rmsd"],
               "deg": r["deg"],
               "R_E": s["regional_energy"] / apo_re,
               "cos_v2_to_native": r["cos_v2_to_native"],
               "angular_anisotropy": s["angular_anisotropy"],
               "angular_entropy_norm": s["angular_entropy_norm"],
               "spectral_centroid_spread": s["spectral_centroid_spread"],
               "probes_in_pml": s.get("probes_in_pml", 0),
               "probes_silent": s.get("probes_silent", 0)}
        row.update(r["classical"])
        rows.append(row)

    native = [r for r in rows if r["kind"] == "native"][0]
    pert = [r for r in rows if r["kind"] != "native"]

    print("=" * 74)
    print("WL-POSE-001 -- 1HXB / saquinavir, %d receptor + %d ligand heavy atoms"
          % (D["n_receptor"], D["n_ligand"]))
    print("=" * 74)

    # ---- integrity: a run contaminated by the boundary is not evidence
    bad = [r for r in rows if r["probes_in_pml"] or r["probes_silent"]]
    print("\nIntegrity: %d/%d runs with probes in PML or silent%s"
          % (len(bad), len(rows), (" -> " + ", ".join(b["name"] for b in bad[:6])) if bad else " (clean)"))

    # ---- noise floor
    print("\n--- Replicate noise floor (native pose, threads 1/4/12) ---")
    reps = D["replicates"]
    floor = {}
    for k in ("regional_energy", "angular_anisotropy", "angular_entropy_norm",
              "spectral_centroid_spread"):
        vals = [x["scalars"][k] for x in reps]
        sp = max(vals) - min(vals)
        rel = sp / abs(vals[0]) if vals[0] else 0.0
        floor[k] = rel
        print("  %-26s spread %.3e  (rel %.2e)" % (k, sp, rel))
    specs = [x["spectral"] for x in reps]
    dmax = max(abs(a - b) for s1, s2 in ((specs[0], specs[1]), (specs[0], specs[2]))
               for a, b in zip(s1, s2))
    print("  %-26s max |diff| %.3e" % ("spectral (416 bins)", dmax))

    # ---- native vs perturbed ranges
    print("\n--- Native pose vs perturbed range ---")
    print("  %-26s %12s   %12s .. %-12s  native rank" %
          ("metric", "native", "min", "max"))
    for m in WAVE + BASE:
        vals = [r[m] for r in rows if not math.isnan(r[m])]
        if not vals:
            continue
        srt = sorted(vals)
        rk = srt.index(native[m]) + 1 if not math.isnan(native[m]) else -1
        print("  %-26s %12.6g   %12.6g .. %-12.6g  %d/%d"
              % (m, native[m], min(vals), max(vals), rk, len(vals)))

    # ---- frozen primary / secondary tests
    def block(title, subset):
        print("\n--- %s (n=%d) ---" % (title, len(subset)))
        if len(subset) < 8:
            print("  too few poses")
            return
        rm = [r["rmsd"] for r in subset]
        print("  %-26s %7s %9s   %-28s" % ("metric vs RMSD", "rho", "p(perm)", "partial rho | clash,contacts"))
        for m in WAVE:
            v = [r[m] for r in subset]
            if any(math.isnan(x) for x in v):
                print("  %-26s   (NaN present)" % m)
                continue
            rho = spearman(rm, v)
            p = perm_p(rm, v, rho)
            pr = partial2(rm, v, [r["clash"] for r in subset],
                          [r["contacts"] for r in subset])
            print("  %-26s %7.3f %9.5f   %7.3f" % (m, rho, p, pr))
        print("  %-26s %7s %9s" % ("-- wave vs classical --", "rho", "p(perm)"))
        for m in WAVE:
            v = [r[m] for r in subset]
            if any(math.isnan(x) for x in v):
                continue
            for b in ("clash", "contacts"):
                bv = [r[b] for r in subset]
                rho = spearman(bv, v)
                print("  %-26s %7.3f %9.5f   (vs %s)"
                      % (m, rho, perm_p(bv, v, rho), b))

    block("PRIMARY: all perturbed poses", pert)
    block("Rotation-only subset (composition and contacts near-constant)",
          [r for r in pert if r["kind"] == "rotation"])
    block("Translation-only subset", [r for r in pert if r["kind"] == "translation"])
    block("Random rigid subset", [r for r in pert if r["kind"] == "random"])

    # ---- small-perturbation regime
    near = [r for r in pert if r["rmsd"] <= 2.0]
    block("Near-native subset (RMSD <= 2 A)", near)

    inv_info = invariance(D)
    differential_rank(D)

    print("\n--- Per-pose table (first 40 by RMSD) ---")
    print("  %-14s %-11s %6s %10s %9s %6s %7s" %
          ("pose", "kind", "rmsd", "R_E", "cos_nat", "clash", "contacts"))
    for r in sorted(rows, key=lambda z: z["rmsd"])[:40]:
        print("  %-14s %-11s %6.2f %10.6f %9.6f %6d %7d"
              % (r["name"], r["kind"], r["rmsd"], r["R_E"],
                 r["cos_v2_to_native"], r["clash"], r["contacts"]))


def jacobi_eig(A, iters=60):
    """Eigenvalues/vectors of a symmetric matrix. No numpy here."""
    n = len(A)
    a = [row[:] for row in A]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(iters):
        off = math.sqrt(sum(a[i][j] ** 2 for i in range(n)
                            for j in range(n) if i != j))
        if off < 1e-12:
            break
        for q in range(1, n):
            for pp in range(q):
                if abs(a[pp][q]) < 1e-18:
                    continue
                th = (a[q][q] - a[pp][pp]) / (2.0 * a[pp][q])
                tsign = 1.0 if th >= 0 else -1.0
                tt = tsign / (abs(th) + math.sqrt(th * th + 1.0))
                c = 1.0 / math.sqrt(tt * tt + 1.0)
                s = tt * c
                for k in range(n):
                    akp, akq = a[k][pp], a[k][q]
                    a[k][pp] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[pp][k], a[q][k]
                    a[pp][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][pp], v[k][q]
                    v[k][pp] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    ev = [a[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: -ev[i])
    return ([ev[i] for i in order],
            [[v[r][i] for i in order] for r in range(n)])


def differential_rank(D):
    """Singular-value structure of dY = Y_pose - Y_native, with a held-out
    check. Fingerprints are POWER spectra -- phase was discarded upstream,
    so this is the rank of magnitude responses only."""
    recs = D["records"]
    nat = [r for r in recs if r["kind"] == "native"]
    if not nat:
        print("\n(no native record; skipping rank analysis)")
        return
    y0 = nat[0]["spectral"]
    rows, names = [], []
    for r in recs:
        if r["kind"] == "native" or not r.get("spectral"):
            continue
        rows.append([a - b for a, b in zip(r["spectral"], y0)])
        names.append(r["name"])
    n = len(rows)
    if n < 8:
        print("\n(too few differential rows)")
        return

    print("\n--- Differential response structure (dY = Y_pose - Y_native) ---")
    print("  %d perturbations x %d spectral bins (power only, no phase)"
          % (n, len(rows[0])))

    G = [[sum(x * y for x, y in zip(rows[i], rows[j])) for j in range(n)]
         for i in range(n)]
    ev, _ = jacobi_eig(G)
    sv = [math.sqrt(max(0.0, e)) for e in ev]
    tot = sum(s * s for s in sv)
    if tot <= 0:
        print("  all-zero differential: no response change at all")
        return
    cum, r90, r99 = 0.0, None, None
    for i, s in enumerate(sv, 1):
        cum += s * s
        if r90 is None and cum / tot >= 0.90:
            r90 = i
        if r99 is None and cum / tot >= 0.99:
            r99 = i
    print("  top singular values (normalized): %s"
          % ", ".join("%.4f" % (s / sv[0]) for s in sv[:8]))
    print("  effective rank: %d for 90%% of energy, %d for 99%%  (of %d)"
          % (r90, r99, n))

    # Held-out: fit the basis on half, measure capture on the other half.
    rng = random.Random(SEED)
    idx = list(range(n)); rng.shuffle(idx)
    half = n // 2
    A, B = idx[:half], idx[half:]
    GA = [[sum(x * y for x, y in zip(rows[i], rows[j])) for j in A] for i in A]
    evA, vecA = jacobi_eig(GA)
    for k in (1, 2, 3, 5, 10):
        if k > len(A):
            break
        basis = []
        for c in range(k):
            s = math.sqrt(max(0.0, evA[c]))
            if s <= 1e-12:
                continue
            vec = [0.0] * len(rows[0])
            for rr, i in enumerate(A):
                w = vecA[rr][c]
                ri = rows[i]
                for b in range(len(vec)):
                    vec[b] += w * ri[b]
            nv = math.sqrt(sum(x * x for x in vec)) or 1.0
            basis.append([x / nv for x in vec])
        capt = []
        for i in B:
            ri = rows[i]
            e = sum(x * x for x in ri)
            if e <= 0:
                continue
            pe = sum(sum(x * y for x, y in zip(ri, bv)) ** 2 for bv in basis)
            capt.append(pe / e)
        if capt:
            print("  held-out capture with k=%-2d basis vectors: %.3f (mean over %d)"
                  % (k, sum(capt) / len(capt), len(capt)))


def invariance(D):
    """Joint translation is a real invariance test. Joint rotation is NOT:
    the Cartesian grid and the golden-angle probe layout do not rotate with
    the molecule, so it measures discretization anisotropy -- which bounds
    the artifact floor for the rotation experiment."""
    inv = D.get("invariance", [])
    if not inv:
        return {}
    recs = D["records"]
    nat = [r for r in recs if r["kind"] == "native"][0]
    apo_re = D["apo"]["regional_energy"]
    base_re = nat["scalars"]["regional_energy"] / apo_re

    print("\n--- Invariance / anisotropy controls (vs native) ---")
    print("  %-22s %-18s %11s %11s %10s"
          % ("control", "kind", "dR_E(rel)", "cos_to_nat", "d_aniso"))
    floors = {"joint_translation": 0.0, "joint_rotation": 0.0}
    cosfloor = {"joint_translation": 1.0, "joint_rotation": 1.0}
    for r in inv:
        re = r["scalars"]["regional_energy"] / apo_re
        drel = abs(re - base_re) / abs(base_re)
        cos = r.get("cos_v2_to_native", float("nan"))
        dan = abs(r["scalars"]["angular_anisotropy"]
                  - nat["scalars"]["angular_anisotropy"])
        print("  %-22s %-18s %11.3e %11.6f %10.4f"
              % (r["tag"], r["kind"], drel, cos, dan))
        floors[r["kind"]] = max(floors[r["kind"]], drel)
        if not math.isnan(cos):
            cosfloor[r["kind"]] = min(cosfloor[r["kind"]], cos)
    print("\n  floor  R_E rel: joint-translation %.3e | joint-rotation %.3e"
          % (floors["joint_translation"], floors["joint_rotation"]))
    print("  floor  cos     : joint-translation %.6f | joint-rotation %.6f"
          % (cosfloor["joint_translation"], cosfloor["joint_rotation"]))
    return {"floors": floors, "cosfloor": cosfloor}


if __name__ == "__main__":
    main()
