#!/usr/bin/env python3
"""WL-POSE-001 analysis. Implements exactly the tests frozen in
bench/WL_POSE_001_PROTOCOL.md -- no metric is added after seeing results.

Pure Python: Spearman via average ranks, p-values by permutation with a
fixed seed, partial correlation by the recursive formula on ranks.
"""
import json, math, random, sys
from pathlib import Path

PERMS = 100000
SEED = 20261228

WAVE = ["R_E", "cos_v2_to_native", "angular_anisotropy",
        "angular_entropy_norm", "spectral_centroid_spread"]
BASE = ["clash", "contacts", "lj"]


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

    print("\n--- Per-pose table (first 40 by RMSD) ---")
    print("  %-14s %-11s %6s %10s %9s %6s %7s" %
          ("pose", "kind", "rmsd", "R_E", "cos_nat", "clash", "contacts"))
    for r in sorted(rows, key=lambda z: z["rmsd"])[:40]:
        print("  %-14s %-11s %6.2f %10.6f %9.6f %6d %7d"
              % (r["name"], r["kind"], r["rmsd"], r["R_E"],
                 r["cos_v2_to_native"], r["clash"], r["contacts"]))


if __name__ == "__main__":
    main()
