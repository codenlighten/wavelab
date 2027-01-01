#!/usr/bin/env python3
"""WL-RANK-001 analysis against the frozen pass marks.

AUC_2 = max(AUC, 1-AUC), with the permutation null taking the same maximum,
so the cost of choosing a feature's direction is paid inside the null rather
than ignored (Phase 9.7 fitted directions on its evaluation set and reported
the result as skill).
"""
import json, math, sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from info001_analysis import (ranks, residuals, pearson, spearman, var, holm)

AUC_MARK = 0.75
SIZE_MARK = 0.50


def auc(vals, labels):
    """P(active > decoy) over all pairs; ties count a half."""
    pos = [v for v, l in zip(vals, labels) if l]
    neg = [v for v, l in zip(vals, labels) if not l]
    if not pos or not neg:
        return float("nan")
    s = 0.0
    for p in pos:
        for n in neg:
            s += 1.0 if p > n else (0.5 if p == n else 0.0)
    return s / (len(pos) * len(neg))


def auc2(vals, labels):
    a = auc(vals, labels)
    return float("nan") if a != a else max(a, 1.0 - a)


def exact_p(vals, labels):
    """Exact permutation over all label assignments, statistic AUC_2."""
    n, k = len(vals), sum(labels)
    obs = auc2(vals, labels)
    if obs != obs:
        return float("nan"), 0
    tot = ge = 0
    for idx in combinations(range(n), k):
        lab = [False] * n
        for i in idx:
            lab[i] = True
        v = auc2(vals, lab)
        tot += 1
        if v == v and v >= obs - 1e-12:
            ge += 1
    return ge / tot, tot


def fval(r, name):
    if name == "cos_v2_to_native":
        return r.get("cos_v2_to_native", float("nan"))
    return r["scalars"].get(name, float("nan"))


def main():
    d = json.loads(Path(sys.argv[1]).read_text())
    feats = d["wave_features"]
    controls = d["controls"]
    runs = list(d["runs"].values())
    labels = [l for l, _ in d["ladder"]]

    print("=" * 86)
    print("WL-RANK-001 -- Cross-Ligand Ranking Beyond Size")
    print("=" * 86)
    print("runs: %d/%d  complete=%s" % (d["cached_jobs"], d["expected_jobs"],
                                        d["complete"]))
    bad = sum(1 for r in runs
              if r["scalars"].get("probes_in_pml", 0)
              or r["scalars"].get("probes_silent", 0) or r["warnings"])
    print("validity: %s (%d problem runs)" % ("PASS" if bad == 0 else "FAIL", bad))
    # Relocation notices are expected: every candidate is deliberately moved
    # onto --place-at. They are counted separately so they cannot be mistaken
    # for defects, and so a genuine warning cannot hide among them.
    nrel = sum(1 for r in runs if r.get("reloc_notices"))
    print("relocation notices (expected, --pose-mode center): %d/%d"
          % (nrel, len(runs)))

    sub0 = [r for r in runs if r["freq_label"] == labels[0]]
    nact = sum(1 for r in sub0 if r["kind"] == "ACTIVE")
    m = [r for r in sub0 if r["matched"]]
    print("candidates: %d (%d active, %d decoy); size-matched subset: %d "
          "(%d active, %d decoy)"
          % (len(sub0), nact, len(sub0) - nact, len(m),
             sum(1 for r in m if r["kind"] == "ACTIVE"),
             sum(1 for r in m if r["kind"] != "ACTIVE")))
    hv = sorted(r["heavy"] for r in sub0)
    print("heavy-atom range %d-%d; matched subset %d-%d"
          % (hv[0], hv[-1], min(r["heavy"] for r in m),
             max(r["heavy"] for r in m)))

    print("\n--- Baseline: do the classical descriptors separate? (matched set) ---")
    lab_m = [r["kind"] == "ACTIVE" for r in m]
    for c in controls + ["heavy"]:
        vals = [(r["heavy"] if c == "heavy" else r["classical"][c]) for r in m]
        a2 = auc2(vals, lab_m)
        p, _ = exact_p(vals, lab_m)
        print("  %-16s AUC_2 = %.3f   exact p = %.4f" % (c, a2, p))

    verdict = {}
    for flab in labels:
        sub = [r for r in runs if r["freq_label"] == flab]
        if len(sub) < 10:
            continue
        msub = [r for r in sub if r["matched"]]
        lab_full = [r["kind"] == "ACTIVE" for r in sub]
        lab_mat = [r["kind"] == "ACTIVE" for r in msub]
        rows = []
        for f in feats:
            # cos to saquinavir is 1 by construction -> drop saquinavir
            if f == "cos_v2_to_native":
                ss = [r for r in sub if r["name"] != "saquinavir"]
                ms = [r for r in msub if r["name"] != "saquinavir"]
            else:
                ss, ms = sub, msub
            lf = [r["kind"] == "ACTIVE" for r in ss]
            lm = [r["kind"] == "ACTIVE" for r in ms]
            vfull = [fval(r, f) for r in ss]
            vmat = [fval(r, f) for r in ms]
            if any(v != v for v in vfull + vmat):
                continue
            a2m = auc2(vmat, lm)
            pm, nperm = exact_p(vmat, lm)
            rows.append({"feature": f, "auc_m": a2m, "p": pm, "nperm": nperm,
                         "auc_full": auc2(vfull, lf),
                         "rho_size": spearman([r["heavy"] for r in ss], vfull)})
        adj = holm([(r["feature"], r["p"]) for r in rows])
        for r in rows:
            r["holm"] = adj[r["feature"]]
        verdict[flab] = rows

        print("\n--- %s (n=%d matched, %d permutations) ---"
              % (flab, len(msub), rows[0]["nperm"] if rows else 0))
        print("  feature                   AUC_2(matched)  exact p   Holm p   "
              "AUC_2(full)  rho(size)")
        for r in sorted(rows, key=lambda t: -t["auc_m"]):
            print("  %-24s %10.3f  %9.4f %8.4f  %10.3f  %+9.3f"
                  % (r["feature"], r["auc_m"], r["p"], r["holm"],
                     r["auc_full"], r["rho_size"]))

    print("\n" + "-" * 86)
    print("FROZEN PASS MARKS")
    print("  R1: some feature, matched set, N06 or N08, AUC_2 >= %.2f and "
          "Holm p < 0.05" % AUC_MARK)
    print("  R2: that feature has |rho with heavy-atom count| <= %.2f on the "
          "full set" % SIZE_MARK)

    r1 = [(f, r) for f in verdict if f != "legacy" for r in verdict[f]
          if r["auc_m"] >= AUC_MARK and r["holm"] < 0.05]
    if not r1:
        print("\n  R1: FAIL -- nothing clears both at a resolved excitation.")
        for f in verdict:
            if f == "legacy":
                continue
            b = max(verdict[f], key=lambda t: t["auc_m"])
            print("      %s best: %-24s AUC_2 %.3f  Holm p %.4f"
                  % (f, b["feature"], b["auc_m"], b["holm"]))
        print("  R2: not evaluated (R1 failed).")
        print("\n  VERDICT: FAIL")
    else:
        print("\n  R1: PASS")
        for f, r in r1:
            print("      %s  %-24s AUC_2 %.3f  Holm p %.4f  rho(size) %+.3f"
                  % (f, r["feature"], r["auc_m"], r["holm"], r["rho_size"]))
        ok = [(f, r) for f, r in r1 if abs(r["rho_size"]) <= SIZE_MARK]
        if ok:
            print("  R2: PASS")
            for f, r in ok:
                print("      %s  %-24s rho(size) = %+.3f"
                      % (f, r["feature"], r["rho_size"]))
            print("\n  VERDICT: PASS")
        else:
            print("  R2: FAIL -- every separating feature is size-correlated.")
            print("\n  VERDICT: FAIL -- size in disguise, again")

    print("\n--- S1 resolution: AUC_2 on the matched set, by excitation ---")
    if verdict:
        names = [r["feature"] for r in verdict[labels[0]]]
        print("  feature                   " + "".join("%10s" % l for l in labels))
        for nm in names:
            cells = ""
            for l in labels:
                got = [r for r in verdict.get(l, []) if r["feature"] == nm]
                cells += "%10s" % ("--" if not got else "%.3f" % got[0]["auc_m"])
            print("  %-24s %s" % (nm, cells))

    print("\n--- S3 partial correlation with the label, controlling size + 6 "
          "descriptors (underpowered; descriptive) ---")
    for flab in labels:
        sub = [r for r in runs if r["freq_label"] == flab]
        if len(sub) < 10:
            continue
        y = [1.0 if r["kind"] == "ACTIVE" else 0.0 for r in sub]
        ctr = [ranks([r["heavy"] for r in sub])] + \
              [ranks([r["classical"][c] for r in sub]) for c in controls]
        ey = residuals(ranks(y), ctr)
        best = None
        for f in feats:
            w = [fval(r, f) for r in sub]
            if any(v != v for v in w):
                continue
            ew = residuals(ranks(w), ctr)
            if ey is None or ew is None:
                continue
            v = pearson(ey, ew)
            if v == v and (best is None or abs(v) > abs(best[1])):
                best = (f, v)
        if best:
            print("  %-8s best: %-24s partial rho = %+.4f"
                  % (flab, best[0], best[1]))

    print("\n--- S4 frequency agreement (N06 vs N08, matched AUC_2) ---")
    if "N06" in verdict and "N08" in verdict:
        a = {r["feature"]: r["auc_m"] for r in verdict["N06"]}
        b = {r["feature"]: r["auc_m"] for r in verdict["N08"]}
        com = [f for f in a if f in b]
        print("  Spearman across %d features: %+.4f"
              % (len(com), spearman([a[f] for f in com], [b[f] for f in com])))
    print("=" * 86)
    return 0


if __name__ == "__main__":
    sys.exit(main())
