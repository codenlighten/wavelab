#!/usr/bin/env python3
"""WL-INV-002 analysis. Every hypothesis is printed with its measured value
and its frozen pass mark from bench/WL_INV_002_PROTOCOL.md, pass or fail.

No numpy here either; the only fit needed is a two-point log-log slope.
"""
import json, math, sys, argparse
from pathlib import Path

GRID_ORDER = ["1.10", "0.85", "0.60", "0.30"]
COND_NOTE = {
    "A": "probes FIXED in lab frame, nearest cell   (published setup)",
    "B": "probes CO-ROTATED,        nearest cell",
    "C": "probes CO-ROTATED,        multilinear",
    "D": "probes FIXED in lab frame, multilinear",
}


def load(paths):
    runs, arts = {}, []
    for pth in paths:
        p = Path(pth)
        if not p.exists():
            continue
        d = json.loads(p.read_text())
        tag = d.get("tag", "f")
        for k, v in d["runs"].items():
            runs[(tag, k)] = v
        for a in d["artifacts"]:
            a = dict(a); a["tag"] = tag
            arts.append(a)
    return runs, arts


def get(arts, tag, grid, cond, deg, axis="z", field="one_minus_cos"):
    for a in arts:
        if (a.get("tag") == tag and a["grid"] == grid and a["cond"] == cond
                and abs(a["deg"] - deg) < 1e-9 and a["axis"] == axis
                and not a.get("legacy_source")):
            v = a.get(field)
            return None if v is None or v != v else v
    return None


def verdict(ok):
    return "PASS" if ok else "FAIL"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    a = ap.parse_args()
    runs, arts = load(a.files)

    print("=" * 78)
    print("WL-INV-002 -- Coordinate Representation and Rotational Convergence")
    print("=" * 78)
    print("runs loaded: %d   artifact rows: %d" % (len(runs), len(arts)))

    # ------------------------------------------------ gate 1: validity
    print("\n--- Gate 1: numerical validity " + "-" * 46)
    bad_pml = bad_silent = bad_warn = 0
    nonfinite = 0
    for (tag, k), r in sorted(runs.items()):
        s = r["scalars"]
        if s.get("probes_in_pml", 0) > 0:
            bad_pml += 1
            print("  PML    %s/%s: %.0f probes inside absorber" % (tag, k, s["probes_in_pml"]))
        if s.get("probes_silent", 0) > 0:
            bad_silent += 1
            print("  SILENT %s/%s: %.0f silent probes" % (tag, k, s["probes_silent"]))
        for w in r.get("warnings", []):
            bad_warn += 1
            print("  WARN   %s/%s: %s" % (tag, k, w[:90]))
        for key, v in s.items():
            if v != v or abs(v) == float("inf"):
                nonfinite += 1
                print("  NONFIN %s/%s: %s" % (tag, k, key))
    print("  %d runs: %d with probes in PML, %d with silent probes, "
          "%d warnings, %d non-finite scalars"
          % (len(runs), bad_pml, bad_silent, bad_warn, nonfinite))
    print("  gate 1: %s" % verdict(bad_pml == 0 and bad_silent == 0
                                   and nonfinite == 0))

    # ------------------------------------- the main artifact table
    print("\n--- Rotation artifact  1 - cos(F(theta), F(0))  [z axis] " + "-" * 20)
    grids = [g for g in GRID_ORDER
             if any(x["grid"] == g for x in arts)]
    for cond in ("A", "B", "C", "D"):
        print("\n  condition %s: %s" % (cond, COND_NOTE[cond]))
        print("    theta |" + "".join("  dx=%-7s" % g for g in grids))
        for deg in (15, 45, 90, 180):
            cells = []
            for g in grids:
                v = get(arts, "f", g, cond, deg)
                cells.append("  %-9s" % ("--" if v is None else "%.4e" % v))
            print("    %4d  |" % deg + "".join(cells))

    print("\n--- Same, x axis " + "-" * 60)
    for cond in ("A", "C"):
        print("\n  condition %s" % cond)
        print("    theta |" + "".join("  dx=%-7s" % g for g in grids))
        for deg in (15, 45, 90, 180):
            cells = []
            for g in grids:
                v = get(arts, "f", g, cond, deg, axis="x")
                cells.append("  %-9s" % ("--" if v is None else "%.4e" % v))
            print("    %4d  |" % deg + "".join(cells))

    # ----------------------------------------------------- H-INV-1
    print("\n--- H-INV-1 (convergence): A_A(90, dx) falls with dx " + "-" * 24)
    print("    pass mark: A_A(90, 0.60) < 0.5 * A_A(90, 1.10)")
    a110 = get(arts, "f", "1.10", "A", 90)
    a085 = get(arts, "f", "0.85", "A", 90)
    a060 = get(arts, "f", "0.60", "A", 90)
    for g, v in (("1.10", a110), ("0.85", a085), ("0.60", a060)):
        print("    dx=%s  A_A(90) = %s" % (g, "--" if v is None else "%.6f" % v))
    if a110 and a060:
        mono = (a110 >= a085 >= a060) if a085 else None
        print("    monotone decreasing: %s" % mono)
        print("    measured %.6f  vs  pass mark %.6f   -> %s"
              % (a060, 0.5 * a110, verdict(a060 < 0.5 * a110)))
        slope = math.log(a060 / a110) / math.log(0.60 / 1.10)
        print("    log-log slope over dx (order of convergence): %.3f" % slope)
        print("    (slope ~0 means refinement does not help at all;")
        print("     slope ~1 first order, ~2 second order)")

    # ----------------------------------------------------- H-INV-2
    print("\n--- H-INV-2 (placement): co-rotating probes removes most of it " + "-" * 13)
    print("    pass mark: A_B(90, 0.85) < 0.5 * A_A(90, 0.85)")
    b085 = get(arts, "f", "0.85", "B", 90)
    if a085 and b085 is not None:
        print("    A_A(90, 0.85) = %.6f" % a085)
        print("    A_B(90, 0.85) = %.6f" % b085)
        print("    reduction: %.1f%%   -> %s"
              % (100.0 * (1.0 - b085 / a085) if a085 else float("nan"),
                 verdict(b085 < 0.5 * a085)))

    # ----------------------------------------------------- H-INV-3
    print("\n--- H-INV-3 (sampling): multilinear reduces the residual " + "-" * 19)
    print("    pass mark: A_C(45, 0.85) < 0.75 * A_B(45, 0.85)")
    b45 = get(arts, "f", "0.85", "B", 45)
    c45 = get(arts, "f", "0.85", "C", 45)
    if b45 and c45 is not None:
        print("    A_B(45, 0.85) = %.6f" % b45)
        print("    A_C(45, 0.85) = %.6f" % c45)
        print("    reduction: %.1f%%   -> %s"
              % (100.0 * (1.0 - c45 / b45), verdict(c45 < 0.75 * b45)))

    # -------------------------------------- decomposition of the artifact
    print("\n--- Artifact decomposition at dx = 0.85 " + "-" * 37)
    print("    A - B = probe placement   |   C - B = probe sampling")
    print("    theta |      A      |      B      |      C      |  placement |  sampling")
    for deg in (15, 45, 90, 180):
        va = get(arts, "f", "0.85", "A", deg)
        vb = get(arts, "f", "0.85", "B", deg)
        vc = get(arts, "f", "0.85", "C", deg)
        if None in (va, vb, vc):
            continue
        print("    %4d  | %.4e | %.4e | %.4e | %+.3e | %+.3e"
              % (deg, va, vb, vc, va - vb, vc - vb))

    # ----------------------------------------------------- H-INV-4
    print("\n--- H-INV-4 (exact lattice symmetry at 90 and 180 deg) " + "-" * 21)
    print("    A rotation of 90/180 deg about a Cartesian axis through a grid")
    print("    NODE maps the lattice onto itself. With geometry, source and")
    print("    probes all transformed, the discrete problem is unchanged, so")
    print("    the rotation-invariant field integrals must agree to roundoff.")
    print("    pass mark: relative difference < 1e-3 in conditions B and C")
    print("\n    cond dx     theta   rel regional_energy  rel focus_score   1-cos")
    worst = 0.0
    for cond in ("A", "B", "C", "D"):
        for g in grids:
            for deg in (90, 180):
                for ax in ("z", "x"):
                    re_ = get(arts, "f", g, cond, deg, ax, "rel_regional_energy")
                    fs_ = get(arts, "f", g, cond, deg, ax, "rel_focus_score")
                    cs_ = get(arts, "f", g, cond, deg, ax)
                    if re_ is None:
                        continue
                    print("    %s    %s   %3d %s  %.6e        %s        %s"
                          % (cond, g, deg, ax, re_,
                             "--" if fs_ is None else "%.4e" % fs_,
                             "--" if cs_ is None else "%.4e" % cs_))
                    if cond in ("B", "C"):
                        worst = max(worst, re_)
    print("\n    worst relative field-integral error in B/C: %.6e  -> %s"
          % (worst, verdict(worst < 1e-3)))
    if worst >= 1e-3:
        print("    NOTE: a discrepancy here cannot be mesh anisotropy -- the")
        print("    mesh IS invariant at these angles. It indicates a")
        print("    coordinate-mapping or splatting defect (cause C4).")

    # ----------------------------------------------------- H-INV-5
    print("\n--- H-INV-5 (precision): float vs double " + "-" * 36)
    print("    pass mark: |double - float| < 10%% of the float artifact")
    any_d = False
    for cond in ("A", "C"):
        for deg in (90, 180):
            vf = get(arts, "f", "0.85", cond, deg)
            vd = get(arts, "d", "0.85", cond, deg)
            if vf is None or vd is None:
                continue
            any_d = True
            rel = abs(vd - vf) / vf if vf else float("nan")
            print("    cond %s theta %3d:  float %.6e  double %.6e  diff %.2f%%  -> %s"
                  % (cond, deg, vf, vd, 100.0 * rel, verdict(rel < 0.10)))
    if not any_d:
        print("    (no double-precision runs loaded)")

    # ------------------------------------------- sub-cell voxelization
    print("\n--- Sub-cell grid offsets (no rotation at all) " + "-" * 30)
    print("    How much the fingerprint moves when only the LATTICE PHASE")
    print("    changes. This bounds how much of any rotation result is")
    print("    simply atoms re-landing between grid points.")
    print("    cond  offset(dx)   1-cos        rel regional_energy")
    for x in sorted([x for x in arts if x["axis"] == "subcell"],
                    key=lambda r: (r["cond"], r["offset_frac"])):
        print("    %s     %.2f         %.4e   %s"
              % (x["cond"], x["offset_frac"], x["one_minus_cos"],
                 "--" if x.get("rel_regional_energy") is None
                 else "%.4e" % x["rel_regional_energy"]))

    # --------------------------------------------- arbitrary-axis
    print("\n--- Arbitrary-axis rotations, theta = 60 deg, dx = 0.85 " + "-" * 20)
    print("    cond  axis      1-cos")
    rows = [x for x in arts if x["axis"].startswith("rand")]
    for x in sorted(rows, key=lambda r: (r["cond"], r["axis"])):
        print("    %s     %s    %.4e" % (x["cond"], x["axis"], x["one_minus_cos"]))
    for cond in ("A", "C"):
        vs = [x["one_minus_cos"] for x in rows if x["cond"] == cond]
        if vs:
            print("    condition %s: mean %.4e  min %.4e  max %.4e"
                  % (cond, sum(vs) / len(vs), min(vs), max(vs)))

    # ----------------------------------------------- legacy continuity
    print("\n--- Continuity with the published configuration " + "-" * 29)
    print("    Condition A at dx=0.85 with the ORIGINAL fixed corner source.")
    print("    WL-POSE-001 reported joint-rotation 1-cos = 0.229 at 90 deg.")
    for x in arts:
        if x.get("legacy_source"):
            print("    theta %3d: 1-cos = %.6f" % (x["deg"], x["one_minus_cos"]))
    print("\n" + "=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
