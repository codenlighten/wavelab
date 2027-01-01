#!/usr/bin/env python3
"""WL-INV-002 runner. Protocol: bench/WL_INV_002_PROTOCOL.md (frozen).

Diagnoses the rotation artifact found by WL-POSE-001 by separating four
candidate causes: mesh anisotropy, probe placement, probe sampling phase,
and outright coordinate-mapping error.

Resumable: every job is cached on disk, so a run killed by WSL teardown or
a harness timeout picks up where it stopped.
"""
import json, math, os, random, subprocess, sys, time, argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "data/pdb/apo/1HXB_apo.pdb"
LIGAND   = ROOT / "data/ligands/extracted/1HXB_ROC.pdb"
CENTER   = (18.257, -0.023, 11.416)

SEED = 20261229

# dx -> (n, steps, pml_cells). n is EVEN in every row so that CENTER lands
# exactly on a grid node (origin = center - 0.5*n*dx), which is what makes
# the 90/180 degree lattice-symmetry test in protocol section 5 sharp.
GRIDS = {
    "1.10": {"dx": 1.10, "n": 88,  "steps": 927,  "pml": 15},
    "0.85": {"dx": 0.85, "n": 112, "steps": 1200, "pml": 20},
    "0.60": {"dx": 0.60, "n": 160, "steps": 1700, "pml": 28},
    "0.30": {"dx": 0.30, "n": 320, "steps": 3400, "pml": 57},
}

# Source 24 A from the pocket centre along (2,1,2)/3 -- neither axis-aligned
# nor diagonal, so a rotation genuinely moves it. Snapped to whole cells per
# dx, so that a 90/180 degree rotation maps it exactly onto another cell.
SRC_RAW = (16.0, 8.0, 16.0)


def snapped_offset(dx):
    return tuple(round(v / dx) * dx for v in SRC_RAW)

# --------------------------------------------------------------- PDB I/O

def parse_atoms(path, hetatm=False):
    out = []
    for line in Path(path).read_text().splitlines():
        rec = line[:6]
        if rec.startswith("ATOM") or (hetatm and rec.startswith("HETATM")):
            if len(line) < 54:
                continue
            if line[16] not in (" ", "A"):      # alt-loc rule, as the parser
                continue
            el = line[76:78].strip() if len(line) >= 78 else ""
            if not el:
                el = line[12:16].strip()[:1]
            if el.upper() in ("H", "D"):
                continue
            out.append({"line": line,
                        "pos": [float(line[30:38]), float(line[38:46]),
                                float(line[46:54])]})
    return out


def write_pdb(path, atoms):
    with open(path, "w") as f:
        f.write("HEADER    WL-INV-002 rotated configuration\n")
        for a in atoms:
            l, p = a["line"], a["pos"]
            f.write("%s%8.3f%8.3f%8.3f%s\n"
                    % (l[:30], p[0], p[1], p[2], l[54:].rstrip("\n")))
        f.write("END\n")

# ------------------------------------------------------------- geometry

def rot_matrix(deg, axis):
    th = math.radians(deg)
    n = math.sqrt(sum(v * v for v in axis)) or 1.0
    ux, uy, uz = (v / n for v in axis)
    s, c = math.sin(th), math.cos(th)
    t = 1.0 - c
    return ((c + ux*ux*t,   ux*uy*t - uz*s, ux*uz*t + uy*s),
            (uy*ux*t + uz*s, c + uy*uy*t,   uy*uz*t - ux*s),
            (uz*ux*t - uy*s, uz*uy*t + ux*s, c + uz*uz*t))


def apply_rot(vec, m):
    return [sum(m[d][j] * vec[j] for j in range(3)) for d in range(3)]


def rotate_about(atoms, m, pivot):
    out = []
    for a in atoms:
        r = [a["pos"][d] - pivot[d] for d in range(3)]
        p = apply_rot(r, m)
        out.append({"line": a["line"],
                    "pos": [pivot[d] + p[d] for d in range(3)]})
    return out

# -------------------------------------------------------------- wavecli

def run_wavecli(binary, gkey, out_json, rec_path, lig_path, deg, axis,
                probe_rotate, interp, grid_offset=(0.0, 0.0, 0.0),
                legacy_source=False):
    g = GRIDS[gkey]
    dx, n = g["dx"], g["n"]

    # Source: part of the physical configuration, so it is rotated in every
    # condition (protocol amendment 1).
    off = snapped_offset(dx)
    m = rot_matrix(deg, axis)
    ro = apply_rot(list(off), m)
    src = tuple(CENTER[d] + ro[d] for d in range(3))

    gc = tuple(CENTER[d] + grid_offset[d] for d in range(3))

    args = [str(binary), "--dim", "3",
            "--nx", str(n), "--ny", str(n), "--nz", str(n),
            "--dx", "%.6f" % dx, "--steps", str(g["steps"]),
            "--pml-cells", str(g["pml"]),
            "--probes", "26", "--probe-radius", "7.0",
            "--probe-normalize", "--bands", "16", "--no-hydrogens",
            "--pdb", str(rec_path),
            "--grid-center", "%.6f,%.6f,%.6f" % gc,
            "--region", "%.6f,%.6f,%.6f,7.0" % CENTER,
            "--add-pdb", str(lig_path), "--include-hetatm",
            "--pose-mode", "keep",
            "-o", str(out_json)]
    if not legacy_source:
        args += ["--source-at", "%.6f,%.6f,%.6f" % src]
    if interp:
        args += ["--probe-interp"]
    if probe_rotate and deg != 0.0:
        args += ["--probe-rotate", "%.6f,%.6f,%.6f,%.6f"
                 % (deg, axis[0], axis[1], axis[2])]

    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("wavecli failed (%d): %s" % (r.returncode, r.stderr[-400:]))
    d = json.loads(Path(out_json).read_text())
    warn = [w for w in r.stderr.splitlines() if "warning" in w.lower()]
    s = d.get("scalar", d.get("scalars", {}))
    return {"scalars": {k: float(v) for k, v in s.items()},
            "spectral": [float(v) for v in d.get("spectral", [])],
            "meta": d.get("meta", {}),
            "warnings": warn}


def cosine(a, b):
    if not a or not b or len(a) != len(b):
        return float("nan")
    na = math.sqrt(sum(x*x for x in a))
    nb = math.sqrt(sum(y*y for y in b))
    if na <= 0 or nb <= 0:
        return float("nan")
    return sum(x*y for x, y in zip(a, b)) / (na * nb)

# ------------------------------------------------------------------ main

CONDITIONS = {            # probe_rotate, interp
    "A": (False, False),  # published setup: probes fixed in lab frame
    "B": (True,  False),  # co-rotated probes
    "C": (True,  True),   # co-rotated + multilinear
    "D": (False, True),   # fixed probes + multilinear
}

AXES = {"z": (0.0, 0.0, 1.0), "x": (1.0, 0.0, 0.0)}


def job_list(grids, with_extras):
    """(key, gkey, cond, deg, axis_name, axis, grid_offset, legacy) tuples."""
    jobs = []
    for gkey in grids:
        for cond in ("A", "B", "C", "D"):
            for deg in (0, 15, 45, 90, 180):
                jobs.append(("%s_%s_z%03d" % (gkey, cond, deg), gkey, cond,
                             float(deg), "z", AXES["z"], (0.0, 0.0, 0.0), False))
        for cond in ("A", "C"):
            for deg in (15, 45, 90, 180):
                jobs.append(("%s_%s_x%03d" % (gkey, cond, deg), gkey, cond,
                             float(deg), "x", AXES["x"], (0.0, 0.0, 0.0), False))
    if not with_extras:
        return jobs

    gk = "0.85"
    # Arbitrary-axis rotations.
    rng = random.Random(SEED)
    for i in range(6):
        v = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        nv = math.sqrt(sum(c*c for c in v)) or 1.0
        ax = tuple(c / nv for c in v)
        for cond in ("A", "C"):
            jobs.append(("%s_%s_r%02d" % (gk, cond, i), gk, cond, 60.0,
                         "rand%02d" % i, ax, (0.0, 0.0, 0.0), False))
    # Sub-cell grid offsets, no rotation at all.
    for frac in (0.0, 0.25, 0.5, 0.75):
        for cond in ("A", "D"):
            jobs.append(("%s_off_%s_%.2f" % (gk, cond, frac), gk, cond, 0.0,
                         "z", AXES["z"], (frac * GRIDS[gk]["dx"], 0.0, 0.0),
                         False))
    # Continuity with the published configuration: original corner source.
    for deg in (0, 90):
        jobs.append(("%s_legacy_z%03d" % (gk, deg), gk, "A", float(deg),
                     "z", AXES["z"], (0.0, 0.0, 0.0), True))
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(Path.home() / "wlbuild/bin/wavecli"))
    ap.add_argument("--work", default=str(Path.home() / "wlinv"))
    ap.add_argument("--out", default=str(Path.home() / "wlinv/wl_inv_002.json"))
    ap.add_argument("--grids", default="1.10,0.85,0.60")
    ap.add_argument("--extras", action="store_true")
    ap.add_argument("--tag", default="f")   # cache namespace (f=float, d=double)
    ap.add_argument("--only", default="",
                    help="comma-separated substrings; keep only matching job keys")
    ap.add_argument("--max-seconds", type=float, default=3000.0)
    a = ap.parse_args()

    t0 = time.time()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    geo = work / "geo"; geo.mkdir(exist_ok=True)
    cache = work / "cache"; cache.mkdir(exist_ok=True)
    runs = work / "runs"; runs.mkdir(exist_ok=True)

    rec0 = parse_atoms(RECEPTOR)
    lig0 = parse_atoms(LIGAND, hetatm=True)

    grids = [g for g in a.grids.split(",") if g]
    jobs = job_list(grids, a.extras)
    if a.only:
        pats = [t for t in a.only.split(",") if t]
        jobs = [j for j in jobs if any(t in j[0] for t in pats)]

    done = 0
    reused = 0
    results = {}
    for (key, gkey, cond, deg, axname, axis, goff, legacy) in jobs:
        ckey = "%s_%s" % (a.tag, key)
        f = cache / ("%s.json" % ckey)
        if f.exists():
            try:
                results[key] = json.loads(f.read_text()); reused += 1; continue
            except Exception:
                pass
        if a.max_seconds - (time.time() - t0) < 40.0:
            print("budget exhausted at %s" % key, flush=True)
            break

        pr, interp = CONDITIONS[cond]
        m = rot_matrix(deg, axis)
        rr = rotate_about(rec0, m, CENTER) if deg else rec0
        ll = rotate_about(lig0, m, CENTER) if deg else lig0
        gtag = "%s_%s%03d" % (gkey, axname, int(round(deg)))
        rp = geo / ("rec_%s.pdb" % gtag)
        lp = geo / ("lig_%s.pdb" % gtag)
        if not rp.exists():
            write_pdb(rp, rr)
        if not lp.exists():
            write_pdb(lp, ll)

        t1 = time.time()
        out = run_wavecli(a.binary, gkey, runs / ("%s.json" % ckey), rp, lp,
                          deg, axis, pr, interp, goff, legacy)
        out.update({"key": key, "grid": gkey, "cond": cond, "deg": deg,
                    "axis": axname, "grid_offset": list(goff),
                    "legacy_source": legacy, "seconds": time.time() - t1})
        f.write_text(json.dumps(out))
        results[key] = out
        done += 1
        print("  %-26s %6.1fs  in_pml=%.0f silent=%.0f" %
              (key, out["seconds"],
               out["scalars"].get("probes_in_pml", -1),
               out["scalars"].get("probes_silent", -1)), flush=True)

    # ------------------------------------------------- derived artifacts
    arts = []
    # Sub-cell voxelization: compare each offset run to the frac=0 run of the
    # SAME condition. No rotation is involved, so whatever this shows is a
    # pure re-voxelization effect and bounds how much of any rotation result
    # is just atoms landing differently between grid points.
    for key, r in sorted(results.items()):
        if "_off_" not in key:
            continue
        frac = key.rsplit("_", 1)[1]
        ref_key = key.rsplit("_", 1)[0] + "_0.00"
        ref = results.get(ref_key)
        if ref is None or key == ref_key:
            continue
        c = cosine(r["spectral"], ref["spectral"])
        row = {"key": key, "grid": r["grid"], "cond": r["cond"], "deg": 0.0,
               "axis": "subcell", "offset_frac": float(frac),
               "legacy_source": False, "ref": ref_key, "cos": c,
               "one_minus_cos": (float("nan") if c != c else 1.0 - c)}
        for sk in ("regional_energy", "focus_score"):
            v, w = r["scalars"].get(sk), ref["scalars"].get(sk)
            if v is not None and w is not None:
                row["d_" + sk] = abs(v - w)
                row["rel_" + sk] = abs(v - w) / abs(w) if w else float("nan")
        arts.append(row)

    for key, r in sorted(results.items()):
        if r["deg"] == 0.0 or "_off_" in key:
            continue
        # Reference: same grid, same condition, same axis family, deg 0.
        if r.get("legacy_source"):
            ref_key = "%s_legacy_z000" % r["grid"]
        else:
            ref_key = "%s_%s_z000" % (r["grid"], r["cond"])
        ref = results.get(ref_key)
        if ref is None:
            continue
        c = cosine(r["spectral"], ref["spectral"])
        row = {"key": key, "grid": r["grid"], "cond": r["cond"],
               "deg": r["deg"], "axis": r["axis"],
               "legacy_source": r.get("legacy_source", False),
               "ref": ref_key, "cos": c,
               "one_minus_cos": (float("nan") if c != c else 1.0 - c)}
        for sk in ("regional_energy", "focus_score"):
            v, w = r["scalars"].get(sk), ref["scalars"].get(sk)
            if v is not None and w is not None:
                row["d_" + sk] = abs(v - w)
                row["rel_" + sk] = abs(v - w) / abs(w) if w else float("nan")
        arts.append(row)

    total = len(jobs)
    have = sum(1 for (k, *_rest) in jobs
               if (cache / ("%s_%s.json" % (a.tag, k))).exists())
    Path(a.out).write_text(json.dumps(
        {"runs": results, "artifacts": arts, "grids": grids,
         "extras": a.extras, "tag": a.tag,
         "expected_jobs": total, "cached_jobs": have,
         "complete": have >= total}, indent=1))
    print("ran %d, reused %d, cache %d/%d -> %s"
          % (done, reused, have, total,
             "COMPLETE" if have >= total else "INCOMPLETE (rerun to resume)"),
          flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
