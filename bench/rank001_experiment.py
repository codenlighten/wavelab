#!/usr/bin/env python3
"""WL-RANK-001 runner. Protocol: bench/WL_RANK_001_PROTOCOL.md (frozen).

Does a resolved, correctly sampled interrogation separate binders from
ligand size? Phase 9.7 found every separating feature was a size proxy, but
measured it at a non-propagating excitation through mis-placed probes.

Resumable: every run is cached on disk.
"""
import json, subprocess, sys, time, argparse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pose_experiment as pe
import angular_benchmark as ab

ROOT = Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "data/pdb/apo/1HXB_apo.pdb"
CENTER = (18.257, -0.023, 11.416)

N, DX, PML, STEPS = 112, 0.85, 20, 1200
SRC_RAW = (16.0, 8.0, 16.0)
C_MIN = 0.350091

LADDER = [("legacy", 2.0),
          ("N06", C_MIN / (6 * DX)),
          ("N08", C_MIN / (8 * DX))]

ACTIVES = [("saquinavir", "data/ligands/extracted/1HXB_ROC.pdb"),
           ("indinavir",  "data/ligands/extracted/1HSG_MK1.pdb"),
           ("XK263",      "data/ligands/extracted/1HVR_XK2.pdb")]

WAVE_FEATURES = ["regional_energy", "cos_v2_to_native", "angular_anisotropy",
                 "angular_entropy_norm", "spectral_centroid_spread",
                 "focus_score", "total_energy", "entropy"]
CONTROLS = ["clash", "contacts", "lj", "min_dist", "shape_comp",
            "coulomb_crude"]
MATCH_TOL = 3


def read_sdf_heavy(path):
    """Heavy atoms from an SDF V2000 block as pseudo-PDB records, so the
    classical descriptors in pose_experiment can consume them unchanged."""
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 4:
        return []
    try:
        n = int(lines[3][0:3])
    except ValueError:
        return []
    out = []
    for i in range(n):
        row = lines[4 + i]
        if len(row) < 34:
            continue
        el = row[31:34].strip()
        if el.upper() in ("H", "D"):
            continue
        x, y, z = float(row[0:10]), float(row[10:20]), float(row[20:30])
        line = ("HETATM%5d %-4s LIG A   1    %8.3f%8.3f%8.3f  1.00  0.00"
                "          %2s" % (i + 1, el[:4], x, y, z, el.upper()[:2]))
        out.append({"line": line, "pos": [x, y, z], "el": el.upper()})
    return out


def read_pdb_heavy(path):
    return pe.parse_atoms(path, hetatm=True)


def centered(atoms, center):
    n = float(len(atoms))
    c = [sum(a["pos"][d] for a in atoms) / n for d in range(3)]
    out = []
    for a in atoms:
        p = [a["pos"][d] - c[d] + center[d] for d in range(3)]
        out.append({"line": a["line"], "pos": p, "el": a["el"]})
    return out


def half_int_offset(dx):
    return [(round(v / dx - 0.5) + 0.5) * dx for v in SRC_RAW]


def candidates():
    out = []
    for name, rel in ACTIVES:
        out.append({"name": name, "kind": "ACTIVE", "path": ROOT / rel,
                    "sdf": False})
    seen = set(n for n, _ in ACTIVES)
    for d in sorted(list((ROOT / "data/ligands/pool").glob("*.sdf"))
                    + list((ROOT / "data/ligands/decoys").glob("*.sdf"))):
        if d.stem in seen:
            continue
        seen.add(d.stem)
        out.append({"name": d.stem, "kind": "decoy", "path": d, "sdf": True})
    for c in out:
        c["heavy"] = ab.count_heavy_atoms(c["path"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(Path.home() / "wlbuild/bin/wavecli"))
    ap.add_argument("--work", default=str(Path.home() / "wlrank"))
    ap.add_argument("--out", default=str(Path.home() / "wlrank/wl_rank_001.json"))
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    a = ap.parse_args()

    t0 = time.time()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    cache = work / "cache"; cache.mkdir(exist_ok=True)
    runs = work / "runs"; runs.mkdir(exist_ok=True)
    raw = work / "raw"; raw.mkdir(exist_ok=True)

    rec = pe.parse_atoms(RECEPTOR)
    off = half_int_offset(DX)
    src = [CENTER[d] + off[d] for d in range(3)]
    cands = candidates()

    actives_heavy = [c["heavy"] for c in cands if c["kind"] == "ACTIVE"]
    for c in cands:
        c["matched"] = (c["kind"] == "ACTIVE" or
                        any(abs(c["heavy"] - h) <= MATCH_TOL
                            for h in actives_heavy))

    results = {}
    done = reused = 0
    for flab, f in LADDER:
        for c in cands:
            key = "%s_%s" % (flab, c["name"])
            cf = cache / ("%s.json" % key)
            if cf.exists():
                try:
                    results[key] = json.loads(cf.read_text()); reused += 1
                    continue
                except Exception:
                    pass
            if a.max_seconds - (time.time() - t0) < 40.0:
                print("budget exhausted at %s" % key, flush=True)
                break

            cmd = [a.binary, "--dim", "3", "--nx", str(N), "--ny", str(N),
                   "--nz", str(N), "--dx", "%.6f" % DX, "--steps", str(STEPS),
                   "--pml-cells", str(PML), "--freq", "%.8f" % f,
                   "--band-range", "%.8f,%.8f" % (f / 4.0, f * 4.0),
                   "--probes", "26", "--probe-radius", "7.0",
                   "--probe-normalize", "--bands", "16", "--no-hydrogens",
                   "--cell-centred", "--probe-interp",
                   "--pdb", str(RECEPTOR),
                   "--grid-center", "%.6f,%.6f,%.6f" % CENTER,
                   "--region", "%.6f,%.6f,%.6f,7.0" % CENTER,
                   "--pose-mode", "center",
                   # WITHOUT --place-at, wavecli sends the added atoms to the
                   # RECEPTOR centroid, which for 1HXB is 5.37 A from the
                   # pocket centre -- i.e. away from the probe sphere, the
                   # scoring region, and the position the classical
                   # descriptors are computed at. The first run of this
                   # experiment omitted it and had to be discarded.
                   "--place-at", "%.6f,%.6f,%.6f" % CENTER,
                   "--source-at", "%.6f,%.6f,%.6f" % tuple(src),
                   "--dump-probes", str(raw / ("%s.bin" % key)),
                   "-o", str(runs / ("%s.json" % key))]
            if c["sdf"]:
                cmd += ["--add-sdf", str(c["path"])]
            else:
                cmd += ["--add-pdb", str(c["path"]), "--include-hetatm"]

            t1 = time.time()
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError("wavecli failed on %s: %s"
                                   % (key, r.stderr[-400:]))
            d = json.loads((runs / ("%s.json" % key)).read_text())
            sc = d.get("scalar", d.get("scalars", {}))

            atoms = (read_sdf_heavy(c["path"]) if c["sdf"]
                     else read_pdb_heavy(c["path"]))
            atoms = centered(atoms, CENTER)

            recd = {"key": key, "freq_label": flab, "freq": f,
                    "name": c["name"], "kind": c["kind"],
                    "heavy": c["heavy"], "matched": c["matched"],
                    "n_atoms_parsed": len(atoms),
                    "classical": pe.classical(rec, atoms),
                    "scalars": {k: float(v) for k, v in sc.items()},
                    "spectral": [float(v) for v in d.get("spectral", [])],
                    "meta": d.get("meta", {}),
                    "warnings": [w for w in r.stderr.splitlines()
                                 if "warning" in w.lower()
                                 and "onto" not in w],
                    "reloc_notices": [w for w in r.stderr.splitlines()
                                      if "onto" in w],
                    "seconds": time.time() - t1}
            cf.write_text(json.dumps(recd))
            results[key] = recd
            done += 1
            if done % 10 == 0:
                print("  %-26s %-7s heavy=%2d  %4.1fs  in_pml=%.0f"
                      % (key, c["kind"], c["heavy"], recd["seconds"],
                         recd["scalars"].get("probes_in_pml", -1)), flush=True)

    for flab, _ in LADDER:
        ref = results.get("%s_saquinavir" % flab)
        if ref is None:
            continue
        for k, r in results.items():
            if r["freq_label"] == flab:
                r["cos_v2_to_native"] = pe.cosine(r["spectral"], ref["spectral"])

    total = len(LADDER) * len(cands)
    Path(a.out).write_text(json.dumps(
        {"ladder": LADDER, "runs": results, "wave_features": WAVE_FEATURES,
         "controls": CONTROLS, "match_tol": MATCH_TOL,
         "candidates": [{k: (str(v) if isinstance(v, Path) else v)
                         for k, v in c.items()} for c in cands],
         "expected_jobs": total, "cached_jobs": len(results),
         "complete": len(results) >= total}, indent=1))
    print("ran %d, reused %d, %d/%d -> %s"
          % (done, reused, len(results), total,
             "COMPLETE" if len(results) >= total else "INCOMPLETE (resume)"),
          flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
