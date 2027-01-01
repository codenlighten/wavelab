#!/usr/bin/env python3
"""WL-INFO-001 runner. Protocol: bench/WL_INFO_001_PROTOCOL.md (frozen).

Reuses WL-POSE-001's exact pose set and classical descriptors -- the
geometry is deliberately not the variable here. What changes is the
excitation (resolved, per WL-POSE-002) and the harness (corrected, per
WL-INV-002).

Resumable: every run is cached on disk.
"""
import json, math, subprocess, sys, time, argparse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pose_experiment as pe          # pose_set, classical, transform, rmsd

ROOT = Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "data/pdb/apo/1HXB_apo.pdb"
LIGAND = ROOT / "data/ligands/extracted/1HXB_ROC.pdb"
CENTER = (18.257, -0.023, 11.416)

N, DX, PML, STEPS = 112, 0.85, 20, 1200
SRC_RAW = (16.0, 8.0, 16.0)
C_MIN = 0.350091

# Both inside the WL-POSE-002 usable window.
LADDER = [("N06", C_MIN / (6 * DX)), ("N08", C_MIN / (8 * DX))]

WAVE_FEATURES = ["regional_energy", "cos_v2_to_native", "angular_anisotropy",
                 "angular_entropy_norm", "spectral_centroid_spread",
                 "focus_score", "total_energy", "entropy"]
CONTROLS = ["clash", "contacts", "lj", "min_dist", "shape_comp",
            "coulomb_crude"]


def half_int_offset(dx):
    return [(round(v / dx - 0.5) + 0.5) * dx for v in SRC_RAW]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(Path.home() / "wlbuild/bin/wavecli"))
    ap.add_argument("--work", default=str(Path.home() / "wlinfo"))
    ap.add_argument("--out", default=str(Path.home() / "wlinfo/wl_info_001.json"))
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    a = ap.parse_args()

    t0 = time.time()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    geo = work / "geo"; geo.mkdir(exist_ok=True)
    cache = work / "cache"; cache.mkdir(exist_ok=True)
    runs = work / "runs"; runs.mkdir(exist_ok=True)
    raw = work / "raw"; raw.mkdir(exist_ok=True)

    rec = pe.parse_atoms(RECEPTOR)
    lig_native = pe.parse_atoms(LIGAND, hetatm=True)
    off = half_int_offset(DX)
    src = [CENTER[d] + off[d] for d in range(3)]
    poses = pe.pose_set()

    results = {}
    done = reused = 0
    for flab, f in LADDER:
        for (name, kind, deg, axis, trans) in poses:
            key = "%s_%s" % (flab, name)
            cf = cache / ("%s.json" % key)
            if cf.exists():
                try:
                    results[key] = json.loads(cf.read_text()); reused += 1; continue
                except Exception:
                    pass
            if a.max_seconds - (time.time() - t0) < 40.0:
                print("budget exhausted at %s" % key, flush=True)
                break

            atoms = (lig_native if kind == "native"
                     else pe.transform(lig_native, deg, axis, trans))
            lp = geo / ("%s.pdb" % name)
            if not lp.exists():
                pe.write_pdb(lp, atoms)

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
                   "--add-pdb", str(lp), "--include-hetatm",
                   "--pose-mode", "keep",
                   "--source-at", "%.6f,%.6f,%.6f" % tuple(src),
                   "--dump-probes", str(raw / ("%s.bin" % key)),
                   "-o", str(runs / ("%s.json" % key))]
            t1 = time.time()
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError("wavecli failed on %s: %s"
                                   % (key, r.stderr[-400:]))
            d = json.loads((runs / ("%s.json" % key)).read_text())
            sc = d.get("scalar", d.get("scalars", {}))
            recd = {"key": key, "freq_label": flab, "freq": f, "name": name,
                    "kind": kind, "deg": deg, "trans": list(trans),
                    "rmsd": pe.rmsd(lig_native, atoms),
                    "classical": pe.classical(rec, atoms),
                    "scalars": {k: float(v) for k, v in sc.items()},
                    "spectral": [float(v) for v in d.get("spectral", [])],
                    "warnings": [w for w in r.stderr.splitlines()
                                 if "warning" in w.lower()],
                    "seconds": time.time() - t1}
            cf.write_text(json.dumps(recd))
            results[key] = recd
            done += 1
            if done % 10 == 0:
                print("  %-22s rmsd=%6.2f  %4.1fs  in_pml=%.0f"
                      % (key, recd["rmsd"], recd["seconds"],
                         recd["scalars"].get("probes_in_pml", -1)), flush=True)

    # cos to native, per frequency
    for flab, _ in LADDER:
        nat = results.get("%s_native" % flab)
        if nat is None:
            continue
        for k, r in results.items():
            if r["freq_label"] == flab:
                r["cos_v2_to_native"] = pe.cosine(r["spectral"], nat["spectral"])

    total = len(LADDER) * len(poses)
    Path(a.out).write_text(json.dumps(
        {"ladder": LADDER, "runs": results, "wave_features": WAVE_FEATURES,
         "controls": CONTROLS, "n_poses": len(poses),
         "expected_jobs": total, "cached_jobs": len(results),
         "complete": len(results) >= total}, indent=1))
    print("ran %d, reused %d, %d/%d -> %s"
          % (done, reused, len(results), total,
             "COMPLETE" if len(results) >= total else "INCOMPLETE (resume)"),
          flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
