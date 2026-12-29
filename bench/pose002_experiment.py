#!/usr/bin/env python3
"""WL-POSE-002 runner. Protocol: bench/WL_POSE_002_PROTOCOL.md (frozen).

Re-runs WL-POSE-001's rotation arm with every correction WL-INV-002 found
to be necessary: co-rotated probes, multilinear sampling, source and probes
on the medium's cell-centred lattice, the source co-rotated and snapped to
half-integer cell offsets, and a band window that follows the source
frequency instead of a hardcoded [0.1, 10].

Resumable: every run is cached on disk.
"""
import json, math, os, subprocess, sys, time, argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "data/pdb/apo/1HXB_apo.pdb"
LIGAND = ROOT / "data/ligands/extracted/1HXB_ROC.pdb"
CENTER = (18.257, -0.023, 11.416)

N, DX, PML, STEPS = 112, 0.85, 20, 1200
SRC_RAW = (16.0, 8.0, 16.0)

# (label, frequency). c_min = 0.350091 measured for this system.
C_MIN = 0.350091
LADDER = [("legacy", 2.0)] + [
    ("N%02d" % n, C_MIN / (n * DX)) for n in (2, 4, 6, 8, 10, 20)]
ANGLES = (15, 45, 90, 180)
AXIS = (0.0, 0.0, 1.0)


def parse_atoms(path, hetatm=False):
    out = []
    for line in Path(path).read_text().splitlines():
        rec = line[:6]
        if rec.startswith("ATOM") or (hetatm and rec.startswith("HETATM")):
            if len(line) < 54 or line[16] not in (" ", "A"):
                continue
            el = line[76:78].strip() if len(line) >= 78 else line[12:16].strip()[:1]
            if el.upper() in ("H", "D"):
                continue
            out.append({"line": line, "pos": [float(line[30:38]),
                                              float(line[38:46]),
                                              float(line[46:54])]})
    return out


def write_pdb(path, atoms):
    with open(path, "w") as f:
        f.write("HEADER    WL-POSE-002\n")
        for a in atoms:
            l, p = a["line"], a["pos"]
            f.write("%s%8.3f%8.3f%8.3f%s\n" % (l[:30], p[0], p[1], p[2],
                                               l[54:].rstrip("\n")))
        f.write("END\n")


def rot_matrix(deg, axis):
    th = math.radians(deg)
    n = math.sqrt(sum(v * v for v in axis)) or 1.0
    ux, uy, uz = (v / n for v in axis)
    s, c = math.sin(th), math.cos(th)
    t = 1.0 - c
    return ((c + ux*ux*t,   ux*uy*t - uz*s, ux*uz*t + uy*s),
            (uy*ux*t + uz*s, c + uy*uy*t,   uy*uz*t - ux*s),
            (uz*ux*t - uy*s, uz*uy*t + ux*s, c + uz*uz*t))


def apply_rot(v, m):
    return [sum(m[d][j] * v[j] for j in range(3)) for d in range(3)]


def centroid(atoms):
    n = float(len(atoms))
    return [sum(a["pos"][d] for a in atoms) / n for d in range(3)]


def rotate_about(atoms, m, pivot):
    out = []
    for a in atoms:
        r = [a["pos"][d] - pivot[d] for d in range(3)]
        q = apply_rot(r, m)
        out.append({"line": a["line"],
                    "pos": [pivot[d] + q[d] for d in range(3)]})
    return out


def half_int_offset(dx):
    """Offsets representable on the medium's cell-centred lattice."""
    return [(round(v / dx - 0.5) + 0.5) * dx for v in SRC_RAW]


def cosine(a, b):
    if not a or not b or len(a) != len(b):
        return float("nan")
    na = math.sqrt(sum(x * x for x in a))
    nb = math.sqrt(sum(y * y for y in b))
    if na <= 0 or nb <= 0:
        return float("nan")
    return sum(x * y for x, y in zip(a, b)) / (na * nb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(Path.home() / "wlbuild/bin/wavecli"))
    ap.add_argument("--work", default=str(Path.home() / "wlpose2"))
    ap.add_argument("--out", default=str(Path.home() / "wlpose2/wl_pose_002.json"))
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    a = ap.parse_args()

    t0 = time.time()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    geo = work / "geo"; geo.mkdir(exist_ok=True)
    cache = work / "cache"; cache.mkdir(exist_ok=True)
    runs = work / "runs"; runs.mkdir(exist_ok=True)
    raw = work / "raw"; raw.mkdir(exist_ok=True)

    rec0 = parse_atoms(RECEPTOR)
    lig0 = parse_atoms(LIGAND, hetatm=True)
    off = half_int_offset(DX)
    lig_centroid = centroid(lig0)

    jobs = []
    for flab, f in LADDER:
        jobs.append(("%s_ref" % flab, flab, f, "ref", 0.0))
        for th in ANGLES:
            jobs.append(("%s_sig_%03d" % (flab, th), flab, f, "signal", float(th)))
            jobs.append(("%s_art_%03d" % (flab, th), flab, f, "artifact", float(th)))

    results = {}
    done = reused = 0
    for (key, flab, f, kind, deg) in jobs:
        cf = cache / ("%s.json" % key)
        if cf.exists():
            try:
                results[key] = json.loads(cf.read_text()); reused += 1; continue
            except Exception:
                pass
        if a.max_seconds - (time.time() - t0) < 40.0:
            print("budget exhausted at %s" % key, flush=True); break

        m = rot_matrix(deg, AXIS)
        if kind == "artifact":
            # Whole configuration rotated about the pocket centre: receptor,
            # ligand, source and probes. Physically identical to the
            # reference, so any change is measurement artifact.
            rr = rotate_about(rec0, m, CENTER)
            ll = rotate_about(lig0, m, CENTER)
            src = [CENTER[d] + apply_rot(off, m)[d] for d in range(3)]
            probe_rot = deg
        elif kind == "signal":
            # Only the ligand moves, about its own centroid: a real change of
            # relative pose. Receptor, source and probes stay put.
            rr = rec0
            ll = rotate_about(lig0, m, lig_centroid)
            src = [CENTER[d] + off[d] for d in range(3)]
            probe_rot = 0.0
        else:
            rr, ll = rec0, lig0
            src = [CENTER[d] + off[d] for d in range(3)]
            probe_rot = 0.0

        gtag = "%s_%03d" % (kind, int(round(deg)))
        rp = geo / ("rec_%s.pdb" % gtag)
        lp = geo / ("lig_%s.pdb" % gtag)
        if not rp.exists(): write_pdb(rp, rr)
        if not lp.exists(): write_pdb(lp, ll)

        cmd = [a.binary, "--dim", "3", "--nx", str(N), "--ny", str(N),
               "--nz", str(N), "--dx", "%.6f" % DX, "--steps", str(STEPS),
               "--pml-cells", str(PML), "--freq", "%.8f" % f,
               "--band-range", "%.8f,%.8f" % (f / 4.0, f * 4.0),
               "--probes", "26", "--probe-radius", "7.0",
               "--probe-normalize", "--bands", "16", "--no-hydrogens",
               "--cell-centred", "--probe-interp",
               "--pdb", str(rp),
               "--grid-center", "%.6f,%.6f,%.6f" % CENTER,
               "--region", "%.6f,%.6f,%.6f,7.0" % CENTER,
               "--add-pdb", str(lp), "--include-hetatm", "--pose-mode", "keep",
               "--source-at", "%.6f,%.6f,%.6f" % tuple(src),
               "--dump-probes", str(raw / ("%s.bin" % key)),
               "-o", str(runs / ("%s.json" % key))]
        if probe_rot != 0.0:
            cmd += ["--probe-rotate", "%.6f,%.6f,%.6f,%.6f"
                    % (probe_rot, AXIS[0], AXIS[1], AXIS[2])]

        t1 = time.time()
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError("wavecli failed on %s: %s" % (key, r.stderr[-400:]))
        d = json.loads((runs / ("%s.json" % key)).read_text())
        sc = d.get("scalar", d.get("scalars", {}))
        rec = {"key": key, "freq_label": flab, "freq": f, "kind": kind,
               "deg": deg,
               "scalars": {k: float(v) for k, v in sc.items()},
               "spectral": [float(v) for v in d.get("spectral", [])],
               "meta": d.get("meta", {}),
               "warnings": [w for w in r.stderr.splitlines()
                            if "warning" in w.lower()],
               "seconds": time.time() - t1}
        cf.write_text(json.dumps(rec))
        results[key] = rec
        done += 1
        print("  %-18s f=%.5f %-8s th=%3d  %5.1fs  in_pml=%.0f silent=%.0f"
              % (key, f, kind, int(deg), rec["seconds"],
                 rec["scalars"].get("probes_in_pml", -1),
                 rec["scalars"].get("probes_silent", -1)), flush=True)

    # ---- derived: signal / artifact per (frequency, angle)
    rows = []
    for flab, f in LADDER:
        ref = results.get("%s_ref" % flab)
        if ref is None:
            continue
        for th in ANGLES:
            sg = results.get("%s_sig_%03d" % (flab, th))
            ar = results.get("%s_art_%03d" % (flab, th))
            if sg is None or ar is None:
                continue
            cs = cosine(sg["spectral"], ref["spectral"])
            ca = cosine(ar["spectral"], ref["spectral"])
            s1 = float("nan") if cs != cs else 1.0 - cs
            a1 = float("nan") if ca != ca else 1.0 - ca
            rows.append({"freq_label": flab, "freq": f, "deg": th,
                         "signal": s1, "artifact": a1,
                         "sar": (s1 / a1) if (a1 and a1 == a1 and a1 > 0)
                                else float("nan")})

    Path(a.out).write_text(json.dumps(
        {"ladder": LADDER, "angles": list(ANGLES), "runs": results,
         "rows": rows, "c_min": C_MIN,
         "expected_jobs": len(jobs), "cached_jobs": len(results),
         "complete": len(results) >= len(jobs)}, indent=1))
    print("ran %d, reused %d, %d/%d -> %s"
          % (done, reused, len(results), len(jobs),
             "COMPLETE" if len(results) >= len(jobs) else "INCOMPLETE (resume)"),
          flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
