#!/usr/bin/env python3
"""WL-POSE-001 runner. Protocol: bench/WL_POSE_001_PROTOCOL.md (frozen).

Geometry is generated here and written as perturbed ligand PDBs; wavecli is
invoked with --pose-mode keep. Python therefore owns the ground-truth
coordinates, so RMSD cannot disagree with what was simulated.

No numpy/scipy in this environment -- statistics are implemented directly
and the correlation p-values are permutation-based.
"""
import json, math, os, random, subprocess, sys, argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

RECEPTOR = ROOT / "data/pdb/apo/1HXB_apo.pdb"
LIGAND   = ROOT / "data/ligands/extracted/1HXB_ROC.pdb"
CENTER   = (18.257, -0.023, 11.416)

# Frozen engine configuration, identical to the Phase 9.7 published runs.
ENGINE = ["--dim", "3", "--nx", "112", "--ny", "112", "--nz", "112",
          "--dx", "0.85", "--steps", "1200", "--probes", "26",
          "--probe-radius", "7.0", "--probe-normalize", "--bands", "16",
          "--no-hydrogens"]

SEED = 20261228

# --------------------------------------------------------------- PDB I/O

def parse_atoms(path, hetatm=False):
    """Heavy atoms with the parser's alt-loc rule (blank or 'A').

    1HXB_ROC carries A/B alt-loc conformers -- 98 lines for 49 heavy atoms --
    so skipping this filter would double the ligand.
    """
    out = []
    for line in Path(path).read_text().splitlines():
        rec = line[:6]
        if rec.startswith("ATOM") or (hetatm and rec.startswith("HETATM")):
            if len(line) < 54:
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            el = line[76:78].strip() if len(line) >= 78 else ""
            if not el:
                el = line[12:16].strip()[:1]
            if el.upper() in ("H", "D"):
                continue
            out.append({"line": line,
                        "pos": [float(line[30:38]), float(line[38:46]),
                                float(line[46:54])],
                        "el": el.upper()})
    return out


def write_pdb(path, atoms):
    with open(path, "w") as f:
        f.write("HEADER    WL-POSE-001 perturbed pose\n")
        for a in atoms:
            l, p = a["line"], a["pos"]
            f.write("%s%8.3f%8.3f%8.3f%s\n"
                    % (l[:30], p[0], p[1], p[2], l[54:].rstrip("\n")))
        f.write("END\n")

# ----------------------------------------------------------- geometry

def centroid(atoms):
    n = float(len(atoms))
    return [sum(a["pos"][d] for a in atoms) / n for d in range(3)]


def transform(atoms, deg, axis, trans):
    """Rotate about the atoms' own centroid, then translate. Same order as
    src/molecule/pose.hpp: placement first, then perturbation."""
    c = centroid(atoms)
    th = math.radians(deg)
    n = math.sqrt(sum(v * v for v in axis)) or 1.0
    ux, uy, uz = (v / n for v in axis)
    s, co = math.sin(th), math.cos(th)
    t = 1.0 - co
    m = ((co + ux*ux*t,    ux*uy*t - uz*s, ux*uz*t + uy*s),
         (uy*ux*t + uz*s,  co + uy*uy*t,   uy*uz*t - ux*s),
         (uz*ux*t - uy*s,  uz*uy*t + ux*s, co + uz*uz*t))
    out = []
    for a in atoms:
        x, y, z = (a["pos"][d] - c[d] for d in range(3))
        p = [c[d] + m[d][0]*x + m[d][1]*y + m[d][2]*z + trans[d]
             for d in range(3)]
        out.append({"line": a["line"], "pos": p, "el": a["el"]})
    return out


def rmsd(a, b):
    assert len(a) == len(b)
    s = sum(sum((a[i]["pos"][d] - b[i]["pos"][d]) ** 2 for d in range(3))
            for i in range(len(a)))
    return math.sqrt(s / len(a))

# ------------------------------------------------- classical baselines

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98}


def classical(rec, lig):
    """Clash count, contact count and a soft 12-6 sum -- coordinates only,
    no simulation. If a wave metric merely reproduces these, it is a
    steric proxy and has bought nothing."""
    clash = contacts = 0
    lj = 0.0
    for L in lig:
        lx, ly, lz = L["pos"]
        rl = VDW.get(L["el"], 1.7)
        for R in rec:
            dx = R["pos"][0] - lx
            if dx > 8.0 or dx < -8.0:
                continue
            dy = R["pos"][1] - ly
            if dy > 8.0 or dy < -8.0:
                continue
            dz = R["pos"][2] - lz
            if dz > 8.0 or dz < -8.0:
                continue
            d2 = dx*dx + dy*dy + dz*dz
            if d2 > 64.0 or d2 <= 0.0:
                continue
            d = math.sqrt(d2)
            if d < 3.0:
                clash += 1
            if d < 4.5:
                contacts += 1
            sig = (rl + VDW.get(R["el"], 1.7)) * 0.5
            r = sig / d
            r6 = r ** 6
            lj += r6 * r6 - 2.0 * r6
    return {"clash": clash, "contacts": contacts, "lj": lj}

# ------------------------------------------------------------ wavecli

def run_wavecli(binary, out_json, lig_path=None, threads=None):
    cx, cy, cz = CENTER
    args = [str(binary)] + ENGINE + [
        "--pdb", str(RECEPTOR),
        "--grid-center", "%.3f,%.3f,%.3f" % CENTER,
        "--region", "%.3f,%.3f,%.3f,7.0" % CENTER,
        "-o", str(out_json)]
    if lig_path is not None:
        args += ["--add-pdb", str(lig_path), "--include-hetatm",
                 "--pose-mode", "keep"]
    env = dict(os.environ)
    if threads is not None:
        env["OMP_NUM_THREADS"] = str(threads)
    r = subprocess.run(args, capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise RuntimeError("wavecli failed (%d): %s" % (r.returncode, r.stderr[-500:]))
    d = json.loads(Path(out_json).read_text())
    warn = [w for w in r.stderr.splitlines() if "warning" in w.lower()]
    return d, warn


def scalars(d):
    s = d.get("scalar", d.get("scalars", {}))
    return {k: float(v) for k, v in s.items()}


def spectral(d):
    return [float(v) for v in d.get("spectral", [])]


def cosine(a, b):
    if not a or not b or len(a) != len(b):
        return float("nan")
    num = sum(x*y for x, y in zip(a, b))
    da = math.sqrt(sum(x*x for x in a))
    db = math.sqrt(sum(y*y for y in b))
    return num / (da*db) if da > 0 and db > 0 else float("nan")

# --------------------------------------------------------------- main

def pose_set():
    """The frozen pose list. Returns (name, kind, deg, axis, trans)."""
    poses = [("native", "native", 0.0, (0, 0, 1), (0.0, 0.0, 0.0))]
    axes = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}
    for an, av in axes.items():
        for th in (10, 20, 30, 45, 60, 90, 120, 150, 180):
            poses.append(("rot_%s_%03d" % (an, th), "rotation",
                          float(th), av, (0.0, 0.0, 0.0)))
    for an, av in axes.items():
        for d in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0):
            for sgn in (+1, -1):
                t = [0.0, 0.0, 0.0]
                t[0 if an == "x" else 1 if an == "y" else 2] = sgn * d
                poses.append(("tr_%s%s%04.1f" % (an, "+" if sgn > 0 else "-", d),
                              "translation", 0.0, (0, 0, 1), tuple(t)))
    rng = random.Random(SEED)
    for i in range(30):
        ax = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        th = rng.uniform(0, 180)
        mag = rng.uniform(0, 6)
        v = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        nv = math.sqrt(sum(c*c for c in v)) or 1.0
        poses.append(("rand_%02d" % i, "random", th, ax,
                      tuple(mag * c / nv for c in v)))
    return poses


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(Path.home() / "wlbuild/bin/wavecli"))
    ap.add_argument("--work", default=str(Path.home() / "wlpose"))
    ap.add_argument("--out", default=str(Path.home() / "wlpose/wl_pose_001.json"))
    a = ap.parse_args()

    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    poses_dir = work / "poses"; poses_dir.mkdir(exist_ok=True)

    rec = parse_atoms(RECEPTOR)
    lig_native = parse_atoms(LIGAND, hetatm=True)
    print("receptor heavy atoms: %d" % len(rec), flush=True)
    print("ligand   heavy atoms: %d  (alt-loc filtered)" % len(lig_native),
          flush=True)

    print("apo reference run ...", flush=True)
    apo, _ = run_wavecli(a.binary, work / "apo.json")
    apo_s = scalars(apo)

    poses = pose_set()
    print("%d poses + 3 replicates" % len(poses), flush=True)

    records = []
    native_spec = None
    for i, (name, kind, deg, axis, trans) in enumerate(poses):
        atoms = (lig_native if kind == "native"
                 else transform(lig_native, deg, axis, trans))
        p = poses_dir / ("%s.pdb" % name)
        write_pdb(p, atoms)
        oj = work / ("fp_%s.json" % name)
        d, warn = run_wavecli(a.binary, oj, lig_path=p)
        s = scalars(d)
        sp = spectral(d)
        if kind == "native":
            native_spec = sp
        cl = classical(rec, atoms)
        rec_out = {"name": name, "kind": kind, "deg": deg,
                   "axis": list(axis), "trans": list(trans),
                   "rmsd": rmsd(lig_native, atoms),
                   "scalars": s, "classical": cl,
                   "pose_mode": d.get("meta", {}).get("pose_mode"),
                   "pose_shift_A": float(d.get("meta", {}).get("pose_shift_A", 0)),
                   "warnings": warn, "_spec": sp}
        records.append(rec_out)
        print("  [%3d/%3d] %-14s rmsd=%6.2f  clash=%4d contacts=%5d"
              % (i+1, len(poses), name, rec_out["rmsd"], cl["clash"],
                 cl["contacts"]), flush=True)

    for r in records:
        r["cos_v2_to_native"] = cosine(r.pop("_spec"), native_spec)

    print("replicates (noise floor) ...", flush=True)
    reps = []
    for t in (1, 4, 12):
        d, _ = run_wavecli(a.binary, work / ("rep_%d.json" % t),
                           lig_path=poses_dir / "native.pdb", threads=t)
        reps.append({"threads": t, "scalars": scalars(d),
                     "spectral": spectral(d)})

    Path(a.out).write_text(json.dumps(
        {"apo": apo_s, "records": records, "replicates": reps,
         "n_receptor": len(rec), "n_ligand": len(lig_native)}, indent=1))
    print("wrote %s" % a.out, flush=True)


if __name__ == "__main__":
    main()
