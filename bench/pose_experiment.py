#!/usr/bin/env python3
"""WL-POSE-001 runner. Protocol: bench/WL_POSE_001_PROTOCOL.md (frozen).

Geometry is generated here and written as perturbed ligand PDBs; wavecli is
invoked with --pose-mode keep. Python therefore owns the ground-truth
coordinates, so RMSD cannot disagree with what was simulated.

No numpy/scipy in this environment -- statistics are implemented directly
and the correlation p-values are permutation-based.
"""
import json, math, os, random, subprocess, sys, time, argparse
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


def rotate_about(atoms, deg, axis, pivot):
    """Rotate about an explicit point (the pocket centre), not the
    atoms' own centroid. Used by the joint-rotation control, which must
    move receptor and ligand through the SAME transform."""
    th = math.radians(deg)
    n = math.sqrt(sum(v * v for v in axis)) or 1.0
    ux, uy, uz = (v / n for v in axis)
    s, co = math.sin(th), math.cos(th)
    tt = 1.0 - co
    m = ((co + ux*ux*tt,   ux*uy*tt - uz*s, ux*uz*tt + uy*s),
         (uy*ux*tt + uz*s, co + uy*uy*tt,   uy*uz*tt - ux*s),
         (uz*ux*tt - uy*s, uz*uy*tt + ux*s, co + uz*uz*tt))
    out = []
    for a in atoms:
        x, y, z = (a["pos"][d] - pivot[d] for d in range(3))
        out.append({"line": a["line"], "el": a["el"],
                    "pos": [pivot[d] + m[d][0]*x + m[d][1]*y + m[d][2]*z
                            for d in range(3)]})
    return out


def shift(atoms, v):
    return [{"line": a["line"], "el": a["el"],
             "pos": [a["pos"][d] + v[d] for d in range(3)]} for a in atoms]


def rmsd(a, b):
    assert len(a) == len(b)
    s = sum(sum((a[i]["pos"][d] - b[i]["pos"][d]) ** 2 for d in range(3))
            for i in range(len(a)))
    return math.sqrt(s / len(a))

# ------------------------------------------------- classical baselines

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98}


# Crude per-element partial charges for the electrostatic baseline. These
# are NOT the parser's pseudo-charges and are not force-field values; the
# metric is labelled coulomb_crude to keep that honest.
CHG = {"C": 0.10, "N": -0.40, "O": -0.50, "S": -0.20, "P": 0.50,
       "F": -0.25, "CL": -0.15, "BR": -0.12, "I": -0.10}


def classical(rec, lig):
    """Coordinate-only descriptors -- no simulation. If a wave metric
    merely reproduces these, it is a steric proxy and has bought nothing.

    clash/contacts/lj were in the original protocol; min_dist, shape_comp
    and coulomb_crude were added by amendment 1."""
    clash = contacts = 0
    lj = 0.0
    min_dist = 1e9
    shell_good = 0      # 3.3-5.0 A: favourable packing
    shell_close = 0     # < 3.3 A: interpenetration
    coul = 0.0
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
            if d < min_dist:
                min_dist = d
            if d < 3.0:
                clash += 1
            if d < 4.5:
                contacts += 1
            if d < 3.3:
                shell_close += 1
            elif d <= 5.0:
                shell_good += 1
            sig = (rl + VDW.get(R["el"], 1.7)) * 0.5
            r = sig / d
            r6 = r ** 6
            lj += r6 * r6 - 2.0 * r6
            # Distance-dependent dielectric, the usual cheap screening.
            coul += CHG.get(L["el"], 0.0) * CHG.get(R["el"], 0.0) / (d * d)
    return {"clash": clash, "contacts": contacts, "lj": lj,
            "min_dist": (min_dist if min_dist < 1e8 else float("nan")),
            "shape_comp": shell_good / float(shell_close + 1),
            "coulomb_crude": coul}

# ------------------------------------------------------------ wavecli

def run_wavecli(binary, out_json, lig_path=None, threads=None,
                receptor=None, center=None):
    rec = str(receptor) if receptor is not None else str(RECEPTOR)
    ctr = tuple(center) if center is not None else CENTER
    args = [str(binary)] + ENGINE + [
        "--pdb", rec,
        "--grid-center", "%.3f,%.3f,%.3f" % ctr,
        "--region", "%.3f,%.3f,%.3f,7.0" % ctr,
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
        for th in (5, 10, 15, 20, 30, 45, 60, 90, 120, 150, 180):
            poses.append(("rot_%s_%03d" % (an, th), "rotation",
                          float(th), av, (0.0, 0.0, 0.0)))
    for an, av in axes.items():
        for d in (0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0):
            for sgn in (+1, -1):
                t = [0.0, 0.0, 0.0]
                t[0 if an == "x" else 1 if an == "y" else 2] = sgn * d
                poses.append(("tr_%s%s%04.1f" % (an, "+" if sgn > 0 else "-", d),
                              "translation", 0.0, (0, 0, 1), tuple(t)))
    # Combined rotation+translation at fixed magnitudes (amendment 1),
    # kept separate from the seeded random set.
    for th in (15, 45, 90):
        for d in (0.5, 1.0, 2.0, 4.0):
            poses.append(("comb_%03d_%04.1f" % (th, d), "combined",
                          float(th), (1, 1, 1), (d / math.sqrt(3.0),) * 3))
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
    ap.add_argument("--max-seconds", type=float, default=480.0,
                    help="stop cleanly before the harness timeout; rerun to resume")
    a = ap.parse_args()

    t_start = time.time()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    poses_dir = work / "poses"; poses_dir.mkdir(exist_ok=True)
    cache = work / "cache"; cache.mkdir(exist_ok=True)

    rec = parse_atoms(RECEPTOR)
    lig_native = parse_atoms(LIGAND, hetatm=True)

    def budget_left():
        return a.max_seconds - (time.time() - t_start)

    def cached(key, fn):
        """Run fn() once and keep it. Lets the sweep resume after the WSL
        teardown that killed the first attempt."""
        f = cache / ("%s.json" % key)
        if f.exists():
            try:
                return json.loads(f.read_text()), True
            except Exception:
                pass
        if budget_left() < 25.0:
            return None, False
        val = fn()
        f.write_text(json.dumps(val))
        return val, False

    jobs_done = jobs_cached = 0

    # ---------------------------------------------------------- apo
    def _apo():
        d, _ = run_wavecli(a.binary, work / "apo.json")
        return {"scalars": scalars(d)}
    apo, hit = cached("apo", _apo)
    if apo is None:
        print("out of budget before apo", flush=True); return 1
    jobs_cached += hit

    # -------------------------------------------------------- poses
    poses = pose_set()

    def make_pose_job(name, kind, deg, axis, trans):
        def _run():
            atoms = (lig_native if kind == "native"
                     else transform(lig_native, deg, axis, trans))
            pp = poses_dir / ("%s.pdb" % name)
            write_pdb(pp, atoms)
            d, warn = run_wavecli(a.binary, work / ("fp_%s.json" % name),
                                  lig_path=pp)
            return {"name": name, "kind": kind, "deg": deg,
                    "axis": list(axis), "trans": list(trans),
                    "rmsd": rmsd(lig_native, atoms),
                    "scalars": scalars(d), "spectral": spectral(d),
                    "classical": classical(rec, atoms),
                    "pose_mode": d.get("meta", {}).get("pose_mode"),
                    "pose_shift_A": float(d.get("meta", {}).get("pose_shift_A", 0)),
                    "warnings": warn}
        return _run

    records = []
    for (name, kind, deg, axis, trans) in poses:
        r, hit = cached("pose_%s" % name, make_pose_job(name, kind, deg, axis, trans))
        if r is None:
            break
        records.append(r)
        jobs_cached += hit
        if not hit:
            jobs_done += 1
            print("  ran %-16s rmsd=%6.2f clash=%4d" %
                  (name, r["rmsd"], r["classical"]["clash"]), flush=True)

    # --------------------------------------- replicates: thread floor
    reps = []
    for th in (1, 4, 12):
        def _rep(th=th):
            pp = poses_dir / "native.pdb"
            if not pp.exists():
                write_pdb(pp, lig_native)
            d, _ = run_wavecli(a.binary, work / ("rep_%d.json" % th),
                               lig_path=pp, threads=th)
            return {"threads": th, "scalars": scalars(d), "spectral": spectral(d)}
        r, hit = cached("rep_%d" % th, _rep)
        if r is not None:
            reps.append(r); jobs_cached += hit; jobs_done += (0 if hit else 1)

    # ------------------------------- invariance / anisotropy controls
    # Joint TRANSLATION: receptor, ligand, grid centre and region all move
    # by the same vector -- a genuine invariance test. Lattice-aligned
    # shifts (multiples of dx=0.85) are separated from sub-cell shifts,
    # because only the latter changes how atoms land between grid points.
    inv = []
    for tag, v in (("alignd_0.85", (0.85, 0.0, 0.0)),
                   ("alignd_1.70", (1.70, 0.0, 0.0)),
                   ("subcell_0.40", (0.40, 0.0, 0.0)),
                   ("subcell_1.00", (1.00, 0.0, 0.0)),
                   ("diag_0.85", (0.85, 0.85, 0.85))):
        def _ji(tag=tag, v=v):
            r2 = shift(rec, v); l2 = shift(lig_native, v)
            rp = poses_dir / ("rec_jt_%s.pdb" % tag)
            lp = poses_dir / ("lig_jt_%s.pdb" % tag)
            write_pdb(rp, r2); write_pdb(lp, l2)
            c2 = tuple(CENTER[d] + v[d] for d in range(3))
            d, warn = run_wavecli(a.binary, work / ("fp_jt_%s.json" % tag),
                                  lig_path=lp, receptor=rp, center=c2)
            return {"tag": tag, "kind": "joint_translation", "vec": list(v),
                    "scalars": scalars(d), "spectral": spectral(d),
                    "warnings": warn}
        r, hit = cached("jt_%s" % tag, _ji)
        if r is not None:
            inv.append(r); jobs_cached += hit; jobs_done += (0 if hit else 1)

    # Joint ROTATION: receptor and ligand rotated together about the pocket
    # centre, grid and probe array left alone. NOT an invariance test --
    # the Cartesian mesh and the golden-angle probe layout do not rotate
    # with the molecule. This measures discretization anisotropy, and it
    # bounds the artifact floor for the rotation experiment.
    for th in (15, 45, 90, 180):
        for an, av in (("z", (0, 0, 1)), ("x", (1, 0, 0))):
            def _jr(th=th, an=an, av=av):
                r2 = rotate_about(rec, th, av, CENTER)
                l2 = rotate_about(lig_native, th, av, CENTER)
                rp = poses_dir / ("rec_jr_%s%03d.pdb" % (an, th))
                lp = poses_dir / ("lig_jr_%s%03d.pdb" % (an, th))
                write_pdb(rp, r2); write_pdb(lp, l2)
                d, warn = run_wavecli(a.binary,
                                      work / ("fp_jr_%s%03d.json" % (an, th)),
                                      lig_path=lp, receptor=rp)
                return {"tag": "%s%03d" % (an, th), "kind": "joint_rotation",
                        "deg": th, "axis": an, "scalars": scalars(d),
                        "spectral": spectral(d), "warnings": warn}
            r, hit = cached("jr_%s%03d" % (an, th), _jr)
            if r is not None:
                inv.append(r); jobs_cached += hit; jobs_done += (0 if hit else 1)

    # ------------------------------------------------- cos to native
    nat = [r for r in records if r["kind"] == "native"]
    if nat:
        ns = nat[0]["spectral"]
        for r in records:
            r["cos_v2_to_native"] = cosine(r["spectral"], ns)
        for r in inv:
            r["cos_v2_to_native"] = cosine(r["spectral"], ns)

    total_expected = 1 + len(poses) + 3 + 5 + 8
    have = len(list(cache.glob("*.json")))
    complete = have >= total_expected
    Path(a.out).write_text(json.dumps(
        {"apo": apo["scalars"], "records": records, "replicates": reps,
         "invariance": inv, "n_receptor": len(rec), "n_ligand": len(lig_native),
         "complete": complete, "cached_jobs": have,
         "expected_jobs": total_expected}, indent=1))
    print("ran %d, reused %d, cache %d/%d -> %s"
          % (jobs_done, jobs_cached, have, total_expected,
             "COMPLETE" if complete else "INCOMPLETE (rerun to resume)"),
          flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
