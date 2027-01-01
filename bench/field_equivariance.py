#!/usr/bin/env python3
"""WL-INV-002 addendum: direct field-equivariance test.

The original H-INV-4 inferred equivariance from aggregated scalars
(total_energy, focus_score). That is weak: two different fields can produce
nearly identical global scalars. This tests the field itself.

For an exact cubic-lattice symmetry R (90/180 degrees about a Cartesian axis
through a grid NODE), the discrete problem is unchanged by relabelling, so

    eps_R = || u_R - P_R u ||_2 / max(|| u ||_2, eps)

should be at the numerical floor, where P_R is the exact index permutation.
Anything larger is a coordinate-mapping or splatting defect.
"""
import json, math, struct, subprocess, sys, argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "data/pdb/apo/1HXB_apo.pdb"
LIGAND = ROOT / "data/ligands/extracted/1HXB_ROC.pdb"
CENTER = (18.257, -0.023, 11.416)
SRC_RAW = (16.0, 8.0, 16.0)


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
        f.write("HEADER    equivariance test\n")
        for a in atoms:
            l, p = a["line"], a["pos"]
            f.write("%s%8.3f%8.3f%8.3f%s\n" % (l[:30], p[0], p[1], p[2],
                                               l[54:].rstrip("\n")))
        f.write("END\n")


def rot90_z(v):
    """(x, y, z) -> (-y, x, z) about the origin. Exact, no trig."""
    return [-v[1], v[0], v[2]]


def rot180_z(v):
    return [-v[0], -v[1], v[2]]


def rot90_x(v):
    return [v[0], -v[2], v[1]]


ROTS = {"z090": rot90_z, "z180": rot180_z, "x090": rot90_x}


def rotate_atoms(atoms, fn, pivot):
    out = []
    for a in atoms:
        r = [a["pos"][d] - pivot[d] for d in range(3)]
        q = fn(r)
        out.append({"line": a["line"],
                    "pos": [pivot[d] + q[d] for d in range(3)]})
    return out


def read_field(path):
    with open(path, "rb") as f:
        magic = f.read(8)
        assert magic == b"WLFIELD1", magic
        rb, dd = struct.unpack("<II", f.read(8))
        shape = struct.unpack("<3I", f.read(12))
        origin = struct.unpack("<3d", f.read(24))
        (h,) = struct.unpack("<d", f.read(8))
        n = shape[0] * shape[1] * shape[2]
        fmt = "f" if rb == 4 else "d"
        data = struct.unpack("<%d%s" % (n, fmt), f.read(n * rb))
    return {"shape": shape, "origin": origin, "h": h, "data": data}


def idx(shape, i, j, k):
    # Field layout: must match wavelab's Field<Real,3> index order.
    return (i * shape[1] + j) * shape[2] + k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=str(Path.home() / "wlbuild/bin/wavecli"))
    ap.add_argument("--work", default=str(Path.home() / "wleqv"))
    ap.add_argument("--n", type=int, default=112)
    ap.add_argument("--dx", type=float, default=0.85)
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--pml", type=int, default=20)
    ap.add_argument("--freq", type=float, default=2.0)
    ap.add_argument("--cell-centred", action="store_true",
                    help="resolve source and probes on the medium's lattice")
    ap.add_argument("--node", action="store_true",
                    help="use --grid-center-node (symmetric domain)")
    ap.add_argument("--margin", type=int, default=0,
                    help="extra cells excluded beyond the PML")
    a = ap.parse_args()

    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    rec0 = parse_atoms(RECEPTOR)
    lig0 = parse_atoms(LIGAND, hetatm=True)
    # On the medium's cell-centre lattice the representable offsets from the
    # grid centre are HALF-integer multiples of dx, (p+0.5)*dx. Snapping the
    # source to an integer number of cells (the node convention) puts it at a
    # position that an exact 90-degree rotation cannot map onto another
    # sample point, so the rotated configuration is not the rotation of the
    # original no matter how exact the geometry is.
    if a.cell_centred:
        off = [(round(v / a.dx - 0.5) + 0.5) * a.dx for v in SRC_RAW]
    else:
        off = [round(v / a.dx) * a.dx for v in SRC_RAW]

    def run(tag, fn):
        rp = work / ("rec_%s.pdb" % tag)
        lp = work / ("lig_%s.pdb" % tag)
        if fn is None:
            write_pdb(rp, rec0); write_pdb(lp, lig0)
            src = [CENTER[d] + off[d] for d in range(3)]
        else:
            write_pdb(rp, rotate_atoms(rec0, fn, CENTER))
            write_pdb(lp, rotate_atoms(lig0, fn, CENTER))
            q = fn(off)
            src = [CENTER[d] + q[d] for d in range(3)]
        fld = work / ("u_%s.bin" % tag)
        if not fld.exists():
            cmd = [a.binary, "--dim", "3",
                   "--nx", str(a.n), "--ny", str(a.n), "--nz", str(a.n),
                   "--dx", "%.6f" % a.dx, "--steps", str(a.steps),
                   "--pml-cells", str(a.pml), "--freq", "%.6f" % a.freq,
                   "--probes", "26", "--probe-radius", "7.0",
                   "--probe-normalize", "--bands", "16", "--no-hydrogens",
                   "--pdb", str(rp),
                   "--grid-center", "%.6f,%.6f,%.6f" % tuple(CENTER),
                   "--region", "%.6f,%.6f,%.6f,7.0" % tuple(CENTER),
                   "--add-pdb", str(lp), "--include-hetatm",
                   "--pose-mode", "keep",
                   "--source-at", "%.6f,%.6f,%.6f" % tuple(src),
                   "--dump-field", str(fld)] + (
                      (["--grid-center-node"] if a.node else [])
                      + (["--cell-centred"] if a.cell_centred else [])) + [
                   "-o", str(work / ("fp_%s.json" % tag))]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError("wavecli failed: %s" % r.stderr[-400:])
        return read_field(fld)

    base = run("base", None)
    shape = base["shape"]
    c = [a.n // 2] * 3          # grid-centre node index (both conventions)
    lo = a.pml + a.margin
    hi = a.n - 1 - a.pml - a.margin

    print("field %s  dx=%.3f  steps=%d  pml=%d  freq=%.4f"
          % (shape, a.dx, a.steps, a.pml, a.freq))
    print("centre node index %s, comparing interior [%d, %d]" % (c, lo, hi))
    print()
    print("  R       eps_R          ||u||_2        max|u_R - P_R u|   compared cells")

    # The medium -- and therefore the physical lattice the wave lives on -- is
    # sampled at CELL CENTRES, origin + (i+0.5)*dx. Offsets from the grid
    # centre are half-integers, so a 90-degree rotation maps index
    # i -> (n-1) - j. The node-centred map (i -> n - j) that probes and
    # sources assume is off by exactly one cell; using it here compares the
    # rotated field against a copy shifted a whole cell, which manufactures a
    # ~1e-2 "asymmetry" that is not there.
    M = a.n - 1
    perms = {
        "z090": lambda i, j, k: (M - j, i, k),
        "z180": lambda i, j, k: (M - i, M - j, k),
        "x090": lambda i, j, k: (i, M - k, j),
    }
    _ = c

    for tag, fn in ROTS.items():
        rot = run(tag, fn)
        ub, ur = base["data"], rot["data"]
        perm = perms[tag]
        num = 0.0
        den = 0.0
        worst = 0.0
        cnt = 0
        skipped = 0
        for i in range(lo, hi + 1):
            for j in range(lo, hi + 1):
                pi, pj, pk0 = perm(i, j, lo)
                if not (0 <= pi < shape[0] and 0 <= pj < shape[1]):
                    skipped += (hi - lo + 1)
                    continue
                for k in range(lo, hi + 1):
                    pi, pj, pk = perm(i, j, k)
                    if not (0 <= pk < shape[2]):
                        skipped += 1
                        continue
                    # u_R at the rotated index must equal u at the original.
                    vr = ur[idx(shape, pi, pj, pk)]
                    vb = ub[idx(shape, i, j, k)]
                    d = vr - vb
                    num += d * d
                    den += vb * vb
                    if abs(d) > worst:
                        worst = abs(d)
                    cnt += 1
        eps = math.sqrt(num) / max(math.sqrt(den), 1e-30)
        print("  %-6s  %.6e   %.6e   %.6e      %d (skipped %d)"
              % (tag, eps, math.sqrt(den), worst, cnt, skipped))
    return 0


if __name__ == "__main__":
    sys.exit(main())
