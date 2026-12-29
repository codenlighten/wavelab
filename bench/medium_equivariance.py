#!/usr/bin/env python3
"""WL-INV-002 addendum: is the SPLATTED MEDIUM rotation-equivariant?

Isolates medium construction from wave propagation. If c(x) itself is not
equivariant under an exact lattice symmetry, nothing downstream can be.

Set LIGONLY=1 to splat only the 49-atom ligand -- compact and entirely
interior -- which separates a per-atom splat defect from boundary clipping
of the receptor.

Result: the medium IS exactly equivariant (eps_R ~ 2e-8, one float ulp). An
earlier version of this script reported ~3e-2 because it used the
node-centred index permutation i -> n - j; the medium is sampled at cell
centres, where the correct map is i -> (n-1) - j. The one-cell error in the
test manufactured the asymmetry it appeared to find.
"""
import sys, math, struct, subprocess
sys.path.insert(0, "bench")
from field_equivariance import (parse_atoms, write_pdb, rotate_atoms, ROTS,
                                read_field, idx, RECEPTOR, LIGAND, CENTER)
from pathlib import Path

W = Path.home() / "wlmed"; W.mkdir(exist_ok=True)
BIN = str(Path.home() / "wlbuild/bin/wavecli")
N, DX, PML = 112, 0.85, 20
rec0 = parse_atoms(RECEPTOR); lig0 = parse_atoms(LIGAND, hetatm=True)

def run(tag, fn):
    rp, lp = W / ("rec_%s.pdb" % tag), W / ("lig_%s.pdb" % tag)
    import os
    only_lig = os.environ.get("LIGONLY") == "1"
    main_atoms = lig0 if only_lig else rec0
    if fn is None:
        write_pdb(rp, main_atoms); write_pdb(lp, lig0)
    else:
        write_pdb(rp, rotate_atoms(main_atoms, fn, CENTER))
        write_pdb(lp, rotate_atoms(lig0, fn, CENTER))
    out = W / ("c_%s.bin" % tag)
    cmd = [BIN, "--dim", "3", "--nx", str(N), "--ny", str(N), "--nz", str(N),
           "--dx", "%.6f" % DX, "--steps", "1", "--pml-cells", str(PML),
           "--probes", "26", "--probe-radius", "7.0", "--probe-normalize",
           "--bands", "16", "--no-hydrogens", "--pdb", str(rp),
           ] + (["--include-hetatm"] if only_lig else []) + [
           "--grid-center", "%.6f,%.6f,%.6f" % tuple(CENTER),
           "--region", "%.6f,%.6f,%.6f,7.0" % tuple(CENTER),
           ] + ([] if only_lig else
           ["--add-pdb", str(lp), "--include-hetatm", "--pose-mode", "keep"]) + [
           "--dump-medium", str(out), "-o", str(W / ("fp_%s.json" % tag))]
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-400:]
    return read_field(out)

base = run("base", None)
shape = base["shape"]; c = [N // 2] * 3
lo, hi = PML + 2, N - 1 - PML - 2
# The medium is sampled at CELL CENTRES, origin + (i+0.5)*dx, so the offsets
# from the grid centre are half-integers and a 90-degree rotation maps
# index i -> (n-1) - j, not n - j. Using the node-centred map compares the
# rotated field against a copy shifted by one whole cell.
M = N - 1
perms = {
    "z090": lambda i, j, k: (M - j, i, k),
    "z180": lambda i, j, k: (M - i, M - j, k),
    "x090": lambda i, j, k: (i, M - k, j),
}
import os
print("MEDIUM c(x) equivariance%s" % (" -- LIGAND ONLY" if os.environ.get("LIGONLY")=="1" else " -- receptor + ligand"))
print("  R       eps_R          max|c_R - P_R c|   n_differing_cells")
for tag, fn in ROTS.items():
    rot = run(tag, fn)
    cb, cr = base["data"], rot["data"]
    num = den = 0.0; worst = 0.0; ndiff = 0
    for i in range(lo, hi + 1):
        for j in range(lo, hi + 1):
            for k in range(lo, hi + 1):
                pi, pj, pk = perms[tag](i, j, k)
                vb = cb[idx(shape, i, j, k)]
                vr = cr[idx(shape, pi, pj, pk)]
                d = vr - vb
                num += d * d; den += vb * vb
                if abs(d) > worst: worst = abs(d)
                if d != 0.0: ndiff += 1
    print("  %-6s  %.6e   %.6e      %d" % (tag, math.sqrt(num) / math.sqrt(den), worst, ndiff))
    # Where are the big differences, and what are the values there?
    rows = []
    for i in range(lo, hi + 1):
        for j in range(lo, hi + 1):
            for k in range(lo, hi + 1):
                pi, pj, pk = perms[tag](i, j, k)
                vb = cb[idx(shape, i, j, k)]
                vr = cr[idx(shape, pi, pj, pk)]
                if abs(vr - vb) > 1e-9:
                    rows.append((abs(vr - vb), i, j, k, vb, vr))
    rows.sort(reverse=True)
    print("      worst cells (|dc|, i,j,k, c_base, c_rot):")
    for r in rows[:5]:
        print("        %.4e  (%3d,%3d,%3d)  base=%.6f  rot=%.6f" % r)
    import collections
    h = collections.Counter()
    for r in rows:
        h[int(math.floor(math.log10(r[0])))] += 1
    print("      |dc| magnitude histogram:",
          " ".join("1e%d:%d" % (k, h[k]) for k in sorted(h)))
    # How many cells have c != c0 at all (i.e. inside the molecule)?
    inmol = sum(1 for i in range(lo,hi+1) for j in range(lo,hi+1) for k in range(lo,hi+1)
                if cb[idx(shape,i,j,k)] < 0.999999)
    print("      cells with c < c0 (inside molecule): %d" % inmol)
