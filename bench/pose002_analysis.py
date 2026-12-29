#!/usr/bin/env python3
"""WL-POSE-002 analysis against the frozen pass marks."""
import json, sys
from pathlib import Path

NLOC = {"legacy": None, "N02": 2, "N04": 4, "N06": 6, "N08": 8,
        "N10": 10, "N20": 20}

d = json.loads(Path(sys.argv[1]).read_text())
rows = d["rows"]
angles = d["angles"]
labels = [l for l, _ in d["ladder"]]


def get(flab, deg, field):
    for r in rows:
        if r["freq_label"] == flab and r["deg"] == deg:
            v = r[field]
            return None if v != v else v
    return None


print("=" * 76)
print("WL-POSE-002 -- Resolved Geometric Interrogation")
print("=" * 76)
print("runs: %d/%d  complete=%s" % (d["cached_jobs"], d["expected_jobs"],
                                    d["complete"]))

bad = 0
for k, r in d["runs"].items():
    s = r["scalars"]
    if s.get("probes_in_pml", 0) or s.get("probes_silent", 0) or r["warnings"]:
        bad += 1
        print("  INVALID %s" % k)
print("validity: %s (%d problem runs)" % ("PASS" if bad == 0 else "FAIL", bad))

print("\n--- 1 - cos, signal (ligand rotated alone) " + "-" * 32)
print("  freq        N_loc  " + "".join("   th=%-6d" % t for t in angles))
for l in labels:
    f = next(ff for ll, ff in d["ladder"] if ll == l)
    cells = "".join("  %-9s" % ("--" if get(l, t, "signal") is None
                                else "%.4e" % get(l, t, "signal")) for t in angles)
    print("  %-9s %5s  %s" % ("%.5f" % f, NLOC[l], cells))

print("\n--- 1 - cos, artifact (whole configuration rotated) " + "-" * 23)
print("  freq        N_loc  " + "".join("   th=%-6d" % t for t in angles))
for l in labels:
    f = next(ff for ll, ff in d["ladder"] if ll == l)
    cells = "".join("  %-9s" % ("--" if get(l, t, "artifact") is None
                                else "%.4e" % get(l, t, "artifact")) for t in angles)
    print("  %-9s %5s  %s" % ("%.5f" % f, NLOC[l], cells))

print("\n--- SAR = signal / artifact   (>1 means the signal exceeds the artifact) ---")
print("  freq        N_loc  " + "".join("   th=%-6d" % t for t in angles) + "   min")
for l in labels:
    f = next(ff for ll, ff in d["ladder"] if ll == l)
    vs = [get(l, t, "sar") for t in angles]
    cells = "".join("  %-9s" % ("--" if v is None else "%.3f" % v) for v in vs)
    ok = [v for v in vs if v is not None]
    print("  %-9s %5s  %s  %s" % ("%.5f" % f, NLOC[l], cells,
                                  "%.3f" % min(ok) if ok else "--"))

print("\n--- Hypotheses " + "-" * 60)
# H1: SAR > 1 at every angle for some resolved frequency (N_local >= 8)
h1 = []
for l in labels:
    if NLOC[l] is None or NLOC[l] < 8:
        continue
    vs = [get(l, t, "sar") for t in angles]
    if all(v is not None and v > 1.0 for v in vs):
        h1.append((l, min(vs)))
print("H1 (SAR > 1 at every angle, for some N_local >= 8):")
if h1:
    for l, m in h1:
        print("    %s (N_local=%d): min SAR = %.3f" % (l, NLOC[l], m))
    print("    -> PASS")
else:
    for l in labels:
        if NLOC[l] is not None and NLOC[l] >= 8:
            vs = [get(l, t, "sar") for t in angles]
            print("    %s (N_local=%d): min SAR = %.3f"
                  % (l, NLOC[l], min(v for v in vs if v is not None)))
    print("    -> FAIL")

# H2: SAR at N_local>=8 beats legacy at 90 deg
leg = get("legacy", 90, "sar")
print("\nH2 (resolved beats legacy f=2.0 at theta=90):")
print("    legacy SAR(90) = %s" % ("--" if leg is None else "%.3f" % leg))
best = None
for l in labels:
    if NLOC[l] is None or NLOC[l] < 8:
        continue
    v = get(l, 90, "sar")
    print("    %s (N_local=%2d) SAR(90) = %s"
          % (l, NLOC[l], "--" if v is None else "%.3f" % v))
    if v is not None and (best is None or v > best):
        best = v
if leg is not None and best is not None:
    print("    -> %s" % ("PASS" if best > leg else "FAIL"))

# H3: monotone in N_local at 90 deg
print("\nH3 (SAR at theta=90 non-decreasing in N_local) [two-sided]:")
seq = [(NLOC[l], get(l, 90, "sar")) for l in labels
       if NLOC[l] is not None and get(l, 90, "sar") is not None]
seq.sort()
print("    " + "  ".join("N%d:%.3f" % (n, v) for n, v in seq))
mono = all(seq[i][1] <= seq[i + 1][1] + 1e-12 for i in range(len(seq) - 1))
print("    monotone non-decreasing: %s -> %s" % (mono, "PASS" if mono else "FAIL"))
if len(seq) >= 2:
    print("    direction overall: %s"
          % ("increasing" if seq[-1][1] > seq[0][1] else "decreasing"))

print("\n--- WL-POSE-001 comparison (published, uncorrected) " + "-" * 23)
old = {15: (6.06e-2, 9.11e-2), 45: (1.32e-1, 1.85e-1),
       90: (1.86e-1, 2.29e-1), 180: (1.76e-1, 3.09e-1)}
print("  theta   WL-POSE-001 SAR   best WL-POSE-002 SAR (N_local>=8)")
for t in angles:
    s, ar = old[t]
    cand = [get(l, t, "sar") for l in labels
            if NLOC[l] is not None and NLOC[l] >= 8]
    cand = [c for c in cand if c is not None]
    print("  %4d    %.3f             %s" % (t, s / ar,
          "%.3f" % max(cand) if cand else "--"))
print("=" * 76)

# ---------------------------------------------------------------------------
# Supplementary, NOT a frozen criterion.
#
# The protocol's H2 and H3 key on theta = 90, which the equivariance fix has
# made an EXACT lattice symmetry: the artifact there is now 1e-10 to 1e-13,
# so SAR is a division by round-off and its value (~1e9) carries no
# information about orientation sensitivity. The informative angles are the
# generic ones, 15 and 45 degrees, where the cubic mesh genuinely cannot
# represent the rotated structure identically.
print("\n--- Supplementary: generic angles only (15, 45) " + "-" * 27)
print("  These are the angles that are NOT lattice symmetries, so the")
print("  artifact is a real discretization effect rather than round-off.")
print()
print("  freq        N_loc   artifact(15)  artifact(45)   SAR(15)   SAR(45)")
for l in labels:
    f = next(ff for ll, ff in d["ladder"] if ll == l)
    a15, a45 = get(l, 15, "artifact"), get(l, 45, "artifact")
    s15, s45 = get(l, 15, "sar"), get(l, 45, "sar")
    print("  %-9s %5s   %-12s  %-12s  %-8s  %-8s"
          % ("%.5f" % f, NLOC[l],
             "--" if a15 is None else "%.3e" % a15,
             "--" if a45 is None else "%.3e" % a45,
             "--" if s15 is None else "%.3f" % s15,
             "--" if s45 is None else "%.3f" % s45))

print()
print("  Usable window -- SAR > 1 at BOTH generic angles:")
win = []
for l in labels:
    s15, s45 = get(l, 15, "sar"), get(l, 45, "sar")
    if s15 is not None and s45 is not None and s15 > 1 and s45 > 1:
        win.append((NLOC[l], l, min(s15, s45)))
        print("    %-9s N_local=%-4s  min generic SAR = %.3f"
              % (l, NLOC[l], min(s15, s45)))
if win:
    ns = [w[0] for w in win if w[0] is not None]
    print("    -> window: N_local %d to %d; best %s at N_local=%d"
          % (min(ns), max(ns),
             "%.3f" % max(w[2] for w in win),
             max(win, key=lambda w: w[2])[0]))
print()
print("  Mesh artifact at generic angles vs excitation (artifact at 45 deg):")
seq = [(NLOC[l] if NLOC[l] else 0, get(l, 45, "artifact")) for l in labels]
for n, v in seq:
    if v is not None:
        print("    N_local=%-4s artifact = %.3e" % (n if n else "legacy", v))
