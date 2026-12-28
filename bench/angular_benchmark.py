#!/usr/bin/env python3
"""Phase 8.3b — does multi-probe angular scattering beat single-probe?

THE QUESTION
------------
Through Phase 9.4 every wavelab discriminator (single-probe spectral
cosine, total R_E, regional R_E, in-pocket-source R_E) tracked one
physical quantity: how much of the wave the ligand blocks. That scales
with atom count, so caffeine (24 atoms, binds nothing here) beat
benzamidine (9 atoms, a real trypsin inhibitor). See
bench/RESULTS_PHASE8.md.

Fingerprint v2 adds an array of probes around the pocket and derives
features that are invariant under uniform attenuation by construction
(angular anisotropy, angular entropy, spectral-centroid spread). If
those features are *also* flat across actives and decoys, then the
engine's chemistry — density plus per-element pseudo-charges — simply
does not contain binding specificity, and more probes will not conjure
it. That is a real, publishable negative result and this script is
built to report it as readily as a positive one.

THE DESIGN
----------
Every candidate is run through BOTH configurations on IDENTICAL
geometry, so the only difference is the measurement:

  v1:  --probes 1                      (historical single probe)
  v2:  --probes N --probe-normalize    (angular array)

Poses: every candidate — active and decoy alike — is placed at the
binding-site centroid. No docking. This deliberately differs from the
Phase 8.6 benchmark, which Vina-docked the decoys:

  * It removes docking as a confound. A v1-vs-v2 difference here cannot
    be an artifact of which pose Vina happened to pick.
  * It costs realism. Centroid-placed decoys may clash with the protein
    in ways a docked pose would not, so ABSOLUTE numbers here are NOT
    comparable to the Phase 8.6/9.1 runs. Only the v1-vs-v2 contrast
    within this run is.

AUC is the fraction of (active, decoy) pairs the active wins.

Usage:
    python3 bench/angular_benchmark.py --wavecli build/bin/wavecli
    python3 bench/angular_benchmark.py --targets 3PTB --probes 26
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# Repo root = parent of bench/. Replaces the hardcoded droplet path that
# made the older benchmarks unrunnable anywhere else.
ROOT = Path(__file__).resolve().parent.parent


# ---------------------------------------------------------------------------
# Target definitions
# ---------------------------------------------------------------------------

@dataclass
class Candidate:
    name: str
    kind: str            # "ACTIVE" | "decoy"
    path: Path
    is_sdf: bool


@dataclass
class Target:
    code: str
    apo: Path
    center: Tuple[float, float, float]
    actives: List[Candidate] = field(default_factory=list)
    decoys: List[Candidate] = field(default_factory=list)

    @property
    def candidates(self) -> List[Candidate]:
        return self.actives + self.decoys


def decoy_set(root: Path) -> List[Candidate]:
    names = ["acetaminophen", "aspirin", "benzene", "caffeine", "glucose"]
    return [
        Candidate(n, "decoy", root / f"data/ligands/decoys/{n}.sdf", True)
        for n in names
    ]


def build_targets(root: Path) -> List[Target]:
    def active(name: str, rel: str) -> Candidate:
        return Candidate(name, "ACTIVE", root / rel, False)

    return [
        # HIV-1 protease — the only target with a non-degenerate
        # multi-active prototype (three distinct inhibitor scaffolds).
        Target(
            code="1HXB",
            apo=root / "data/pdb/apo/1HXB_apo.pdb",
            center=(18.257, -0.023, 11.416),
            actives=[
                active("saquinavir", "data/ligands/extracted/1HXB_ROC.pdb"),
                active("indinavir",  "data/ligands/extracted/1HSG_MK1.pdb"),
                active("XK263",      "data/ligands/extracted/1HVR_XK2.pdb"),
            ],
            decoys=decoy_set(root),
        ),
        # Single-active targets: the prototype IS the active, so cosine
        # AUC is tautological. Reported, but never counted as evidence.
        Target(
            code="3PTB",
            apo=root / "data/pdb/apo/3PTB_apo.pdb",
            center=(-1.759, 14.461, 16.916),
            actives=[active("benzamidine", "data/ligands/extracted/3PTB_BEN.pdb")],
            decoys=decoy_set(root),
        ),
        Target(
            code="1STP",
            apo=root / "data/pdb/apo/1STP_apo.pdb",
            center=(11.118, 1.680, -10.755),
            actives=[active("biotin", "data/ligands/extracted/1STP_BTN.pdb")],
            decoys=decoy_set(root),
        ),
    ]


# ---------------------------------------------------------------------------
# wavecli driver
# ---------------------------------------------------------------------------

@dataclass
class RunConfig:
    nx: int
    ny: int
    nz: int
    dx: float
    freq: float
    steps: int
    beta_rho: float
    beta_q: float
    region_half: float
    probes: int
    probe_radius: Optional[float]
    probe_normalize: bool
    grid_center: bool = True


def wavecli_args(cfg: RunConfig, apo: Path,
                 center: Tuple[float, float, float],
                 out_fp: Path,
                 cand: Optional[Candidate]) -> List[str]:
    cx, cy, cz = center
    args = [
        "--dim", "3",
        "--pdb", str(apo),
        "--region", f"{cx:.3f},{cy:.3f},{cz:.3f},{cfg.region_half:.1f}",
        "--nx", str(cfg.nx), "--ny", str(cfg.ny), "--nz", str(cfg.nz),
        "--dx", f"{cfg.dx:.4f}",
        "--freq", f"{cfg.freq:.4f}",
        "--steps", str(cfg.steps),
        "--pulse",
        "--beta-rho", f"{cfg.beta_rho:.3f}",
        "--beta-q", f"{cfg.beta_q:.3f}",
        "--probes", str(cfg.probes),
        "-o", str(out_fp),
    ]
    if cfg.grid_center:
        # Center the domain on the pocket. Without this the origin is the
        # protein bbox min, which routinely drops the pocket and its probe
        # sphere into the 20-cell PML absorbing layer — measuring boundary
        # damping instead of ligand scattering.
        args += ["--grid-center", f"{cx:.3f},{cy:.3f},{cz:.3f}"]
    if cand is not None:
        args += ["--add-sdf" if cand.is_sdf else "--add-pdb", str(cand.path),
                 "--place-at", f"{cx:.3f},{cy:.3f},{cz:.3f}"]
        if not cand.is_sdf:
            args += ["--include-hetatm"]
    if cfg.probes > 1:
        if cfg.probe_radius is not None:
            args += ["--probe-radius", f"{cfg.probe_radius:.3f}"]
        if cfg.probe_normalize:
            args += ["--probe-normalize"]
    return args


def run_wavecli(wavecli: Path, args: List[str]) -> Tuple[dict, str]:
    r = subprocess.run([str(wavecli)] + args, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(
            f"wavecli failed ({r.returncode}):\n  "
            + " ".join(args) + f"\nstderr:\n{r.stderr}")
    out_fp = Path(args[args.index("-o") + 1])
    with open(out_fp) as f:
        return json.load(f), r.stderr


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def cosine(a: Sequence[float], b: Sequence[float]) -> float:
    if len(a) != len(b) or not a:
        return 0.0
    dot = sum(x * y for x, y in zip(a, b))
    na = math.sqrt(sum(x * x for x in a))
    nb = math.sqrt(sum(x * x for x in b))
    if na == 0.0 or nb == 0.0:
        return 0.0
    return dot / (na * nb)


def mean_vector(vs: List[Sequence[float]]) -> List[float]:
    if not vs:
        return []
    n = len(vs[0])
    out = [0.0] * n
    for v in vs:
        if len(v) != n:
            raise ValueError("spectral length mismatch while averaging")
        for i, x in enumerate(v):
            out[i] += x
    return [x / len(vs) for x in out]


def auc(active_scores: List[float], decoy_scores: List[float],
        higher_is_better: bool = True) -> Tuple[float, int, int]:
    """Fraction of (active, decoy) pairs the active wins. Ties count 0.5."""
    pairs = 0
    wins = 0.0
    for a in active_scores:
        for d in decoy_scores:
            pairs += 1
            if a == d:
                wins += 0.5
            elif (a > d) == higher_is_better:
                wins += 1.0
    if pairs == 0:
        return 0.0, 0, 0
    return wins / pairs, int(wins), pairs


def two_sided_auc(active: List[float], decoy: List[float]) -> Tuple[float, str]:
    """Best AUC over both directions.

    Returned value is DIRECTION-FITTED on the evaluation set: with no
    held-out data it is an optimistic bound, not a measured skill. Always
    labeled as such in the report.
    """
    hi, _, _ = auc(active, decoy, True)
    lo, _, _ = auc(active, decoy, False)
    return (hi, "higher") if hi >= lo else (lo, "lower")


# ---------------------------------------------------------------------------
# Per-target run
# ---------------------------------------------------------------------------

ANGULAR_KEYS = ["angular_anisotropy", "angular_entropy_norm",
                "spectral_centroid_spread"]


def run_target(t: Target, wavecli: Path, work: Path,
               cfg_v1: RunConfig, cfg_v2: RunConfig,
               verbose: bool = True) -> dict:
    print(f"\n========== {t.code} ==========")
    print(f"  apo: {t.apo.name}   site: {t.center}")
    print(f"  actives: {[c.name for c in t.actives]}")
    print(f"  decoys:  {[c.name for c in t.decoys]}")

    fp_dir = work / t.code
    fp_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # --- apo baselines (R_E denominator), one per configuration --------
    apo_v1, _ = run_wavecli(wavecli, wavecli_args(
        cfg_v1, t.apo, t.center, fp_dir / "apo_v1.fp.json", None))
    apo_v2, apo_err = run_wavecli(wavecli, wavecli_args(
        cfg_v2, t.apo, t.center, fp_dir / "apo_v2.fp.json", None))
    apo_E = apo_v1["scalars"].get("regional_energy", 0.0)
    apo_atoms = int(apo_v1["meta"]["atoms"])
    print(f"  regional_energy(apo) = {apo_E:.6e}   apo atoms = {apo_atoms}")
    if "warning:" in apo_err:
        for line in apo_err.strip().splitlines():
            print(f"    [apo] {line}")

    silent_total = 0
    pml_total = 0
    rows: List[dict] = []
    for c in t.candidates:
        if not c.path.exists():
            print(f"  !! missing {c.path} — skipping {c.name}")
            continue
        v1, _ = run_wavecli(wavecli, wavecli_args(
            cfg_v1, t.apo, t.center, fp_dir / f"{c.name}_v1.fp.json", c))
        v2, err = run_wavecli(wavecli, wavecli_args(
            cfg_v2, t.apo, t.center, fp_dir / f"{c.name}_v2.fp.json", c))

        sil = int(v2["scalars"].get("probes_silent", 0))
        pml = int(v2["scalars"].get("probes_in_pml", 0))
        silent_total += sil
        pml_total += pml
        if pml and verbose:
            print(f"    [{c.name}] {pml} probes in PML")
        if sil and verbose:
            print(f"    [{c.name}] {sil} silent probes")

        R_E = (v1["scalars"]["regional_energy"] / apo_E) if apo_E else 0.0
        row = {
            "name": c.name,
            "kind": c.kind,
            "spec_v1": v1["spectral"],
            "spec_v2": v2["spectral"],
            "R_E": R_E,
            "atoms": int(v1["meta"]["atoms"]),
            # Ligand-only heavy+H count: the scene is apo protein plus this
            # ligand, so the difference is exactly the ligand. This is the
            # quantity the size-proxy control must correlate against.
            "lig_atoms": int(v1["meta"]["atoms"]) - apo_atoms,
        }
        for k in ANGULAR_KEYS:
            row[k] = v2["scalars"].get(k, float("nan"))
        rows.append(row)
        if verbose:
            print(f"  {c.kind:>6} {c.name:<14} lig_atoms={row['lig_atoms']:>4} "
                  f"R_E={R_E:7.4f}  anis={row['angular_anisotropy']:7.4f}  "
                  f"Hn={row['angular_entropy_norm']:6.4f}  "
                  f"spread={row['spectral_centroid_spread']:7.4f}")

    actives = [r for r in rows if r["kind"] == "ACTIVE"]
    decoys = [r for r in rows if r["kind"] == "decoy"]
    if not actives or not decoys:
        raise RuntimeError(f"{t.code}: need at least one active and one decoy")

    # --- prototypes -----------------------------------------------------
    proto_v1 = mean_vector([r["spec_v1"] for r in actives])
    proto_v2 = mean_vector([r["spec_v2"] for r in actives])
    for r in rows:
        r["cos_v1"] = cosine(r["spec_v1"], proto_v1)
        r["cos_v2"] = cosine(r["spec_v2"], proto_v2)

    tautological = len(actives) == 1

    # --- AUCs -----------------------------------------------------------
    results: Dict[str, dict] = {}

    a_cos1 = [r["cos_v1"] for r in actives]
    d_cos1 = [r["cos_v1"] for r in decoys]
    v, w, p = auc(a_cos1, d_cos1, True)
    results["cos_v1"] = {"auc": v, "wins": w, "pairs": p, "note":
                         "tautological (1 active)" if tautological else ""}

    a_cos2 = [r["cos_v2"] for r in actives]
    d_cos2 = [r["cos_v2"] for r in decoys]
    v, w, p = auc(a_cos2, d_cos2, True)
    results["cos_v2"] = {"auc": v, "wins": w, "pairs": p, "note":
                         "tautological (1 active)" if tautological else ""}

    # R_E: bigger perturbation = further from 1.
    v, w, p = auc([abs(1 - r["R_E"]) for r in actives],
                  [abs(1 - r["R_E"]) for r in decoys], True)
    results["R_E"] = {"auc": v, "wins": w, "pairs": p, "note": ""}

    for k in ANGULAR_KEYS:
        a = [r[k] for r in actives]
        d = [r[k] for r in decoys]
        best, direction = two_sided_auc(a, d)
        results[k] = {"auc": best, "wins": -1, "pairs": len(a) * len(d),
                      "note": f"DIRECTION-FITTED ({direction} wins)"}

    # --- the control: does the feature just track atom count? -----------
    # Spearman-style rank correlation between each feature and the
    # LIGAND's atom count across ALL candidates. |rho| near 1 means the feature is a
    # proxy for size, whatever its AUC says.
    def rank(xs: List[float]) -> List[float]:
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        rk = [0.0] * len(xs)
        for pos, i in enumerate(order):
            rk[i] = float(pos)
        return rk

    def spearman(xs: List[float], ys: List[float]) -> float:
        if len(xs) < 3:
            return float("nan")
        rx, ry = rank(xs), rank(ys)
        mx, my = statistics.fmean(rx), statistics.fmean(ry)
        num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
        dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
        dy = math.sqrt(sum((b - my) ** 2 for b in ry))
        return num / (dx * dy) if dx and dy else float("nan")

    atoms = [r["lig_atoms"] for r in rows]
    size_corr = {
        "R_E": spearman([abs(1 - r["R_E"]) for r in rows], atoms),
        "cos_v1": spearman([r["cos_v1"] for r in rows], atoms),
        "cos_v2": spearman([r["cos_v2"] for r in rows], atoms),
    }
    for k in ANGULAR_KEYS:
        size_corr[k] = spearman([r[k] for r in rows], atoms)

    elapsed = time.time() - t0

    # --- report ---------------------------------------------------------
    print(f"\n  --- {t.code} ranking by v2 cosine ---")
    print(f"  {'kind':>6} {'name':<14} {'lig_at':>6} {'cos_v1':>9} {'cos_v2':>9} "
          f"{'R_E':>8} {'anis':>8} {'H_norm':>7} {'spread':>8}")
    for r in sorted(rows, key=lambda x: -x["cos_v2"]):
        print(f"  {r['kind']:>6} {r['name']:<14} {r['lig_atoms']:>6} "
              f"{r['cos_v1']:>9.6f} {r['cos_v2']:>9.6f} {r['R_E']:>8.4f} "
              f"{r['angular_anisotropy']:>8.4f} "
              f"{r['angular_entropy_norm']:>7.4f} "
              f"{r['spectral_centroid_spread']:>8.4f}")

    print(f"\n  --- {t.code} AUC ---")
    for k, res in results.items():
        note = f"   [{res['note']}]" if res["note"] else ""
        print(f"    {k:<26} {res['auc']:.3f}{note}")

    print(f"\n  --- {t.code} rank-correlation with LIGAND atom count ---")
    print("    (|rho| near 1 == the feature is a size proxy)")
    for k, v in size_corr.items():
        print(f"    {k:<26} rho = {v:+.3f}")

    if silent_total:
        print(f"\n  !! {silent_total} silent probe-readings across candidates — "
              f"angular features are UNRELIABLE at --steps {cfg_v2.steps}")
    if pml_total:
        print(f"\n  !! {pml_total} probe-readings inside the PML absorbing "
              f"layer — angular features are UNRELIABLE for this geometry")
    print(f"  wall time: {elapsed:.1f}s")

    return {
        "target": t.code,
        "rows": rows,
        "auc": results,
        "size_corr": size_corr,
        "tautological": tautological,
        "silent_total": silent_total,
        "pml_total": pml_total,
        "elapsed_s": elapsed,
    }


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Multi-probe angular vs single-probe discrimination.")
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--wavecli", type=Path, default=None,
                    help="path to wavecli (default: <root>/build/bin/wavecli)")
    ap.add_argument("--targets", type=str, default="1HXB,3PTB,1STP")
    ap.add_argument("--nx", type=int, default=64)
    ap.add_argument("--ny", type=int, default=64)
    ap.add_argument("--nz", type=int, default=64)
    ap.add_argument("--dx", type=float, default=0.85)
    ap.add_argument("--freq", type=float, default=0.5)
    ap.add_argument("--steps", type=int, default=1200,
                    help="must be long enough for the wave to reach EVERY "
                         "probe; the run warns when it is not (default 1200)")
    ap.add_argument("--beta-rho", type=float, default=0.5)
    ap.add_argument("--beta-q", type=float, default=0.5)
    ap.add_argument("--region-half", type=float, default=7.0)
    ap.add_argument("--probes", type=int, default=26)
    ap.add_argument("--probe-radius", type=float, default=None,
                    help="default: --region-half")
    ap.add_argument("--no-grid-center", action="store_true",
                    help="use the legacy bbox-min origin (reproduces the "
                         "pre-fix geometry, pocket may land in the PML)")
    ap.add_argument("--no-normalize", action="store_true",
                    help="skip per-probe L2 normalization in the v2 config")
    ap.add_argument("--work-dir", type=Path, default=Path("/tmp/angular_bench"))
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()

    root: Path = args.root
    wavecli: Path = args.wavecli or (root / "build" / "bin" / "wavecli")
    if not wavecli.exists():
        print(f"error: wavecli not found at {wavecli}\n"
              f"       build it first, or pass --wavecli", file=sys.stderr)
        return 2

    common = dict(nx=args.nx, ny=args.ny, nz=args.nz, dx=args.dx,
                  freq=args.freq, steps=args.steps,
                  beta_rho=args.beta_rho, beta_q=args.beta_q,
                  region_half=args.region_half)
    gc = not args.no_grid_center
    cfg_v1 = RunConfig(probes=1, probe_radius=None,
                       probe_normalize=False, grid_center=gc, **common)
    cfg_v2 = RunConfig(probes=args.probes,
                       probe_radius=args.probe_radius or args.region_half,
                       probe_normalize=not args.no_normalize,
                       grid_center=gc, **common)

    work: Path = args.work_dir
    work.mkdir(parents=True, exist_ok=True)

    selected = set(args.targets.split(","))
    targets = [t for t in build_targets(root) if t.code in selected]
    if not targets:
        print(f"error: no targets matched {args.targets}", file=sys.stderr)
        return 2

    print("Phase 8.3b — multi-probe angular vs single-probe")
    print(f"  grid {args.nx}x{args.ny}x{args.nz}  dx={args.dx}  "
          f"steps={args.steps}  freq={args.freq}")
    print(f"  v1: 1 probe        v2: {args.probes} probes, r={cfg_v2.probe_radius} Å, "
          f"normalize={cfg_v2.probe_normalize}")
    print(f"  poses: ALL candidates placed at the site centroid (no docking)")
    print(f"  grid centered on pocket: {gc}")
    print(f"  work: {work}")

    out = []
    for t in targets:
        try:
            out.append(run_target(t, wavecli, work, cfg_v1, cfg_v2))
        except Exception as e:
            print(f"\nTARGET {t.code} FAILED: {e}", file=sys.stderr)
            import traceback
            traceback.print_exc()

    # ---- summary -------------------------------------------------------
    print("\n==================== SUMMARY ====================")
    hdr = (f"{'target':<7} {'cos_v1':>8} {'cos_v2':>8} {'R_E':>8} "
           f"{'anis*':>8} {'H_norm*':>8} {'spread*':>8}")
    print(hdr)
    print("-" * len(hdr))
    for r in out:
        a = r["auc"]
        taut = " (taut.)" if r["tautological"] else ""
        print(f"{r['target']:<7} {a['cos_v1']['auc']:>8.3f} "
              f"{a['cos_v2']['auc']:>8.3f} {a['R_E']['auc']:>8.3f} "
              f"{a['angular_anisotropy']['auc']:>8.3f} "
              f"{a['angular_entropy_norm']['auc']:>8.3f} "
              f"{a['spectral_centroid_spread']['auc']:>8.3f}{taut}")
    print("\n  * direction-fitted on the evaluation set: an optimistic")
    print("    upper bound, not measured skill. 0.5 == no signal.")
    print("  (taut.) == single active, so the prototype IS the active and")
    print("    its cosine AUC carries no information.")

    if any(r.get("pml_total") for r in out):
        print("\n  !! PROBES IN PML — these angular numbers are invalid.")
    if any(r["silent_total"] for r in out):
        print("\n  !! SILENT PROBES DETECTED — increase --steps before "
              "believing any angular number above.")

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.json_out, "w") as f:
            json.dump(out, f, indent=2)
        print(f"\n  wrote {args.json_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
