#!/usr/bin/env python3
"""Exact permutation test for wavelab benchmark AUCs.

WHY
---
These benchmarks have 3 actives against 7 decoys: 21 pairs, so AUC moves in
steps of 1/21 = 0.048 and "0.810" can look impressive while being entirely
compatible with chance. With candidate counts this small the exact test is
cheap — C(10,3) = 120 labelings — so there is no excuse for reporting an
AUC without its p-value.

The null hypothesis: the active/decoy labels carry no information about the
feature. We enumerate EVERY way of choosing which candidates are the
actives, recompute the statistic, and report the fraction of labelings that
match or beat the observed value. That is an exact p-value, not an
approximation.

Direction-fitted features (anisotropy, entropy, centroid spread) have no
a-priori direction, so their statistic is max(AUC, 1-AUC). The permutation
distribution is computed for that SAME statistic, which is what makes the
comparison fair — fitting the direction inflates the observed value and
inflates the null identically, so the p-value stays honest.

Usage:
    python3 bench/permutation_test.py ~/wlrun/matched.json
    python3 bench/permutation_test.py ~/wlrun/matched.json --target 1HXB
"""

from __future__ import annotations

import argparse
import json
import sys
from itertools import combinations
from pathlib import Path
from typing import Callable, Dict, List, Sequence, Tuple


def auc(active: Sequence[float], decoy: Sequence[float]) -> float:
    """Fraction of (active, decoy) pairs the active wins; ties 0.5."""
    pairs = len(active) * len(decoy)
    if pairs == 0:
        return 0.0
    wins = 0.0
    for a in active:
        for d in decoy:
            if a == d:
                wins += 0.5
            elif a > d:
                wins += 1.0
    return wins / pairs


def two_sided(active: Sequence[float], decoy: Sequence[float]) -> float:
    v = auc(active, decoy)
    return max(v, 1.0 - v)


def exact_p(values: List[float], n_active: int,
            stat: Callable[[Sequence[float], Sequence[float]], float],
            observed: float) -> Tuple[float, int, int]:
    """P(stat >= observed) over all ways to label n_active of the values."""
    idx = range(len(values))
    total = 0
    at_least = 0
    for combo in combinations(idx, n_active):
        s = set(combo)
        a = [values[i] for i in combo]
        d = [values[i] for i in idx if i not in s]
        total += 1
        # 1e-12 guards float equality on the observed labeling itself.
        if stat(a, d) >= observed - 1e-12:
            at_least += 1
    return at_least / total, at_least, total


# Feature -> (extractor, statistic, label)
METRICS: Dict[str, Tuple[Callable[[dict], float], str]] = {
    "cos_v1":  (lambda r: r["cos_v1"], "one-sided"),
    "cos_v2":  (lambda r: r["cos_v2"], "one-sided"),
    "R_E":     (lambda r: abs(1.0 - r["R_E"]), "one-sided"),
    "angular_anisotropy":       (lambda r: r["angular_anisotropy"], "two-sided"),
    "angular_entropy_norm":     (lambda r: r["angular_entropy_norm"], "two-sided"),
    "spectral_centroid_spread": (lambda r: r["spectral_centroid_spread"], "two-sided"),
    # Control: heavy-atom count itself. On a size-matched set this should
    # be indistinguishable from chance; if it is not, the matching failed
    # and every other p-value here is suspect.
    "lig_atoms (CONTROL)":      (lambda r: float(r["lig_atoms"]), "two-sided"),
}


def run_target(r: dict, alpha: float) -> None:
    rows = r["rows"]
    actives = [x for x in rows if x["kind"] == "ACTIVE"]
    decoys = [x for x in rows if x["kind"] == "decoy"]
    n_a, n_d = len(actives), len(decoys)

    print("=" * 72)
    print(f"{r['target']}:  {n_a} actives x {n_d} decoys = {n_a * n_d} pairs, "
          f"C({n_a + n_d},{n_a}) = "
          f"{len(list(combinations(range(n_a + n_d), n_a)))} labelings")
    if n_a == 1:
        print("  NOTE: a single active makes every prototype-cosine AUC 1.000 by")
        print("        construction. The minimum attainable p-value here is")
        print(f"        1/{n_a + n_d} = {1.0 / (n_a + n_d):.3f}, so nothing on this")
        print("        target can reach significance regardless of the engine.")

    print(f"  {'metric':<26} {'AUC':>7} {'p_exact':>9} {'signif':>7}")
    for name, (get, kind) in METRICS.items():
        stat = two_sided if kind == "two-sided" else auc
        a_vals = [get(x) for x in actives]
        d_vals = [get(x) for x in decoys]
        observed = stat(a_vals, d_vals)
        all_vals = [get(x) for x in rows]
        p, hits, total = exact_p(all_vals, n_a, stat, observed)
        mark = "*" if p <= alpha else ""
        suffix = " (2-sided)" if kind == "two-sided" else ""
        print(f"  {name:<26} {observed:>7.3f} {p:>9.3f} {mark:>7}{suffix}")

    print(f"\n  * p <= {alpha}. Smallest attainable p on this target: "
          f"{1.0 / len(list(combinations(range(n_a + n_d), n_a))):.4f}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("json", type=Path, help="angular_benchmark --json-out file")
    ap.add_argument("--target", type=str, default=None)
    ap.add_argument("--alpha", type=float, default=0.05)
    args = ap.parse_args()

    data = json.load(open(args.json))
    if args.target:
        data = [r for r in data if r["target"] == args.target]
    if not data:
        print("no targets matched", file=sys.stderr)
        return 2

    print("Exact permutation test over active/decoy labelings")
    print(f"  source: {args.json}\n")
    for r in data:
        run_target(r, args.alpha)
    return 0


if __name__ == "__main__":
    sys.exit(main())
