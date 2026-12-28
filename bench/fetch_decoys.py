#!/usr/bin/env python3
"""Fetch 3D conformer SDFs from PubChem to build a size-matched decoy pool.

WHY
---
The in-repo decoy set (acetaminophen, aspirin, benzene, caffeine, glucose)
spans 6-14 heavy atoms. The crystal actives span 9-49. For HIV-1 protease
(45-49 heavy atoms) there is no decoy within 30 atoms, so every
"active vs decoy" comparison on that target has been confounded with a
large size difference — and Phase 8.3b measured R_E ranking candidates in
almost exactly atom-count order (rho = +0.976).

Testing whether wave features carry anything beyond size therefore needs
decoys matched to each active's heavy-atom count. This script fetches a
pool wide enough for the matcher to choose from.

DECOY ASSUMPTION
----------------
"Decoy" here means "not a known inhibitor of this target". The pool is
drawn from drugs and natural products with unrelated primary targets
(antifungals, macrolide antibiotics, topoisomerase inhibitors, flavonoid
glycosides, statins...). That assumption is standard but imperfect: a
large molecule may still bind opportunistically, and none of these are
experimentally confirmed inactives. Property-matched *confirmed* inactives
(e.g. LIT-PCBA) are the stronger design and remain future work.

Nothing here is an HIV-1 protease, trypsin or streptavidin ligand.

Usage:
    python3 bench/fetch_decoys.py --out data/ligands/pool
    python3 bench/fetch_decoys.py --out data/ligands/pool --only itraconazole
"""

from __future__ import annotations

import argparse
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           "{name}/SDF?record_type=3d")

# Generic client string: no user or project identity is sent.
USER_AGENT = "wavelab-bench/0.1 (+https://github.com/codenlighten/wavelab)"

# Candidate pool, grouped by the size band they are meant to cover. The
# heavy-atom counts in comments are expectations only — the matcher counts
# atoms from the downloaded file and never trusts these numbers.
POOL: Dict[str, List[str]] = {
    # ~6-12 heavy: small aromatics near benzamidine (9).
    "small": [
        "phenol",            # 7
        "aniline",           # 7
        "toluene",           # 7
        "catechol",          # 8
        "uracil",            # 8
        "benzamide",         # 9  — benzamidine scaffold WITHOUT the
                             #      charged amidine: the sharpest possible
                             #      control for trypsin's S1 pocket
        "benzoic acid",      # 9
        "thymine",           # 9
        "adenine",           # 10
        "salicylic acid",    # 10
        "nicotinamide",      # 11
        "guanine",           # 11
    ],
    # ~13-20 heavy: around biotin (16).
    "medium": [
        "theophylline",      # 13
        "tyrosine",          # 13
        "ibuprofen",         # 15
        "tryptophan",        # 15
        "naproxen",          # 16
        "coumestrol",        # 18
        "apigenin",          # 19
        "indomethacin",      # 20
    ],
    # ~38-52 heavy: around the HIV-1 protease inhibitors (45-49).
    "large": [
        "montelukast",       # 41
        "atorvastatin",      # 41
        "naringin",          # 41
        "etoposide",         # 42
        "rutin",             # 43
        "hesperidin",        # 43
        "irinotecan",        # 43
        "ergotamine",        # 43
        "reserpine",         # 44
        "novobiocin",        # 44
        "itraconazole",      # 49
        "stachyose",         # 45 — tetrasaccharide
        "acarbose",          # 44 — alpha-glucosidase inhibitor
        "cefoperazone",      # 44 — cephalosporin antibiotic
        "diosmin",           # 43 — flavone glycoside
        "troxerutin",        # 52 — rutin derivative
        "simeprevir",        # 52 — HCV (not HIV) protease inhibitor
        "erythromycin",      # 51
        "posaconazole",      # 51
    ],
}


def slug(name: str) -> str:
    return name.replace(" ", "_").lower()


def fetch(name: str, out_dir: Path, retries: int = 3,
          pause: float = 0.34) -> Tuple[bool, str]:
    """Download one 3D SDF. Returns (ok, message)."""
    dest = out_dir / f"{slug(name)}.sdf"
    if dest.exists() and dest.stat().st_size > 0:
        return True, "cached"

    url = PUBCHEM.format(name=urllib.parse.quote(name))
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    last = ""
    for attempt in range(retries):
        try:
            # PubChem asks for <= 5 requests/sec; we stay well under.
            time.sleep(pause)
            with urllib.request.urlopen(req, timeout=60) as r:
                data = r.read()
            if not data or b"$$$$" not in data:
                last = "no SDF record returned"
                continue
            dest.write_bytes(data)
            return True, f"{len(data)} bytes"
        except urllib.error.HTTPError as e:
            # 404 == no 3D conformer for this name; retrying will not help.
            last = f"HTTP {e.code}"
            if e.code == 404:
                break
        except Exception as e:  # noqa: BLE001 - report and move on
            last = str(e)
        if attempt < retries - 1:
            time.sleep(1.5 * (attempt + 1))
    return False, last or "unknown error"


def count_heavy_atoms_sdf(path: Path) -> int:
    """Heavy (non-H) atom count from an SDF V2000 atom block."""
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 4:
        return 0
    try:
        n_atoms = int(lines[3][0:3])
    except ValueError:
        return 0
    heavy = 0
    for i in range(n_atoms):
        row = lines[4 + i]
        if len(row) < 34:
            continue
        if row[31:34].strip().upper() != "H":
            heavy += 1
    return heavy


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("data/ligands/pool"))
    ap.add_argument("--groups", type=str, default="small,medium,large")
    ap.add_argument("--only", type=str, default=None,
                    help="fetch a single named compound")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)

    if args.only:
        names = [args.only]
    else:
        wanted = set(args.groups.split(","))
        names = [n for g, ns in POOL.items() if g in wanted for n in ns]

    print(f"Fetching {len(names)} compounds from PubChem -> {args.out}")
    ok, failed = [], []
    for n in names:
        good, msg = fetch(n, args.out)
        if good:
            heavy = count_heavy_atoms_sdf(args.out / f"{slug(n)}.sdf")
            ok.append((n, heavy))
            print(f"  ok   {n:<18} heavy={heavy:<3d} ({msg})")
        else:
            failed.append((n, msg))
            print(f"  FAIL {n:<18} {msg}")

    print(f"\n{len(ok)} fetched, {len(failed)} failed")
    if ok:
        print("\nPool by heavy-atom count:")
        for n, h in sorted(ok, key=lambda x: x[1]):
            print(f"  {h:>3d}  {n}")
    if failed:
        print("\nFailed:", ", ".join(n for n, _ in failed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
