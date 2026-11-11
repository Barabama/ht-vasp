"""Is the converged AFM sign pattern the bcc A/B sublattice?

Free check: uses only the structures and OUTCARs already on disk.  If the signs
line up with the sublattice, then "which Cr is up" is a geometric fact, not a
property of the SQS realization -- and the second realization only has to
confirm the rule generalises.

Sublattice rule for a 2x2x2 supercell of the 2-atom bcc cell, in fractional
coordinates of that supercell:

    A (corner type):      coords in {0, 0.5}   -> frac*4 is all even
    B (body-centre type): coords in {0.25, 0.75} -> frac*4 is all odd

Verified geometrically in an earlier probe: every nearest-neighbour bond
crosses A/B, i.e. this is the bipartition of the bcc NN graph.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
from pymatgen.core import Structure

ROOT = Path(__file__).resolve().parent.parent / "data" / "sqs_mixing" / "Cr-magnetic-probe"


def sublattice(frac) -> str:
    scaled = np.round(np.asarray(frac) * 4).astype(int) % 2
    if all(v == 0 for v in scaled):
        return "A"
    if all(v == 1 for v in scaled):
        return "B"
    return "?"


def last_moment_block(path: Path, n_sites: int) -> list[float] | None:
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt") as handle:
        lines = handle.read().splitlines()
    blocks: list[list[float]] = []
    for index, line in enumerate(lines):
        if "magnetization (x)" not in line:
            continue
        row_start = None
        for probe in range(index + 1, min(index + 6, len(lines))):
            if lines[probe].strip().startswith("---"):
                row_start = probe + 1
                break
        if row_start is None:
            continue
        values: list[float] = []
        for row in lines[row_start: row_start + n_sites]:
            parts = row.split()
            if len(parts) < 2:
                break
            try:
                values.append(float(parts[-1]))
            except ValueError:
                break
        if len(values) == n_sites:
            blocks.append(values)
    return blocks[-1] if blocks else None


def main() -> int:
    comparison = json.loads((ROOT / "comparison.json").read_text())
    print(f"{'system':14s} {'subl':>12} {'n_Cr A/B':>10}   sign by sublattice      verdict")
    print("-" * 96)

    all_ok = True
    for row in comparison["rows"]:
        task_id = row["task_id"]
        result = json.loads((ROOT / "results" / f"{task_id}.json").read_text())
        structure = Structure.from_dict(result["observation"]["final_structure"])
        species = [str(site.specie) for site in structure]

        moments = None
        for stage in ("2-sqs_relax_2", "1-sqs_relax_1"):
            for name in ("OUTCAR", "OUTCAR.gz"):
                path = ROOT / "runs" / task_id / stage / name
                if path.is_file():
                    moments = last_moment_block(path, len(species))
                    if moments:
                        break
            if moments:
                break
        if moments is None:
            print(f"{row['system']:14s}  no moment block")
            continue

        cr = [(i, sublattice(structure[i].frac_coords), moments[i])
              for i, element in enumerate(species) if element == "Cr"]
        if not cr:
            continue

        counts: dict[str, int] = {"A": 0, "B": 0}
        by_slab: dict[str, list[float]] = {"A": [], "B": []}
        for _, slab, moment in cr:
            if slab in by_slab:
                counts[slab] += 1
                by_slab[slab].append(moment)

        magnetic = max(abs(m) for _, _, m in cr) > 0.3
        if not magnetic:
            print(f"{row['system']:14s} {'nonmagnetic':>12} {'-':>10}   "
                  f"{'-':24s}   (nothing to check)")
            continue

        # every site on one sublattice should share a sign, and the two
        # sublattices should differ
        def sign(values: list[float]) -> str:
            if not values:
                return "-"
            net = sum(values)
            if all(v > 0 for v in values):
                return "+"
            if all(v < 0 for v in values):
                return "-"
            return "mixed"

        sign_a, sign_b = sign(by_slab["A"]), sign(by_slab["B"])
        consistent = (sign_a in "+-" and sign_b in "+-" and sign_a != sign_b)
        all_ok &= consistent
        slab_text = f"A({counts['A']})={sign_a}  B({counts['B']})={sign_b}"
        print(f"{row['system']:14s} {'yes':>12} {counts['A']:>4}/{counts['B']:<5}   "
              f"{slab_text:24s}   {'OK' if consistent else 'NOT sublattice'}")

    print()
    print("sublattice rule holds in every magnetic case" if all_ok
          else "WARNING: at least one system does not follow the sublattice rule")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
