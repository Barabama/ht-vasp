#!/usr/bin/env python3
"""Gate 2: FCC-Al-Cr-4 same-volume FM-vs-NM comparison.

Why this exists
---------------
The archived dfpt-qhaflow run (``1-EOS_equilibrium_relaxation``) started from
``MAGMOM = 1*1.0 3*3.0`` (Al 1.0, Cr 3.0, 10 muB total) and reached
``mag = 0.0010`` in the FIRST SCF (OSZICAR ionic step 1).  That is a genuine
nonmagnetic collapse on the relaxed cell, but a collapse proves only that this
starting point fell into the nonmagnetic basin -- not that the magnetic
solution is absent, nor that it is higher in energy.

``magnetic-state.json`` says exactly that: "a comparison at THIS relaxed volume
is needed before the curve is used."

What this script does
---------------------
Builds N magnetic variants on the ARCHIVED RELAXED CELL (identical cell for
every variant, so the comparison is same-volume by construction) and relaxes
the IONS at fixed cell (ISIF=2).  ENCUT / KPOINTS / POTCAR / smearing / EDIFF
are copied verbatim from the archived INCAR, so the only changed variables are
the initial moments and ISYM.

Variants
--------
nm         4*0.0                ISYM=2   nonmagnetic reference
fm3        1*1.0 3*3.0         ISYM=2   reproduces the archived collapse
fm3_isym0  1*1.0 3*3.0         ISYM=0   is symmetry killing the moment?
fm5        1*0.0 3*5.0         ISYM=2   stronger start, escape the NM basin
staggered  1*0.0 3 -3 3        ISYM=2   staggered Cr (net +3)

Usage
-----
    python scripts/gate2/fcc_al_cr_same_volume.py --dry-run   # build inputs, no submit
    python scripts/gate2/fcc_al_cr_same_volume.py --submit    # build + sbatch to 429e
    python scripts/gate2/fcc_al_cr_same_volume.py --report    # read finished runs
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENDPOINT = "FCC-Al-Cr-4"
ARCHIVE = (
    ROOT
    / "data/endpoints"
    / ENDPOINT
    / "dfpt-qhaflow/runs/dfpt-qha-a44c3a723d696b092e48/1-EOS_equilibrium_relaxation"
)
WORK = ROOT / "data/endpoints" / ENDPOINT / "gate2"
LOGS = ROOT / "logs"

#: k-points and NBANDS are FIXED across every variant so that the only changed
#: variables are the initial moments.  Round 1 of this gate did not do that and
#: the comparison was invalid: ISYM=2 gave 120 irreducible k-points for the
#: symmetric starts but 288 for the staggered one, and VASP auto-derived
#: NBANDS = 24 / 30 / 36 for nm / fm3 / fm5.  Equal cell, different basis and
#: different k-sampling is not a same-volume comparison at the meV/atom level.
#:
#: ISYM=0 keeps the full 14x14x14 grid (1376 irreducible points after time
#: reversal) for EVERY variant, so the k-point set is literally identical no
#: matter what the magnetic order does to the symmetry.
FIXED_NBANDS = 40

#: (label, MAGMOM line, ISYM, what the variant tests)
VARIANTS = [
    ("nm", "4*0.0", 0, "nonmagnetic reference"),
    ("fm3", "1*1.0 3*3.0", 0, "reproduces the archived collapse"),
    ("fm5", "1*0.0 3*5.0", 0, "stronger start, escape the NM basin"),
    ("staggered", "1*0.0 3.0 -3.0 3.0", 0, "staggered Cr (net +3 muB)"),
]


def _read_gz(path: Path) -> str:
    with gzip.open(path, "rt", errors="replace") as handle:
        return handle.read()


def _archived_incar() -> dict[str, str]:
    """The archived INCAR as an ordered key -> raw-value map."""
    out: dict[str, str] = {}
    for line in _read_gz(ARCHIVE / "INCAR.gz").splitlines():
        key, sep, value = line.partition("=")
        if sep and key.strip() and not key.strip().startswith(("#", "!")):
            out[key.strip()] = value.strip()
    return out


def build_variant(label: str, magmom: str, isym: int, note: str, incar: dict[str, str]) -> Path:
    """Write one variant directory; returns its path."""
    target = WORK / label
    target.mkdir(parents=True, exist_ok=True)

    with gzip.open(ARCHIVE / "CONTCAR.gz", "rt", errors="replace") as src:
        (target / "POSCAR").write_text(src.read(), encoding="utf-8")
    with gzip.open(ARCHIVE / "POTCAR.gz", "rb") as src:
        (target / "POTCAR").write_bytes(src.read())
    with gzip.open(ARCHIVE / "KPOINTS.gz", "rt", errors="replace") as src:
        (target / "KPOINTS").write_text(src.read(), encoding="utf-8")

    # Start from the archived INCAR, then change only what the gate needs:
    # fixed cell (ISIF=2), ionic relaxation at that cell, and the spin start.
    variant = dict(incar)
    variant.update(
        {
            "ISIF": "2",
            "IBRION": "2",
            "NSW": "40",
            "EDIFFG": "-0.02",
            "ISPIN": "2",
            "MAGMOM": magmom,
            "ISYM": str(isym),
            # Pinned: VASP otherwise auto-derives NBANDS from the moment
            # pattern (24 / 30 / 36 for nm / fm3 / fm5), so equal cells would
            # still be compared in different bases.
            "NBANDS": str(FIXED_NBANDS),
        }
    )
    order = [
        "SYSTEM", "ENCUT", "PREC", "GGA", "ALGO", "EDIFF", "EDIFFG", "NELM",
        "NELMIN", "NELMDL", "ISMEAR", "SIGMA", "ISPIN", "MAGMOM", "ISYM",
        "IBRION", "ISIF", "NSW", "POTIM", "ISTART", "ICHARG", "NBANDS", "LREAL",
        "LORBIT", "LWAVE", "LCHARG", "LVTOT", "LAECHG", "LELF", "LMIXTAU",
        "KPAR", "NCORE",
    ]
    seen = set()
    lines = [f"SYSTEM = {ENDPOINT} gate2 {label}"]
    seen.add("SYSTEM")
    for key in order[1:]:
        if key in variant:
            lines.append(f"{key} = {variant[key]}")
            seen.add(key)
    for key, value in variant.items():
        if key not in seen:
            lines.append(f"{key} = {value}")
    (target / "INCAR").write_text("\n".join(lines) + "\n", encoding="utf-8")

    (target / "variant.json").write_text(
        json.dumps(
            {"label": label, "magmom": magmom, "isym": isym, "note": note,
             "isif": 2, "cell": "archived CONTCAR (same volume for every variant)"},
            indent=2,
        ),
        encoding="utf-8",
    )
    return target


def write_submit_script() -> Path:
    script = WORK / "submit-gate2.sh"
    variant_list = " ".join(label for label, *_ in VARIANTS)
    script.write_text(
        f"""#!/bin/bash
#SBATCH --job-name=gate2-FCC-Al-Cr
#SBATCH --partition=partCPU
#SBATCH --nodelist=429e
#SBATCH --nodes=1
#SBATCH --ntasks=48
#SBATCH --mem=180G
#SBATCH --time=04:00:00
#SBATCH --output={LOGS}/gate2-FCC-Al-Cr.log

set -u
. /etc/profile.d/modules.sh
module purge
module load vasp-cpu
ulimit -s unlimited
export OMP_NUM_THREADS=1

cd {WORK}
for v in {variant_list}; do
  echo "=== $v $(date) ==="
  ( cd "$v" && srun vasp_std > vasp.out 2> std_err.txt )
  echo "=== $v exit=$? $(date) ==="
done
""",
        encoding="utf-8",
    )
    script.chmod(0o755)
    return script


def report() -> None:
    """Print the same-volume comparison from the finished runs."""
    rows = []
    for label, *_ in VARIANTS:
        outcar = WORK / label / "OUTCAR"
        if not outcar.is_file():
            rows.append((label, None, None, "no OUTCAR"))
            continue
        text = outcar.read_text(errors="replace")
        energies = re.findall(r"free  energy   TOTEN  =\s+(-?\d+\.\d+)", text)
        if not energies:
            rows.append((label, None, None, "no TOTEN"))
            continue
        energy = float(energies[-1])
        tail = text[text.rfind("magnetization (x)"):][:600]
        moments = []
        for line in tail.splitlines():
            parts = line.split()
            if len(parts) >= 5 and parts[0].isdigit():
                try:
                    moments.append(float(parts[4]))
                except ValueError:
                    pass
        converged = "reached required accuracy" in text
        nk = re.search(r"NKPTS =\s*(\d+)", text)
        nb = re.search(r"NBANDS=\s*(\d+)", text)
        rows.append(
            (label, energy, moments,
             f"{'conv' if converged else 'NOT conv'} nk={nk.group(1) if nk else '?'}"
             f" nb={nb.group(1) if nb else '?'}")
        )

    nm = next((r for r in rows if r[0] == "nm" and r[1] is not None), None)
    print(f"{'variant':<12}{'E (eV)':>14}{'dE vs nm':>12}{'meV/atom':>11}  {'moments (muB)':<34} status")
    for label, energy, moments, status in rows:
        if energy is None:
            print(f"{label:<12}{'-':>14}{'-':>12}{'-':>11}  {'-':<34} {status}")
            continue
        if nm is not None and label != "nm":
            delta = energy - nm[1]
            per_atom = 1e3 * delta / 4.0
            delta_s, per_atom_s = f"{delta:+.4f}", f"{per_atom:+.2f}"
        else:
            delta_s, per_atom_s = "", ""
        mom_s = ", ".join(f"{m:+.3f}" for m in (moments or []))
        print(f"{label:<12}{energy:>14.6f}{delta_s:>12}{per_atom_s:>11}  {mom_s:<34} {status}")
    print()
    sampling = {(r[3].split("nk=")[-1].split()[0], r[3].split("nb=")[-1]) for r in rows if r[1] is not None}
    if len(sampling) > 1:
        print(f"!! INVALID COMPARISON: k-points/NBANDS differ across variants: {sorted(sampling)}")
        print()
    print("Interpretation: a variant with max|m| > 0.5 muB AND dE < 0 is a magnetic")
    print("ground state at this volume -> FCC-Al-Cr-4 is magnetic, needs TB2J.")
    print("If every magnetic variant is >= nm in energy, or collapses to ~0 muB,")
    print("the endpoint is nonmagnetic at this volume -> no TC/BMAGN.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()

    if args.report:
        report()
        return

    if not ARCHIVE.is_dir():
        raise SystemExit(f"archived run not found: {ARCHIVE}")
    incar = _archived_incar()
    WORK.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)

    print(f"archived cell : {ARCHIVE}")
    print(f"archived INCAR: ENCUT={incar.get('ENCUT')} EDIFF={incar.get('EDIFF')} "
          f"ISMEAR={incar.get('ISMEAR')} SIGMA={incar.get('SIGMA')} ISYM={incar.get('ISYM')}")
    print(f"work root     : {WORK}")
    print()
    for label, magmom, isym, note in VARIANTS:
        path = build_variant(label, magmom, isym, note, incar)
        print(f"  built {path.relative_to(ROOT)}  MAGMOM={magmom!r} ISYM={isym}  ({note})")

    script = write_submit_script()
    print(f"\nsubmit script : {script.relative_to(ROOT)}")

    (WORK / "manifest.json").write_text(
        json.dumps(
            {
                "endpoint": ENDPOINT,
                "archive": str(ARCHIVE.relative_to(ROOT)),
                "archived_incar": incar,
                "cell": "archived CONTCAR (same volume for every variant)",
                "isif": 2,
                "variants": [
                    {"label": l, "magmom": m, "isym": s, "note": n}
                    for l, m, s, n in VARIANTS
                ],
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    if args.submit:
        result = subprocess.run(
            ["sbatch", "--parsable", str(script)], capture_output=True, text=True
        )
        print(f"\nsbatch: rc={result.returncode} {result.stdout.strip()} {result.stderr.strip()}")
    elif args.dry_run:
        print("\ndry run: inputs built, nothing submitted (use --submit)")
    else:
        print(f"\ninputs built. submit with: sbatch {script}")


if __name__ == "__main__":
    main()
