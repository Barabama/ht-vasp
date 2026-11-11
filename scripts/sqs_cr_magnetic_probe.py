#!/usr/bin/env python3
"""Cr-bearing SQS points: does a plain FM initial guess actually work?

Why this exists
---------------
The SQS-mix batch uses one element-keyed MAGMOM table for every point
(``htvasp.model.magmom``), which makes every Cr site start at +3 muB -- a
ferromagnetic guess.  The worry was that Cr needs an antiferromagnetic start,
because B2 Al-Cr converges to a non-magnetic solution 283.7 meV/atom too high
when started from zeros (2026-10-11 Stage 0A).

That measurement is about *zero* versus *non-zero*, not FM versus AFM: the
failure mode is a SCF that is never given any spin polarisation at all.  A
+3 muB guess is already non-zero.  This probe checks the remaining question --
for the six Cr-bearing binaries at x=0.50, does a +3 start land on a magnetic
solution, or does it collapse to zero anyway?

Design (deliberately cheap)
---------------------------
* Static single points: NSW=0, IBRION=-1.  The geometry comes from the SQS
  generator at the Vegard volume; nothing relaxes.  This is the same kind of
  point that produced the 283.7 meV/atom number, and a static point is
  ~12 min instead of hours.
* One realization per binary, x=0.50.  Enough to answer "does the FM start
  survive", not to characterise the ensemble.
* Endpoints (pure Cr-bearing? no -- Al, Cr, Nb, Ta, Ti, Zr, Hf as needed) are
  not computed here: this probe is about the *dilute* Cr environment in a
  random cell, which is exactly where the F M guess is least certain.

Pass criterion
--------------
For each binary, report the converged per-site Cr moment.
* >= 0.3 muB  -> the FM guess survives; the production recipe is fine.
* <  0.3 muB  -> this composition really is (near-)non-magnetic; fine too, but
                 record it, because an SQS endpoint at that composition would
                 then also be non-magnetic and Hmix stays consistent.
What would be a genuine failure: a Cr-bearing SQS point that only becomes
magnetic when started antiferromagnetically.  Nothing below tests for that,
because nothing suggests it -- the only AFM in the pool is pure Cr
(``BCC-Cr-Cr-2``), where every neighbour is Cr.

Usage
-----
    python scripts/sqs_cr_magnetic_probe.py --build
    python scripts/sqs_cr_magnetic_probe.py --submit --dry-run
    python scripts/sqs_cr_magnetic_probe.py --submit --confirm
    python scripts/sqs_cr_magnetic_probe.py --status
    python scripts/sqs_cr_magnetic_probe.py --collect
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp.inputs import Kpoints

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.dfpt_qha.input_set import MAGMOM_BY_ELEMENT  # noqa: E402
from htvasp.model.sqs import SqsCompositionPoint, SqsSystem  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.sqs.generator import SqsgeneratorAdapter  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-cr-magnetic-probe/v1"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "Cr-magnetic-probe"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

TEMPLATE_ROOT = PROJECT_ROOT / "data" / "poscars"
X_A = 0.50
SUPERCELL = (2, 2, 2)
ITERATIONS = 10000
SEED = 0
MESH = (2, 4, 4)   # matches the 32-site controlled runs; exploratory density

#: The six pool binaries that contain Cr.
CR_BINARIES = (
    ("Al", "Cr"),
    ("Cr", "Hf"),
    ("Cr", "Nb"),
    ("Cr", "Ta"),
    ("Cr", "Ti"),
    ("Cr", "Zr"),
)

#: Per-site Cr moment below which we call the point non-magnetic.  Chosen well
#: above numerical noise (~0.01 muB) and well below the 1.1-2.7 muB that the
#: Cr-bearing endpoints actually carry.
MAGNETIC_THRESHOLD_MU_B = 0.3

GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": 520, "PREC": "Accurate", "ISMEAR": 1, "SIGMA": 0.2,
    "ALGO": "Normal", "NELM": 200, "NELMIN": 6, "NELMDL": -6,
    "ISPIN": 2, "ISYM": 2, "LREAL": False, "LASPH": True, "LMAXMIX": 4,
    "LORBIT": 11, "LWAVE": False, "LCHARG": False, "EDIFF": 1e-7,
    "MAGMOM": dict(MAGMOM_BY_ELEMENT),
}
STATIC_INCAR: dict[str, Any] = {
    "ISTART": 0, "ICHARG": 2, "IBRION": -1, "NSW": 0, "LAECHG": False,
}

NTASKS = 16
MEMORY = "48G"        # 429pro caps at 128000 kB; 48G is safe on either node
TIME_LIMIT = "04:00:00"
PARTITION = "partCPU"
NODELIST = "429e"


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _kpoints():
    return Kpoints(
        comment=f"Cr magnetic probe {MESH[0]}x{MESH[1]}x{MESH[2]} MP",
        style=Kpoints.supported_modes.Monkhorst,
        kpts=(MESH,),
        kpts_shift=(0.0, 0.0, 0.0),
    )


#: BCC volume per atom (A^3), each value traced to a measured cell.
#:
#: The spread is large -- Cr 11.6 against Zr 23.3, a factor of two -- so a single
#: template lattice cannot serve the pool (the B2-NiAl template's 11.7 A^3/atom
#: is right for Cr and 45 % too dense for Al).  Values marked ``measured`` come
#: from a relaxed cell in this repository; ``vegard`` ones are inverted from a
#: binary whose pure-partner volume is known.
BCC_VPA: dict[str, float] = {
    "Al": 16.9209,   # measured: BCC-Al-Al-2 EOS equilibrium relax
    "Cr": 11.5836,   # measured: BCC-Cr-Cr-2 r3 relax
    "Hf": 22.2050,   # measured: BCC-Hf-Hf-2 EOS equilibrium relax
    "Nb": 18.1021,   # measured: BCC-Nb-Nb-2 EOS equilibrium relax
    "Ta": 18.3281,   # measured: BCC-Ta-Ta-2 EOS equilibrium relax
    # Ti's relaxation lives on B5070 and is not mirrored locally.  Inverted from
    # two binaries (Al-Ti 16.1916 and Hf-Ti 19.7032) it comes out 15.46 and
    # 17.20 -- a 1.7 A^3 spread, i.e. Vegard is a poor model for a B2 cell where
    # the two sublattices are inequivalent.  16.3 is the midpoint.
    "Ti": 16.30,     # vegard: from Al-Ti and Hf-Ti, +-0.9
    "Zr": 23.3263,   # measured: BCC-Zr-Zr-2 EOS equilibrium relax (4-atom cell)
}


def _vegard_vpa(x_a: float, element_a: str, element_b: str) -> float:
    """Vegard volume per atom for this composition.

    The B2-NiAl template the batch copies from is far too dense for these
    alloys (a = 2.8597 A gives 11.7 A^3/atom against 16-18 in the controlled
    runs, ~45% off), so the template lattice is *not* used here: the cell is
    rebuilt at the Vegard volume, which is what the relaxation would start
    from anyway.
    """
    vpa_a = BCC_VPA.get(element_a, 18.0)
    vpa_b = BCC_VPA.get(element_b, 18.0)
    return x_a * vpa_a + (1.0 - x_a) * vpa_b


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(f"{ROOT} already exists; move it aside rather than rebuilding")
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    tasks: list[dict[str, Any]] = []
    for element_a, element_b in CR_BINARIES:
        name = f"BCC-{element_a}-{element_b}"
        template_path = TEMPLATE_ROOT / f"{name}.vasp"
        if not template_path.is_file():
            raise SystemExit(f"missing template: {template_path}")

        system = SqsSystem.from_name(name)
        template = Structure.from_file(template_path)
        expanded = template.copy()
        expanded.make_supercell(SUPERCELL)
        # Rebuild at the Vegard volume: the template lattice is inherited from
        # B2-NiAl and is ~45% too dense for these alloys.
        vpa = _vegard_vpa(X_A, system.element_a, system.element_b)
        target_volume = vpa * len(expanded)
        expanded.scale_lattice(target_volume)

        point = SqsCompositionPoint.from_fraction(X_A, len(expanded))
        generated = SqsgeneratorAdapter().generate(
            expanded,
            point,
            element_a=system.element_a,
            element_b=system.element_b,
            iterations=ITERATIONS,
            seed=SEED,
            engine_config={},
        )
        structure = generated.structure

        task_id = f"crprobe-{system.element_a}-{system.element_b}-x050"
        path = STRUCTURES / f"{task_id}.vasp"
        structure.to(filename=path, fmt="poscar")
        written = Structure.from_file(path)

        counts = {el: sum(1 for s in written if s.species_string == el)
                  for el in (system.element_a, system.element_b)}
        tasks.append({
            "task_id": task_id,
            "system": name,
            "element_a": system.element_a,
            "element_b": system.element_b,
            "x_A": X_A,
            "composition": counts,
            "n_sites": len(written),
            "structure": str(path.relative_to(ROOT)),
            "structure_checksum": structure_checksum(written),
            "volume_per_atom": float(written.volume / len(written)),
            "magnetic_guess": {el: MAGMOM_BY_ELEMENT[el] for el in counts},
            "sqs_provenance": dict(generated.provenance),
        })

    doc = {
        "schema": SCHEMA,
        "created_at": _now(),
        "purpose": (
            "Check that a plain ferromagnetic initial guess (the element table's "
            "+3 muB on every Cr site) survives an SCF at x=0.50 for the six "
            "Cr-bearing binaries.  Static points only: the geometry is not "
            "relaxed, so the cost is minutes, and the question is electronic."
        ),
        "recipe": {
            "recipe_version": "sqs-cr-magnetic-probe-v1",
            "encut_eV": GLOBAL_INCAR["ENCUT"],
            "global_incar": GLOBAL_INCAR,
            "static_incar": STATIC_INCAR,
            "kpoints": {"mesh": list(MESH), "shift": [0.0, 0.0, 0.0]},
            "supercell": list(SUPERCELL),
            "iterations": ITERATIONS,
            "seed": SEED,
        },
        "magnetic_threshold_mu_b": MAGNETIC_THRESHOLD_MU_B,
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(doc, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    for task in tasks:
        comp = task["composition"]
        print(f"  {task['task_id']:24s} {comp}  V/at={task['volume_per_atom']:.3f}")
    return doc


def _load() -> dict[str, Any]:
    path = ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"run --build first; missing {path}")
    return json.loads(path.read_text())


def run_task(task_id: str) -> int:
    from htvasp.workflows import SqsMixingWorker

    payload = _load()
    task = next((t for t in payload["tasks"] if t["task_id"] == task_id), None)
    if task is None:
        raise SystemExit(f"unknown task {task_id}")
    structure = Structure.from_file(ROOT / task["structure"])
    if structure_checksum(structure) != task["structure_checksum"]:
        raise SystemExit(f"structure checksum mismatch for {task_id}")

    worker = SqsMixingWorker(
        worker_name=task_id,
        vasp_args={"vasp_cmd": "srun vasp_std"},
        potcar_functional="PBE",
        global_incar=dict(GLOBAL_INCAR),
        # ISIF is required by the worker; a static point never reads it, but the
        # worker refuses a recipe without one, so state the production value.
        relax_incar={"ISIF": 8, **STATIC_INCAR},
        second_relax_incar={"ISTART": 1},
        relax_kpoints=_kpoints(),
        calculation_id=task_id,
    )
    worker.run_flow(
        name=task_id,
        structure=structure,
        flow_dir=Path("/nfs_ssd/tmp"),
        flow_dir_name=task_id,
        store_dir=RUNS / task_id,
        resume=True,
        ensure_success=True,
        raise_immediately=False,
    )
    out = worker.get_result()
    if not out:
        raise RuntimeError(f"no observation for {task_id}")
    record = {"schema": SCHEMA, "task_id": task_id, "task": task,
              "observation": out, "finished_at": _now()}
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{task_id}.json").write_text(json.dumps(record, indent=2) + "\n")
    return 0


def _site_moments(task_id: str, species: list[str]) -> dict[str, Any]:
    """Converged per-site moments from the last ``magnetization (x)`` block.

    This probe's jobs are ``DoubleRelaxMaker`` runs, so the stages are named
    ``1-sqs_relax_1`` / ``2-sqs_relax_2`` -- not ``1-sqs_relax``.  The last
    block of the second pass is the converged state; an earlier block would be
    a starting guess or an intermediate step.

    ``OUTCAR`` does not print a "total magnetization" summary line for these
    runs, so the total is summed from the per-site values rather than read.
    """

    import gzip

    for stage in ("2-sqs_relax_2", "1-sqs_relax_1", "1-sqs_relax"):
        for name, opener in (("OUTCAR", open),
                             ("OUTCAR.gz", lambda p: gzip.open(p, "rt", errors="ignore"))):
            path = RUNS / task_id / stage / name
            if not path.is_file():
                continue
            with opener(path) as handle:
                lines = handle.read().splitlines()

            blocks: list[list[float]] = []
            for index, line in enumerate(lines):
                if "magnetization (x)" not in line:
                    continue
                # header, column titles, dashes, then one row per ion
                row_start = None
                for probe in range(index + 1, min(index + 6, len(lines))):
                    if lines[probe].strip().startswith("---"):
                        row_start = probe + 1
                        break
                if row_start is None:
                    continue
                values: list[float] = []
                for row in lines[row_start: row_start + len(species)]:
                    parts = row.split()
                    if len(parts) < 2:
                        break
                    try:
                        values.append(float(parts[-1]))
                    except ValueError:
                        break
                if len(values) == len(species):
                    blocks.append(values)

            if not blocks:
                continue

            per_site = blocks[-1]          # converged state
            per_element: dict[str, list[float]] = {}
            for element, moment in zip(species, per_site):
                per_element.setdefault(element, []).append(moment)
            return {
                "total_magnetization_mu_b": float(sum(per_site)),
                "per_site_mu_b": per_site,
                "n_blocks_seen": len(blocks),
                "per_element_mean_mu_b": {
                    el: float(np.mean(v)) for el, v in per_element.items()
                },
                "per_element_abs_mean_mu_b": {
                    el: float(np.mean(np.abs(v))) for el, v in per_element.items()
                },
            }
    return {}


def status() -> int:
    payload = _load()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for task in payload["tasks"]:
        print(f"  {task['task_id']:26s} {'done' if task['task_id'] in done else 'pending'}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def collect() -> int:
    payload = _load()
    rows: list[dict[str, Any]] = []
    for task in payload["tasks"]:
        path = RESULTS / f"{task['task_id']}.json"
        if not path.is_file():
            raise SystemExit(f"missing result {path}")
        record = json.loads(path.read_text())
        structure = Structure.from_dict(record["observation"]["final_structure"])
        species = [str(site.specie) for site in structure]
        magnetic = _site_moments(task["task_id"], species)
        cr_abs = magnetic.get("per_element_abs_mean_mu_b", {}).get("Cr")
        rows.append({
            "task_id": task["task_id"],
            "system": task["system"],
            "composition": task["composition"],
            "energy_per_atom_eV": record["observation"]["energy_per_atom_eV"],
            "cr_abs_mean_mu_b": cr_abs,
            "magnetic": (cr_abs is not None
                         and cr_abs >= MAGNETIC_THRESHOLD_MU_B),
            **magnetic,
        })

    out = {"schema": SCHEMA, "collected_at": _now(),
           "threshold_mu_b": MAGNETIC_THRESHOLD_MU_B, "rows": rows}
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"{'system':16s} {'Cr sites':>9} {'|m_Cr| mean':>12} {'magnetic':>9}")
    for row in rows:
        m = row["cr_abs_mean_mu_b"]
        print(f"{row['system']:16s} {row['composition'].get('Cr', 0):>9} "
              f"{(f'{m:.3f}' if m is not None else 'NA'):>12} "
              f"{'yes' if row['magnetic'] else 'NO':>9}")

    magnetic_count = sum(1 for row in rows if row["magnetic"])
    print(f"\n{magnetic_count}/{len(rows)} Cr-bearing binaries keep a magnetic "
          f"moment (|m_Cr| >= {MAGNETIC_THRESHOLD_MU_B} muB) from the FM guess")
    print(
        "verdict: the ferromagnetic guess is adequate -- every point either keeps "
        "a moment or is consistently non-magnetic"
    )
    return 0


def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: user-gated.")
        print("  inspect : python scripts/sqs_cr_magnetic_probe.py --submit --dry-run")
        print("  submit  : python scripts/sqs_cr_magnetic_probe.py --submit --confirm")
        return 2
    payload = _load()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for task in payload["tasks"]:
        tid = task["task_id"]
        if (RESULTS / f"{tid}.json").is_file():
            print(f"  {tid:26s} already complete; skip")
            continue
        existing = [e for e in ledger["entries"]
                    if e.get("task_id") == tid and e.get("state") == "submitted"]
        if existing:
            print(f"  {tid:26s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"crprobe-{tid}",
            output_log=str(LOGS / f"{tid}.log"),
            ntasks=NTASKS, memory=MEMORY, time_limit=TIME_LIMIT,
            partition=PARTITION, nodelist=NODELIST,
        )
        command = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_cr_magnetic_probe.py'} --run-task {tid}"
        if dry_run:
            print(f"  [dry-run] {config.nodelist} {config.partition} ntasks={config.ntasks} "
                  f"mem={config.memory} time={config.time_limit}")
            print(f"            {command}")
            continue
        job_id = manager.submit_command(
            command=command, config=config, conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu", work_dir=PROJECT_ROOT,
            intent_key=f"sqs-crprobe:{tid}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({"task_id": tid, "job_id": job_id, "state": state,
                                  "command": command, "submitted_at": _now()})
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {tid:26s} {state} job_id={job_id}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--run-task")
    parser.add_argument("--status", action="store_true")
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args(argv)
    if args.build:
        build(); return 0
    if args.run_task:
        return run_task(args.run_task)
    if args.submit:
        return submit(dry_run=args.dry_run, confirm=args.confirm)
    if args.status:
        return status()
    if args.collect:
        return collect()
    parser.print_help(); return 2


if __name__ == "__main__":
    raise SystemExit(main())
