#!/usr/bin/env python3
"""Second SQS realization per Cr binary: does the sublattice rule survive?

Why
---
The first realization (``scripts/sqs_cr_magnetic_probe.py``) converged from a
ferromagnetic guess to a *staggered* state in all four magnetic binaries, and a
free check (``scripts/check_afm_sublattice.py``) found the sign pattern is
exactly the bcc A/B sublattice -- 4/4.  Two things could still be coincidence:

1. Each system's A/B occupancy is fixed by *its own* random arrangement
   (Al-Cr has 3 Cr on A and 5 on B, Cr-Ti has 5 and 3, ...).  With only one
   realization per system, "signs follow the sublattice" could be one lucky
   arrangement per system.
2. The sublattice rule was read off the geometry *after* seeing the moments.
   A second realization with a *different* A/B split tests it predictively.

This probe therefore:
* draws a genuinely different realization for each binary,
* computes each Cr site's sublattice from geometry alone,
* predicts the sign pattern from that assignment,
* and compares prediction against the converged moments.

Design
------
Same recipe as the first probe (static single points, ISIF never exercised,
ENCUT 520, EDIFF 1e-7, element MAGMOM table).  Only the SQS seed/realization
differs, plus an explicit check that the new structure is NOT the same as the
first one.

Cost
----
Measured on the first realization: 4-12 min per point at 16 cores.  Six points,
so well under an hour of node time even serially.

Usage
-----
    python scripts/sqs_cr_realization2.py --build
    python scripts/sqs_cr_realization2.py --submit --dry-run
    python scripts/sqs_cr_realization2.py --submit --confirm
    python scripts/sqs_cr_realization2.py --status
    python scripts/sqs_cr_realization2.py --collect
"""

from __future__ import annotations

import argparse
import gzip
import json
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
from htvasp.model.sqs import SqsCompositionPoint  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.sqs.generator import SqsgeneratorAdapter  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-cr-realization2/v1"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "Cr-realization2"
FIRST_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "Cr-magnetic-probe"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"
TEMPLATE_ROOT = PROJECT_ROOT / "data" / "poscars"

X_A = 0.50
SUPERCELL = (2, 2, 2)
ITERATIONS = 10000
MESH = (2, 4, 4)

#: BCC volume per atom, measured (see the first probe's docstring for sources).
BCC_VPA: dict[str, float] = {
    "Al": 16.9209, "Cr": 11.5836, "Hf": 22.2050, "Nb": 18.1021,
    "Ta": 18.3281, "Ti": 16.30, "Zr": 23.3263,
}

CR_BINARIES = (
    ("Al", "Cr"), ("Cr", "Hf"), ("Cr", "Nb"),
    ("Cr", "Ta"), ("Cr", "Ti"), ("Cr", "Zr"),
)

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
MEMORY = "48G"
TIME_LIMIT = "04:00:00"
PARTITION = "partCPU"
NODELIST = "429e"


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _kpoints():
    return Kpoints(
        comment=f"Cr realization-2 {MESH[0]}x{MESH[1]}x{MESH[2]} MP",
        style=Kpoints.supported_modes.Monkhorst,
        kpts=(MESH,),
        kpts_shift=(0.0, 0.0, 0.0),
    )


def _sublattice(frac) -> str:
    """A = corner-type (frac*4 all even), B = body-centre-type (all odd)."""

    scaled = np.round(np.asarray(frac) * 4).astype(int) % 2
    if all(v == 0 for v in scaled):
        return "A"
    if all(v == 1 for v in scaled):
        return "B"
    return "?"


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(f"{ROOT} already exists; move it aside rather than rebuilding")
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    first_tasks = {t["system"]: t for t in
                   json.loads((FIRST_ROOT / "tasks.json").read_text())["tasks"]}
    first_checksums = {name: t["structure_checksum"] for name, t in first_tasks.items()}

    tasks: list[dict[str, Any]] = []
    for element_a, element_b in CR_BINARIES:
        name = f"BCC-{element_a}-{element_b}"
        template = Structure.from_file(TEMPLATE_ROOT / f"{name}.vasp")
        expanded = template.copy()
        expanded.make_supercell(SUPERCELL)
        vpa = X_A * BCC_VPA[element_a] + (1 - X_A) * BCC_VPA[element_b]
        expanded.scale_lattice(vpa * len(expanded))

        point = SqsCompositionPoint.from_fraction(X_A, len(expanded))
        adapter = SqsgeneratorAdapter()

        # Draw a realization that is genuinely different from the first probe's.
        # The engine has no seed key (see the controlled-rerun notes), so ask
        # repeatedly and keep the first structure whose checksum differs.
        chosen = None
        for attempt in range(20):
            generated = adapter.generate(
                expanded, point,
                element_a=element_a, element_b=element_b,
                iterations=ITERATIONS, seed=attempt, engine_config={},
            )
            candidate = generated.structure
            reference = Structure.from_file(FIRST_ROOT / first_tasks[name]["structure"])
            if structure_checksum(candidate) != first_checksums[name]:
                chosen = (candidate, generated.provenance, attempt, reference)
                break
        if chosen is None:
            raise SystemExit(f"could not draw a distinct realization for {name}")
        structure, provenance, attempt, first_structure = chosen

        task_id = f"crreal2-{element_a}-{element_b}-x050"
        path = STRUCTURES / f"{task_id}.vasp"
        structure.to(filename=path, fmt="poscar")
        written = Structure.from_file(path)

        prediction = [
            {"site": index, "sublattice": _sublattice(site.frac_coords),
             "element": str(site.specie)}
            for index, site in enumerate(written)
            if str(site.specie) == "Cr"
        ]
        counts = {"A": sum(1 for p in prediction if p["sublattice"] == "A"),
                  "B": sum(1 for p in prediction if p["sublattice"] == "B")}

        # how different is this from the first realization, structurally?
        first_counts = {
            el: sum(1 for s in first_structure if str(s.specie) == el)
            for el in (element_a, element_b)
        }
        tasks.append({
            "task_id": task_id,
            "system": name,
            "element_a": element_a,
            "element_b": element_b,
            "x_A": X_A,
            "n_sites": len(written),
            "structure": str(path.relative_to(ROOT)),
            "structure_checksum": structure_checksum(written),
            "volume_per_atom": float(written.volume / len(written)),
            "attempts_used": attempt + 1,
            "cr_sublattice_counts": counts,
            "sublattice_prediction": prediction,
            "first_realization_checksum": first_checksums[name],
        })

    doc = {
        "schema": SCHEMA,
        "created_at": _now(),
        "purpose": (
            "Second realization per Cr binary, to test whether the staggered sign "
            "pattern follows the bcc A/B sublattice predictively rather than by "
            "coincidence in one arrangement."
        ),
        "recipe": {
            "recipe_version": "sqs-cr-realization2-v1",
            "global_incar": GLOBAL_INCAR,
            "static_incar": STATIC_INCAR,
            "kpoints": {"mesh": list(MESH), "shift": [0.0, 0.0, 0.0]},
            "supercell": list(SUPERCELL),
            "iterations": ITERATIONS,
        },
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(doc, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    for task in tasks:
        print(f"  {task['task_id']:22s} Cr on A/B = "
              f"{task['cr_sublattice_counts']['A']}/"
              f"{task['cr_sublattice_counts']['B']}  "
              f"V/at={task['volume_per_atom']:.3f}  draws={task['attempts_used']}")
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


def _last_moment_block(task_id: str, n_sites: int) -> list[float] | None:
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
            if blocks:
                return blocks[-1]
    return None


def status() -> int:
    payload = _load()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for task in payload["tasks"]:
        print(f"  {task['task_id']:22s} {'done' if task['task_id'] in done else 'pending'}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def collect() -> int:
    payload = _load()
    comparison = json.loads((FIRST_ROOT / "comparison.json").read_text())
    first_by_system = {row["system"]: row for row in comparison["rows"]}

    rows: list[dict[str, Any]] = []
    for task in payload["tasks"]:
        path = RESULTS / f"{task['task_id']}.json"
        if not path.is_file():
            raise SystemExit(f"missing result {path}")
        record = json.loads(path.read_text())
        structure = Structure.from_dict(record["observation"]["final_structure"])
        species = [str(site.specie) for site in structure]
        moments = _last_moment_block(task["task_id"], len(species))
        if moments is None:
            raise SystemExit(f"no moment block for {task['task_id']}")

        cr_sites = [
            {"site": index, "sublattice": _sublattice(structure[index].frac_coords),
             "moment": moments[index]}
            for index, element in enumerate(species) if element == "Cr"
        ]
        by_slab: dict[str, list[float]] = {"A": [], "B": []}
        for entry in cr_sites:
            if entry["sublattice"] in by_slab:
                by_slab[entry["sublattice"]].append(entry["moment"])

        magnetic = max(abs(entry["moment"]) for entry in cr_sites) > 0.3

        def sign_of(values: list[float]) -> str:
            if not values:
                return "-"
            if all(v > 0 for v in values):
                return "+"
            if all(v < 0 for v in values):
                return "-"
            return "mixed"

        sign_a, sign_b = sign_of(by_slab["A"]), sign_of(by_slab["B"])
        rule_holds = (magnetic and sign_a in "+-" and sign_b in "+-"
                      and sign_a != sign_b)
        first = first_by_system.get(task["system"], {})
        first_signs = ""
        if first.get("per_site_mu_b"):
            magnetic_sites = [v for v in first["per_site_mu_b"] if abs(v) > 0.5]
            first_signs = "".join("+" if v > 0 else "-" for v in magnetic_sites)

        rows.append({
            "task_id": task["task_id"],
            "system": task["system"],
            "energy_per_atom_eV": record["observation"]["energy_per_atom_eV"],
            "cr_sublattice_counts": task["cr_sublattice_counts"],
            "magnetic": magnetic,
            "sign_A": sign_a,
            "sign_B": sign_b,
            "rule_holds": rule_holds,
            "cr_sites": cr_sites,
            "first_realization_abs_mean": first.get("cr_abs_mean_mu_b"),
            "first_realization_signs": first_signs,
        })

    out = {"schema": SCHEMA, "collected_at": _now(), "rows": rows}
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"{'system':14s} {'Cr A/B':>7} {'magnetic':>9} {'sign A':>7} {'sign B':>7} "
          f"{'rule':>6}   realization 1 vs 2")
    for row in rows:
        counts = row["cr_sublattice_counts"]
        first_signs = row["first_realization_signs"] or "-"
        second_signs = "".join("+" if e["moment"] > 0 else "-"
                               for e in row["cr_sites"] if abs(e["moment"]) > 0.3)
        print(f"{row['system']:14s} {counts['A']:>3}/{counts['B']:<3} "
              f"{'yes' if row['magnetic'] else 'NO':>9} "
              f"{row['sign_A']:>7} {row['sign_B']:>7} "
              f"{'OK' if row['rule_holds'] else 'FAIL':>6}   "
              f"{first_signs} -> {second_signs}")

    checked = [row for row in rows if row["magnetic"]]
    held = [row for row in checked if row["rule_holds"]]
    print(f"\nsublattice rule holds in {len(held)}/{len(checked)} magnetic systems "
          f"on the second realization")
    if len(checked) != 4:
        print(f"note: {4 - len(checked)} of the 4 previously magnetic systems "
              f"are non-magnetic here")
    return 0


def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: user-gated.")
        print("  inspect : python scripts/sqs_cr_realization2.py --submit --dry-run")
        print("  submit  : python scripts/sqs_cr_realization2.py --submit --confirm")
        return 2
    payload = _load()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for task in payload["tasks"]:
        tid = task["task_id"]
        if (RESULTS / f"{tid}.json").is_file():
            print(f"  {tid:22s} already complete; skip")
            continue
        existing = [e for e in ledger["entries"]
                    if e.get("task_id") == tid and e.get("state") == "submitted"]
        if existing:
            print(f"  {tid:22s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"crreal2-{tid}",
            output_log=str(LOGS / f"{tid}.log"),
            ntasks=NTASKS, memory=MEMORY, time_limit=TIME_LIMIT,
            partition=PARTITION, nodelist=NODELIST,
        )
        command = (f"{sys.executable} "
                   f"{PROJECT_ROOT / 'scripts' / 'sqs_cr_realization2.py'} --run-task {tid}")
        if dry_run:
            print(f"  [dry-run] {config.nodelist} {config.partition} ntasks={config.ntasks} "
                  f"mem={config.memory} time={config.time_limit}")
            print(f"            {command}")
            continue
        job_id = manager.submit_command(
            command=command, config=config, conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu", work_dir=PROJECT_ROOT,
            intent_key=f"sqs-crreal2:{tid}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({"task_id": tid, "job_id": job_id, "state": state,
                                  "command": command, "submitted_at": _now()})
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {tid:22s} {state} job_id={job_id}")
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
