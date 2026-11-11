#!/usr/bin/env python
"""Controlled BCC-Al-Nb SQS re-run: Vegard start, fixed k-mesh, ISIF=3 vs 8.

NOTE (main_sqs-v4): the flow these scripts drove was ``Relax -> Static``; the
worker now runs ``Relax -> Relax``.  The ``static_incar`` / ``static_kpoints``
arguments they pass are accepted but ignored (with a warning), because their
archived results are published evidence and rewriting the drivers would rewrite
that provenance for nothing.  A re-run does NOT reproduce the archived numbers:
it relaxes twice instead of running one static point.  Treat the output under
``data/sqs_mixing/`` as the record.

This is an *experiment*, not the production CLI.  It never touches existing
batches and writes only under ``data/sqs_mixing/BCC-Al-Nb-v3-controlled/``.

Why this exists
---------------
The 2026-10-25 audit and the 2026-10-27 ISIF review found that the archived
SQS JSONs were produced from a 2.8597 A B2-AlNi template (41-54% denser than
the relaxed cell), with an ENCUT-400 relaxation against an ENCUT-520 static, a
per-cell automatic k-mesh, ``LREAL=Auto`` and no ISIF comparison.  This driver
re-runs one system (BCC-Al-Nb) with:

  * Vegard start volume from the pool's BCC elemental volumes;
  * ENCUT=520 / PREC=Accurate for both stages;
  * one fixed 4x4x4 Monkhorst-Pack mesh on the 16-site supercell, which is the
    same reciprocal sampling as 8x8x8 on the 2-atom conventional cell (the
    DFPT-QHA recipe);
  * LREAL=False, LASPH=True, LMAXMIX=4, ISYM=2;
  * two independent SQS realizations per composition;
  * ISIF=3 and ISIF=8 started from the *same* structure.

ISIF=3 relaxes ions, shape and volume; ISIF=8 relaxes ions and the isotropic
volume but keeps the cubic shape.  Comparing them is the controlled question
the review asked for.

Usage
-----
    python scripts/sqs_controlled_rerun.py --build
    python scripts/sqs_controlled_rerun.py --submit [--dry-run]
    python scripts/sqs_controlled_rerun.py --run-task <id>
    python scripts/sqs_controlled_rerun.py --status
    python scripts/sqs_controlled_rerun.py --collect
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp.inputs import Kpoints

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.model.sqs import SqsCompositionPoint  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.sqs.generator import SqsgeneratorAdapter  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-controlled-rerun/v1"
SYSTEM = ("Al", "Nb")
SYSTEM_NAME = "BCC-Al-Nb"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v3-controlled"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

# BCC volumes per atom used by scripts/legacy_qha_pool/build_pool_structures.py.
# Al has a looked-up BCC polymorph (mp-998860); Nb is its BCC ground state.
BCC_VPA = {"Al": 16.1160, "Nb": 18.2581}

COMPOSITIONS = (0.25, 0.50, 0.75)
REALIZATIONS = 2
ISIF_VARIANTS = (3, 8)
MESH = 4  # 4x4x4 supercell == 8x8x8 conventional
ITERATIONS = 10000
SEED = 0

# 2x2x2 supercell of the 2-atom bcc basis, in supercell fractional coordinates.
BASE_COORDS = [
    [0.0, 0.0, 0.0], [0.0, 0.0, 0.5], [0.0, 0.5, 0.0], [0.0, 0.5, 0.5],
    [0.5, 0.0, 0.0], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0], [0.5, 0.5, 0.5],
    [0.25, 0.25, 0.25], [0.25, 0.25, 0.75], [0.25, 0.75, 0.25], [0.25, 0.75, 0.75],
    [0.75, 0.25, 0.25], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25], [0.75, 0.75, 0.75],
]
N_SITES = len(BASE_COORDS)

GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": 520,
    "PREC": "Accurate",
    "ISMEAR": 1,
    "SIGMA": 0.2,
    "ALGO": "Normal",
    "NELM": 200,
    "NELMIN": 6,
    "NELMDL": -6,
    "ISPIN": 2,
    "ISYM": 2,
    "LREAL": False,
    "LASPH": True,
    "LMAXMIX": 4,
    "LORBIT": 10,
    "LWAVE": False,
    "LCHARG": False,
    "EDIFF": 1e-6,
    "MAGMOM": {"Al": 0.0, "Nb": 0.0},
}
RELAX_BASE: dict[str, Any] = {"IBRION": 2, "NSW": 200, "POTIM": 0.2, "EDIFFG": -0.05}
STATIC_INCAR: dict[str, Any] = {}

KPOINTS = Kpoints(
    comment=f"controlled SQS {MESH}x{MESH}x{MESH} MP (equiv 8x8x8 conventional)",
    style=Kpoints.supported_modes.Monkhorst,
    kpts=((MESH, MESH, MESH),),
    kpts_shift=(0.0, 0.0, 0.0),
)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _vegard_vpa(x_a: float) -> float:
    return x_a * BCC_VPA["Al"] + (1.0 - x_a) * BCC_VPA["Nb"]


def _supercell(vpa: float) -> Structure:
    a = (N_SITES * vpa) ** (1.0 / 3.0)
    return Structure(Lattice.cubic(a), ["Al"] * N_SITES, BASE_COORDS)


def _recipe() -> dict[str, Any]:
    return {
        "recipe_version": "sqs-controlled-v2",
        "global_incar": GLOBAL_INCAR,
        "relax_incar": RELAX_BASE,
        "static_incar": STATIC_INCAR,
        "isif_variants": list(ISIF_VARIANTS),
        "kpoints": {
            "style": "Monkhorst-Pack",
            "grid": [MESH, MESH, MESH],
            "shift": [0.0, 0.0, 0.0],
            "supercell_equivalent": [2 * MESH, 2 * MESH, 2 * MESH],
        },
        "supercell": [2, 2, 2],
        "n_sites": N_SITES,
        "iterations": ITERATIONS,
        "seed": SEED,
        "seed_applied": False,
        "seed_note": "sqsgenerator 0.5.6 rejects a seed key; realizations are independent calls",
        "bcc_volume_per_atom": BCC_VPA,
    }


def _write_structure(task_id: str, structure: Structure) -> str:
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    path = STRUCTURES / f"{task_id}.vasp"
    structure.to(filename=path, fmt="poscar")
    return str(path.relative_to(ROOT))


def _generate_realizations(x_a: float, count: int) -> list[tuple[Structure, dict[str, Any]]]:
    adapter = SqsgeneratorAdapter()
    template = _supercell(_vegard_vpa(x_a))
    point = SqsCompositionPoint.from_fraction(x_a, N_SITES)
    seen: set[str] = set()
    out: list[tuple[Structure, dict[str, Any]]] = []
    attempts = 0
    while len(out) < count:
        attempts += 1
        if attempts > 20 * count:
            raise RuntimeError(f"Could not obtain {count} distinct realizations for x={x_a}")
        generated = adapter.generate(
            template,
            point,
            element_a=SYSTEM[0],
            element_b=SYSTEM[1],
            iterations=ITERATIONS,
            seed=SEED,
            engine_config={},
        )
        checksum = structure_checksum(generated.structure)
        if checksum in seen:
            continue
        seen.add(checksum)
        out.append((generated.structure, dict(generated.provenance)))
    return out


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(
            f"Experiment root already exists: {ROOT}. Move it aside before rebuilding; "
            "this driver never overwrites prior evidence."
        )
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    tasks: list[dict[str, Any]] = []

    # Pure-element endpoints, each at its own BCC volume.
    for element in SYSTEM:
        structure = Structure(Lattice.cubic((N_SITES * BCC_VPA[element]) ** (1 / 3)),
                              [element] * N_SITES, BASE_COORDS)
        task_id = f"ep-{element}"
        rel = _write_structure(task_id, structure)
        tasks.append({
            "task_id": task_id,
            "kind": "endpoint",
            "element": element,
            "isif": 3,
            "structure": rel,
            "structure_checksum": structure_checksum(structure),
            "n_sites": N_SITES,
            "vpa": BCC_VPA[element],
        })

    # SQS composition points, two realizations each, both ISIF protocols.
    for x_a in COMPOSITIONS:
        point = SqsCompositionPoint.from_fraction(x_a, N_SITES)
        for realization, (structure, provenance) in enumerate(_generate_realizations(x_a, REALIZATIONS)):
            for isif in ISIF_VARIANTS:
                task_id = f"pt-x{x_a:.2f}-r{realization}-isif{isif}"
                rel = _write_structure(task_id, structure)
                tasks.append({
                    "task_id": task_id,
                    "kind": "point",
                    "x_A": x_a,
                    "site_counts": {
                        SYSTEM[0]: point.element_a_count,
                        SYSTEM[1]: point.element_b_count,
                    },
                    "realization": realization,
                    "isif": isif,
                    "structure": rel,
                    "structure_checksum": structure_checksum(structure),
                    "n_sites": N_SITES,
                    "vpa": _vegard_vpa(x_a),
                    "sqs": provenance,
                })

    payload = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": SYSTEM_NAME,
        "elements": list(SYSTEM),
        "recipe": _recipe(),
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    for task in tasks:
        print(f"  {task['task_id']:28s} {task['kind']:8s} vpa={task['vpa']:.4f} isif={task['isif']}")
    return payload


def _load_tasks() -> dict[str, Any]:
    path = ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"Run --build first; missing {path}")
    return json.loads(path.read_text())


def run_task(task_id: str) -> int:
    from htvasp.workflows import SqsMixingWorker

    payload = _load_tasks()
    task = next((item for item in payload["tasks"] if item["task_id"] == task_id), None)
    if task is None:
        raise SystemExit(f"Unknown task: {task_id}")
    structure = Structure.from_file(ROOT / task["structure"])
    if structure_checksum(structure) != task["structure_checksum"]:
        raise SystemExit(f"Structure checksum mismatch for {task_id}")

    worker = SqsMixingWorker(
        worker_name=task_id,
        vasp_args={"vasp_cmd": "srun vasp_std"},
        potcar_functional="PBE",
        global_incar=dict(GLOBAL_INCAR),
        relax_incar={**RELAX_BASE, "ISIF": int(task["isif"])},
        static_incar=dict(STATIC_INCAR),
        relax_kpoints=KPOINTS,
        static_kpoints=KPOINTS,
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
    output = worker.get_result()
    if not output:
        raise RuntimeError(f"No observation output for {task_id}")
    record = {
        "schema": SCHEMA,
        "task_id": task_id,
        "task": task,
        "observation": output,
        "finished_at": _now(),
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{task_id}.json").write_text(json.dumps(record, indent=2) + "\n")
    return 0


def status() -> int:
    payload = _load_tasks()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for task in payload["tasks"]:
        mark = "done" if task["task_id"] in done else "pending"
        print(f"  {task['task_id']:28s} {mark}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def _geometry(structure: Structure) -> dict[str, Any]:
    """Cell metrics that say whether ISIF=3 broke the cubic shape."""

    import numpy as np
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    matrix = np.asarray(structure.lattice.matrix)
    lengths = [float(np.linalg.norm(row)) for row in matrix]
    return {
        "volume_per_atom": float(structure.volume / len(structure)),
        "abc": lengths,
        "axis_ratio": float(max(lengths) / min(lengths)),
        "angles": [float(value) for value in structure.lattice.angles],
        "space_group": SpacegroupAnalyzer(structure, symprec=1e-3).get_space_group_symbol(),
    }


def collect() -> int:
    payload = _load_tasks()
    energies: dict[str, float] = {}
    for task in payload["tasks"]:
        path = RESULTS / f"{task['task_id']}.json"
        if not path.is_file():
            raise SystemExit(f"Missing result for {task['task_id']}")
        observation = json.loads(path.read_text())["observation"]
        energies[task["task_id"]] = float(observation["energy_per_atom_eV"])

    ref = {element: energies[f"ep-{element}"] for element in SYSTEM}
    rows: list[dict[str, Any]] = []
    for task in payload["tasks"]:
        if task["kind"] != "point":
            continue
        x_a = task["x_A"]
        reference = x_a * ref[SYSTEM[0]] + (1.0 - x_a) * ref[SYSTEM[1]]
        h_ev = energies[task["task_id"]] - reference
        task_record = json.loads((RESULTS / f"{task['task_id']}.json").read_text())
        final = Structure.from_dict(task_record["observation"]["final_structure"])
        rows.append({
            "task_id": task["task_id"],
            "x_A": x_a,
            "realization": task["realization"],
            "isif": task["isif"],
            "energy_per_atom_eV": energies[task["task_id"]],
            "h_mix_eV_per_atom": h_ev,
            "h_mix_meV_per_atom": h_ev * 1000.0,
            "h_mix_J_per_mol_atom": h_ev * 96485.33212331002,
            "structure_checksum": task["structure_checksum"],
            "final_geometry": _geometry(final),
            "isif_realized": task["isif"],
        })

    grouped: dict[tuple[float, int], list[dict[str, Any]]] = {}
    for row in rows:
        grouped.setdefault((row["x_A"], row["isif"]), []).append(row)
    summary: list[dict[str, Any]] = []
    for (x_a, isif), items in sorted(grouped.items()):
        values = [item["h_mix_meV_per_atom"] for item in items]
        mean = sum(values) / len(values)
        spread = max(values) - min(values)
        summary.append({
            "x_A": x_a,
            "isif": isif,
            "n_realizations": len(values),
            "h_mix_mean_meV_per_atom": mean,
            "h_mix_realization_spread_meV_per_atom": spread,
            "values_meV_per_atom": values,
        })

    out = {
        "schema": SCHEMA,
        "collected_at": _now(),
        "system": SYSTEM_NAME,
        "references_eV_per_atom": ref,
        "rows": rows,
        "summary": summary,
        "recipe": payload["recipe"],
    }
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"references (eV/atom): {ref}")
    print(f"{'x_A':>5} {'ISIF':>4} {'n':>3} {'mean Hmix':>12} {'spread':>10}")
    for item in summary:
        print(f"{item['x_A']:>5.2f} {item['isif']:>4d} {item['n_realizations']:>3d} "
              f"{item['h_mix_mean_meV_per_atom']:>10.2f} meV "
              f"{item['h_mix_realization_spread_meV_per_atom']:>8.2f}")
    print(f"wrote {ROOT / 'comparison.json'}")
    return 0


def submit(dry_run: bool = False) -> int:
    payload = _load_tasks()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for task in payload["tasks"]:
        task_id = task["task_id"]
        if (RESULTS / f"{task_id}.json").is_file():
            print(f"  {task_id:28s} already complete; skip")
            continue
        existing = [entry for entry in ledger["entries"]
                    if entry.get("task_id") == task_id and entry.get("state") == "submitted"]
        if existing:
            print(f"  {task_id:28s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"sqsctl-{task_id}",
            output_log=str(LOGS / f"{task_id}.log"),
            ntasks=16,
            memory="48G",
            time_limit="48:00:00",
            partition="partCPU",
            nodelist="429e",
        )
        command = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_controlled_rerun.py'} --run-task {task_id}"
        if dry_run:
            print(f"  [dry-run] {config.nodelist} ntasks={config.ntasks} :: {command}")
            continue
        job_id = manager.submit_command(
            command=command,
            config=config,
            conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu",
            work_dir=PROJECT_ROOT,
            intent_key=f"sqs-controlled:{task_id}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({
            "task_id": task_id, "job_id": job_id, "state": state,
            "command": command, "submitted_at": _now(),
        })
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {task_id:28s} {state} job_id={job_id}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--run-task")
    parser.add_argument("--status", action="store_true")
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args(argv)
    if args.build:
        build()
        return 0
    if args.run_task:
        return run_task(args.run_task)
    if args.submit:
        return submit(dry_run=args.dry_run)
    if args.status:
        return status()
    if args.collect:
        return collect()
    parser.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
