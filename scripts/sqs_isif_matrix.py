#!/usr/bin/env python
"""ISIF degree-of-freedom decomposition for BCC-Al-Nb SQS mixing (Layer 1).

NOTE (main_sqs-v4): the flow these scripts drove was ``Relax -> Static``; the
worker now runs ``Relax -> Relax``.  The ``static_incar`` / ``static_kpoints``
arguments they pass are accepted but ignored (with a warning), because their
archived results are published evidence and rewriting the drivers would rewrite
that provenance for nothing.  A re-run does NOT reproduce the archived numbers:
it relaxes twice instead of running one static point.  Treat the output under
``data/sqs_mixing/`` as the record.

This is **Layer 1 of the 3-layer validation matrix**, not a production run.
It decomposes the ISIF=3 vs ISIF=8 Hmix difference at x=0.50 into three
contributions -- ion relaxation, uniform volume, cell shape -- by running four
ISIF protocols (2, 7, 8, 3) on the two v3 realizations (r0/r1) that already
exist from ``BCC-Al-Nb-v3-controlled``.

ISIF semantics (VASP 6.4.3 ``src/main.F`` lines 4096-4115):

  =====  ===========================================  ========================
  ISIF   relaxed degrees of freedom                    lattice constraint
  =====  ===========================================  ========================
  2      ions only                                     volume AND shape locked
  7      uniform volume only                           ions frozen, shape locked
  8      ions + uniform volume                         shape locked
  3      ions + full lattice                           none (volume+shape free)
  =====  ===========================================  ========================

The four protocols share one Vegard-start structure per realization, so the
energy differences telescope into:

  volume contribution  = Hmix(ISIF=8) - Hmix(ISIF=2)
  ion contribution     = Hmix(ISIF=8) - Hmix(ISIF=7)
  shape contribution   = Hmix(ISIF=3) - Hmix(ISIF=8)

The task set is deliberately small: 2 realizations x 4 protocols = 8 tasks at
the single composition (x=0.50) where the v3 controlled rerun showed the
largest ISIF effect (43-55 meV/atom) and the only non-trivial realization
spread.  Endpoints (ep-Al / ep-Nb) are NOT recomputed; their v3 energies and
volumes are recorded as references.

This driver never submits VASP itself.  ``--build`` creates the task manifest,
``--submit --dry-run`` prints the submission objects, and ``--submit`` (after
the user confirms) is what actually goes to Slurm.

Usage
-----
    python scripts/sqs_isif_matrix.py --build
    python scripts/sqs_isif_matrix.py --submit --dry-run
    python scripts/sqs_isif_matrix.py --submit
    python scripts/sqs_isif_matrix.py --run-task <id>
    python scripts/sqs_isif_matrix.py --status
    python scripts/sqs_isif_matrix.py --collect
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from pymatgen.core import Structure

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.model.sqs import SqsCompositionPoint  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-isif-matrix/v1"
SYSTEM = ("Al", "Nb")
SYSTEM_NAME = "BCC-Al-Nb"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v4-isif-matrix"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

# v3 experiment root -- read-only source for the reused structures and the
# endpoint references.  Never written by this driver.
V3_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v3-controlled"
V3_STRUCTURES = V3_ROOT / "structures"
V3_COMPARISON = V3_ROOT / "comparison.json"

# BCC volumes per atom (same pool values as v3; recorded for provenance).
BCC_VPA = {"Al": 16.1160, "Nb": 18.2581}

X_A = 0.50
REALIZATIONS = (0, 1)
ISIF_VARIANTS = (2, 7, 8, 3)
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

# Identical recipe to v3: same global INCAR, relax base, k-point mesh, and
# static settings.  Only the ISIF variant changes per task.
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

from pymatgen.io.vasp.inputs import Kpoints  # noqa: E402

KPOINTS = Kpoints(
    comment=f"ISIF-matrix {MESH}x{MESH}x{MESH} MP (equiv 8x8x8 conventional)",
    style=Kpoints.supported_modes.Monkhorst,
    kpts=((MESH, MESH, MESH),),
    kpts_shift=(0.0, 0.0, 0.0),
)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _vegard_vpa(x_a: float) -> float:
    return x_a * BCC_VPA["Al"] + (1.0 - x_a) * BCC_VPA["Nb"]


def _isif_semantics() -> dict[int, dict[str, Any]]:
    """Document the VASP semantic of each ISIF protocol in this matrix."""

    return {
        2: {
            "relax": ["ions"],
            "lattice_constraint": "volume AND shape locked",
            "contribution": "ion relaxation at fixed cell (Vegard start)",
            "note": "pure ion-position relaxation",
        },
        7: {
            "relax": ["uniform volume"],
            "lattice_constraint": "ions frozen, shape locked",
            "contribution": "uniform volume relaxation at fixed ion positions",
            "note": "pure volume relaxation",
        },
        8: {
            "relax": ["ions", "uniform volume"],
            "lattice_constraint": "shape locked",
            "contribution": "ions + uniform volume, shape locked",
            "note": "main proposed protocol (Ghosh 2008 Step II equivalent)",
        },
        3: {
            "relax": ["ions", "full lattice"],
            "lattice_constraint": "none (volume + shape free)",
            "contribution": "full cell + ion relaxation",
            "note": "full relaxation control",
        },
    }


def _recipe() -> dict[str, Any]:
    return {
        "recipe_version": "sqs-isif-matrix-v1",
        "global_incar": GLOBAL_INCAR,
        "relax_incar": RELAX_BASE,
        "static_incar": STATIC_INCAR,
        "isif_variants": list(ISIF_VARIANTS),
        "isif_semantics": _isif_semantics(),
        "composition": {"x_A": X_A, "site_counts": {SYSTEM[0]: 8, SYSTEM[1]: 8}},
        "realizations": list(REALIZATIONS),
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
        "seed_note": "structures reused from v3; no regeneration (sqsgenerator 0.5.6 rejects a seed key)",
        "bcc_volume_per_atom": BCC_VPA,
        "endpoint_reuse": {
            "source": "data/sqs_mixing/BCC-Al-Nb-v3-controlled",
            "note": "endpoints NOT recomputed; v3 energies/volumes recorded as references",
        },
        "decomposition": {
            "volume": "Hmix(ISIF=8) - Hmix(ISIF=2)",
            "ion": "Hmix(ISIF=8) - Hmix(ISIF=7)",
            "shape": "Hmix(ISIF=3) - Hmix(ISIF=8)",
            "self_consistency": "|Hmix(ISIF=2) - Hmix(ISIF=8)| ~ 0 (Vegard start near equilibrium)",
        },
    }


def _copy_v3_structure(task_id: str, realization: int) -> tuple[str, str]:
    """Reuse the v3 x=0.50 SQS structure without regenerating it.

    The v3 ISIF=3 and ISIF=8 tasks for the same realization share one identical
    POSCAR (same checksum).  We read the v3 ISIF=3 POSCAR (identical to ISIF=8)
    and write it into the v4 structures dir under the v4 task id.
    """

    src = V3_STRUCTURES / f"pt-x{X_A:.2f}-r{realization}-isif3.vasp"
    if not src.is_file():
        raise SystemExit(f"Missing v3 structure to reuse: {src}")
    structure = Structure.from_file(src)
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    dst = STRUCTURES / f"{task_id}.vasp"
    structure.to(filename=dst, fmt="poscar")
    return structure_checksum(structure), str(dst.relative_to(ROOT))


def _load_v3_comparison() -> dict[str, Any]:
    if not V3_COMPARISON.is_file():
        raise SystemExit(f"Missing v3 comparison.json: {V3_COMPARISON}")
    return json.loads(V3_COMPARISON.read_text())


def _load_v3_result(task_id: str) -> dict[str, Any]:
    path = V3_ROOT / "results" / f"{task_id}.json"
    if not path.is_file():
        raise SystemExit(f"Missing v3 result: {path}")
    return json.loads(path.read_text())


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(
            f"Experiment root already exists: {ROOT}. Move it aside before rebuilding; "
            "this driver never overwrites prior evidence."
        )
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    point = SqsCompositionPoint.from_fraction(X_A, N_SITES)
    v3 = _load_v3_comparison()
    ref_e = v3["references_eV_per_atom"]

    # Record endpoint references from v3 (no recomputation).  Both the Vegard
    # start volume and the relaxed final volume are recorded so the reference
    # state is fully specified.
    endpoints: list[dict[str, Any]] = []
    for element in SYSTEM:
        v3_task = next(t for t in _load_tasks_v3() if t["task_id"] == f"ep-{element}")
        v3_record = _load_v3_result(f"ep-{element}")
        final = Structure.from_dict(v3_record["observation"]["final_structure"])
        endpoints.append({
            "element": element,
            "vpa_start_ang3_per_atom": v3_task["vpa"],
            "vpa_relaxed_ang3_per_atom": final.volume / len(final),
            "energy_eV_per_atom": ref_e[element],
            "source_task": f"ep-{element}",
            "reused_from_v3": True,
        })

    tasks: list[dict[str, Any]] = []
    for realization in REALIZATIONS:
        for isif in ISIF_VARIANTS:
            task_id = f"pt-x{X_A:.2f}-r{realization}-isif{isif}"
            checksum, rel = _copy_v3_structure(task_id, realization)
            tasks.append({
                "task_id": task_id,
                "kind": "point",
                "x_A": X_A,
                "site_counts": {
                    SYSTEM[0]: point.element_a_count,
                    SYSTEM[1]: point.element_b_count,
                },
                "realization": realization,
                "isif": isif,
                "structure": rel,
                "structure_checksum": checksum,
                "structure_reused_from": f"pt-x{X_A:.2f}-r{realization}-isif3",
                "n_sites": N_SITES,
                "vpa_start": _vegard_vpa(X_A),
                "source_v3_task": f"pt-x{X_A:.2f}-r{realization}-isif3",
            })

    payload = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": SYSTEM_NAME,
        "elements": list(SYSTEM),
        "endpoint_references": endpoints,
        "recipe": _recipe(),
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    print("endpoint references (reused from v3, NOT recomputed):")
    for ep in endpoints:
        print(f"  ep-{ep['element']}: V_start={ep['vpa_start_ang3_per_atom']:.4f} "
              f"V_relaxed={ep['vpa_relaxed_ang3_per_atom']:.4f} "
              f"E={ep['energy_eV_per_atom']:.8f} eV/atom")
    for task in tasks:
        print(f"  {task['task_id']:28s} x={task['x_A']:.2f} r={task['realization']} "
              f"isif={task['isif']} checksum={task['structure_checksum'][:12]}")
    return payload


def _load_tasks() -> dict[str, Any]:
    path = ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"Run --build first; missing {path}")
    return json.loads(path.read_text())


def _load_tasks_v3() -> list[dict[str, Any]]:
    path = V3_ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"Missing v3 tasks.json: {path}")
    return json.loads(path.read_text())["tasks"]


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


def _relax_convergence(task_id: str) -> dict[str, Any]:
    """Extract max|F| and final volume from the relax OUTCAR (gzipped)."""

    import gzip

    import numpy as np

    outcar = RUNS / task_id / "1-sqs_relax" / "OUTCAR.gz"
    if not outcar.is_file():
        return {"available": False}
    lines = gzip.open(outcar, "rt").readlines()
    idx = [i for i, line in enumerate(lines) if "TOTAL-FORCE" in line]
    max_force = None
    n_ions = None
    if idx:
        start = idx[-1] + 2
        vals = []
        for line in lines[start:start + 200]:
            parts = line.split()
            if len(parts) >= 6:
                try:
                    vals.append([float(x) for x in parts[3:6]])
                except ValueError:
                    break
        if vals:
            arr = np.array(vals)
            n_ions = len(arr)
            max_force = float(np.max(np.linalg.norm(arr, axis=1)))
    vol_lines = [line for line in lines if "volume of cell" in line]
    final_volume = None
    if vol_lines:
        final_volume = float(vol_lines[-1].split("=")[-1].split()[0])
    return {
        "available": True,
        "max_force_eV_per_ang": max_force,
        "n_ions": n_ions,
        "final_volume_ang3": final_volume,
        "final_volume_per_atom_ang3": (
            final_volume / n_ions if final_volume is not None and n_ions else None
        ),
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

    ref = {ep["element"]: ep["energy_eV_per_atom"] for ep in payload["endpoint_references"]}
    rows: list[dict[str, Any]] = []
    for task in payload["tasks"]:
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
            "relax_convergence": _relax_convergence(task["task_id"]),
            "isif_realized": task["isif"],
        })

    # Decompose per realization.
    def h(realization: int, isif: int) -> float:
        row = next(r for r in rows if r["realization"] == realization and r["isif"] == isif)
        return row["h_mix_meV_per_atom"]

    decompositions: list[dict[str, Any]] = []
    for realization in REALIZATIONS:
        d_vol = h(realization, 8) - h(realization, 2)
        d_ion = h(realization, 8) - h(realization, 7)
        d_shape = h(realization, 3) - h(realization, 8)
        self_check = abs(h(realization, 2) - h(realization, 8))
        contributions = {
            "ion": d_ion,
            "volume": d_vol,
            "shape": d_shape,
        }
        ranking = sorted(contributions.items(), key=lambda kv: abs(kv[1]), reverse=True)
        decompositions.append({
            "realization": realization,
            "contributions_meV_per_atom": contributions,
            "contributions_J_per_mol_atom": {k: v * 96.48533212331002 for k, v in contributions.items()},
            "ranking_by_magnitude": [k for k, _ in ranking],
            "self_consistency_abs_H2_minus_H8_meV_per_atom": self_check,
            "total_H3_minus_H2_meV_per_atom": h(realization, 3) - h(realization, 2),
            "check_volume_plus_shape_meV_per_atom": d_vol + d_shape,
        })

    out = {
        "schema": SCHEMA,
        "collected_at": _now(),
        "system": SYSTEM_NAME,
        "composition": {"x_A": X_A},
        "references_eV_per_atom": ref,
        "endpoint_references": payload["endpoint_references"],
        "rows": rows,
        "decompositions": decompositions,
        "recipe": payload["recipe"],
    }
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"references (eV/atom, reused from v3): {ref}")
    print(f"\n{'task_id':>28s} {'ISIF':>4} {'Hmix meV/at':>13} {'V/atom':>9} {'max|F|':>8}")
    for row in rows:
        conv = row["relax_convergence"]
        mf = conv.get("max_force_eV_per_ang")
        mf_str = f"{mf:.4f}" if mf is not None else "NA"
        print(f"{row['task_id']:>28s} {row['isif']:>4d} "
              f"{row['h_mix_meV_per_atom']:>13.4f} "
              f"{row['final_geometry']['volume_per_atom']:>9.4f} {mf_str:>8s}")

    print("\nDecomposition (meV/atom, at x=0.50):")
    for d in decompositions:
        c = d["contributions_meV_per_atom"]
        print(f"  realization r{d['realization']}: "
              f"ion={c['ion']:+.4f}  volume={c['volume']:+.4f}  shape={c['shape']:+.4f} "
              f"  |ranking|={d['ranking_by_magnitude']}")
        print(f"    self-consistency |H2-H8|={d['self_consistency_abs_H2_minus_H8_meV_per_atom']:.4f} meV/atom")

    print(f"\nwrote {ROOT / 'comparison.json'}")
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
            job_name=f"sqsisif-{task_id}",
            output_log=str(LOGS / f"{task_id}.log"),
            ntasks=32,
            memory="64G",
            time_limit="48:00:00",
            partition="partCPU",
            nodelist="429e",
        )
        command = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_isif_matrix.py'} --run-task {task_id}"
        if dry_run:
            print(f"  [dry-run] {config.nodelist} ntasks={config.ntasks} :: {command}")
            continue
        job_id = manager.submit_command(
            command=command,
            config=config,
            conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu",
            work_dir=PROJECT_ROOT,
            intent_key=f"sqs-isif-matrix:{task_id}",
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
