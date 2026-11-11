#!/usr/bin/env python3
"""DEPRECATED (main_sqs-v4): archived evidence, not a re-runnable recipe.

Its result is complete and published: ``data/sqs_mixing/BCC-Al-Nb-v8-magstart/
comparison.json`` reports a 6e-7 meV/atom difference and zero magnetization, so
both starts reach the same non-magnetic solution.

Do **not** expect a re-run to reproduce it.  This script was built for the old
``Relax -> Static`` worker; since v4 the worker runs ``Relax -> Relax``, so the
same invocation now performs two relaxations instead of one static point, on a
geometry that was supposed to stay frozen.  ``relax_incar`` carries an explicit
``ISIF`` only because the worker requires it -- the probe's own physics lives
in ``BASE_INCAR`` (IBRION=-1/NSW=0), which both passes inherit.

Does the initial magnetic guess change the Al-Nb SQS answer?

The controlled-rerun recipes (v3-v6) forced ``MAGMOM = {Al: 0.0, Nb: 0.0}``
while the shared table in ``htvasp/model/magmom.py`` starts Al at 1.0 and Nb at
3.0.  Before the shared table becomes the production default we must show the
two starts reach the same electronic solution for a non-magnetic alloy -- if
they do not, every zero-start number in v3-v6 is suspect for a different reason
than the ISIF protocol.

Two static points on the *same* relaxed geometry, differing only in MAGMOM.
No geometry relaxation, so any energy difference is purely electronic.

Usage:
    python scripts/sqs_magstart_check.py --build
    python scripts/sqs_magstart_check.py --submit --dry-run
    python scripts/sqs_magstart_check.py --submit --confirm
    python scripts/sqs_magstart_check.py --status
    python scripts/sqs_magstart_check.py --collect
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from pymatgen.core import Structure

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.model.magmom import MAGMOM_BY_ELEMENT  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-magstart-check/v1"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v8-magstart"
SOURCE = (
    PROJECT_ROOT
    / "data/sqs_mixing/BCC-Al-Nb-v6-ediffg-tighten/runs/tighten-r0-isif8"
    / "1-sqs_relax/CONTCAR.gz"
)
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

#: NOTE: this mesh is the *exploratory* density (reciprocal_density ~32),
#: kept deliberately so these runs stay comparable with v3-v6.  It is NOT
#: the production mesh: as of 2026-11-07 production uses
#: ``main_sqs.SQS_RELAX_RECIPROCAL_DENSITY = 200`` (atomate2's metal
#: default).  The convergence run showed this density is not converged
#: (see docs/SQS-收敛性测试-20261107.md).
MESH = (2, 4, 4)

BASE_INCAR: dict[str, Any] = {
    "ENCUT": 520, "PREC": "Accurate", "ISMEAR": 1, "SIGMA": 0.2,
    "ALGO": "Normal", "NELM": 200, "NELMIN": 6, "NELMDL": -6,
    "ISPIN": 2, "ISYM": 2, "LREAL": False, "LASPH": True, "LMAXMIX": 4,
    "LORBIT": 10, "LWAVE": False, "LCHARG": False, "EDIFF": 1e-7,
    "IBRION": -1, "NSW": 0, "ISTART": 0, "ICHARG": 2,
}

STARTS = {
    "zero": {"Al": 0.0, "Nb": 0.0},
    "table": {"Al": MAGMOM_BY_ELEMENT["Al"], "Nb": MAGMOM_BY_ELEMENT["Nb"]},
}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _kpoints():
    from pymatgen.io.vasp.inputs import Kpoints
    return Kpoints(
        comment=f"magstart {MESH[0]}x{MESH[1]}x{MESH[2]} MP",
        style=Kpoints.supported_modes.Monkhorst,
        kpts=(tuple(MESH),),
        kpts_shift=(0.0, 0.0, 0.0),
    )


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(f"{ROOT} already exists; move it aside rather than rebuilding")
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    source = Structure.from_file(SOURCE)
    tasks = []
    for label, table in STARTS.items():
        task_id = f"magstart-{label}"
        path = STRUCTURES / f"{task_id}.vasp"
        source.to(filename=path, fmt="poscar")
        written = Structure.from_file(path)  # checksum what run_task will load
        tasks.append({
            "task_id": task_id,
            "kind": "static",
            "start": label,
            "magmom": dict(table),
            "structure": str(path.relative_to(ROOT)),
            "structure_checksum": structure_checksum(written),
            "n_sites": len(written),
        })

    doc = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": "BCC-Al-Nb",
        "x_A": 0.50,
        "purpose": (
            "Show that a zero MAGMOM start and the shared-table start (Al 1.0, "
            "Nb 3.0) converge to the same electronic solution for this "
            "non-magnetic alloy."
        ),
        "source_structure": str(SOURCE.relative_to(PROJECT_ROOT)),
        "recipe": {
            "recipe_version": "sqs-magstart-v1",
            "global_incar": BASE_INCAR,
            "kpoints": {"mesh": list(MESH), "shift": [0.0, 0.0, 0.0]},
        },
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(doc, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    for task in tasks:
        print(f"  {task['task_id']:20s} MAGMOM={task['magmom']}  n={task['n_sites']}")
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

    incar = {**BASE_INCAR, "MAGMOM": dict(task["magmom"])}
    worker = SqsMixingWorker(
        worker_name=task_id,
        vasp_args={"vasp_cmd": "srun vasp_std"},
        potcar_functional="PBE",
        global_incar=incar,
        # This probe is a single static point (IBRION=-1, NSW=0), so ISIF is
        # inert.  The worker still requires it: since main_sqs-v4 the flow is
        # Relax -> Relax and the relaxation protocol is the caller's, never a
        # module default.  Stating the production value keeps the guard
        # meaningful without changing a single number here.
        relax_incar={"ISIF": 8},
        static_incar={},
        relax_kpoints=_kpoints(),
        static_kpoints=_kpoints(),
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


def _magnetization(task_id: str) -> dict[str, Any]:
    """Final total magnetization and per-site moments from the relax/static step."""
    import gzip
    info: dict[str, Any] = {}
    for stage in ("1-sqs_relax", "2-sqs_static"):
        for name in ("OUTCAR", "OUTCAR.gz"):
            path = RUNS / task_id / stage / name
            if not path.is_file():
                continue
            text = (
                gzip.open(path, "rt", errors="ignore").read()
                if name.endswith(".gz") else path.read_text(errors="ignore")
            )
            # VASP never writes a "total magnetization" line.  The value sits
            # on ``number of electron  256.0 magnetization  64.0``, which is
            # exactly what ``Outcar.total_mag`` parses.  Scanning for the
            # literal used to leave the key absent, so ``max(mags)`` below
            # collapsed to 0.0 and the verdict was a constant PASS -- the
            # committed comparison.json still shows that PASS.  Parsing with
            # pymatgen is both correct and the reason the failure is visible.
            from pymatgen.io.vasp.outputs import Outcar

            outcar = Outcar(str(path))
            if outcar.total_mag is not None:
                info["total_magnetization"] = float(outcar.total_mag)
            sites = outcar.magnetization or ()
            if sites:
                info["max_abs_site_moment"] = max(
                    abs(site.get("tot") or 0.0) for site in sites
                )
            break
        if info:
            break
    return info


def status() -> int:
    payload = _load()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for task in payload["tasks"]:
        print(f"  {task['task_id']:20s} {'done' if task['task_id'] in done else 'pending'}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def collect() -> int:
    import numpy as np

    payload = _load()
    rows = []
    for task in payload["tasks"]:
        path = RESULTS / f"{task['task_id']}.json"
        if not path.is_file():
            raise SystemExit(f"missing result {path}")
        record = json.loads(path.read_text())
        obs = record["observation"]
        structure = Structure.from_dict(obs["final_structure"])
        rows.append({
            "task_id": task["task_id"],
            "start": task["start"],
            "magmom": task["magmom"],
            "energy_per_atom_eV": obs["energy_per_atom_eV"],
            "volume_per_atom": structure.volume / len(structure),
            "n_sites": len(structure),
            **_magnetization(task["task_id"]),
        })

    out = {"schema": SCHEMA, "collected_at": _now(), "system": "BCC-Al-Nb",
           "x_A": 0.5, "rows": rows}
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"{'task':20s} {'MAGMOM':>22s} {'E (eV/atom)':>14s} {'tot mag':>10s}")
    for row in rows:
        mag = row.get("total_magnetization")
        print(f"{row['task_id']:20s} {str(row['magmom']):>22s} "
              f"{row['energy_per_atom_eV']:>14.6f} "
              f"{(f'{mag:.4f}' if mag is not None else 'NA'):>10s}")

    if len(rows) == 2:
        d_e = abs(rows[0]["energy_per_atom_eV"] - rows[1]["energy_per_atom_eV"]) * 1000.0
        unparsed = [r["task_id"] for r in rows if "total_magnetization" not in r]
        if unparsed:
            # Fail closed: a missing magnetization is a parsing failure, not a
            # measured zero.  The previous version silently treated it as 0.0,
            # which made this check incapable of reporting a failure.
            print(f"\nERROR: could not parse magnetization for {unparsed}")
            print("verdict: FAIL (unparsed), do not read this as non-magnetic")
            out["verdict"] = "FAIL: magnetization unparsed"
            return 1
        mags = [abs(r.get("total_magnetization") or 0.0) for r in rows]
        print(f"\n|dE| between starts = {d_e:.4f} meV/atom")
        print(f"max |total magnetization| = {max(mags):.6f} muB")
        verdict = (
            "PASS: both starts reach the same non-magnetic solution"
            if d_e < 0.5 and max(mags) < 0.01
            else "FAIL: the starts differ; zero-start data is not safe to combine"
        )
        print(f"verdict: {verdict}")
        out["delta_energy_meV_per_atom"] = d_e
        out["max_abs_magnetization"] = max(mags)
        out["verdict"] = verdict
        (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")
    return 0


def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: user-gated.")
        print("  inspect : python scripts/sqs_magstart_check.py --submit --dry-run")
        print("  submit  : python scripts/sqs_magstart_check.py --submit --confirm")
        return 2
    payload = _load()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for task in payload["tasks"]:
        tid = task["task_id"]
        if (RESULTS / f"{tid}.json").is_file():
            print(f"  {tid:20s} already complete; skip")
            continue
        existing = [e for e in ledger["entries"]
                    if e.get("task_id") == tid and e.get("state") == "submitted"]
        if existing:
            print(f"  {tid:20s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"magstart-{tid}",
            output_log=str(LOGS / f"{tid}.log"),
            ntasks=16, memory="32G", time_limit="04:00:00",
            partition="partCPU", nodelist="429e",
        )
        command = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_magstart_check.py'} --run-task {tid}"
        if dry_run:
            print(f"  [dry-run] {config.nodelist} {config.partition} ntasks={config.ntasks} "
                  f"mem={config.memory} time={config.time_limit}")
            print(f"            {command}")
            continue
        job_id = manager.submit_command(
            command=command, config=config, conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu", work_dir=PROJECT_ROOT,
            intent_key=f"sqs-magstart:{tid}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({"task_id": tid, "job_id": job_id, "state": state,
                                  "command": command, "submitted_at": _now()})
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {tid:20s} {state} job_id={job_id}")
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
