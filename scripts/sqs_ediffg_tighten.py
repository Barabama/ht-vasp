#!/usr/bin/env python3
"""EDIFFG tightening check for the ISIF=8 SQS protocol.

NOTE (main_sqs-v4): the flow these scripts drove was ``Relax -> Static``; the
worker now runs ``Relax -> Relax``.  The ``static_incar`` / ``static_kpoints``
arguments they pass are accepted but ignored (with a warning), because their
archived results are published evidence and rewriting the drivers would rewrite
that provenance for nothing.  A re-run does NOT reproduce the archived numbers:
it relaxes twice instead of running one static point.  Treat the output under
``data/sqs_mixing/`` as the record.

Question (raised by the independent review): does EDIFFG=-0.05 actually converge
the *volume* under ISIF=8?  VASP's ISIF>=3 branch tests |PRESS|/NIONS against
|EDIFFG| (see vasp.6.4.3/src/main.F 4175/4195/4205), so -0.05 on a 32-atom cell
means |PRESS| < 1.6 kB = 0.16 GPa — and the finished r0 ISIF=8 run left -3.02 kB.

This script restarts from a finished ISIF=8 CONTCAR with a tighter EDIFFG and
records whether volume / energy / pressure move.  It writes ONLY under
``BCC-Al-Nb-v6-ediffg-tighten``; v3/v4/v5 are read-only inputs.

Usage:
    python scripts/sqs_ediffg_tighten.py --build
    python scripts/sqs_ediffg_tighten.py --submit --dry-run
    python scripts/sqs_ediffg_tighten.py --submit --confirm
    python scripts/sqs_ediffg_tighten.py --status
    python scripts/sqs_ediffg_tighten.py --collect
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from pymatgen.core import Structure

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-ediffg-tighten/v1"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v6-ediffg-tighten"
V5 = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v5-32site"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

# Tightened tolerance.  Under ISIF=8 this means |PRESS| < 0.01*32 = 0.32 kB = 32 MPa.
TIGHT_EDIFFG = -0.01
POTIM = 0.2

GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": 520, "PREC": "Accurate", "ISMEAR": 1, "SIGMA": 0.2,
    "ALGO": "Normal", "NELM": 200, "NELMIN": 6, "NELMDL": -6,
    "ISPIN": 2, "ISYM": 2, "LREAL": False, "LASPH": True, "LMAXMIX": 4,
    "LORBIT": 10, "LWAVE": False, "LCHARG": False, "EDIFF": 1e-7,
    "MAGMOM": {"Al": 0.0, "Nb": 0.0},
}
RELAX_INCAR = {"IBRION": 2, "NSW": 200, "POTIM": POTIM, "EDIFFG": TIGHT_EDIFFG, "ISIF": 8}

#: NOTE: this mesh is the *exploratory* density (reciprocal_density ~32),
#: kept deliberately so these runs stay comparable with v3-v6.  It is NOT
#: the production mesh: as of 2026-11-07 production uses
#: ``main_sqs.SQS_RELAX_RECIPROCAL_DENSITY = 200`` (atomate2's metal
#: default).  The convergence run showed this density is not converged
#: (see docs/SQS-收敛性测试-20261107.md).
# Same folding-equivalent mesh as the 32-site layer (verified elsewhere).
MESH = (2, 4, 4)

SOURCES = [("r0", "pt-x0.50-r0-isif8"), ("r1", "pt-x0.50-r1-isif8")]


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _kpoints():
    from pymatgen.io.vasp.inputs import Kpoints
    return Kpoints(
        comment=f"tighten {MESH[0]}x{MESH[1]}x{MESH[2]} MP (folding-equiv to 16-site 4x4x4)",
        style=Kpoints.supported_modes.Monkhorst,
        kpts=(tuple(MESH),),
        kpts_shift=(0.0, 0.0, 0.0),
    )


def _geometry(structure: Structure) -> dict[str, Any]:
    m = structure.lattice.matrix
    lengths = np.linalg.norm(m, axis=1)
    cubic = lengths / np.array([4.0, 2.0, 2.0])
    return {
        "lengths": [float(x) for x in lengths],
        "cubic_equivalent": [float(x) for x in cubic],
        "cubic_ratio_max_over_min": float(cubic.max() / cubic.min()),
        "volume_per_atom": float(structure.volume / len(structure)),
        "n_sites": len(structure),
    }


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(f"{ROOT} already exists; move it aside rather than rebuilding")
    for p in (RUNS, RESULTS, LOGS, STRUCTURES):
        p.mkdir(parents=True, exist_ok=True)

    tasks = []
    for realization, src_id in SOURCES:
        src_result = V5 / "results" / f"{src_id}.json"
        if not src_result.is_file():
            raise SystemExit(f"missing source result: {src_result}")
        payload = json.loads(src_result.read_text())
        final = Structure.from_dict(payload["observation"]["final_structure"])
        task_id = f"tighten-{realization}-isif8"
        path = STRUCTURES / f"{task_id}.vasp"
        # The source structure carries a per-site ``magmom`` property that POSCAR
        # cannot represent, so a round-trip is NOT an identity on ``as_dict()``.
        # Checksum the structure as it will actually be loaded at run time (i.e.
        # re-read from disk) rather than the in-memory original.
        final.to(filename=path, fmt="poscar")
        written = Structure.from_file(path)
        e_old = payload["observation"]["energy_per_atom_eV"]
        tasks.append({
            "task_id": task_id,
            "kind": "tighten",
            "realization": int(realization[1]),
            "isif": 8,
            "ediifg": TIGHT_EDIFFG,
            "source_task": src_id,
            "source_energy_per_atom_eV": e_old,
            "source_geometry": _geometry(written),
            "structure": str(path.relative_to(ROOT)),
            "structure_checksum": structure_checksum(written),
            "n_sites": len(written),
        })

    doc = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": "BCC-Al-Nb",
        "x_A": 0.50,
        "purpose": "EDIFFG tightening gate for the ISIF=8 SQS protocol before scaling out",
        "recipe": {
            "recipe_version": "sqs-ediffg-tighten-v1",
            "global_incar": GLOBAL_INCAR,
            "relax_incar": RELAX_INCAR,
            "kpoints": {"mesh": list(MESH), "shift": [0.0, 0.0, 0.0]},
            "start_from": "v5 32-site ISIF=8 relaxed CONTCAR",
        },
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(doc, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    for t in tasks:
        g = t["source_geometry"]
        print(f"  {t['task_id']:20s} V/at={g['volume_per_atom']:.4f}  "
              f"E={t['source_energy_per_atom_eV']:.6f}  EDIFFG={t['ediifg']}")
    return doc


def _load() -> dict[str, Any]:
    p = ROOT / "tasks.json"
    if not p.is_file():
        raise SystemExit(f"run --build first; missing {p}")
    return json.loads(p.read_text())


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
        relax_incar=dict(RELAX_INCAR),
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


def _pressure_and_steps(task_id: str) -> dict[str, Any]:
    d = RUNS / task_id / "1-sqs_relax"
    out: dict[str, Any] = {}
    for name, kwargs in (("OUTCAR", {}), ("OUTCAR.gz", {"gz": True})):
        path = d / name
        if not path.is_file():
            continue
        if kwargs.get("gz"):
            import gzip
            text = gzip.open(path, "rt", errors="ignore").read()
        else:
            text = path.read_text(errors="ignore")
        energies = [l for l in text.splitlines() if "free  energy   TOTEN" in l]
        pressures = [l for l in text.splitlines() if "external pressure" in l]
        out["scf_steps"] = len(energies)
        if pressures:
            try:
                out["final_external_pressure_kB"] = float(pressures[-1].split("=")[1].split()[0])
            except (IndexError, ValueError):
                pass
        out["converged"] = "reached required accuracy" in text
        break
    return out


def status() -> int:
    payload = _load()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for t in payload["tasks"]:
        print(f"  {t['task_id']:20s} {'done' if t['task_id'] in done else 'pending'}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def collect() -> int:
    payload = _load()
    # Reference energies: reuse the v3 endpoint values (same recipe, cubic endpoint).
    v3 = json.loads((PROJECT_ROOT / "data/sqs_mixing/BCC-Al-Nb-v3-controlled/comparison.json").read_text())
    ref = v3["references_eV_per_atom"]
    ref_x = 0.5 * ref["Al"] + 0.5 * ref["Nb"]

    rows = []
    for t in payload["tasks"]:
        path = RESULTS / f"{t['task_id']}.json"
        if not path.is_file():
            raise SystemExit(f"missing result {path}")
        rec = json.loads(path.read_text())
        obs = rec["observation"]
        s = Structure.from_dict(obs["final_structure"])
        geo = _geometry(s)
        e = obs["energy_per_atom_eV"]
        rows.append({
            "task_id": t["task_id"],
            "realization": t["realization"],
            "source_task": t["source_task"],
            "source_energy_per_atom_eV": t["source_energy_per_atom_eV"],
            "energy_per_atom_eV": e,
            "delta_energy_meV_per_atom": (e - t["source_energy_per_atom_eV"]) * 1000.0,
            "source_volume_per_atom": t["source_geometry"]["volume_per_atom"],
            "volume_per_atom": geo["volume_per_atom"],
            "delta_volume_percent": 100.0 * (geo["volume_per_atom"] / t["source_geometry"]["volume_per_atom"] - 1.0),
            "cubic_ratio": geo["cubic_ratio_max_over_min"],
            "h_mix_meV_per_atom": (e - ref_x) * 1000.0,
            "h_mix_J_per_mol_atom": (e - ref_x) * 96485.33212331002,
            **_pressure_and_steps(t["task_id"]),
        })

    out = {"schema": SCHEMA, "collected_at": _now(), "system": "BCC-Al-Nb", "x_A": 0.5,
           "references_eV_per_atom": ref, "tight_ediifg": TIGHT_EDIFFG, "rows": rows}
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"reference E(x=0.50) = {ref_x:.8f} eV/atom")
    print(f"{'task':20s} {'dE(meV/at)':>12} {'dV(%)':>9} {'cub-ratio':>10} {'P(kB)':>8} {'conv':>5}")
    for r in rows:
        p = r.get("final_external_pressure_kB")
        print(f"{r['task_id']:20s} {r['delta_energy_meV_per_atom']:>12.3f} "
              f"{r['delta_volume_percent']:>9.4f} {r['cubic_ratio']:>10.5f} "
              f"{(f'{p:.2f}' if p is not None else 'NA'):>8s} {str(r.get('converged', 'NA')):>5}")

    worst_e = max(abs(r["delta_energy_meV_per_atom"]) for r in rows)
    worst_v = max(abs(r["delta_volume_percent"]) for r in rows)
    verdict = "PASS: -0.05 is adequate" if (worst_e < 1.0 and worst_v < 0.05) else \
              "FAIL: -0.05 is NOT adequate; ISIF=8 production must use the tighter tolerance"
    print(f"\nworst |dE| = {worst_e:.3f} meV/atom, worst |dV| = {worst_v:.4f} %")
    print(f"verdict: {verdict}")
    return 0


def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: user-gated.")
        print("  inspect : python scripts/sqs_ediffg_tighten.py --submit --dry-run")
        print("  submit  : python scripts/sqs_ediffg_tighten.py --submit --confirm")
        return 2
    payload = _load()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for t in payload["tasks"]:
        tid = t["task_id"]
        if (RESULTS / f"{tid}.json").is_file():
            print(f"  {tid:20s} already complete; skip")
            continue
        existing = [e for e in ledger["entries"] if e.get("task_id") == tid and e.get("state") == "submitted"]
        if existing:
            print(f"  {tid:20s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"tighten-{tid}",
            output_log=str(LOGS / f"{tid}.log"),
            ntasks=32, memory="64G", time_limit="24:00:00",
            partition="partCPU", nodelist="429e",
        )
        cmd = f"{sys.executable} {PROJECT_ROOT/'scripts'/'sqs_ediffg_tighten.py'} --run-task {tid}"
        if dry_run:
            print(f"  [dry-run] {config.nodelist} {config.partition} ntasks={config.ntasks} "
                  f"mem={config.memory} time={config.time_limit}")
            print(f"            {cmd}")
            continue
        job_id = manager.submit_command(
            command=cmd, config=config, conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu", work_dir=PROJECT_ROOT, intent_key=f"sqs-tighten:{tid}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({"task_id": tid, "job_id": job_id, "state": state,
                                  "command": cmd, "submitted_at": _now()})
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {tid:20s} {state} job_id={job_id}")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--submit", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--confirm", action="store_true")
    ap.add_argument("--run-task")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--collect", action="store_true")
    args = ap.parse_args(argv)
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
    ap.print_help(); return 2


if __name__ == "__main__":
    raise SystemExit(main())
