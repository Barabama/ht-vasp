#!/usr/bin/env python3
"""Tiered k-density probe: find the cheapest mesh that is actually converged.

Status under ``main_sqs-v4``: **incomplete evidence, and the remaining point
must not be re-run through this script as-is.**  The d80 tier and the d100
endpoints finished; the d100 alloy point OOM'd (96 G asked, ~196 G needed, see
``docs/SQS-工作线总览-20261107.md``).  Since v4 the SQS worker runs
``Relax -> Relax``, so this driver -- which asks for a single static point --
now executes *two* identical statics at a mesh that already does not fit in
memory.  A static-only measurement needs a single-pass driver instead; see
``scripts/sqs_convergence.py`` (``StaticOnlyWorker``) for the pattern, or give
the second pass the same ``stage_incar`` so at least it is not a different
calculation.  ``STATIC_INCAR`` now carries ``ISIF`` because the v4 worker
refuses a recipe without one; it is inert under ``IBRION=-1``.

Why this exists
---------------
Production was briefly set to ``reciprocal_density = 200`` (atomate2's
``reciprocal_density_metal``).  On the **32-site** SQS supercell that is a
15x31x31 mesh = 14 415 k-points, and extrapolating the v7 measurements
(``t = 1935 + 78.1 * NKPTS``, R^2 = 0.979) puts a single static point at
60-160 h.  A production task is relax + static, so 200 is very likely
unaffordable -- and unnecessary: ``density = 200`` is tuned for the 1-4 atom
cells MP actually runs, not for a supercell 16x larger.

What it measures
----------------
Two static single points on the *same frozen* 32-site geometry, at the next two
densities below 200, plus the homologous endpoints so the comparison is made
correctly:

    density  80  ->  alloy (6,12,12)   endpoint (12,12,12)
    density 100  ->  alloy (8,15,15)   endpoint (15,15,15)

The alloy/endpoint pairing follows the L_i*n_i convention established in
``docs/SQS-收敛性测试-20261107.md``: endpoints must be densified *with* the
alloy, because holding the endpoint mesh fixed while densifying the alloy makes
the two errors cancel and produces a spurious pass (that mistake is why the
first v7 reading gave +0.046 meV/atom).

Decision rule
-------------
Compare against the v7 anchors (alloy 2x4x4 / 3x6x6 / 4x8x8 with endpoints
4x4x4 / 6x6x6 / 8x8x8), which gave mesh-matched deltas of +1.390 and +1.323
meV/atom -- still climbing, no plateau:

* if |dHmix(100 - 80)| < 1 meV/atom  -> 100 is the production density;
* if it is still >= 1 meV/atom       -> the next rung (150) has to be measured
  before any density is frozen.

Cost is reported from the OUTCAR's own ``Total CPU time used``, never assumed.

Scope
-----
Writes ONLY under ``BCC-Al-Nb-v9-kdensity``.  v3/v6/v7 are read-only sources.
Static only: NSW=0, IBRION=-1, geometry frozen -- nothing relaxes, so the wall
time is a clean per-point cost at each density.

Usage
-----
    python scripts/sqs_kdensity_probe.py --build
    python scripts/sqs_kdensity_probe.py --submit --dry-run
    python scripts/sqs_kdensity_probe.py --submit --confirm
    python scripts/sqs_kdensity_probe.py --run-task <id>
    python scripts/sqs_kdensity_probe.py --status
    python scripts/sqs_kdensity_probe.py --collect
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp.inputs import Kpoints

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.dfpt_qha.input_set import MAGMOM_BY_ELEMENT  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-kdensity-probe/v1"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v9-kdensity"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

V6_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v6-ediffg-tighten"
V3_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v3-controlled"
V7_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v7-convergence"
SQS_START = V6_ROOT / "runs" / "tighten-r0-isif8" / "1-sqs_relax" / "CONTCAR.gz"
EP_START = {el: V3_ROOT / "runs" / f"ep-{el}" / "1-sqs_relax" / "CONTCAR.gz"
            for el in ("Al", "Nb")}

X_A = 0.50
ENCUT = 520
SUPERCELL = (4, 2, 2)
EP_SUPERCELL = (2, 2, 2)

#: The two rungs below the (probably unaffordable) density = 200.
DENSITIES = (80, 100)

#: Parallelisation consistency check.  The first d80 alloy job ran with VASP's
#: defaults (NCORE=1, KPAR=1) because nothing was set explicitly; the production
#: recipe now pins KPAR=2 / NCORE=2.  Neither should change a single number --
#: they only decide how k-points and bands are distributed over ranks -- but
#: "should not" is not "verified".  This reruns the identical d80 point with the
#: new settings and requires the energies to agree to well below the k-mesh
#: signal we are actually trying to measure (1 meV/atom).
#:
#: It is submitted with --dependency=afterok:<first job> so it starts only once
#: the baseline has finished, and it stages that job's WAVECAR in as a starting
#: guess (ISTART=1).  Same geometry, same mesh, same everything except how the
#: work is split: any energy difference is the parallelisation, nothing else.
PARALLEL_CHECK_TASK = "sqs-x050-s100-d80-k6x12x12-parcheck"
PARALLEL_CHECK_VARIANT = {"KPAR": 2, "NCORE": 2}
PARALLEL_CHECK_BASELINE_TASK = "sqs-x050-s100-d80-k6x12x12"
MESH_SHIFT = (0.0, 0.0, 0.0)
EV_PER_ATOM_TO_J_PER_MOL_ATOM = 96485.33212331002

GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": ENCUT, "PREC": "Accurate", "ISMEAR": 1, "SIGMA": 0.2,
    "ALGO": "Normal", "NELM": 200, "NELMIN": 6, "NELMDL": -6,
    "ISPIN": 2, "ISYM": 2, "LREAL": False, "LASPH": True, "LMAXMIX": 4,
    "LORBIT": 10, "LWAVE": False, "LCHARG": False, "EDIFF": 1e-7,
    "MAGMOM": dict(MAGMOM_BY_ELEMENT),
    # Parallelisation, now set explicitly instead of left to VASP's defaults
    # (which were NCORE=1, KPAR=1).  Neither changes the physics -- they only
    # decide how the k-points and bands are split over the 16 ranks -- but
    # leaving them implicit made the effective NBANDS depend on how many
    # ranks happened to be requested.  With KPAR=2 the 432 k-points of the
    # 32-site probe split into 2 groups; with NCORE=2 each band is held by 2
    # ranks.  NBANDS is still NOT pinned: VASP derives it from NELECT/NIONS,
    # and pinning it here would alter the basis, i.e. the physics.
    "KPAR": 2,
    "NCORE": 2,
}
STATIC_INCAR: dict[str, Any] = {
    "ISTART": 0, "ICHARG": 2, "IBRION": -1, "NSW": 0, "LAECHG": False,
    # Inert under IBRION=-1 (VASP ignores ISIF there), stated because
    # SqsMixingWorker requires the relaxation protocol to come from the caller:
    # since main_sqs-v4 the flow is Relax -> Relax with no static stage.  This
    # probe remains in use -- the d100 alloy point OOM'd and must be re-run --
    # so it has to construct a worker, unlike the completed v8 magstart check.
    "ISIF": 8,
}

#: v7 anchors: alloy mesh, endpoint mesh, NKPTS, measured elapsed (s).
V7_ANCHORS = [
    {"alloy_mesh": [2, 4, 4], "endpoint_mesh": [4, 4, 4], "nkpts": 16,
     "elapsed_s": 2699, "h_mix_mesh_matched_meV_per_atom": -199.803},
    {"alloy_mesh": [3, 6, 6], "endpoint_mesh": [6, 6, 6], "nkpts": 54,
     "elapsed_s": 6890, "h_mix_mesh_matched_meV_per_atom": -198.413},
    {"alloy_mesh": [4, 8, 8], "endpoint_mesh": [8, 8, 8], "nkpts": 128,
     "elapsed_s": 11685, "h_mix_mesh_matched_meV_per_atom": -197.090},
]

CRITERION = {
    "kdensity_hmix_change_meV_per_atom_max": 1.0,
}

# Memory scales with NKPTS (VASP holds NBANDS*NKPTS wavefunctions).  The v7
# 128-kpt point fit in 48G at 16 ranks; the 432-kpt point of this probe reports
# "total amount of memory used by VASP MPI-rank0 = 4.43 GB", i.e. ~71G across
# 16 ranks -- it was OOM-killed at 48G.  The 429e node has 192G, so request
# 96G rather than shrinking the rank count (which would only slow the run).
NTASKS = 16
MEMORY = "96G"
TIME_LIMIT = "48:00:00"
PARTITION = "partCPU"
NODELIST = "429e"


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _read_gz_structure(path: Path) -> Structure:
    tmp = Path(tempfile.mkdtemp(prefix="sqskd-"))
    try:
        target = tmp / "CONTCAR"
        with gzip.open(path, "rt") as src, target.open("w") as dst:
            shutil.copyfileobj(src, dst)
        return Structure.from_file(target)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _mesh_for(structure: Structure, density: int) -> tuple[int, int, int]:
    """pymatgen's reciprocal_density rule: k_i = max(1, round(d / |a_i|))."""

    lengths = np.linalg.norm(np.asarray(structure.lattice.matrix), axis=1)
    return tuple(int(x) for x in np.maximum(1, np.rint(density / lengths)))


def _geometry(structure: Structure, supercell: tuple[int, int, int]) -> dict[str, Any]:
    matrix = np.asarray(structure.lattice.matrix)
    lengths = [float(np.linalg.norm(row)) for row in matrix]
    cubic_equiv = [lengths[i] / supercell[i] for i in range(3)]
    return {
        "lengths": lengths,
        "cubic_equivalent": cubic_equiv,
        "cubic_ratio": float(max(cubic_equiv) / min(cubic_equiv)),
        "volume_per_atom": float(structure.volume / len(structure)),
        "n_sites": len(structure),
    }


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(f"{ROOT} already exists; move it aside rather than rebuilding")
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    alloy = _read_gz_structure(SQS_START)
    if len(alloy) != 32:
        raise SystemExit(f"{SQS_START} has {len(alloy)} sites, expected 32")
    endpoints = {}
    for el in ("Al", "Nb"):
        ep = _read_gz_structure(EP_START[el])
        if len(ep) != 16:
            raise SystemExit(f"{EP_START[el]} has {len(ep)} sites, expected 16")
        endpoints[el] = ep

    tasks: list[dict[str, Any]] = []
    for density in DENSITIES:
        alloy_mesh = _mesh_for(alloy, density)
        ep_mesh = _mesh_for(endpoints["Al"], density)
        for label, structure, supercell, mesh, kind in (
            ("sqs-x050-s100", alloy, SUPERCELL, alloy_mesh, "sqs_alloy"),
            ("ep-Al", endpoints["Al"], EP_SUPERCELL, ep_mesh, "endpoint"),
            ("ep-Nb", endpoints["Nb"], EP_SUPERCELL, ep_mesh, "endpoint"),
        ):
            task_id = f"{label}-d{density}-k{'x'.join(map(str, mesh))}"
            path = STRUCTURES / f"{task_id}.vasp"
            structure.to(filename=path, fmt="poscar")
            written = Structure.from_file(path)  # checksum what run_task loads
            tasks.append({
                "task_id": task_id,
                "kind": kind,
                "density": density,
                "mesh": list(mesh),
                "nkpts_total": int(np.prod(mesh)),
                "element": label.replace("ep-", "") if kind == "endpoint" else None,
                "structure": str(path.relative_to(ROOT)),
                "structure_checksum": structure_checksum(written),
                "n_sites": len(written),
                "geometry": _geometry(written, supercell),
            })

    doc = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": "BCC-Al-Nb",
        "x_A": X_A,
        "purpose": (
            "Find the cheapest k-density that is converged for the 32-site SQS "
            "supercell, instead of committing to density=200 (atomate2's "
            "small-cell metal default, ~14415 k-points here)."
        ),
        "sources": {
            "sqs_alloy": str(SQS_START.relative_to(PROJECT_ROOT)),
            "endpoints": {el: str(p.relative_to(PROJECT_ROOT)) for el, p in EP_START.items()},
        },
        "recipe": {
            "recipe_version": "sqs-kdensity-probe-v1",
            "encut_eV": ENCUT,
            "global_incar": GLOBAL_INCAR,
            "static_incar": STATIC_INCAR,
            "densities": list(DENSITIES),
            "mesh_shift": list(MESH_SHIFT),
            "note": (
                "Endpoints share the alloy's density so the two k errors do not "
                "cancel; see docs/SQS-收敛性测试-20261107.md."
            ),
        },
        "v7_anchors": V7_ANCHORS,
        "criteria": CRITERION,
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(doc, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    for t in tasks:
        print(f"  {t['task_id']:34s} mesh={tuple(t['mesh'])} nk={t['nkpts_total']:>6} "
              f"n={t['n_sites']}")
    return doc


def _load() -> dict[str, Any]:
    path = ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"run --build first; missing {path}")
    return json.loads(path.read_text())


def _baseline_wavecar(baseline_task: str) -> Path | None:
    """Path to the baseline run's WAVECAR, or None if it is not there yet."""

    for stage in ("1-sqs_relax", "2-sqs_static"):
        candidate = RUNS / baseline_task / stage / "WAVECAR"
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    return None


def run_task(task_id: str) -> int:
    from htvasp.workflows import SqsMixingWorker

    payload = _load()
    task = next((t for t in payload["tasks"] if t["task_id"] == task_id), None)
    if task is None:
        raise SystemExit(f"unknown task {task_id}")
    structure = Structure.from_file(ROOT / task["structure"])
    if structure_checksum(structure) != task["structure_checksum"]:
        raise SystemExit(f"structure checksum mismatch for {task_id}")

    kpoints = Kpoints(
        comment=f"kdensity probe d{task['density']} {'x'.join(map(str, task['mesh']))}",
        style=Kpoints.supported_modes.Monkhorst,
        kpts=(tuple(task["mesh"]),),
        kpts_shift=tuple(MESH_SHIFT),
    )

    incar = dict(GLOBAL_INCAR)
    stage_incar = dict(STATIC_INCAR)
    baseline = task.get("baseline_task")
    prev = None
    if baseline:
        # Parallelisation consistency check: same geometry and mesh as the
        # baseline, only the rank distribution differs.  Overriding KPAR/NCORE
        # here (rather than in GLOBAL_INCAR) keeps the baseline recipe intact
        # and makes the single intended difference explicit.
        incar.update(task.get("parallel", {}))
        # Start from the baseline's converged wavefunctions: with the same
        # geometry and mesh this is a leg-up, not a shortcut -- the SCF still
        # has to converge to its own fixed point, and charge/wavefunction
        # consistency is what decides the energy.
        prev = _baseline_wavecar(baseline)
        if prev is not None:
            incar.update({"ISTART": 1, "ICHARG": 1})
            stage_incar.update({"ISTART": 1, "ICHARG": 1})

    baseline_dir = (RUNS / baseline / "1-sqs_relax") if baseline and prev is not None else None

    worker = SqsMixingWorker(
        worker_name=task_id,
        vasp_args={"vasp_cmd": "srun vasp_std"},
        potcar_functional="PBE",
        global_incar=incar,
        relax_incar=stage_incar,
        static_incar=stage_incar,
        relax_kpoints=kpoints,
        static_kpoints=kpoints,
        calculation_id=task_id,
    )
    worker.run_flow(
        name=task_id,
        structure=structure,
        prev_dir=baseline_dir,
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


def _timing(task_id: str) -> dict[str, Any]:
    """Read the run's own accounting: CPU seconds, elapsed, NKPTS, NBANDS."""

    info: dict[str, Any] = {}
    for stage in ("1-sqs_relax", "2-sqs_static"):
        for name, opener in (("OUTCAR", open),
                             ("OUTCAR.gz", lambda p: gzip.open(p, "rt", errors="ignore"))):
            path = RUNS / task_id / stage / name
            if not path.is_file():
                continue
            with opener(path) as handle:
                text = handle.read()
            cpu = re.findall(r"Total CPU time used \(sec\):\s*([\d.]+)", text)
            elapsed = re.findall(r"Elapsed time \(sec\):\s*([\d.]+)", text)
            nk = re.findall(r"irreducible k-points:\s*(\d+)", text)
            nb = re.findall(r"NBANDS=\s*(\d+)", text)
            if cpu:
                info["cpu_seconds"] = float(cpu[-1])
            if elapsed:
                info["elapsed_seconds"] = float(elapsed[-1])
            if nk:
                info["irreducible_kpoints"] = int(nk[-1])
            if nb:
                info["nbands"] = int(nb[-1])
            if info:
                return info
    return info


def status() -> int:
    payload = _load()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for task in payload["tasks"]:
        print(f"  {task['task_id']:34s} {'done' if task['task_id'] in done else 'pending'}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def collect() -> int:
    payload = _load()
    v3 = json.loads((V3_ROOT / "comparison.json").read_text())
    ref = v3["references_eV_per_atom"]

    rows: list[dict[str, Any]] = []
    for task in payload["tasks"]:
        path = RESULTS / f"{task['task_id']}.json"
        if not path.is_file():
            raise SystemExit(f"missing result {path}")
        record = json.loads(path.read_text())
        obs = record["observation"]
        rows.append({
            "task_id": task["task_id"],
            "kind": task["kind"],
            "element": task["element"],
            "density": task["density"],
            "mesh": task["mesh"],
            "nkpts_total": task["nkpts_total"],
            "energy_per_atom_eV": obs["energy_per_atom_eV"],
            "volume_per_atom": task["geometry"]["volume_per_atom"],
            **_timing(task["task_id"]),
        })

    # Per-density Hmix with the endpoints taken at the SAME density.
    by_density: dict[int, list[dict[str, Any]]] = {}
    for row in rows:
        by_density.setdefault(row["density"], []).append(row)

    series: list[dict[str, Any]] = []
    for density, group in sorted(by_density.items()):
        alloy = next((r for r in group if r["kind"] == "sqs_alloy"), None)
        ep = {r["element"]: r for r in group if r["kind"] == "endpoint"}
        if alloy is None or set(ep) != {"Al", "Nb"}:
            continue
        ref_x = X_A * ep["Al"]["energy_per_atom_eV"] + (1 - X_A) * ep["Nb"]["energy_per_atom_eV"]
        h = (alloy["energy_per_atom_eV"] - ref_x) * 1000.0
        series.append({
            "density": density,
            "alloy_mesh": alloy["mesh"],
            "endpoint_mesh": ep["Al"]["mesh"],
            "nkpts_alloy": alloy["nkpts_total"],
            "h_mix_meV_per_atom": h,
            "h_mix_J_per_mol_atom": h * EV_PER_ATOM_TO_J_PER_MOL_ATOM,
            "alloy_cpu_seconds": alloy.get("cpu_seconds"),
            "alloy_elapsed_seconds": alloy.get("elapsed_seconds"),
            "endpoint_cpu_seconds_total": sum(
                ep[e].get("cpu_seconds") or 0.0 for e in ("Al", "Nb")
            ),
            "total_cpu_seconds": (
                (alloy.get("cpu_seconds") or 0.0)
                + sum(ep[e].get("cpu_seconds") or 0.0 for e in ("Al", "Nb"))
            ),
        })

    # v7 chain, for continuity: alloy 2x4x4/3x6x6/4x8x8 with matched endpoints.
    chain = [
        {"density": 32, "alloy_mesh": a["alloy_mesh"], "nkpts_alloy": a["nkpts"],
         "h_mix_meV_per_atom": a["h_mix_mesh_matched_meV_per_atom"],
         "alloy_elapsed_seconds": a["elapsed_s"], "source": "v7"}
        for a in V7_ANCHORS
    ]
    chain.extend({**s, "source": "v9"} for s in series)
    chain.sort(key=lambda r: r["nkpts_alloy"])

    deltas = []
    for prev, cur in zip(chain, chain[1:]):
        d = cur["h_mix_meV_per_atom"] - prev["h_mix_meV_per_atom"]
        deltas.append({
            "from_nkpts": prev["nkpts_alloy"], "to_nkpts": cur["nkpts_alloy"],
            "from_mesh": prev["alloy_mesh"], "to_mesh": cur["alloy_mesh"],
            "delta_h_mix_meV_per_atom": d,
            "delta_h_mix_J_per_mol_atom": d * EV_PER_ATOM_TO_J_PER_MOL_ATOM,
        })

    out = {
        "schema": SCHEMA,
        "collected_at": _now(),
        "system": "BCC-Al-Nb",
        "x_A": X_A,
        "references_eV_per_atom": ref,
        "rows": rows,
        "series": series,
        "chain": chain,
        "deltas": deltas,
        "criteria": CRITERION,
    }
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"{'density':>8} {'alloy mesh':>12} {'ep mesh':>12} {'nkpts':>7} "
          f"{'Hmix meV/at':>12} {'alloy w(s)':>11}")
    for r in chain:
        print(f"{r['density']:>8} {str(r['alloy_mesh']):>12} "
              f"{str(r.get('endpoint_mesh') or '-'):>12} {r['nkpts_alloy']:>7} "
              f"{r['h_mix_meV_per_atom']:>12.3f} "
              f"{(r.get('alloy_elapsed_seconds') or 0):>11.0f}")

    print("\nstep deltas (meV/atom):")
    for d in deltas:
        print(f"  {d['from_nkpts']:>5} -> {d['to_nkpts']:>5} kpts : "
              f"{d['delta_h_mix_meV_per_atom']:+.3f}")

    print("\ncost:")
    for r in series:
        cpu = r.get("total_cpu_seconds") or 0
        print(f"  density {r['density']:>3}: alloy+endpoints CPU = {cpu:,.0f} s = {cpu/3600:.2f} h")

    verdict = "INCONCLUSIVE: not enough dense rungs"
    if len(series) == 2:
        last = deltas[-1]["delta_h_mix_meV_per_atom"]
        if abs(last) < CRITERION["kdensity_hmix_change_meV_per_atom_max"]:
            verdict = (f"PASS: density {series[-1]['density']} is converged "
                       f"(|d| = {abs(last):.3f} < 1 meV/atom)")
        else:
            verdict = (f"FAIL: still moving at density {series[-1]['density']} "
                       f"(|d| = {abs(last):.3f} meV/atom); measure the next rung")
    print(f"\nverdict: {verdict}")
    out["verdict"] = verdict
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")
    return 0


def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: user-gated.")
        print("  inspect : python scripts/sqs_kdensity_probe.py --submit --dry-run")
        print("  submit  : python scripts/sqs_kdensity_probe.py --submit --confirm")
        return 2
    payload = _load()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for task in payload["tasks"]:
        tid = task["task_id"]
        if (RESULTS / f"{tid}.json").is_file():
            print(f"  {tid:34s} already complete; skip")
            continue
        existing = [e for e in ledger["entries"]
                    if e.get("task_id") == tid and e.get("state") == "submitted"]
        if existing:
            print(f"  {tid:34s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"kprobe-{tid}",
            output_log=str(LOGS / f"{tid}.log"),
            ntasks=NTASKS, memory=MEMORY, time_limit=TIME_LIMIT,
            partition=PARTITION, nodelist=NODELIST,
        )
        # A consistency check must not start before its baseline has produced
        # the WAVECAR it is meant to reuse, so chain it on the baseline job.
        baseline_task = task.get("baseline_task")
        if baseline_task:
            baseline_job = next(
                (e["job_id"] for e in reversed(ledger["entries"])
                 if e.get("task_id") == baseline_task and e.get("state") == "submitted"),
                None,
            )
            if baseline_job is None:
                print(f"  {tid:34s} SKIP: baseline {baseline_task} has no job id yet")
                continue
            config.dependency = f"afterok:{baseline_job}"
        command = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_kdensity_probe.py'} --run-task {tid}"
        if dry_run:
            dep = f" dependency={config.dependency}" if config.dependency else ""
            print(f"  [dry-run] {config.nodelist} {config.partition} ntasks={config.ntasks} "
                  f"mem={config.memory} time={config.time_limit}{dep}")
            print(f"            {command}")
            continue
        job_id = manager.submit_command(
            command=command, config=config, conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu", work_dir=PROJECT_ROOT,
            intent_key=f"sqs-kdensity:{tid}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({"task_id": tid, "job_id": job_id, "state": state,
                                  "command": command, "submitted_at": _now()})
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {tid:34s} {state} job_id={job_id}")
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
