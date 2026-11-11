#!/usr/bin/env python3
"""ENCUT and KPOINTS convergence for the ISIF=8 SQS protocol (BCC-Al-Nb).

Why this exists
---------------
The production protocol for the Al-Nb SQS mixing data is ISIF=8 (lock the cell
shape, relax ions and the isotropic volume).  Under ISIF=8 the equilibrium
volume is set by *stress*, not by the energy.  The Pulay stress converges much
more slowly with the plane-wave cutoff than the total energy does, so an ENCUT
chosen on an energy criterion (or, worse, inherited from the MP default of 520
eV and never checked) can shift the volume enough to move the mixing enthalpy.

Two questions, both about the *volume* the protocol settles on:

P1  ENCUT 480/520/560/600 eV, at V0 and at 0.99 V0 / 1.01 V0 of the SQS cell,
    plus each pure endpoint at its own equilibrium volume.  From the three
    volume points per cutoff we obtain E(V), fit the equilibrium volume V_eq,
    and read the zero-pressure crossing from VASP's own stress tensor.  The
    pass criterion is |dV_eq(520->560)| < 0.05 % and |dHmix(520->560)| < 1
    meV/atom.

P2  k-meshes 2x4x4 (current baseline), 3x6x6, 4x8x8 on the same geometry at
    ENCUT = 520.  The baseline was only ever shown to be *folding equivalent*
    to the 16-site 4x4x4 mesh; its absolute convergence was never tested.
    The pass criterion is |dHmix(3x6x6 - 2x4x4)| < 1 meV/atom.

Every point is a static single point: NSW=0, IBRION=-1, ISTART=0, ICHARG=2.
Geometry is frozen; nothing relaxes.  Endpoints get the homologous mesh
sequence 4x4x4 / 6x6x6 / 8x8x8, which is the *same* L_i*n_i scaling as the
alloy's 2x4x4 / 3x6x6 / 4x8x8 (see the doc), so "x1.5" and "x2" mean the same
absolute k-spacing increase in both cells.

MAGMOM
------
The recipe uses the project-wide per-element initial-moment table imported
from ``htvasp.dfpt_qha.input_set.MAGMOM_BY_ELEMENT`` (the user-specified
source of truth).  Earlier controlled runs (v3-v6) used a uniform zero guess;
that inconsistency is exactly what this import removes.  For Al-Nb the table
gives Al 1.0 / Nb 3.0 muB.

Scope
-----
Writes ONLY under ``BCC-Al-Nb-v7-convergence``.  v3/v5/v6 are read-only
sources: the SQS start geometry comes from the EDIFFG=-0.01 ISIF=8 CONTCAR of
v6, the endpoint geometries from the v3 relaxations.  NBANDS and ENAUG are
deliberately NOT scanned (decided separately).

Usage
-----
    python scripts/sqs_convergence.py --build
    python scripts/sqs_convergence.py --submit --dry-run
    python scripts/sqs_convergence.py --submit --confirm
    python scripts/sqs_convergence.py --run-task <id>
    python scripts/sqs_convergence.py --status
    python scripts/sqs_convergence.py --collect
"""

from __future__ import annotations

import argparse
import gzip
import json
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

SCHEMA = "sqs-convergence/v1"
SYSTEM_NAME = "BCC-Al-Nb"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v7-convergence"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

# Read-only sources.  Never written by this driver.
V6_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v6-ediffg-tighten"
V3_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v3-controlled"
SQS_START = V6_ROOT / "runs" / "tighten-r0-isif8" / "1-sqs_relax" / "CONTCAR.gz"
EP_START = {el: V3_ROOT / "runs" / f"ep-{el}" / "1-sqs_relax" / "CONTCAR.gz"
            for el in ("Al", "Nb")}

X_A = 0.50
ENCUTS = (480, 520, 560, 600)
VOLUME_SCALES = (0.99, 1.00, 1.01)
# Alloy 32-site cell is (4,2,2) of the cubic conventional cell, so the current
# baseline mesh is (2,4,4) and L_i*n_i = 8*a0 on every axis.
ALLOY_MESHES = ((2, 4, 4), (3, 6, 6), (4, 8, 8))
# The 16-atom endpoint cell is (2,2,2) of the conventional cell, so the
# homologue of (2,4,4) is (4,4,4) -- the existing endpoint baseline.
EP_MESHES = ((4, 4, 4), (6, 6, 6), (8, 8, 8))
MESH_SHIFT = (0.0, 0.0, 0.0)
SUPERCELL = (4, 2, 2)
EP_SUPERCELL = (2, 2, 2)
EV_PER_ATOM_TO_J_PER_MOL_ATOM = 96485.33212331002

BASE_ENCUT = 520
BASE_SCALE = 1.00
BASE_ALL_MESH = ALLOY_MESHES[0]
BASE_EP_MESH = EP_MESHES[0]

# Baseline recipe.  Only ENCUT (P1) and the mesh (P2) vary.
GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": BASE_ENCUT, "PREC": "Accurate", "ISMEAR": 1, "SIGMA": 0.2,
    "ALGO": "Normal", "NELM": 200, "NELMIN": 6, "NELMDL": -6,
    "ISPIN": 2, "ISYM": 2, "LREAL": False, "LASPH": True, "LMAXMIX": 4,
    "LORBIT": 10, "LWAVE": False, "LCHARG": False, "EDIFF": 1e-7,
    "MAGMOM": dict(MAGMOM_BY_ELEMENT),
}
STATIC_INCAR: dict[str, Any] = {
    "ISTART": 0, "ICHARG": 2, "IBRION": -1, "NSW": 0, "LAECHG": False,
}

# Pass criteria, in the units --collect reports.
CRITERION = {
    "encut_volume_change_percent_max": 0.05,   # |dV_eq| 520 -> 560, percent
    "encut_hmix_change_meV_per_atom_max": 1.0,  # |dHmix| 520 -> 560
    "kpoints_hmix_change_meV_per_atom_max": 1.0,  # |Hmix(3x6x6) - Hmix(2x4x4)|
}

# Measured anchors used for the cost extrapolation.  These are read from
# finished OUTCARs, not assumed; see the doc's anchor table.
COST_ANCHOR_SOURCE = {
    "alloy_32site": "data/sqs_mixing/BCC-Al-Nb-v6-ediffg-tighten/runs/"
                    "tighten-r0-isif8/2-sqs_static",
    "ep_Al": "data/sqs_mixing/BCC-Al-Nb-v3-controlled/runs/ep-Al/2-sqs_static",
    "ep_Nb": "data/sqs_mixing/BCC-Al-Nb-v3-controlled/runs/ep-Nb/2-sqs_static",
}

# Submission resources.  16 tasks lets three points run at once on the 48-core
# 429e; measured throughput is ~1.8x better than one 32-task job at a time.
NTASKS = 16
MEMORY = "48G"
TIME_LIMIT = "12:00:00"
PARTITION = "partCPU"
NODELIST = "429e"


# --------------------------------------------------------------------------
# build
# --------------------------------------------------------------------------
def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _read_gz_structure(path: Path) -> Structure:
    """Read a gzipped POSCAR/CONTCAR without leaving anything in the source tree."""

    tmp = Path(tempfile.mkdtemp(prefix="sqsconv-"))
    try:
        target = tmp / "CONTCAR"
        with gzip.open(path, "rt") as src, target.open("w") as dst:
            shutil.copyfileobj(src, dst)
        return Structure.from_file(target)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _geometry(structure: Structure, supercell: tuple[int, int, int]) -> dict[str, Any]:
    matrix = np.asarray(structure.lattice.matrix)
    lengths = [float(np.linalg.norm(row)) for row in matrix]
    cubic_equiv = [lengths[i] / supercell[i] for i in range(3)]
    return {
        "lengths_ang": lengths,
        "cubic_equivalent_abc_ang": cubic_equiv,
        "cubic_equivalent_axis_ratio": float(max(cubic_equiv) / min(cubic_equiv)),
        "volume_ang3": float(structure.volume),
        "volume_per_atom_ang3": float(structure.volume / len(structure)),
        "n_sites": len(structure),
    }


def _mesh_tag(mesh: tuple[int, int, int]) -> str:
    return "k{}x{}x{}".format(*mesh)


def _task_id(structure_id: str, encut: int, mesh: tuple[int, int, int]) -> str:
    return f"{structure_id}-e{encut}-{_mesh_tag(mesh)}"


def _priority(task: dict[str, Any]) -> int:
    """Order the queue so the pivotal points land first."""

    baseline = task["encut"] == BASE_ENCUT and task["mesh"] == list(task["base_mesh"])
    if baseline:
        return 0
    if task["mesh"] == task["base_mesh"]:
        return 1                       # ENCUT scans, all volumes / endpoints
    if task["encut"] == BASE_ENCUT:
        return 3                       # k-point rungs
    return 2


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(f"{ROOT} already exists; move it aside rather than rebuilding")
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    sources: list[dict[str, Any]] = []

    # --- SQS alloy: V0 from the EDIFFG=-0.01 ISIF=8 CONTCAR of v6. -------------
    sqs_v0 = _read_gz_structure(SQS_START)
    if len(sqs_v0) != 32:
        raise SystemExit(f"{SQS_START} has {len(sqs_v0)} sites, expected 32")
    v0_total = float(sqs_v0.volume)
    sources.append({
        "structure_id": "sqs-x050-s100",
        "kind": "sqs_alloy",
        "x_A": X_A,
        "volume_scale": 1.00,
        "source": str(SQS_START.relative_to(PROJECT_ROOT)),
        "source_geometry": _geometry(sqs_v0, SUPERCELL),
        "base_mesh": list(BASE_ALL_MESH),
        "supercell": list(SUPERCELL),
    })
    for scale in VOLUME_SCALES:
        if scale == 1.00:
            continue
        sources.append({
            "structure_id": f"sqs-x050-s{int(round(scale * 100)):03d}",
            "kind": "sqs_alloy",
            "x_A": X_A,
            "volume_scale": scale,
            "source": f"{SQS_START.relative_to(PROJECT_ROOT)} scaled to {scale:.2f} V0",
            "source_geometry": _geometry(sqs_v0, SUPERCELL),
            "base_mesh": list(BASE_ALL_MESH),
            "supercell": list(SUPERCELL),
        })

    # --- Pure endpoints at their relaxed (equilibrium) cubic volume. ----------
    for el in ("Al", "Nb"):
        ep = _read_gz_structure(EP_START[el])
        if len(ep) != 16:
            raise SystemExit(f"{EP_START[el]} has {len(ep)} sites, expected 16")
        sources.append({
            "structure_id": f"ep-{el}",
            "kind": "endpoint",
            "element": el,
            "x_A": 1.0 if el == "Al" else 0.0,
            "volume_scale": 1.00,
            "source": str(EP_START[el].relative_to(PROJECT_ROOT)),
            "source_geometry": _geometry(ep, EP_SUPERCELL),
            "base_mesh": list(BASE_EP_MESH),
            "supercell": list(EP_SUPERCELL),
        })

    # --- Materialise every structure once, in its frozen geometry. -----------
    for src in sources:
        if src["kind"] == "sqs_alloy":
            structure = sqs_v0.copy()
            if src["volume_scale"] != 1.00:
                structure.scale_lattice(v0_total * src["volume_scale"])
        else:
            structure = _read_gz_structure(EP_START[src["element"]])
        path = STRUCTURES / f"{src['structure_id']}.vasp"
        structure.to(filename=path, fmt="poscar")
        # The checksum must describe the structure as it will be loaded at run
        # time.  A POSCAR round trip is not an identity on ``as_dict()`` when the
        # in-memory object carries site properties, so re-read from disk.
        written = Structure.from_file(path)
        src["structure"] = str(path.relative_to(ROOT))
        src["structure_checksum"] = structure_checksum(written)
        src["n_sites"] = len(written)
        src["geometry"] = _geometry(written, tuple(src["supercell"]))

    # --- Task matrix.  A dict keyed by task_id de-duplicates the rungs that P1
    # and P2 share (the 520 eV baseline point of each structure). -------------
    tasks: dict[str, dict[str, Any]] = {}

    def add(src: dict[str, Any], encut: int, mesh: tuple[int, int, int]) -> None:
        tid = _task_id(src["structure_id"], encut, mesh)
        if tid in tasks:
            return
        tasks[tid] = {
            "task_id": tid,
            "structure_id": src["structure_id"],
            "kind": src["kind"],
            "element": src.get("element"),
            "x_A": src["x_A"],
            "volume_scale": src["volume_scale"],
            "volume_per_atom_ang3": src["geometry"]["volume_per_atom_ang3"],
            "encut": int(encut),
            "mesh": list(mesh),
            "base_mesh": list(src["base_mesh"]),
            "n_sites": src["n_sites"],
            "structure": src["structure"],
            "structure_checksum": src["structure_checksum"],
            "supercell": src["supercell"],
        }
        tasks[tid]["priority"] = _priority(tasks[tid])

    for src in sources:
        base = tuple(src["base_mesh"])
        for encut in ENCUTS:                       # P1: ENCUT at fixed geometry
            add(src, encut, base)
    alloy_src = next(s for s in sources if s["structure_id"] == "sqs-x050-s100")
    for mesh in ALLOY_MESHES:                      # P2: alloy k-mesh rungs
        add(alloy_src, BASE_ENCUT, mesh)
    for src in sources:
        if src["kind"] != "endpoint":
            continue
        for mesh in EP_MESHES:                     # P2: endpoint k-mesh rungs
            add(src, BASE_ENCUT, mesh)

    ordered = sorted(tasks.values(), key=lambda t: (t["priority"], t["task_id"]))

    doc = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": SYSTEM_NAME,
        "x_A": X_A,
        "purpose": "ENCUT and KPOINTS convergence of the ISIF=8 SQS protocol, "
                   "judged on equilibrium volume, stress and mixing enthalpy",
        "recipe": {
            "recipe_version": "sqs-convergence-v1",
            "global_incar": _jsonable_incar(GLOBAL_INCAR),
            "static_incar": STATIC_INCAR,
            "kpoints": {"style": "Monkhorst (standard MP, half-shifted)",
                        "shift": list(MESH_SHIFT)},
            "magnetic_guess": dict(MAGMOM_BY_ELEMENT),
            "magnetic_guess_source": "htvasp.dfpt_qha.input_set.MAGMOM_BY_ELEMENT",
            "encuts_eV": list(ENCUTS),
            "volume_scales": list(VOLUME_SCALES),
            "alloy_meshes": [list(m) for m in ALLOY_MESHES],
            "endpoint_meshes": [list(m) for m in EP_MESHES],
            "kinetic_point": "static single point: NSW=0 IBRION=-1 ISTART=0 ICHARG=2",
        },
        "criteria": CRITERION,
        "structures": sources,
        "tasks": ordered,
        "cost_anchor_source": COST_ANCHOR_SOURCE,
    }
    (ROOT / "tasks.json").write_text(json.dumps(doc, indent=2) + "\n")

    print(f"built {len(ordered)} unique static single points under {ROOT}")
    print("structures:")
    for src in sources:
        g = src["geometry"]
        print(f"  {src['structure_id']:18s} n={src['n_sites']:2d} "
              f"V/at={g['volume_per_atom_ang3']:.6f} A^3  "
              f"cubic-equiv abc={g['cubic_equivalent_abc_ang'][0]:.6f}  "
              f"ratio={g['cubic_equivalent_axis_ratio']:.6f}")
    print("task matrix (priority order):")
    for task in ordered:
        print(f"  p{task['priority']} {task['task_id']:28s} "
              f"ENCUT={task['encut']:3d} eV  mesh={task['mesh']}  "
              f"V/at={task['volume_per_atom_ang3']:.6f}")
    print(f"\nP1 points: {sum(1 for t in ordered if t['mesh'] == t['base_mesh'])} "
          f"(12 alloy + 8 endpoint = 20)")
    print(f"P2 points: {sum(1 for t in ordered if t['mesh'] != t['base_mesh'])} "
          f"(2 alloy + 4 endpoint = 6 new; the 3 shared baselines are counted once)")
    return doc


def _jsonable_incar(incar: dict[str, Any]) -> dict[str, Any]:
    return {str(k): v for k, v in incar.items()}


def _load() -> dict[str, Any]:
    path = ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"run --build first; missing {path}")
    return json.loads(path.read_text())


# --------------------------------------------------------------------------
# run
# --------------------------------------------------------------------------
def _kpoints(mesh: tuple[int, int, int], label: str) -> Kpoints:
    return Kpoints(
        comment=f"convergence {label} {mesh[0]}x{mesh[1]}x{mesh[2]} MP",
        style=Kpoints.supported_modes.Monkhorst,
        kpts=(tuple(mesh),),
        kpts_shift=MESH_SHIFT,
    )


def _static_worker(task: dict[str, Any]):
    """A static-only Worker: no relax stage, geometry never moves."""

    from atomate2.vasp.jobs.core import StaticMaker
    from atomate2.vasp.sets.core import StaticSetGenerator
    from jobflow import Flow

    from htvasp.sqs.jobs import make_static_observation
    from htvasp.workflows.base import Worker

    incar = dict(GLOBAL_INCAR)
    incar["ENCUT"] = int(task["encut"])
    kpoints = _kpoints(tuple(task["mesh"]), task["task_id"])

    class StaticOnlyWorker(Worker):
        def __init__(self) -> None:
            super().__init__(
                worker_name=task["task_id"],
                vasp_args={"vasp_cmd": "srun vasp_std"},
                potcar_functional="PBE",
                global_incar=incar,
            )
            self.static_maker = StaticMaker(
                name="sqs static",
                run_vasp_kwargs=self.run_vasp_kwargs,
                stop_children_kwargs={"handle_unsuccessful": False},
                copy_vasp_kwargs={},
                input_set_generator=StaticSetGenerator(
                    user_potcar_functional="PBE",
                    user_kpoints_settings=kpoints,
                    user_incar_settings={
                        **self.global_incar,
                        **STATIC_INCAR,
                    },
                ),
            )

        def _make_flow(self, structure, prev_dir=None) -> Flow:
            static_job = self.static_maker.make(structure, prev_dir=prev_dir)
            observation = make_static_observation(
                static_job.output, calculation_id=task["task_id"]
            )
            observation.name = "sqs observation"
            return Flow(
                [static_job, observation],
                output=observation.output,
                name=task["task_id"],
            )

    return StaticOnlyWorker()


def run_task(task_id: str) -> int:
    payload = _load()
    task = next((t for t in payload["tasks"] if t["task_id"] == task_id), None)
    if task is None:
        raise SystemExit(f"unknown task {task_id}")
    structure = Structure.from_file(ROOT / task["structure"])
    if structure_checksum(structure) != task["structure_checksum"]:
        raise SystemExit(f"structure checksum mismatch for {task_id}")

    worker = _static_worker(task)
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
    # ``Worker.get_result`` requires the job-name regex; the observation job is
    # named "sqs observation" by ``_make_flow`` above.
    out = worker.get_result("sqs observation")
    if not out:
        raise RuntimeError(f"no observation for {task_id}")
    record = {
        "schema": SCHEMA,
        "task_id": task_id,
        "task": task,
        "observation": out,
        "applied_inputs": _applied_inputs(task_id),
        "finished_at": _now(),
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{task_id}.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"wrote {RESULTS / (task_id + '.json')}")
    return 0


def _stage_dir(task_id: str) -> Path | None:
    base = RUNS / task_id
    if not base.is_dir():
        return None
    for path in sorted(base.iterdir()):
        if path.is_dir() and path.name.endswith("sqs_static"):
            return path
    return None


def _applied_inputs(task_id: str) -> dict[str, Any]:
    """What VASP actually ran with, so a custodian edit cannot pass unnoticed."""

    stage = _stage_dir(task_id)
    if stage is None:
        return {"available": False}
    out: dict[str, Any] = {"available": True, "stage_dir": str(stage.relative_to(ROOT))}
    for name in ("INCAR", "KPOINTS"):
        for candidate in (stage / name, stage / f"{name}.gz"):
            if not candidate.is_file():
                continue
            if candidate.suffix == ".gz":
                text = gzip.open(candidate, "rt", errors="ignore").read()
            else:
                text = candidate.read_text(errors="ignore")
            out[name.lower()] = text.splitlines()
            break
    for name in ("INCAR", "KPOINTS"):
        if (stage / f"{name}.orig.gz").is_file() or (stage / f"{name}.orig").is_file():
            out[f"{name.lower()}_had_custodian_backup"] = True
    return out


# --------------------------------------------------------------------------
# diagnostics
# --------------------------------------------------------------------------
def _stage_diagnostics(task_id: str) -> dict[str, Any]:
    import re

    stage = _stage_dir(task_id)
    out: dict[str, Any] = {"available": False, "stage_dir": None}
    if stage is None:
        return out
    out["stage_dir"] = str(stage.relative_to(ROOT))

    def read(name: str) -> str | None:
        for candidate in (stage / name, stage / f"{name}.gz"):
            if not candidate.is_file():
                continue
            if candidate.suffix == ".gz":
                return gzip.open(candidate, "rt", errors="ignore").read()
            return candidate.read_text(errors="ignore")
        return None

    outcar = read("OUTCAR")
    oszicar = read("OSZICAR")
    if outcar:
        out["available"] = True
        out["reached_required_accuracy"] = outcar.count("reached required accuracy")
        out["reached_nelm"] = outcar.count("reached NELM")
        pressures = re.findall(r"external pressure\s*=\s*(-?\d+\.\d+)\s*kB", outcar)
        if pressures:
            out["external_pressure_kB"] = float(pressures[-1])
        pulay = re.findall(r"Pullay stress\s*=\s*(-?\d+\.\d+)\s*kB", outcar)
        if pulay:
            out["pulay_stress_kB"] = float(pulay[-1])
        nkpts = re.search(r"NKPTS\s*=\s*(\d+)", outcar)
        if nkpts:
            out["nkpts_irreducible"] = int(nkpts.group(1))
        nbands = re.search(r"NBANDS\s*=\s*(\d+)", outcar)
        if nbands:
            out["nbands"] = int(nbands.group(1))
        nplw = re.search(r"NPLWV\s*=\s*(\d+)", outcar)
        if nplw:
            out["nplw"] = int(nplw.group(1))
        encut = re.search(r"ENCUT\s*=\s*(\d+\.?\d*)", outcar)
        if encut:
            out["encut_eV"] = float(encut.group(1))
        cores = re.findall(r"running on\s+(\d+)\s+total cores", outcar)
        if cores:
            out["total_cores"] = int(cores[-1])
        elapsed = re.findall(r"Elapsed time \(sec\):\s*(\d+\.\d+)", outcar)
        if elapsed:
            out["elapsed_seconds"] = float(elapsed[-1])
        cpu = re.findall(r"Total CPU time used \(sec\):\s*(\d+\.\d+)", outcar)
        if cpu:
            out["total_cpu_seconds"] = float(cpu[-1])
    if oszicar:
        out["scf_iterations"] = oszicar.count("DAV:") + oszicar.count("RMM:")
        mags = re.findall(r"mag=\s*(-?\d+\.\d+)", oszicar)
        if mags:
            out["total_magnetization_muB"] = float(mags[-1])
    kpoints = read("KPOINTS")
    if kpoints:
        out["kpoints_file"] = kpoints.splitlines()
    return out


# --------------------------------------------------------------------------
# collect
# --------------------------------------------------------------------------
def _load_results(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    found: dict[str, dict[str, Any]] = {}
    for task in payload["tasks"]:
        path = RESULTS / f"{task['task_id']}.json"
        if not path.is_file():
            continue
        record = json.loads(path.read_text())
        obs = record["observation"]
        found[task["task_id"]] = {
            "task": task,
            "energy_per_atom_eV": float(obs["energy_per_atom_eV"]),
            "diagnostics": _stage_diagnostics(task["task_id"]),
            "applied_inputs": record.get("applied_inputs", {}),
        }
    return found


def _quadratic_vertex(xs: list[float], ys: list[float]) -> tuple[float, float] | None:
    """Vertex of the least-squares parabola through the E(V) points.

    Three volume points give exactly determined coefficients; the vertex is a
    minimum only when the curvature is positive, which is the physical branch.
    """

    if len(xs) < 3:
        return None
    coeffs = np.polyfit(np.asarray(xs, float), np.asarray(ys, float), 2)
    curvature = float(coeffs[0])
    if curvature <= 0:
        return None
    vertex = float(-coeffs[1] / (2.0 * curvature))
    return vertex, float(np.polyval(coeffs, vertex))


def _zero_pressure_volume(
    volumes: list[float], pressures: list[float | None]
) -> float | None:
    """Linear P(V) zero crossing from the bracketing pair of volume points.

    VASP prints ``external pressure`` in kB for every static; the sign is
    positive when the cell is compressed.  Two of the three scanned volumes
    normally bracket P = 0 for an equilibrium geometry, and the secant crossing
    is what "the volume the ISIF=8 protocol would settle on" means.  Points
    whose pressure could not be read are dropped rather than guessed.
    """

    pairs = [(v, p) for v, p in zip(volumes, pressures) if p is not None]
    if len(pairs) < 2:
        return None
    pairs.sort()
    for (v0, p0), (v1, p1) in zip(pairs, pairs[1:]):
        if p0 == 0.0:
            return float(v0)
        if p0 * p1 < 0.0:
            return float(v0 - p0 * (v1 - v0) / (p1 - p0))
    return None


def _endpoint_reference(
    data: dict[str, dict[str, Any]], encut: int, mesh: tuple[int, int, int]
) -> float | None:
    """x=0.5 endpoint reference at one (ENCUT, mesh), or None if incomplete.

    The x=0.5 reference is the arithmetic mean of the two pure endpoints,
    ``0.5*E(Al) + 0.5*E(Nb)``, which is what Redlich-Kister L0 at x=0.5
    reduces to.  Both endpoints must be present: substituting one endpoint
    into the other's place would silently move the reference by tens of
    meV/atom.
    """

    parts = {}
    for el in ("Al", "Nb"):
        tid = _task_id(f"ep-{el}", encut, mesh)
        if tid in data:
            parts[el] = data[tid]["energy_per_atom_eV"]
    if len(parts) != 2:
        return None
    return 0.5 * parts["Al"] + 0.5 * parts["Nb"]


def collect() -> int:
    payload = _load()
    data = _load_results(payload)
    missing = [t["task_id"] for t in payload["tasks"] if t["task_id"] not in data]
    for task_id in missing:
        print(f"  MISSING {task_id}")

    alloys = [t for t in payload["tasks"] if t["kind"] == "sqs_alloy"]
    endpoints = [t for t in payload["tasks"] if t["kind"] == "endpoint"]

    # ---- endpoint reference energies, per (ENCUT, mesh) ---------------------
    ref_by_encut: dict[int, float] = {}
    ref_rows: list[dict[str, Any]] = []
    for encut in ENCUTS:
        parts = {}
        for el in ("Al", "Nb"):
            tid = _task_id(f"ep-{el}", encut, EP_MESHES[0])
            if tid in data:
                parts[el] = data[tid]["energy_per_atom_eV"]
        if len(parts) == 2:
            ref_by_encut[encut] = 0.5 * parts["Al"] + 0.5 * parts["Nb"]
            ref_rows.append({"encut_eV": encut, "mesh": list(EP_MESHES[0]),
                             "Al": parts["Al"], "Nb": parts["Nb"],
                             "reference_eV_per_atom": ref_by_encut[encut]})

    # ---- P1: ENCUT ----------------------------------------------------------
    encut_rows: list[dict[str, Any]] = []
    for encut in ENCUTS:
        per_volume: list[tuple[float, float]] = []
        pressures: list[float] = []
        complete = True
        for scale in VOLUME_SCALES:
            sid = f"sqs-x050-s{int(round(scale * 100)):03d}"
            tid = _task_id(sid, encut, ALLOY_MESHES[0])
            if tid not in data:
                complete = False
                continue
            rec = data[tid]
            vpa = rec["task"]["volume_per_atom_ang3"]
            per_volume.append((vpa, rec["energy_per_atom_eV"]))
            pressure = rec["diagnostics"].get("external_pressure_kB")
            pressures.append(pressure if pressure is not None else float("nan"))
        pressures = [None if np.isnan(p) else p for p in pressures]
        row: dict[str, Any] = {
            "encut_eV": encut,
            "complete": complete,
            "points": [{"volume_per_atom_ang3": v, "energy_per_atom_eV": e,
                        "pressure_kB": p}
                       for (v, e), p in zip(per_volume, pressures)],
        }
        if complete and len(per_volume) == 3:
            volumes = [v for v, _ in per_volume]
            energies = [e for _, e in per_volume]
            vertex = _quadratic_vertex(volumes, energies)
            if vertex is not None:
                row["v_eq_quadratic_fit_ang3_per_atom"] = vertex[0]
                row["e_at_v_eq_eV_per_atom"] = vertex[1]
            v_zero = _zero_pressure_volume(volumes, pressures)
            if v_zero is not None:
                row["v_eq_zero_pressure_ang3_per_atom"] = v_zero
            # mixing enthalpy both at the fixed V0 geometry and at V_eq
            e_v0 = energies[1]
            ref = ref_by_encut.get(encut)
            if ref is not None:
                row["h_mix_at_v0_meV_per_atom"] = (e_v0 - ref) * 1000.0
                row["h_mix_at_v0_J_per_mol_atom"] = (e_v0 - ref) * EV_PER_ATOM_TO_J_PER_MOL_ATOM
                if vertex is not None:
                    row["h_mix_at_v_eq_meV_per_atom"] = (vertex[1] - ref) * 1000.0
                    row["h_mix_at_v_eq_J_per_mol_atom"] = (
                        (vertex[1] - ref) * EV_PER_ATOM_TO_J_PER_MOL_ATOM)
            known = [abs(p) for p in pressures if p is not None]
            if known:
                row["max_abs_pressure_kB"] = float(max(known))
            # The three sampled |P| values: at equilibrium the middle volume
            # should sit near zero and the outer two should straddle it with
            # opposite signs.  ``max_abs_pressure`` is NOT a convergence
            # residual -- the outer points sit +-1 % from V0 and
            # dP/dV ~ -82 kB/(A^3/atom) (identical to <0.1 % across cutoffs),
            # so it is simply the width of the scanned grid.  The meaningful
            # residual stress is P at V0, which measures how far the frozen
            # start geometry is from this cutoff's own equilibrium.
            row["pressure_at_v0_kB"] = pressures[1]
            row["abs_pressures_kB"] = known
        encut_rows.append(row)

    # ---- P2: k-mesh ---------------------------------------------------------
    #
    # Two readings are computed and both are reported, because they answer
    # different questions and they disagree:
    #
    # (a) ``h_mix_meV_per_atom`` -- alloy mesh refined, endpoint reference held
    #     at the BASELINE 4x4x4 endpoint.  This is what the original P2 pass
    #     rule compared, and it is not a convergence measure of Hmix: the
    #     endpoints' own mesh error (Al  +7.7 meV/atom at 4->6, Nb -10.4) is
    #     held fixed on the reference side, so it cancels against whatever the
    #     alloy does.  It is reported for continuity with the pre-registered
    #     rule, and it is the reason that rule alone is not sufficient.
    #
    # (b) ``h_mix_mesh_matched_meV_per_atom`` -- every mesh rung is formed
    #     against the endpoint computed on the HOMOLOGOUS mesh (2x4x4/4x4x4,
    #     3x6x6/6x6x6, 4x8x8/8x8x8).  This is the mesh-convergence curve of
    #     Hmix itself, and it is what the verdict uses.
    kpoint_rows: list[dict[str, Any]] = []
    baseline_ref = ref_by_encut.get(BASE_ENCUT)
    for mesh_index, mesh in enumerate(ALLOY_MESHES):
        tid = _task_id("sqs-x050-s100", BASE_ENCUT, mesh)
        endpoint_mesh = EP_MESHES[min(mesh_index, len(EP_MESHES) - 1)]
        row = {"alloy_mesh": list(mesh), "endpoint_mesh": list(endpoint_mesh),
               "task_id": tid}
        if tid in data:
            rec = data[tid]
            energy = rec["energy_per_atom_eV"]
            row["energy_per_atom_eV"] = energy
            row["diagnostics"] = {k: rec["diagnostics"].get(k) for k in
                                  ("nkpts_irreducible", "nbands", "nplw",
                                   "external_pressure_kB", "elapsed_seconds")}
            if baseline_ref is not None:
                row["h_mix_meV_per_atom"] = (energy - baseline_ref) * 1000.0
                row["h_mix_J_per_mol_atom"] = (
                    (energy - baseline_ref) * EV_PER_ATOM_TO_J_PER_MOL_ATOM)
                row["h_mix_reference"] = "endpoints fixed at baseline mesh"
            matched = _endpoint_reference(data, BASE_ENCUT, endpoint_mesh)
            if matched is not None:
                row["h_mix_mesh_matched_meV_per_atom"] = (energy - matched) * 1000.0
                row["h_mix_mesh_matched_J_per_mol_atom"] = (
                    (energy - matched) * EV_PER_ATOM_TO_J_PER_MOL_ATOM)
                row["mesh_matched_reference_eV_per_atom"] = matched
        kpoint_rows.append(row)

    endpoint_kpoint_rows: list[dict[str, Any]] = []
    for el in ("Al", "Nb"):
        series = []
        for mesh in EP_MESHES:
            tid = _task_id(f"ep-{el}", BASE_ENCUT, mesh)
            entry = {"mesh": list(mesh), "task_id": tid}
            if tid in data:
                entry["energy_per_atom_eV"] = data[tid]["energy_per_atom_eV"]
                entry["nkpts_irreducible"] = data[tid]["diagnostics"].get("nkpts_irreducible")
                entry["elapsed_seconds"] = data[tid]["diagnostics"].get("elapsed_seconds")
            series.append(entry)
        present = [e["energy_per_atom_eV"] for e in series if "energy_per_atom_eV" in e]
        spread = 1000.0 * (max(present) - min(present)) if len(present) > 1 else None
        endpoint_kpoint_rows.append({
            "element": el, "series": series,
            "energy_spread_meV_per_atom": spread,
            "is_homologously_paired": len(series) == len(ALLOY_MESHES),
        })

    # ---- verdicts -----------------------------------------------------------
    verdict = {"encut": "INCOMPLETE", "kpoints": "INCOMPLETE", "endpoints": "INCOMPLETE"}
    details: dict[str, Any] = {}

    by_encut = {row["encut_eV"]: row for row in encut_rows if row.get("complete")}
    if 520 in by_encut and 560 in by_encut:
        lo, hi = by_encut[520], by_encut[560]
        d_vertex = d_zero = d_hmix_v0 = d_hmix_veq = None
        if "v_eq_quadratic_fit_ang3_per_atom" in lo and "v_eq_quadratic_fit_ang3_per_atom" in hi:
            d_vertex = 100.0 * (hi["v_eq_quadratic_fit_ang3_per_atom"]
                                / lo["v_eq_quadratic_fit_ang3_per_atom"] - 1.0)
        if "v_eq_zero_pressure_ang3_per_atom" in lo and "v_eq_zero_pressure_ang3_per_atom" in hi:
            d_zero = 100.0 * (hi["v_eq_zero_pressure_ang3_per_atom"]
                              / lo["v_eq_zero_pressure_ang3_per_atom"] - 1.0)
        if "h_mix_at_v0_meV_per_atom" in lo and "h_mix_at_v0_meV_per_atom" in hi:
            d_hmix_v0 = hi["h_mix_at_v0_meV_per_atom"] - lo["h_mix_at_v0_meV_per_atom"]
        if "h_mix_at_v_eq_meV_per_atom" in lo and "h_mix_at_v_eq_meV_per_atom" in hi:
            d_hmix_veq = hi["h_mix_at_v_eq_meV_per_atom"] - lo["h_mix_at_v_eq_meV_per_atom"]
        details["encut_520_to_560"] = {
            "delta_v_eq_quadratic_fit_percent": d_vertex,
            "delta_v_eq_zero_pressure_percent": d_zero,
            "delta_h_mix_at_v0_meV_per_atom": d_hmix_v0,
            "delta_h_mix_at_v_eq_meV_per_atom": d_hmix_veq,
        }
        ok = True
        if d_vertex is not None:
            ok &= abs(d_vertex) < CRITERION["encut_volume_change_percent_max"]
        if d_zero is not None:
            ok &= abs(d_zero) < CRITERION["encut_volume_change_percent_max"]
        if d_hmix_veq is not None:
            ok &= abs(d_hmix_veq) < CRITERION["encut_hmix_change_meV_per_atom_max"]
        if d_hmix_v0 is not None:
            ok &= abs(d_hmix_v0) < CRITERION["encut_hmix_change_meV_per_atom_max"]
        verdict["encut"] = "PASS: ENCUT=520 is converged" if ok else \
            "FAIL: ENCUT=520 is NOT converged; raise it and rerun production"

    k_by_mesh = {tuple(row["alloy_mesh"]): row for row in kpoint_rows}
    matched = {m: row["h_mix_mesh_matched_meV_per_atom"] for m, row in k_by_mesh.items()
               if "h_mix_mesh_matched_meV_per_atom" in row}
    baseline_reading = {m: row["h_mix_meV_per_atom"] for m, row in k_by_mesh.items()
                        if "h_mix_meV_per_atom" in row}

    if ALLOY_MESHES[0] in matched and ALLOY_MESHES[1] in matched:
        d = matched[ALLOY_MESHES[1]] - matched[ALLOY_MESHES[0]]
        d_asis = (baseline_reading.get(ALLOY_MESHES[1], float("nan"))
                  - baseline_reading.get(ALLOY_MESHES[0], float("nan")))
        details["kpoints_3x6x6_minus_2x4x4"] = {
            "delta_h_mix_mesh_matched_meV_per_atom": d,
            "delta_h_mix_mesh_matched_J_per_mol_atom": d * EV_PER_ATOM_TO_J_PER_MOL_ATOM,
            "delta_h_mix_endpoints_held_at_baseline_meV_per_atom": d_asis,
            "delta_alloy_energy_per_atom_meV": 1000.0 * (
                k_by_mesh[ALLOY_MESHES[1]]["energy_per_atom_eV"]
                - k_by_mesh[ALLOY_MESHES[0]]["energy_per_atom_eV"]),
        }
        if len(ALLOY_MESHES) == 3 and ALLOY_MESHES[2] in matched:
            d2 = matched[ALLOY_MESHES[2]] - matched[ALLOY_MESHES[1]]
            details["kpoints_4x8x8_minus_3x6x6"] = {
                "delta_h_mix_mesh_matched_meV_per_atom": d2,
                "delta_alloy_energy_per_atom_meV": 1000.0 * (
                    k_by_mesh[ALLOY_MESHES[2]]["energy_per_atom_eV"]
                    - k_by_mesh[ALLOY_MESHES[1]]["energy_per_atom_eV"]),
            }
        endpoint_spread = {row["element"]: row.get("energy_spread_meV_per_atom")
                           for row in endpoint_kpoint_rows}
        details["endpoint_own_mesh_convergence_meV_per_atom"] = endpoint_spread
        worst_endpoint = max((abs(v) for v in endpoint_spread.values()
                              if v is not None), default=float("nan"))
        # A converged Hmix REQUIRES both sides to be converged independently:
        # a mesh-matched difference can still be small while every term is
        # still drifting (that is exactly what the as-is reading did).  So the
        # verdict tests the mesh-matched rung AND the endpoint drift.
        hmix_ok = all(abs(x) < CRITERION["kpoints_hmix_change_meV_per_atom_max"]
                      for x in matched.values())
        fine_enough = len(matched) >= 2 and (
            abs(d) < CRITERION["kpoints_hmix_change_meV_per_atom_max"])
        # The endpoint drift is diagnostic of the SAME absolute k-spacing
        # question, so it is reported against the same 1 meV/atom bar but does
        # not by itself fail the alloy mesh: a converged Hmix with a drifting
        # endpoint means the ENDPOINTS need a denser mesh (their own runs),
        # which is a separate production decision recorded in the doc.
        if fine_enough and hmix_ok:
            verdict["kpoints"] = "PASS: 2x4x4 Hmix is converged (mesh-matched)"
        else:
            verdict["kpoints"] = ("FAIL: 2x4x4 Hmix is NOT converged; "
                                  "refine the mesh and rerun production")
        if endpoint_spread and not np.isnan(worst_endpoint) and \
                worst_endpoint > CRITERION["kpoints_hmix_change_meV_per_atom_max"]:
            verdict["endpoints"] = (
                f"FAIL: pure endpoints are NOT mesh-converged "
                f"({worst_endpoint:.2f} meV/atom spread across "
                f"{'/'.join(_mesh_str(m) for m in EP_MESHES)}); the baseline "
                f"endpoint mesh must be densified")
        else:
            verdict["endpoints"] = "PASS: pure endpoints are mesh-converged"

    # ---- write and print ----------------------------------------------------
    out = {
        "schema": SCHEMA,
        "collected_at": _now(),
        "system": SYSTEM_NAME,
        "x_A": X_A,
        "encut_eV": list(ENCUTS),
        "volume_scales": list(VOLUME_SCALES),
        "alloy_meshes": [list(m) for m in ALLOY_MESHES],
        "criteria": CRITERION,
        "endpoint_references": ref_rows,
        "encut_series": encut_rows,
        "kpoints_alloy_series": kpoint_rows,
        "kpoints_endpoint_series": endpoint_kpoint_rows,
        "details": details,
        "verdict": verdict,
        "missing_tasks": missing,
        "cost_anchor_source": COST_ANCHOR_SOURCE,
    }
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print("\n--- endpoint references (eV/atom, own equilibrium volume) ---")
    for row in ref_rows:
        print(f"  ENCUT={row['encut_eV']:3d}  Al={row['Al']:.8f}  Nb={row['Nb']:.8f}  "
              f"ref(x=0.5)={row['reference_eV_per_atom']:.8f}")

    print("\n--- P1: ENCUT, alloy E(V) at V0 x {0.99, 1.00, 1.01} ---")
    print(f"  {'ENCUT':>5s} {'V_eq(quad)':>12s} {'V_eq(P=0)':>12s} "
          f"{'Hmix(V0)':>12s} {'Hmix(Veq)':>12s} {'P(V0)':>8s}")
    print(f"  {'eV':>5s} {'A^3/atom':>12s} {'A^3/atom':>12s} "
          f"{'meV/atom':>12s} {'meV/atom':>12s} {'kB':>8s}")
    for row in encut_rows:
        if not row["complete"]:
            print(f"  {row['encut_eV']:>5d} {'incomplete':>12s}")
            continue
        print(f"  {row['encut_eV']:>5d} "
              f"{_fmt(row.get('v_eq_quadratic_fit_ang3_per_atom')):>12s} "
              f"{_fmt(row.get('v_eq_zero_pressure_ang3_per_atom')):>12s} "
              f"{_fmt(row.get('h_mix_at_v0_meV_per_atom'), 3):>12s} "
              f"{_fmt(row.get('h_mix_at_v_eq_meV_per_atom'), 3):>12s} "
              f"{_fmt(row.get('pressure_at_v0_kB'), 3):>8s}")

    print("\n--- P2: k-mesh, alloy at ENCUT=520, V0 ---")
    print(f"  {'alloy':>7s} {'ep-mesh':>8s} {'nkpts':>6s} {'E/atom(eV)':>14s} "
          f"{'Hmix as-is':>12s} {'Hmix matched':>13s}")
    print(f"  {'':>7s} {'':>8s} {'':>6s} {'':>14s} {'meV/atom':>12s} {'meV/atom':>13s}")
    for row in kpoint_rows:
        d = row.get("diagnostics", {})
        print(f"  {_mesh_str(row['alloy_mesh']):>7s} "
              f"{_mesh_str(row['endpoint_mesh']):>8s} "
              f"{str(d.get('nkpts_irreducible', 'NA')):>6s} "
              f"{_fmt(row.get('energy_per_atom_eV'), 8):>14s} "
              f"{_fmt(row.get('h_mix_meV_per_atom'), 3):>12s} "
              f"{_fmt(row.get('h_mix_mesh_matched_meV_per_atom'), 3):>13s}")

    print("\n--- P2: k-mesh, endpoints at ENCUT=520 (own convergence) ---")
    for row in endpoint_kpoint_rows:
        cells = [f"{_mesh_str(e['mesh'])}:nk={e.get('nkpts_irreducible', 'NA')}"
                 for e in row["series"]]
        print(f"  {row['element']:>2s}  {'  '.join(cells)}  "
              f"E-spread={_fmt(row.get('energy_spread_meV_per_atom'), 3)} meV/atom")

    if details:
        print("\n--- 520 -> 560 differences ---")
        for key, value in details.items():
            if "encut" in key:
                for name, val in value.items():
                    print(f"  {name:44s} {_fmt(val, 4)}")
    if "kpoints_3x6x6_minus_2x4x4" in details:
        print("\n--- k-mesh rungs ---")
        for key in ("kpoints_3x6x6_minus_2x4x4", "kpoints_4x8x8_minus_3x6x6"):
            if key not in details:
                continue
            for name, val in details[key].items():
                print(f"  {key:28s} {name:34s} {_fmt(val, 3)}")

    print(f"\nverdict ENCUT   : {verdict['encut']}")
    print(f"verdict KPOINTS : {verdict['kpoints']}")
    print(f"verdict ENDPOINT: {verdict['endpoints']}")
    if missing:
        print(f"\n{len(missing)}/{len(payload['tasks'])} tasks incomplete; "
              f"verdicts above cover only complete series.")
        return 1
    return 0


def _fmt(value: Any, digits: int = 6) -> str:
    if value is None:
        return "NA"
    return f"{value:.{digits}f}"


def _mesh_str(mesh: list[int]) -> str:
    return "{}x{}x{}".format(*mesh)


# --------------------------------------------------------------------------
# submit / status
# --------------------------------------------------------------------------
def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: user-gated.")
        print("  inspect : python scripts/sqs_convergence.py --submit --dry-run")
        print("  submit  : python scripts/sqs_convergence.py --submit --confirm")
        return 2
    payload = _load()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}

    pending = []
    for task in sorted(payload["tasks"], key=lambda t: (t["priority"], t["task_id"])):
        tid = task["task_id"]
        if (RESULTS / f"{tid}.json").is_file():
            print(f"  {tid:28s} already complete; skip")
            continue
        existing = [e for e in ledger["entries"]
                    if e.get("task_id") == tid and e.get("state") == "submitted"]
        if existing:
            job_id = str(existing[-1].get("job_id") or "")
            if job_id and job_id in _live_job_ids():
                print(f"  {tid:28s} already submitted as {job_id} (still live); skip")
                continue
            # Reaching here means the submission died: either it never produced
            # a result (crashed outside VASP) or it was cancelled.  A cancelled
            # job cannot be resumed and slurmdbd accounting is disabled here, so
            # "not in squeue" is the only signal available.  Resubmit rather than
            # silently drop the point -- ``run_flow(resume=True)`` reuses any
            # completed stage, so a resubmission never recomputes a finished VASP
            # run; it only redoes the failed step.
            print(f"  {tid:28s} prior job {job_id or '<none>'} is no longer queued; "
                  f"resubmitting")
        pending.append(task)

    if dry_run:
        print(f"\n[DRY-RUN] {len(pending)} tasks would be submitted "
              f"(of {len(payload['tasks'])} total); nothing is sent to Slurm.\n")
        for task in pending:
            config = _config(manager, task)
            cmd = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_convergence.py'} " \
                  f"--run-task {task['task_id']}"
            print(f"  {task['task_id']:28s} ENCUT={task['encut']:3d} eV "
                  f"mesh={_mesh_str(task['mesh'])} "
                  f"V/at={task['volume_per_atom_ang3']:.6f} A^3  n={task['n_sites']}")
            print(f"    slurm: nodelist={config.nodelist} partition={config.partition} "
                  f"ntasks={config.ntasks} mem={config.memory} time={config.time_limit}")
            print(f"    cmd  : {cmd}")
        print(f"\n[DRY-RUN] resource total if all run: {len(pending)} x "
              f"{NTASKS} tasks; at most {48 // NTASKS} run concurrently on {NODELIST}.")
        return 0

    for task in pending:
        tid = task["task_id"]
        config = _config(manager, task)
        cmd = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_convergence.py'} --run-task {tid}"
        job_id = manager.submit_command(
            command=cmd, config=config,
            conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu",
            work_dir=PROJECT_ROOT,
            intent_key=f"sqs-convergence:{tid}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({"task_id": tid, "job_id": job_id, "state": state,
                                  "command": cmd, "submitted_at": _now()})
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {tid:28s} {state} job_id={job_id}")
    return 0


def _live_job_ids() -> set[str]:
    """Job ids currently known to Slurm (queued or running) for this user."""

    import getpass
    import subprocess

    try:
        out = subprocess.run(
            ["squeue", "-h", "-u", getpass.getuser(), "-o", "%i"],
            capture_output=True, text=True, check=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return set()
    return {line.strip() for line in out.stdout.splitlines() if line.strip()}


def _config(manager: SlurmJobManager, task: dict[str, Any]):
    return manager.get_cpu_config(
        job_name=f"sqsconv-{task['task_id']}"[:64],
        output_log=str(LOGS / f"{task['task_id']}.log"),
        ntasks=NTASKS, memory=MEMORY, time_limit=TIME_LIMIT,
        partition=PARTITION, nodelist=NODELIST,
    )


def status() -> int:
    payload = _load()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    live: dict[str, dict[str, Any]] = {}
    try:
        import subprocess
        out = subprocess.run(["squeue", "-u", __import__("getpass").getuser(),
                              "-o", "%i %T %M %N %j"], capture_output=True, text=True)
        for line in out.stdout.splitlines()[1:]:
            parts = line.split(None, 4)
            if len(parts) == 5:
                live[parts[0]] = {"state": parts[1], "time": parts[2], "node": parts[3],
                                  "name": parts[4]}
    except Exception:
        pass
    for task in sorted(payload["tasks"], key=lambda t: (t["priority"], t["task_id"])):
        tid = task["task_id"]
        mark = "done" if tid in done else "pending"
        entry = next((e for e in reversed(ledger["entries"]) if e.get("task_id") == tid), None)
        job = entry["job_id"] if entry and entry.get("job_id") else "-"
        info = live.get(str(job), {})
        suffix = f" job={job} {info.get('state', '-')} {info.get('time', '')}".rstrip()
        print(f"  {tid:28s} {mark:8s}{suffix}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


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
