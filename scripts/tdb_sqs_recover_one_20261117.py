#!/usr/bin/env python3
"""Recover exactly one failed SQS endpoint or point without resubmitting it.

The plan is prepared by the supervisor.  This script never submits/cancels
Slurm, changes physical settings, or retries automatically.  In dry-run mode it
only validates the plan, archive, manifest, and checkpoint.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import time
import traceback
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Mapping
from zoneinfo import ZoneInfo

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from emmet.core.tasks import TaskDoc
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar, Kpoints, Outcar, Vasprun

import main_sqs
from htvasp.model import SqsSystem, payload_checksum, structure_checksum
from htvasp.model.sqs import SqsCalculationSpec
from htvasp.sqs.orchestrator import SqsOrchestrationError, SqsOrchestrator
from htvasp.sqs.task_doc import SqsStaticObservation
from htvasp.slurm import atomic_json_write
from htvasp.workflows import SqsMixingWorker

SCRIPTS_ROOT = PROJECT_ROOT / "scripts"
if str(SCRIPTS_ROOT) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_ROOT))
import tdb_sqs_postrun_audit_20261117 as postrun_audit

LOCAL_TIMEZONE = ZoneInfo("Asia/Shanghai")
REQUIRED_PLAN_FIELDS = (
    "run_root",
    "pair",
    "kind",
    "calculation_id",
    "expected_batch_fingerprint",
    "start_structure",
    "initial_structure_checksum",
    "start_structure_checksum",
    "failed_task_archive",
    "original_failure_path",
    "reason",
)


@dataclass(frozen=True)
class RecoveryContext:
    plan_path: Path
    plan: Mapping[str, Any]
    run_root: Path
    pair: str
    kind: str
    calculation_id: str
    expected_batch_fingerprint: str
    target: SqsCalculationSpec
    endpoint_cache_key: str | None
    checkpoint_path: Path
    checkpoint: Structure
    initial_structure: Structure
    failed_task_archive: Path
    canonical_task: Path
    resume_completed_first: bool
    previous_failure: Mapping[str, Any] | None
    failure_archive: Mapping[str, Any]
    archive_store_summary: Mapping[str, Any] | None
    archive_first_input: Mapping[str, Any] | None


def _now() -> str:
    return datetime.now(LOCAL_TIMEZONE).isoformat()


def _job_id() -> str | None:
    return os.environ.get("SLURM_JOB_ID") or os.environ.get("SLURM_JOBID")


def _resolve_path(value: str | Path, base: Path) -> Path:
    path = Path(value).expanduser()
    return (path if path.is_absolute() else base / path).resolve()


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256_file(path: Path) -> str:
    import hashlib

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _relative_to(path: Path, root: Path, label: str) -> Path:
    resolved = path.resolve()
    try:
        resolved.relative_to(root.resolve())
    except ValueError as exc:
        raise SqsOrchestrationError(f"{label} escapes {root}: {resolved}") from exc
    return resolved


def _task_archive(archive_root: Path, kind: str, calculation_id: str) -> Path:
    for candidate in (
        archive_root / calculation_id,
        archive_root / "runs" / kind / calculation_id,
        archive_root,
    ):
        if candidate.is_dir() and (candidate / "store.json").is_file():
            return candidate.resolve()
    raise SqsOrchestrationError(
        f"failed_task_archive does not contain the target task: {archive_root}"
    )


def _selected_record(manifest: Any, kind: str, calculation_id: str) -> Any:
    if kind == "endpoint":
        records = [
            record
            for record in manifest.endpoints
            if record.spec.calculation_id == calculation_id
        ]
    else:
        records = [
            point
            for system in manifest.systems
            for point in system.points
            if point.calculation_id == calculation_id
        ]
    if len(records) != 1:
        raise SqsOrchestrationError(
            f"Expected exactly one {kind} record for {calculation_id}, found {len(records)}"
        )
    return records[0]


def _snapshot_unselected(manifest: Any, kind: str, calculation_id: str) -> dict[str, Any]:
    snapshot: dict[str, Any] = {}
    for endpoint in manifest.endpoints:
        if kind == "endpoint" and endpoint.spec.calculation_id == calculation_id:
            continue
        snapshot[f"endpoint:{endpoint.cache_key}"] = {
            "state": endpoint.state,
            "observation_path": endpoint.observation_path,
        }
    for system in manifest.systems:
        for point in system.points:
            if kind == "point" and point.calculation_id == calculation_id:
                continue
            snapshot[f"point:{point.calculation_id}"] = {
                "state": point.state,
                "observation_path": point.observation_path,
            }
    return snapshot


def _assert_invariants(
    context: RecoveryContext,
    manifest: Any,
    expected_unselected: Mapping[str, Any],
) -> None:
    if manifest.batch_fingerprint != context.expected_batch_fingerprint:
        raise SqsOrchestrationError(
            "manifest.batch_fingerprint changed during recovery: "
            f"{manifest.batch_fingerprint} != {context.expected_batch_fingerprint}"
        )
    current = _snapshot_unselected(manifest, context.kind, context.calculation_id)
    if current != dict(expected_unselected):
        raise SqsOrchestrationError(
            "An unselected spec changed state/observation during recovery"
        )


def _validate_completed_first_archive(task_archive: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    store_path = task_archive / "store.json"
    store_data_path = task_archive / "store-data.json"
    first_round = task_archive / "1-sqs_relax_1"
    for path in (store_path, store_data_path, first_round):
        if not path.exists():
            raise SqsOrchestrationError(f"Completed-first archive is missing: {path}")
    records = _read_json(store_path)
    if not isinstance(records, list) or len(records) != 1:
        raise SqsOrchestrationError(
            "Completed-first store.json must contain exactly one job record"
        )
    record = records[0]
    if record.get("name") != "sqs relax 1" or int(record.get("index", -1)) != 1:
        raise SqsOrchestrationError(
            "Completed-first store.json does not contain the first SQS relaxation"
        )
    output = record.get("output")
    output_state = output.get("state") if isinstance(output, Mapping) else None
    if record.get("state") != "successful" and output_state != "successful":
        raise SqsOrchestrationError(
            "Completed-first store.json record is not successful"
        )
    dir_name = str((output or {}).get("dir_name", "")).rstrip("/") if isinstance(output, Mapping) else ""
    if dir_name.split("/")[-1] != "1-sqs_relax_1":
        raise SqsOrchestrationError(
            "Completed-first store.json is not bound to 1-sqs_relax_1"
        )
    for name in ("CONTCAR.gz", "WAVECAR.gz"):
        path = first_round / name
        if not path.is_file() or path.stat().st_size <= 0:
            raise SqsOrchestrationError(f"Completed-first archive lacks non-empty {path}")
    _read_json(store_data_path)
    summary = {
        "store_json": str(store_path),
        "store_json_sha256": _sha256_file(store_path),
        "store_data_json": str(store_data_path),
        "store_data_json_sha256": _sha256_file(store_data_path),
        "record": {
            "name": record.get("name"),
            "index": record.get("index"),
            "state": record.get("state") or output_state,
            "uuid": record.get("uuid"),
        },
        "first_round": str(first_round),
        "first_round_contcar_gz_bytes": (first_round / "CONTCAR.gz").stat().st_size,
        "first_round_wavecar_gz_bytes": (first_round / "WAVECAR.gz").stat().st_size,
    }
    return record, summary


def _archive_input_summary(task_dir: Path) -> dict[str, Any]:
    structure = Structure.from_file(
        _existing_file(task_dir, ("POSCAR.gz", "POSCAR"))
    )
    kpoints = Kpoints.from_file(
        _existing_file(task_dir, ("KPOINTS.gz", "KPOINTS"))
    )
    return {
        "task_dir": str(task_dir),
        "n_sites": len(structure),
        "volume_A3": float(structure.lattice.volume),
        "kpoints": {
            "style_name": getattr(kpoints.style, "name", str(kpoints.style)),
            "grid": [int(value) for value in kpoints.kpts[0]],
            "shift": [float(value) for value in kpoints.kpts_shift],
        },
    }


def _validate(plan_path: Path, *, require_pending: bool) -> RecoveryContext:
    plan = _read_json(plan_path)
    if not isinstance(plan, Mapping):
        raise SqsOrchestrationError("Recovery plan must be a JSON object")
    missing = [name for name in REQUIRED_PLAN_FIELDS if plan.get(name) in (None, "")]
    if missing:
        raise SqsOrchestrationError(f"Recovery plan is missing fields: {missing}")
    if not str(plan["reason"]).strip():
        raise SqsOrchestrationError("Recovery plan reason must be non-empty")
    resume_completed_first = plan.get("resume_completed_first", False)
    if not isinstance(resume_completed_first, bool):
        raise SqsOrchestrationError("resume_completed_first must be a boolean")

    base = plan_path.parent
    run_root = _resolve_path(plan["run_root"], base)
    pair = SqsSystem.from_name(str(plan["pair"])).canonical_name
    if pair != str(plan["pair"]):
        raise SqsOrchestrationError(f"pair must be canonical: expected {pair}")
    kind = str(plan["kind"]).strip().lower()
    if kind not in {"endpoint", "point"}:
        raise SqsOrchestrationError("kind must be endpoint or point")
    calculation_id = str(plan["calculation_id"]).strip()
    expected_batch_fingerprint = str(plan["expected_batch_fingerprint"]).strip()

    orchestrator = SqsOrchestrator(run_root)
    manifest = orchestrator.load()
    manifest.assert_valid(run_root)
    if manifest.batch_fingerprint != expected_batch_fingerprint:
        raise SqsOrchestrationError(
            "Plan expected_batch_fingerprint does not match manifest.batch_fingerprint"
        )
    if len(manifest.systems) != 1 or manifest.systems[0].system_id != pair:
        raise SqsOrchestrationError(
            f"Plan pair {pair} does not match the single manifest system"
        )
    if plan.get("run_id") is not None:
        if str(plan["run_id"]) != str(manifest.calculation.get("run_id")):
            raise SqsOrchestrationError("Plan run_id does not match manifest calculation.run_id")
    if plan.get("settings_fingerprint") is not None:
        if str(plan["settings_fingerprint"]) != str(manifest.calculation.get("settings_fingerprint")):
            raise SqsOrchestrationError("Plan settings_fingerprint does not match manifest")

    record = _selected_record(manifest, kind, calculation_id)
    target = record.spec
    if target.kind != kind or target.calculation_id != calculation_id:
        raise SqsOrchestrationError("Target spec does not match plan kind/calculation_id")
    allowed_states = {"pending", "failed"} if not require_pending else {"pending"}
    if record.state not in allowed_states:
        raise SqsOrchestrationError(
            f"Target record state must be one of {sorted(allowed_states)}, got {record.state!r}"
        )

    canonical_task = run_root / "runs" / kind / calculation_id
    if plan.get("canonical_task") is not None:
        planned_canonical = _resolve_path(plan["canonical_task"], base)
        if planned_canonical != canonical_task.resolve():
            raise SqsOrchestrationError("Plan canonical_task does not match run_root/kind/id")
    if canonical_task.exists():
        raise SqsOrchestrationError(f"Canonical task already exists: {canonical_task}")

    archive_root = _resolve_path(plan["failed_task_archive"], base)
    task_archive = _task_archive(archive_root, kind, calculation_id)
    checkpoint_path = _resolve_path(plan["start_structure"], base)
    _relative_to(checkpoint_path, task_archive, "start_structure")
    if not checkpoint_path.is_file():
        raise SqsOrchestrationError(f"checkpoint does not exist: {checkpoint_path}")

    checkpoint = Structure.from_file(checkpoint_path)
    initial_structure = main_sqs._structure_for_spec(run_root, target)
    if len(checkpoint) != len(initial_structure):
        raise SqsOrchestrationError("checkpoint and initial spec site counts differ")
    if len(checkpoint) != target.structure.n_sites:
        raise SqsOrchestrationError("checkpoint site count differs from target spec")
    checkpoint_species = tuple(str(site.specie) for site in checkpoint)
    initial_species = tuple(str(site.specie) for site in initial_structure)
    if checkpoint_species != initial_species:
        raise SqsOrchestrationError("checkpoint element order differs from initial spec")
    if checkpoint.composition != initial_structure.composition:
        raise SqsOrchestrationError("checkpoint composition differs from initial spec")
    if structure_checksum(checkpoint) != str(plan["start_structure_checksum"]):
        raise SqsOrchestrationError("start_structure_checksum does not match checkpoint")
    if structure_checksum(initial_structure) != str(plan["initial_structure_checksum"]):
        raise SqsOrchestrationError("initial_structure_checksum does not match target spec")

    original_failure_name = Path(str(plan["original_failure_path"])).name
    failure_archive_path = plan_path.parent / original_failure_name
    if not failure_archive_path.is_file():
        raise SqsOrchestrationError(
            f"Preserved original failure copy is missing: {failure_archive_path}"
        )
    failure_payload = _read_json(failure_archive_path)
    previous_failure = (
        failure_payload
        if isinstance(failure_payload, Mapping)
        else {"payload": failure_payload}
    )
    failure_archive = {
        "path": str(failure_archive_path),
        "sha256": _sha256_file(failure_archive_path),
        "payload": dict(previous_failure),
    }

    archive_first_dir = task_archive / "1-sqs_relax_1"
    archive_first_input = (
        _archive_input_summary(archive_first_dir)
        if archive_first_dir.is_dir()
        else None
    )

    archive_store_summary = None
    if resume_completed_first:
        _, archive_store_summary = _validate_completed_first_archive(task_archive)

    return RecoveryContext(
        plan_path=plan_path,
        plan=plan,
        run_root=run_root,
        pair=pair,
        kind=kind,
        calculation_id=calculation_id,
        expected_batch_fingerprint=expected_batch_fingerprint,
        target=target,
        endpoint_cache_key=record.cache_key if kind == "endpoint" else None,
        checkpoint_path=checkpoint_path,
        checkpoint=checkpoint,
        initial_structure=initial_structure,
        failed_task_archive=task_archive,
        canonical_task=canonical_task,
        resume_completed_first=resume_completed_first,
        previous_failure=previous_failure,
        failure_archive=failure_archive,
        archive_store_summary=archive_store_summary,
        archive_first_input=archive_first_input,
    )


def _copy_completed_first(context: RecoveryContext) -> None:
    if context.canonical_task.exists():
        raise SqsOrchestrationError(
            f"Canonical task appeared before completed-first copy: {context.canonical_task}"
        )
    context.canonical_task.mkdir(parents=False, exist_ok=False)
    first_round = context.failed_task_archive / "1-sqs_relax_1"
    shutil.copytree(first_round, context.canonical_task / "1-sqs_relax_1")
    shutil.copy2(
        context.failed_task_archive / "store.json",
        context.canonical_task / "store.json",
    )
    shutil.copy2(
        context.failed_task_archive / "store-data.json",
        context.canonical_task / "store-data.json",
    )


def _run_from_checkpoint(
    context: RecoveryContext,
    manifest: Any,
) -> Mapping[str, Any] | SqsStaticObservation:
    """Mirror main_sqs._run_spec, changing only structure source and resume=False."""

    calculation = dict(manifest.calculation)
    global_incar, relax_incar, second_relax_incar = main_sqs._resolve_execution_incar(
        calculation
    )
    kpoints = dict(calculation.get("kpoints", {}))
    vasp_command = str(
        calculation.get("vasp", {}).get("command", main_sqs.SQS_VASP_COMMAND)
    )
    potcar_functional = str(
        calculation.get("potcar", {}).get(
            "functional", main_sqs.SQS_POTCAR_FUNCTIONAL
        )
    )
    worker = SqsMixingWorker(
        worker_name=context.calculation_id,
        vasp_args={"vasp_cmd": vasp_command},
        potcar_functional=potcar_functional,
        global_incar=global_incar,
        relax_incar=relax_incar,
        second_relax_incar=second_relax_incar,
        relax_reciprocal_density=kpoints.get(
            "relax_reciprocal_density",
            main_sqs.SQS_RELAX_RECIPROCAL_DENSITY,
        ),
        calculation_spec=context.target,
    )
    worker.run_flow(
        name=context.calculation_id,
        structure=context.checkpoint,
        flow_dir=Path(main_sqs.SQS_FLOW_ROOT).resolve(),
        store_dir=context.canonical_task,
        resume=False,
        ensure_success=True,
        raise_immediately=False,
    )
    output = worker.get_result()
    if not output:
        raise RuntimeError(f"No observation output for {context.calculation_id}")
    return output


def _execute(context: RecoveryContext, manifest: Any) -> Mapping[str, Any] | SqsStaticObservation:
    if context.resume_completed_first:
        _copy_completed_first(context)
        return main_sqs._run_spec(
            context.run_root,
            context.target,
            manifest.calculation,
            rerun=False,
        )
    return _run_from_checkpoint(context, manifest)


def _observation(
    output: Mapping[str, Any] | SqsStaticObservation,
    batch_fingerprint: str,
) -> SqsStaticObservation:
    payload = (
        output.model_dump(mode="json")
        if isinstance(output, SqsStaticObservation)
        else dict(output)
    )
    existing = payload.get("batch_fingerprint")
    if existing is None:
        payload["batch_fingerprint"] = batch_fingerprint
    elif existing != batch_fingerprint:
        raise SqsOrchestrationError(
            f"Observation batch fingerprint mismatch: {existing} != {batch_fingerprint}"
        )
    return SqsStaticObservation.model_validate(payload)


RECIPE_TAGS = (
    "ALGO",
    "EDIFF",
    "EDIFFG",
    "ISMEAR",
    "SIGMA",
    "ENCUT",
    "ISPIN",
    "ISIF",
    "ISTART",
    "GGA",
    "PREC",
    "IBRION",
    "NSW",
    "ISYM",
    "LREAL",
    "LASPH",
    "LMAXMIX",
    "SYMPREC",
    "NELM",
    "ICHARG",
)


def _tag_matches(tag: str, actual: Any, expected: Any) -> bool:
    if tag in {"ALGO", "GGA", "PREC"}:
        return str(actual).upper() == str(expected).upper()
    if tag in {"LREAL", "LASPH"}:
        return bool(actual) == bool(expected)
    return math.isclose(
        float(actual), float(expected), rel_tol=0.0, abs_tol=1e-12
    )


def _check_round_recipe(
    task_dir: Path,
    round_record: Mapping[str, Any],
    expected: Mapping[str, Any],
) -> dict[str, Any]:
    actual = dict(round_record["incar"])
    requested = {
        key: value
        for key, value in Incar.from_file(task_dir / "INCAR.orig.gz").as_dict().items()
        if value is not None and not str(key).startswith("@")
    }
    adjustments: dict[str, Any] = {}
    for tag in RECIPE_TAGS:
        if tag not in expected or tag not in requested or tag not in actual:
            raise SqsOrchestrationError(
                f"{task_dir}: missing frozen recipe tag {tag}"
            )
        if not _tag_matches(tag, requested[tag], expected[tag]):
            raise SqsOrchestrationError(
                f"{task_dir}: INCAR.orig {tag}={requested[tag]!r} != {expected[tag]!r}"
            )
        if tag == "EDIFF" and float(actual[tag]) <= float(expected[tag]) + 1e-15:
            if float(actual[tag]) != float(expected[tag]):
                adjustments[tag] = {
                    "requested": float(expected[tag]),
                    "actual": float(actual[tag]),
                    "reason": "custodian_tightened_numerical_convergence",
                }
            continue
        if not _tag_matches(tag, actual[tag], expected[tag]):
            raise SqsOrchestrationError(
                f"{task_dir}: final INCAR {tag}={actual[tag]!r} != {expected[tag]!r}"
            )
    return {
        "requested": {tag: requested[tag] for tag in RECIPE_TAGS},
        "actual": {tag: actual[tag] for tag in RECIPE_TAGS},
        "custodian_adjustments": adjustments,
    }


def _second_taskdoc(task_dir: Path) -> tuple[TaskDoc, dict[str, Any]]:
    records = _read_json(task_dir / "store.json")
    matches = [
        record
        for record in records
        if isinstance(record, Mapping) and record.get("name") == "sqs relax 2"
    ] if isinstance(records, list) else []
    if len(matches) != 1:
        raise SqsOrchestrationError(
            f"Expected one sqs relax 2 TaskDoc in {task_dir / 'store.json'}, found {len(matches)}"
        )
    payload = matches[0].get("output")
    if not isinstance(payload, Mapping):
        raise SqsOrchestrationError("Second SQS relaxation has no TaskDoc output")
    return TaskDoc.model_validate(payload), matches[0]


def _existing_file(task_dir: Path, names: tuple[str, ...]) -> Path:
    for name in names:
        path = task_dir / name
        if path.is_file():
            return path
    raise FileNotFoundError(f"None of {names} exists in {task_dir}")


def _checkpoint_restart_summary(
    context: RecoveryContext,
    first_round: Mapping[str, Any],
) -> dict[str, Any]:
    archive = context.archive_first_input
    checkpoint_volume = float(context.checkpoint.lattice.volume)
    archive_volume = None if archive is None else float(archive["volume_A3"])
    first_kpoints = dict(first_round["kpoints"])
    archive_kpoints = None if archive is None else dict(archive["kpoints"])
    return {
        "mode": (
            "completed_first_resume"
            if context.resume_completed_first
            else "full_double_relax_from_checkpoint"
        ),
        "checkpoint_volume_A3": checkpoint_volume,
        "archive_failed_first_input_volume_A3": archive_volume,
        "volume_delta_A3": (
            None if archive_volume is None else checkpoint_volume - archive_volume
        ),
        "archive_failed_first_kpoints": archive_kpoints,
        "recovery_first_kpoints": first_kpoints,
        "grid_changed_from_failed_first": (
            None
            if archive_kpoints is None
            else archive_kpoints["grid"] != first_kpoints["grid"]
        ),
        "style_changed_from_failed_first": (
            None
            if archive_kpoints is None
            else archive_kpoints["style_name"] != first_kpoints["style_name"]
        ),
        "shift_changed_from_failed_first": (
            None
            if archive_kpoints is None
            else archive_kpoints["shift"] != first_kpoints["shift"]
        ),
    }


def _accept_recovery_products(
    context: RecoveryContext,
    manifest: Any,
    observation: SqsStaticObservation,
) -> tuple[SqsStaticObservation, dict[str, Any]]:
    canonical = context.canonical_task
    first_dir = canonical / "1-sqs_relax_1"
    second_dir = canonical / "2-sqs_relax_2"
    if not first_dir.is_dir() or not second_dir.is_dir():
        raise SqsOrchestrationError(
            f"Recovery did not archive both relaxation rounds under {canonical}"
        )

    first_round = postrun_audit._round_record(first_dir, second_pass=False)
    second_round = postrun_audit._round_record(second_dir, second_pass=True)
    _, expected_first, expected_second = main_sqs._resolve_execution_incar(
        manifest.calculation
    )
    recipe_checks = {
        "first": _check_round_recipe(first_dir, first_round, expected_first),
        "second": _check_round_recipe(second_dir, second_round, expected_second),
    }

    taskdoc, _ = _second_taskdoc(canonical)
    taskdoc_state = getattr(taskdoc.state, "value", taskdoc.state)
    if taskdoc_state != "successful":
        raise SqsOrchestrationError(
            f"Second-round TaskDoc is not successful: {taskdoc_state!r}"
        )

    vasprun = Vasprun(
        str(_existing_file(second_dir, ("vasprun.xml.gz", "vasprun.xml"))),
        parse_dos=False,
        parse_eigen=False,
        parse_projected_eigen=False,
    )
    if not bool(vasprun.converged_electronic):
        raise SqsOrchestrationError("Second-round electronic convergence failed")
    if not bool(vasprun.converged_ionic):
        raise SqsOrchestrationError("Second-round ionic convergence failed")

    if taskdoc.structure is None:
        raise SqsOrchestrationError("Second-round TaskDoc has no final structure")
    taskdoc_structure = (
        taskdoc.structure
        if isinstance(taskdoc.structure, Structure)
        else Structure.from_dict(taskdoc.structure)
    )
    observation_structure = Structure.from_dict(observation.final_structure)
    if structure_checksum(taskdoc_structure) != structure_checksum(observation_structure):
        raise SqsOrchestrationError(
            "Second-round TaskDoc final structure differs from observation"
        )

    outcar_energy = float(
        Outcar(str(_existing_file(second_dir, ("OUTCAR.gz", "OUTCAR")))).final_energy
    )
    if not math.isfinite(outcar_energy):
        raise SqsOrchestrationError("OUTCAR.final_energy is not finite")
    taskdoc_energy = None if taskdoc.output is None else taskdoc.output.energy
    if taskdoc_energy is None or not math.isclose(
        float(taskdoc_energy), outcar_energy, rel_tol=0.0, abs_tol=1e-5
    ):
        raise SqsOrchestrationError(
            "TaskDoc total energy differs from Outcar.final_energy"
        )
    expected_per_atom = outcar_energy / observation.n_sites
    if not math.isclose(
        observation.energy_total_eV, outcar_energy, rel_tol=0.0, abs_tol=1e-5
    ) or not math.isclose(
        observation.energy_per_atom_eV, expected_per_atom, rel_tol=0.0, abs_tol=1e-10
    ):
        raise SqsOrchestrationError(
            "Observation energy differs from Outcar.final_energy"
        )
    corrected = observation.model_copy(
        update={
            "energy_total_eV": outcar_energy,
            "energy_per_atom_eV": expected_per_atom,
        }
    )
    evidence = {
        "status": "pass",
        "taskdoc_state": taskdoc_state,
        "converged_electronic": bool(vasprun.converged_electronic),
        "converged_ionic": bool(vasprun.converged_ionic),
        "taskdoc_energy_total_eV": float(taskdoc_energy),
        "observation_energy_before_total_eV": observation.energy_total_eV,
        "observation_energy_before_per_atom_eV": observation.energy_per_atom_eV,
        "outcar_energy_total_eV": outcar_energy,
        "outcar_energy_per_atom_eV": expected_per_atom,
        "final_structure_checksum": structure_checksum(taskdoc_structure),
        "rounds": {"first": first_round, "second": second_round},
        "recipe_checks": recipe_checks,
        "actual_grids": {
            "first": first_round["kpoints"],
            "second": second_round["kpoints"],
        },
        "checkpoint_restart": _checkpoint_restart_summary(context, first_round),
    }
    return corrected, evidence


def _mark_success(
    orchestrator: SqsOrchestrator,
    context: RecoveryContext,
    observation: SqsStaticObservation,
) -> None:
    if context.kind == "endpoint":
        assert context.endpoint_cache_key is not None
        orchestrator.mark_endpoint_success(context.endpoint_cache_key, observation)
    else:
        orchestrator.mark_point_success(context.calculation_id, observation)


def _mark_failure(
    orchestrator: SqsOrchestrator,
    context: RecoveryContext,
    error: str,
) -> Any:
    if context.kind == "endpoint":
        assert context.endpoint_cache_key is not None
        return orchestrator.mark_endpoint_failure(context.endpoint_cache_key, error)
    return orchestrator.mark_point_failure(context.calculation_id, error)


def _selected_state(manifest: Any, context: RecoveryContext) -> str:
    return _selected_record(manifest, context.kind, context.calculation_id).state


def _execution_payload(context: RecoveryContext, *, status: str) -> dict[str, Any]:
    return {
        "schema_version": 1,
        "status": status,
        "plan": str(context.plan_path),
        "attempt": context.plan.get("attempt"),
        "pair": context.pair,
        "kind": context.kind,
        "calculation_id": context.calculation_id,
        "resume_completed_first": context.resume_completed_first,
        "run_root": str(context.run_root),
        "canonical_task": str(context.canonical_task),
        "failed_task_archive": str(context.failed_task_archive),
        "manifest_batch_fingerprint": context.expected_batch_fingerprint,
        "manifest_state_before": "pending",
        "slurm_job_id": _job_id(),
        "started_at": _now(),
        "reason": context.plan["reason"],
        "failure_archive": dict(context.failure_archive),
        "previous_failure": dict(context.previous_failure or {}),
        "start_structure": {
            "path": str(context.checkpoint_path),
            "structure_checksum": structure_checksum(context.checkpoint),
            "payload_sha256": payload_checksum(context.checkpoint.as_dict()),
            "n_sites": len(context.checkpoint),
            "species_order": [str(site.specie) for site in context.checkpoint],
            "composition": dict(context.checkpoint.composition.as_dict()),
            "pymatgen_payload": context.checkpoint.as_dict(),
        },
        "initial_structure_checksum": structure_checksum(context.initial_structure),
        "archive_first_input": dict(context.archive_first_input or {}),
        "archive_store": dict(context.archive_store_summary or {}),
        "cr_scientific_admission": context.plan.get("cr_scientific_admission"),
        "physical_settings_changed": False,
    }


def _result_summary(context: RecoveryContext, observation: SqsStaticObservation) -> dict[str, Any]:
    final_structure = Structure.from_dict(observation.final_structure)
    return {
        "energy_total_eV": observation.energy_total_eV,
        "energy_per_atom_eV": observation.energy_per_atom_eV,
        "n_sites": observation.n_sites,
        "final_structure_checksum": structure_checksum(final_structure),
        "final_structure_payload_sha256": payload_checksum(observation.final_structure),
        "observation_path": (
            f"endpoints/{context.endpoint_cache_key}.observation.json"
            if context.kind == "endpoint"
            else f"points/{context.calculation_id}.observation.json"
        ),
    }


def _dry_run_summary(context: RecoveryContext) -> dict[str, Any]:
    return {
        "status": "dry_run_ok",
        "pair": context.pair,
        "kind": context.kind,
        "calculation_id": context.calculation_id,
        "resume_completed_first": context.resume_completed_first,
        "canonical_task_absent": not context.canonical_task.exists(),
        "failure_archive": dict(context.failure_archive),
        "checkpoint": str(context.checkpoint_path),
        "start_structure_checksum": structure_checksum(context.checkpoint),
        "initial_structure_checksum": structure_checksum(context.initial_structure),
        "would_copy": (
            [
                "1-sqs_relax_1",
                "store.json",
                "store-data.json",
            ]
            if context.resume_completed_first
            else []
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    plan_path = args.plan.expanduser().resolve()
    try:
        context = _validate(plan_path, require_pending=not args.dry_run)
    except Exception as exc:
        print(
            json.dumps(
                {"status": "failed", "phase": "validation", "error": str(exc)},
                separators=(",", ":"),
            )
        )
        return 1

    if args.dry_run:
        print(json.dumps(_dry_run_summary(context), separators=(",", ":")))
        return 0

    orchestrator = SqsOrchestrator(context.run_root)
    manifest = orchestrator.load()
    invariant_snapshot = _snapshot_unselected(
        manifest, context.kind, context.calculation_id
    )
    execution_path = plan_path.parent / "execution.json"
    execution = _execution_payload(context, status="running")
    started_monotonic = time.monotonic()
    atomic_json_write(execution_path, execution)

    try:
        _assert_invariants(context, manifest, invariant_snapshot)
        output = _execute(context, manifest)

        latest = orchestrator.load()
        _assert_invariants(context, latest, invariant_snapshot)
        if _selected_state(latest, context) != "pending":
            raise SqsOrchestrationError(
                "Target record left pending state before success was recorded"
            )

        observation = _observation(output, context.expected_batch_fingerprint)
        observation, acceptance = _accept_recovery_products(
            context, latest, observation
        )
        _mark_success(orchestrator, context, observation)

        final_manifest = orchestrator.load()
        _assert_invariants(context, final_manifest, invariant_snapshot)
        finished_at = _now()
        elapsed = time.monotonic() - started_monotonic
        execution.update(
            {
                "status": "success",
                "finished_at": finished_at,
                "elapsed_seconds": elapsed,
                "manifest_state_after": _selected_state(final_manifest, context),
                "result": _result_summary(context, observation),
                "acceptance": acceptance,
            }
        )
        atomic_json_write(execution_path, execution)
        print(
            json.dumps(
                {
                    "status": "success",
                    "pair": context.pair,
                    "kind": context.kind,
                    "calculation_id": context.calculation_id,
                    "resume_completed_first": context.resume_completed_first,
                    "execution": str(execution_path),
                },
                separators=(",", ":"),
            )
        )
        return 0
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        failure_mark_error = None
        manifest_state_after = None
        try:
            latest = orchestrator.load()
            _assert_invariants(context, latest, invariant_snapshot)
            failed_manifest = _mark_failure(orchestrator, context, error)
            _assert_invariants(context, failed_manifest, invariant_snapshot)
            manifest_state_after = _selected_state(failed_manifest, context)
        except Exception as mark_exc:
            failure_mark_error = f"{type(mark_exc).__name__}: {mark_exc}"
        elapsed = time.monotonic() - started_monotonic
        execution.update(
            {
                "status": "failed",
                "finished_at": _now(),
                "elapsed_seconds": elapsed,
                "error": error,
                "traceback": traceback.format_exc(),
                "manifest_state_after": manifest_state_after,
                "failure_mark_error": failure_mark_error,
            }
        )
        atomic_json_write(execution_path, execution)
        print(
            json.dumps(
                {
                    "status": "failed",
                    "pair": context.pair,
                    "kind": context.kind,
                    "calculation_id": context.calculation_id,
                    "error": error,
                    "failure_mark_error": failure_mark_error,
                    "execution": str(execution_path),
                },
                separators=(",", ":"),
            )
        )
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
