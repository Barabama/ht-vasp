#!/usr/bin/env python3
"""Re-entrant continuation tick for the 2026-11-17 TDB-SQS campaign.

The existing per-pair ``main_sqs.py`` ledger remains authoritative.  This tick
only performs the two transitions that the one-shot CLI cannot queue safely:

1. after every endpoint in a pair has a successful observation, submit the
   existing ``points --slurm`` stage;
2. after all three point observations succeed, run the existing ``collect``.

Points are submitted only after the manifest's endpoint-success gate passes.
The CLI's optional afterok ledger lookup is skipped at this point because this
cluster has Slurm accounting disabled; the manifest gate is the scientific
entry condition and remains enforced.  No fitting is performed here, ever.
Cr pairs are collected only as provisional technical artifacts.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from htvasp.slurm import atomic_json_write, file_lock
from htvasp.sqs.orchestrator import SqsOrchestrator

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAMPAIGN = (
    PROJECT_ROOT / "data/sqs_mixing/tdb-sqs-campaign-20261117/campaign.json"
)
MAIN_SQS = PROJECT_ROOT / "main_sqs.py"
PYTHON = PROJECT_ROOT / ".conda/bin/python"
ACTIVE_STATES = {
    "PENDING",
    "RUNNING",
    "CONFIGURING",
    "COMPLETING",
    "SUSPENDED",
    "RESIZING",
}
FAILED_STATES = {
    "CANCELLED",
    "DEADLINE",
    "FAILED",
    "NODE_FAIL",
    "OUT_OF_MEMORY",
    "OOM",
    "PREEMPTED",
    "REVOKED",
    "TIMEOUT",
}


def _scheduler_state(job_id: str | None) -> str | None:
    if not job_id:
        return None
    try:
        result = subprocess.run(
            ["squeue", "-h", "-j", str(job_id), "--format=%T"],
            check=False,
            capture_output=True,
            text=True,
            timeout=5,
        )
        state = result.stdout.strip().splitlines()
        if state:
            return state[0].strip().upper()
    except subprocess.TimeoutExpired:
        return "QUERY_TIMEOUT"
    except OSError:
        pass
    try:
        result = subprocess.run(
            ["scontrol", "show", "job", str(job_id), "-o"],
            check=False,
            capture_output=True,
            text=True,
            timeout=5,
        )
        for token in result.stdout.split():
            if token.startswith("JobState="):
                return token.split("=", 1)[1].upper()
    except subprocess.TimeoutExpired:
        return "QUERY_TIMEOUT"
    except OSError:
        pass
    return None


def _assert_endpoint_observations_bound(root: Path) -> int:
    """Require every endpoint observation to belong to this immutable batch."""

    manifest = SqsOrchestrator(root).load()
    if not manifest.batch_fingerprint:
        raise ValueError("manifest has no batch fingerprint")
    checked = 0
    for endpoint in manifest.endpoints:
        if endpoint.state != "successful" or not endpoint.observation_path:
            raise ValueError(f"endpoint is not ready: {endpoint.cache_key}")
        observation = json.loads(
            (root / endpoint.observation_path).read_text(encoding="utf-8")
        )
        if observation.get("batch_fingerprint") != manifest.batch_fingerprint:
            raise ValueError(
                f"endpoint observation batch fingerprint mismatch: {endpoint.cache_key}"
            )
        checked += 1
    return checked


def _latest_job(root: Path, stage: str) -> dict[str, Any] | None:
    path = root / "slurm_submissions.json"
    if not path.is_file():
        return None
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    entries = raw.get("entries", []) if isinstance(raw, dict) else raw
    candidates = [dict(item) for item in entries if item.get("stage") == stage]
    return max(candidates, key=lambda item: int(item.get("attempt", 1)), default=None)


def _submit_points_without_afterok(pair: str, run_id: str) -> dict[str, Any]:
    """Call the reviewed CLI, skipping only the unusable afterok ledger lookup."""

    root = PROJECT_ROOT / "data/endmembers" / pair / "sqsflow" / "runs" / run_id
    _assert_endpoint_observations_bound(root)
    sys.path.insert(0, str(PROJECT_ROOT))
    import main_sqs  # noqa: PLC0415

    original = main_sqs._endpoint_dependency_job_ids

    def manifest_gated_no_afterok(*args: Any, **kwargs: Any) -> list[str]:
        return []

    main_sqs._endpoint_dependency_job_ids = manifest_gated_no_afterok
    try:
        return_code = main_sqs._portal_submit(pair, "points", run_id=run_id)
    finally:
        main_sqs._endpoint_dependency_job_ids = original
    if return_code != 0:
        raise RuntimeError(f"main_sqs points submission refused for {pair}")
    root = PROJECT_ROOT / "data/endmembers" / pair / "sqsflow" / "runs" / run_id
    entry = _latest_job(root, "points")
    if not entry or not entry.get("job_id"):
        raise RuntimeError(f"points submission returned no ledger job for {pair}")
    return entry



def _ensure_postrun_audit(root: Path) -> dict[str, Any]:
    """Run the existing compact audit once before collection.

    The audit uses pymatgen Outcar for final energy and per-site magnetization;
    this path is reached only after all points succeed and only until a complete
    per-run sidecar exists.
    """

    sidecar = root / "preflight" / "postrun-actual-inputs.json"
    expected = SqsOrchestrator(root).load().batch_fingerprint
    if sidecar.is_file():
        existing = json.loads(sidecar.read_text(encoding="utf-8"))
        if (
            existing.get("manifest_batch_fingerprint") == expected
            and existing.get("postrun_complete") is True
        ):
            return existing
    sys.path.insert(0, str(PROJECT_ROOT / "scripts"))
    from tdb_sqs_postrun_audit_20261117 import audit_run  # noqa: PLC0415

    payload = audit_run(root)
    if payload.get("manifest_batch_fingerprint") != expected:
        raise RuntimeError("post-run audit batch fingerprint mismatch")
    if payload.get("postrun_complete") is not True:
        raise RuntimeError("post-run audit incomplete before collection")
    return payload

def _collect(pair: str, run_id: str) -> dict[str, Any]:
    run_root = (
        PROJECT_ROOT
        / "data/endmembers"
        / pair
        / "sqsflow"
        / "runs"
        / run_id
    )
    output = run_root / "collected" / f"{pair}-sqs.json"
    orchestrator = SqsOrchestrator(run_root)
    expected_fingerprint = orchestrator.load().batch_fingerprint
    if output.is_file():
        existing = json.loads(output.read_text(encoding="utf-8"))
        actual_fingerprint = existing.get("validation", {}).get("batch_fingerprint")
        if actual_fingerprint != expected_fingerprint:
            raise RuntimeError(
                f"Existing collected dataset has wrong batch fingerprint: {output}"
            )
    else:
        # Explicit per-run output path prevents the CLI default
        # (runs/<pair>-sqs.json) from becoming a cross-run overwrite target.
        # collect() still executes the complete manifest/validator path.
        orchestrator.collect(pair, output_path=output)
    if not output.is_file():
        raise RuntimeError(f"collect completed but output is absent: {output}")
    collected = json.loads(output.read_text(encoding="utf-8"))
    if collected.get("validation", {}).get("batch_fingerprint") != expected_fingerprint:
        raise RuntimeError(f"Collected dataset fingerprint mismatch: {output}")
    return {"output": str(output), "sha256": _sha256(output)}


def _sha256(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def _tick(campaign_path: Path) -> tuple[bool, list[dict[str, Any]]]:
    campaign = json.loads(campaign_path.read_text(encoding="utf-8"))
    states: list[dict[str, Any]] = []
    changed = False
    for pair in campaign["pairs"]:
        root = Path(pair["root"])
        if str(pair.get("blocked_reason", "")).startswith("tick_error:"):
            pair["blocked_reason"] = None
            changed = True
        state: dict[str, Any] = {
            "pair": pair["pair"],
            "run_id": pair["run_id"],
            "magnetic_scope": pair["magnetic_scope"],
            "endpoint_job_id": pair["job_id"],
            "endpoint_scheduler_state": None,
            "points_job_id": pair.get("points_job_id"),
            "points_scheduler_state": None,
            "action": "none",
            "blocked_reason": pair.get("blocked_reason"),
        }
        try:
            orchestrator = SqsOrchestrator(root)
            manifest = orchestrator.load()
            status = orchestrator.status()
            state.update(status)
            endpoint_job = _latest_job(root, "endpoints")
            points_job = _latest_job(root, "points")
            if endpoint_job:
                state["endpoint_scheduler_state"] = _scheduler_state(
                    endpoint_job.get("job_id")
                )
            if points_job:
                pair["points_job_id"] = points_job.get("job_id")
                state["points_job_id"] = points_job.get("job_id")
                state["points_scheduler_state"] = _scheduler_state(
                    points_job.get("job_id")
                )

            if status["endpoints_failed"]:
                pair["blocked_reason"] = "endpoint_failed; manual review required"
                state["blocked_reason"] = pair["blocked_reason"]
                changed = True
                states.append(state)
                continue

            if status["endpoints_successful"] < status["endpoints"]:
                scheduler_state = state["endpoint_scheduler_state"]
                if scheduler_state in FAILED_STATES:
                    pair["blocked_reason"] = (
                        f"endpoint scheduler state {scheduler_state}; "
                        "manual review required; no automatic resubmission"
                    )
                    state["blocked_reason"] = pair["blocked_reason"]
                    state["action"] = "blocked_endpoint_terminal"
                    changed = True
                elif scheduler_state == "COMPLETED":
                    pair["blocked_reason"] = (
                        "endpoint scheduler state COMPLETED but manifest endpoints "
                        "are incomplete; manual review required"
                    )
                    state["blocked_reason"] = pair["blocked_reason"]
                    state["action"] = "blocked_endpoint_manifest_unknown"
                    changed = True
                elif endpoint_job and scheduler_state is None:
                    pair["blocked_reason"] = (
                        "endpoint job has no scheduler record but manifest endpoints "
                        "are incomplete; unknown state, manual review required"
                    )
                    state["blocked_reason"] = pair["blocked_reason"]
                    state["action"] = "blocked_endpoint_unknown"
                    changed = True
                elif scheduler_state == "QUERY_TIMEOUT":
                    state["action"] = "wait_endpoints_scheduler_query_timeout"
                    state["scheduler_query_warning"] = "Slurm query exceeded 5s"
                else:
                    state["action"] = "wait_endpoints"
                states.append(state)
                continue

            state["endpoint_state"] = "all_successful"
            pair["endpoint_state"] = "all_successful"
            try:
                state["endpoint_observations_fingerprint_checked"] = (
                    _assert_endpoint_observations_bound(root)
                )
            except Exception as exc:
                pair["blocked_reason"] = (
                    "endpoint observation fingerprint check failed: "
                    f"{type(exc).__name__}: {exc}"
                )
                state["blocked_reason"] = pair["blocked_reason"]
                state["action"] = "blocked_endpoint_observation_fingerprint"
                changed = True
                states.append(state)
                continue

            if status["points_failed"]:
                pair["blocked_reason"] = "point_failed; no automatic retry"
                state["blocked_reason"] = pair["blocked_reason"]
                changed = True
                states.append(state)
                continue

            if status["points_successful"] < status["points"]:
                scheduler_state = state["points_scheduler_state"]
                if scheduler_state in ACTIVE_STATES:
                    state["action"] = "wait_points_running"
                elif scheduler_state in FAILED_STATES:
                    pair["blocked_reason"] = (
                        f"points scheduler state {scheduler_state}; manual review required"
                    )
                    state["blocked_reason"] = pair["blocked_reason"]
                    changed = True
                elif points_job and scheduler_state is None:
                    pair["blocked_reason"] = (
                        "points job is no longer queryable but manifest is incomplete; "
                        "manual review required"
                    )
                    state["blocked_reason"] = pair["blocked_reason"]
                    changed = True
                else:
                    # The CLI's assert_points_ready(root) is still executed inside
                    # _portal_submit; only the unusable afterok lookup is omitted.
                    result = _submit_points_without_afterok(
                        pair["pair"], pair["run_id"]
                    )
                    pair["points_job_id"] = result.get("job_id")
                    pair["points_intent_key"] = result.get("intent_key")
                    pair["points_submitted_at"] = time.strftime(
                        "%Y-%m-%dT%H:%M:%S%z"
                    )
                    pair["blocked_reason"] = None
                    state["points_job_id"] = result.get("job_id")
                    state["points_scheduler_state"] = _scheduler_state(
                        result.get("job_id")
                    )
                    state["action"] = "submitted_points"
                    changed = True
                states.append(state)
                continue

            state["points_state"] = "all_successful"
            pair["points_state"] = "all_successful"
            if not pair.get("collected"):
                postrun = _ensure_postrun_audit(root)
                state["postrun_audit_complete"] = True
                state["postrun_sidecar"] = str(
                    root / "preflight" / "postrun-actual-inputs.json"
                )
                collected = _collect(pair["pair"], pair["run_id"])
                pair["collected"] = True
                pair["collected_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
                pair["collect_output"] = collected["output"]
                pair["collect_sha256"] = collected["sha256"]
                pair["scientific_admission"] = (
                    False if "Cr" in pair["pair"] else pair.get("scientific_admission")
                )
                state["action"] = "collected"
                state["collect_output"] = collected["output"]
                changed = True
            else:
                state["action"] = "already_collected"
            states.append(state)
        except Exception as exc:  # keep other pairs advancing
            pair["blocked_reason"] = f"tick_error: {type(exc).__name__}: {exc}"
            state["blocked_reason"] = pair["blocked_reason"]
            state["action"] = "error"
            changed = True
            states.append(state)

    if changed:
        campaign["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        atomic_json_write(campaign_path, campaign)
    return changed, states


def _terminal(campaign_path: Path) -> str:
    """Return complete, blocked, or active; tick errors are retryable."""

    campaign = json.loads(campaign_path.read_text(encoding="utf-8"))
    pairs = campaign["pairs"]
    if all(pair.get("collected") for pair in pairs):
        return "complete"
    unresolved = [pair for pair in pairs if not pair.get("collected")]
    blocked = [
        pair
        for pair in unresolved
        if pair.get("blocked_reason")
        and not str(pair["blocked_reason"]).startswith("tick_error:")
    ]
    if len(blocked) == len(unresolved):
        return "blocked"
    return "active"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--campaign", type=Path, default=DEFAULT_CAMPAIGN)
    parser.add_argument("--interval", type=int, default=60)
    parser.add_argument("--once", action="store_true")
    parser.add_argument("--exit-when-done", action="store_true")
    args = parser.parse_args()
    campaign_path = args.campaign.resolve()
    lock_path = campaign_path.parent / ".tick.lock"
    state_path = campaign_path.parent / "watch-state.json"

    while True:
        started = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        try:
            with file_lock(lock_path, timeout=10):
                changed, states = _tick(campaign_path)
                atomic_json_write(
                    state_path,
                    {
                        "schema_version": 1,
                        "pid": os.getpid(),
                        "checked_at": started,
                        "changed": changed,
                        "pairs": states,
                    },
                )
            print(
                json.dumps(
                    {
                        "checked_at": started,
                        "pid": os.getpid(),
                        "changed": changed,
                        "summary": {
                            state["pair"]: {
                                "action": state["action"],
                                "endpoints": [
                                    state.get("endpoints_successful"),
                                    state.get("endpoints"),
                                ],
                                "points": [
                                    state.get("points_successful"),
                                    state.get("points"),
                                ],
                                "points_job_id": state.get("points_job_id"),
                                "blocked_reason": state.get("blocked_reason"),
                            }
                            for state in states
                        },
                    },
                    ensure_ascii=False,
                ),
                flush=True,
            )
        except Exception as exc:
            print(
                json.dumps(
                    {
                        "checked_at": started,
                        "pid": os.getpid(),
                        "tick_error": f"{type(exc).__name__}: {exc}",
                    },
                    ensure_ascii=False,
                ),
                flush=True,
            )
            if args.once:
                return 2
        if args.once:
            return 0
        if args.exit_when_done:
            terminal = _terminal(campaign_path)
            if terminal in {"complete", "blocked"}:
                print(
                    json.dumps(
                        {
                            "stopped_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                            "pid": os.getpid(),
                            "terminal_state": terminal,
                        },
                        ensure_ascii=False,
                    ),
                    flush=True,
                )
                return 0 if terminal == "complete" else 3
        time.sleep(max(10, args.interval))


if __name__ == "__main__":
    raise SystemExit(main())
