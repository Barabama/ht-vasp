#!/usr/bin/env python
"""Mark ledger entries ``completed`` when their result artifact is on disk.

The opposite failure from ``reconcile_vanished_jobs.py``.  There the job died
and wrote nothing; here the job finished and wrote its ``*-dfpt-qha.json``, but
the ledger entry is frozen at ``submitted`` because nothing ever wrote the
terminal state back -- the local runner marks the artifact, not the ledger.

Leaving them alone is not harmless.  ``submit_intent`` reconciles a matching
entry before doing anything else, and ``reconcile_entry`` resolves an entry by
querying its ``job_id``: this cluster has Slurm accounting disabled, so a job
that has left the queue and is no longer in squeue returns ``None`` and the
entry flips to ``reconcile_required``.  That is why a finished endpoint can
refuse to resubmit.  A terminal state is only reachable when ``job_id`` is
empty -- ``reconcile_entry`` returns ``entry["state"]`` unchanged in that case
-- so this script clears it and records the job it came from in
``reconcile_note``.

Evidence demanded before anything is rewritten (all four must hold):

1. the entry is in a non-terminal state and carries an ``artifact_path``;
2. that file exists and its payload has ``ok is True``;
3. the artifact lives under the entry's own ``run_id``, so it is this
   submission's output and not a sibling attempt's;
4. the completion marker beside the artifact matches the entry field for
   field.  A marker written by a different attempt (different ``intent_key``)
   is precisely the ambiguous case this script must not decide.

The entry's job is also required to be out of squeue.  Dry run by default.

    ./.conda/bin/python scripts/reconcile_completed_artifacts.py
    ./.conda/bin/python scripts/reconcile_completed_artifacts.py --apply
    ./.conda/bin/python scripts/reconcile_completed_artifacts.py --apply BCC-Ta-Ta-2
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Callable, Iterable

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from htvasp.slurm.manager import (  # noqa: E402
    SlurmJobManager,
    artifact_marker_matches,
    file_lock,
)

TRAIL = Path("dfpt-qhaflow") / "slurm_submissions.json"
NON_TERMINAL = {"planned", "submitting", "submitted", "active"}
MARKER_FIELDS = ("intent_key", "system_name", "stage", "recipe_version",
                 "settings_fingerprint", "manifest_fingerprint")


def in_queue(job_id: str) -> bool:
    result = subprocess.run(
        ["squeue", "-h", "-j", str(job_id), "-o", "%T"],
        capture_output=True, text=True, check=False,
    )
    return bool(result.stdout.strip())


def artifact_is_complete(entry: dict, *, queue_probe: Callable[[str], bool] = in_queue):
    """Return (verdict, reason).  ``verdict`` is 'complete', 'skip' or 'manual'."""

    artifact = entry.get("artifact_path")
    if not artifact:
        return "skip", "no artifact_path recorded"
    path = Path(artifact)
    if not path.is_file():
        return "skip", "artifact missing"
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return "manual", f"artifact unreadable: {exc}"
    if payload.get("ok") is not True:
        return "skip", f"artifact ok={payload.get('ok')!r}, not a success"

    run_id = entry.get("run_id")
    if not run_id or run_id not in path.parts:
        return "manual", "artifact is not under this entry's run id"

    marker = path.with_name(f".{path.name}.intent.json")
    if not marker.is_file():
        return "manual", "no completion marker beside the artifact"
    try:
        marker_payload = json.loads(marker.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return "manual", f"marker unreadable: {exc}"
    differing = [f for f in MARKER_FIELDS if marker_payload.get(f) != entry.get(f)]
    if differing or not artifact_marker_matches(path, entry):
        return "manual", f"marker does not match this entry ({', '.join(differing) or 'artifact path'})"

    job_id = entry.get("job_id")
    if job_id and queue_probe(str(job_id)):
        return "skip", f"job {job_id} still in squeue"

    return "complete", "artifact present, marker matches"


def reconcile(ledger_path: Path, *, apply: bool,
              queue_probe: Callable[[str], bool] = in_queue) -> list[tuple[str, str, str, str]]:
    """Rewrite matching entries.  Returns (run_id, verdict, job_id, reason) rows."""

    entries = SlurmJobManager.ledger_entries(ledger_path)
    rows: list[tuple[str, str, str, str]] = []
    changed = False
    for entry in entries:
        if entry.get("state") not in NON_TERMINAL:
            continue
        verdict, reason = artifact_is_complete(entry, queue_probe=queue_probe)
        rows.append((str(entry.get("run_id")), verdict, str(entry.get("job_id")), reason))
        if verdict != "complete" or not apply:
            continue
        job_id = entry.get("job_id")
        entry["state"] = "completed"
        entry["job_id"] = None
        entry["updated_at"] = SlurmJobManager()._now()
        entry["reconcile_note"] = (
            f"artifact written by job {job_id}; job id cleared so reconcile_entry "
            "reports the terminal state"
        )
        changed = True

    if apply and changed:
        with file_lock(ledger_path.with_name(f".{ledger_path.name}.lock")):
            payload = SlurmJobManager.read_ledger(ledger_path)
            by_key = {(e.get("intent_key"), e.get("run_id")): e for e in entries}
            merged = []
            for original in payload["entries"]:
                key = (original.get("intent_key"), original.get("run_id"))
                merged.append(by_key.get(key, original))
            SlurmJobManager._write_ledger(ledger_path, {**payload, "entries": merged})
    return rows


def ledgers(names: Iterable[str] | None) -> list[tuple[str, Path]]:
    if names:
        found = []
        for name in names:
            path = ROOT / "data" / "endpoints" / name / TRAIL
            found.append((name, path))
        return found
    return [(p.parent.parent.name, p)
            for p in sorted((ROOT / "data" / "endpoints").glob(f"*/{TRAIL}"))]


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("names", nargs="*", help="endpoint names (default: all)")
    parser.add_argument("--apply", action="store_true", help="write the change")
    args = parser.parse_args(argv)

    totals = {"complete": 0, "skip": 0, "manual": 0}
    for name, path in ledgers(args.names or None):
        if not path.is_file():
            print(f"{name:16s} no ledger at {path} -- nothing to do")
            continue
        rows = reconcile(path, apply=args.apply)
        for run_id, verdict, job_id, reason in rows:
            totals[verdict] += 1
            mark = {"complete": "-> completed", "skip": "skip", "manual": "MANUAL"}[verdict]
            print(f"{name:16s} {run_id:<32} job={job_id:<7} {mark:<14} {reason}")
    print(
        f"\ncompletable {totals['complete']} | skipped {totals['skip']} | "
        f"needs a human {totals['manual']}"
    )
    if not args.apply and totals["complete"]:
        print("(dry run; pass --apply to write)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
