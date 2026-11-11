"""Offline regression tests for ``scripts/reconcile_completed_artifacts.py``.

The script decides whether a ledger entry's result artifact proves the entry is
finished.  Every test here builds a ledger in a temporary directory and passes
an explicit queue probe, so nothing touches squeue, sbatch or the real tree.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "reconcile_completed_artifacts.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("reconcile_completed_artifacts", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture()
def module():
    return _load_script()


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")


IDENTITY = {
    "intent_key": "abc123",
    "system_name": "TEST-1",
    "stage": "dfpt-qha",
    "recipe_version": "main_dfpt_qha-v1",
    "settings_fingerprint": "s" * 64,
    "manifest_fingerprint": "m" * 64,
}


def _make_endpoint(tmp_path: Path, *, ok: bool = True, state: str = "submitted",
                   marker_override: dict | None = None, job_id: str = "123",
                   write_marker: bool = True, artifact_in_run: bool = True):
    """Build one endpoint tree and return (ledger_path, entry)."""

    run_id = "dfpt-qha-testrun"
    run_dir = tmp_path / "dfpt-qhaflow" / "runs" / run_id
    artifact = run_dir / "TEST-1-dfpt-qha.json"
    _write_json(artifact, {"ok": ok, "qha_applicability": "harmonic_QHA_applicable"})

    if write_marker:
        marker = dict(IDENTITY, artifact=str(artifact.resolve()), run_id=run_id)
        marker.update(marker_override or {})
        _write_json(run_dir / f".{artifact.name}.intent.json", marker)

    entry = {
        **IDENTITY,
        "state": state,
        "job_id": job_id,
        "run_id": run_id,
        "artifact_path": str(artifact),
        "created_at": "2026-10-01T00:00:00Z",
        "updated_at": "2026-10-01T00:00:00Z",
        "attempt": 1,
        "retry_of": None,
    }
    ledger_path = tmp_path / "dfpt-qhaflow" / "slurm_submissions.json"
    _write_json(ledger_path, {
        "schema_version": 1,
        "kind": "htvasp.slurm_intent_ledger",
        "entries": [entry],
    })
    return ledger_path, entry


def _never_running(_job_id: str) -> bool:
    return False


def _always_running(_job_id: str) -> bool:
    return True


def test_completes_entry_whose_artifact_and_marker_agree(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path)

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert [row[1] for row in rows] == ["complete"]
    saved = json.loads(ledger.read_text())["entries"][0]
    assert saved["state"] == "completed"
    # The job id must go: reconcile_entry re-queries it, and with Slurm
    # accounting off a vanished job would flip the entry to reconcile_required.
    assert saved["job_id"] is None
    assert "123" in saved["reconcile_note"]


def test_keeps_job_id_when_it_is_still_in_the_queue(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path)

    rows = module.reconcile(ledger, apply=True, queue_probe=_always_running)

    assert rows[0][1] == "skip"
    assert json.loads(ledger.read_text())["entries"][0]["state"] == "submitted"


def test_refuses_when_marker_belongs_to_another_attempt(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path, marker_override={"intent_key": "other"})

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert rows[0][1] == "manual"
    assert "intent_key" in rows[0][3]
    assert json.loads(ledger.read_text())["entries"][0]["state"] == "submitted"


def test_refuses_without_a_completion_marker(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path, write_marker=False)

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert rows[0][1] == "manual"
    assert "marker" in rows[0][3]


def test_skips_artifact_that_reports_failure(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path, ok=False)

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert rows[0][1] == "skip"
    assert "ok=False" in rows[0][3]
    assert json.loads(ledger.read_text())["entries"][0]["state"] == "submitted"


def test_skips_missing_artifact(module, tmp_path):
    ledger, entry = _make_endpoint(tmp_path)
    Path(entry["artifact_path"]).unlink()

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert rows[0][1] == "skip"
    assert "missing" in rows[0][3]


def test_refuses_artifact_from_a_different_run(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path)
    payload = json.loads(ledger.read_text())
    payload["entries"][0]["run_id"] = "dfpt-qha-someotherrun"
    ledger.write_text(json.dumps(payload))

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert rows[0][1] == "manual"
    assert "run id" in rows[0][3]


def test_leaves_terminal_entries_untouched(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path, state="completed")

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert rows == []


def test_dry_run_reports_but_never_writes(module, tmp_path):
    ledger, _ = _make_endpoint(tmp_path)
    before = ledger.read_text()

    rows = module.reconcile(ledger, apply=False, queue_probe=_never_running)

    assert [row[1] for row in rows] == ["complete"]
    assert ledger.read_text() == before


def test_only_the_matching_entry_is_rewritten(module, tmp_path):
    """A second, unrelated entry in the same ledger must survive untouched."""

    ledger, _ = _make_endpoint(tmp_path)
    other = {
        **IDENTITY,
        "intent_key": "def456",
        "system_name": "TEST-2",
        "state": "submitted",
        "job_id": "999",
        "run_id": "dfpt-qha-other",
        "artifact_path": str(tmp_path / "nowhere.json"),
    }
    payload = json.loads(ledger.read_text())
    payload["entries"].append(other)
    ledger.write_text(json.dumps(payload))

    rows = module.reconcile(ledger, apply=True, queue_probe=_never_running)

    assert [row[1] for row in rows] == ["complete", "skip"]
    saved = {e["system_name"]: e for e in json.loads(ledger.read_text())["entries"]}
    assert saved["TEST-1"]["state"] == "completed"
    assert saved["TEST-2"]["state"] == "submitted"
    assert saved["TEST-2"]["job_id"] == "999"
