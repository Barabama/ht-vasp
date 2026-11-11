"""``gather_status.py`` must not let a rerun shadow the run that has the verdict.

An endpoint that was rerun owns several ``ok: true`` analysis files.  The older
ones predate ``qha_applicability``, so they read as ``unknown``.  When rows were
a set of whole lines, ``build_manifest.py`` took the alphabetically later one
and ``"unknown"`` beat ``"harmonic_QHA_applicable"`` -- BCC-Ta-Ta-2 was recorded
as unclassified while its owning run said harmonic.  These tests pin the
selection rule: prefer a row with an applicability, then the newest artifact.
"""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "gather_status.py"


def _load():
    spec = importlib.util.spec_from_file_location("gather_status", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _write_analysis(root: Path, name: str, run_id: str, payload: dict, mtime: float) -> Path:
    run = root / name / "dfpt-qhaflow" / "runs" / run_id
    run.mkdir(parents=True)
    path = run / f"{name}-dfpt-qha.json"
    path.write_text(json.dumps({"endpoint": name, "ok": True, **payload}))
    os.utime(path, (mtime, mtime))
    return path


def test_rerun_without_applicability_does_not_shadow_the_verdict(tmp_path):
    gather = _load()
    old = _write_analysis(tmp_path, "BCC-Ta-Ta-2", "runs-a", {}, mtime=1_700_000_000)
    _write_analysis(
        tmp_path, "BCC-Ta-Ta-2", "runs-b",
        {"qha_applicability": "harmonic_QHA_applicable"}, mtime=1_700_000_100,
    )
    assert old.exists()

    rows: dict[tuple[str, str], tuple] = {}
    gather.scan(tmp_path, "429pro", rows)

    lines = [entry[2] for entry in rows.values()]
    assert lines == ["BCC-Ta-Ta-2|429pro|done 429pro|harmonic_QHA_applicable"]


def test_newest_wins_when_both_carry_a_verdict(tmp_path):
    gather = _load()
    _write_analysis(
        tmp_path, "X-1", "runs-a",
        {"qha_applicability": "numerical_unresolved"}, mtime=1_700_000_000,
    )
    _write_analysis(
        tmp_path, "X-1", "runs-b",
        {"qha_applicability": "finite_q_soft_mode"}, mtime=1_700_000_500,
    )

    rows: dict[tuple[str, str], tuple] = {}
    gather.scan(tmp_path, "429pro", rows)

    assert [entry[2] for entry in rows.values()] == ["X-1|429pro|done 429pro|finite_q_soft_mode"]


def test_one_row_per_endpoint_per_cluster(tmp_path):
    gather = _load()
    for index in range(3):
        _write_analysis(
            tmp_path, "Y-2", f"runs-{index}",
            {"qha_applicability": "harmonic_QHA_applicable"}, mtime=1_700_000_000 + index,
        )

    rows: dict[tuple[str, str], tuple] = {}
    gather.scan(tmp_path, "B5070", rows)

    assert len(rows) == 1
    assert ("B5070", "Y-2") in rows


@pytest.mark.parametrize("ok", [False, None])
def test_failed_artifacts_are_ignored(tmp_path, ok):
    gather = _load()
    run = tmp_path / "Z-1" / "dfpt-qhaflow" / "runs" / "runs-a"
    run.mkdir(parents=True)
    payload = {"endpoint": "Z-1", "qha_applicability": "harmonic_QHA_applicable"}
    if ok is not None:
        payload["ok"] = ok
    (run / "Z-1-dfpt-qha.json").write_text(json.dumps(payload))

    rows: dict[tuple[str, str], tuple] = {}
    gather.scan(tmp_path, "429pro", rows)

    assert rows == {}
