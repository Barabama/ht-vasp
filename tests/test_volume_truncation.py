"""Tests for the imaginary-mode truncation diagnostic.

The diagnostic reports where F(V, T=1000 K) steps down while the interpolated
imaginary-mode count drops, and whether the high-temperature equilibrium volume
sits on the far side of such a step.  It is a diagnostic, not a verdict; these
tests pin the arithmetic and the two states ("crossed" vs "stopped before")
without asserting that either one rejects an endpoint.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "diagnostics"))

import volume_truncation as V  # noqa: E402


def _payload(volumes, f_per_atom_ev, n_imaginary, eq_volume, n_atoms=2, n_modes=336):
    return {
        "ok": True,
        "temperatures": [0.0, 1000.0],
        "volumes": volumes,
        "n_atoms_cell": n_atoms,
        "qha_applicability": "finite_q_soft_mode",
        # two rows of free energies (V, T); column 1 is T=1000 K
        "free_energies_eV": [[0.0, f * n_atoms] for f in f_per_atom_ev],
        "equilibrium_volume_angstrom3": [volumes[0], eq_volume],
        "mesh_diagnostics": [
            {"index": i, "n_mesh_imaginary_modes": n, "n_modes": n_modes}
            for i, n in enumerate(n_imaginary)
        ],
    }


def test_step_flagged_only_when_imaginary_count_drops():
    """A large drop without a change in the imaginary count is not flagged."""
    payload = _payload([40.0, 43.0], [0.0, -0.100], [10, 10], 40.0)   # -100 meV/atom
    result = V.scan("X", payload, 1000.0, step_threshold=20.0)
    assert result["largest_drop_meV_per_atom"] == pytest.approx(-100.0)
    assert result["n_flagged_steps"] == 0


def test_step_below_threshold_is_not_flagged():
    payload = _payload([40.0, 43.0], [0.0, -0.010], [10, 0], 40.0)    # -10 meV/atom
    result = V.scan("X", payload, 1000.0, step_threshold=20.0)
    assert result["n_flagged_steps"] == 0


def test_simultaneous_drop_is_flagged():
    payload = _payload([40.0, 43.0], [0.0, -0.100], [10, 0], 40.0)
    result = V.scan("X", payload, 1000.0, step_threshold=20.0)
    assert result["n_flagged_steps"] == 1
    assert result["steps"][0]["imaginary_dropped"] is True


def test_equilibrium_on_the_high_side_crosses_the_step():
    """Landing above a flagged step is the strict case and the loose case."""
    payload = _payload([40.0, 43.0, 46.0], [0.0, -0.100, -0.120], [80, 0, 0], 43.0)
    result = V.scan("X", payload, 1000.0, step_threshold=20.0)
    assert result["equilibrium_entered_via_flagged_step"] is True
    assert result["equilibrium_crosses_flagged_step"] is True
    assert result["entry_step"]["to_volume"] == pytest.approx(43.0)
    assert result["n_flagged_steps_below_equilibrium"] == 1


def test_equilibrium_two_volumes_above_a_step_is_only_loose():
    """A step further down the curve is crossed but was not the last move."""
    payload = _payload([40.0, 43.0, 46.0], [0.0, -0.100, -0.120], [80, 0, 0], 46.0)
    result = V.scan("X", payload, 1000.0, step_threshold=20.0)
    assert result["equilibrium_entered_via_flagged_step"] is False
    assert result["equilibrium_crosses_flagged_step"] is True


def test_equilibrium_at_the_low_side_stopped_before():
    """The argmin sitting just below a step has not crossed it."""
    payload = _payload([40.0, 43.0], [0.0, -0.100], [80, 0], 40.0)
    result = V.scan("X", payload, 1000.0, step_threshold=20.0)
    assert result["equilibrium_crosses_flagged_step"] is False
    assert result["equilibrium_entered_via_flagged_step"] is False
    assert result["equilibrium_stops_before_flagged_step"] is True


def test_missing_temperature_returns_none():
    payload = _payload([40.0, 43.0], [0.0, -0.1], [10, 0], 40.0)
    payload["temperatures"] = [0.0, 300.0]
    assert V.scan("X", payload, 1000.0) is None


def test_end_to_end_over_a_mirror_tree(tmp_path, monkeypatch):
    """The reader must pick the newest ok analysis and skip a failed one."""
    stale = tmp_path / "data" / "endpoints" / "A" / "dfpt-qhaflow" / "runs" / "r1"
    stale.mkdir(parents=True)
    (stale / "A-dfpt-qha.json").write_text(json.dumps(_payload(
        [40.0, 43.0], [0.0, -0.1], [80, 0], 43.0)))
    live = tmp_path / "data" / "endpoints" / "A" / "dfpt-qhaflow" / "runs" / "r2"
    live.mkdir(parents=True)
    (live / "A-dfpt-qha.json").write_text(json.dumps(_payload(
        [40.0, 43.0], [0.0, -0.1], [80, 0], 40.0)))
    (live / "A-dfpt-qha.json").touch()
    import os
    os.utime(live / "A-dfpt-qha.json", (2_000_000_000, 2_000_000_000))
    failed = tmp_path / "data" / "endpoints" / "B" / "dfpt-qhaflow" / "runs" / "r3"
    failed.mkdir(parents=True)
    bad = _payload([40.0], [0.0], [1], 40.0)
    bad["ok"] = False
    (failed / "B-dfpt-qha.json").write_text(json.dumps(bad))

    monkeypatch.setattr(V, "ROOT", tmp_path)
    index = V.analysis_index()
    assert set(index) == {"A"}
    assert index["A"][1].parent.name == "r2"

