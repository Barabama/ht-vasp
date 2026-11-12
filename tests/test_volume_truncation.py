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
            {
                "index": i,
                "n_mesh_imaginary_modes": n,
                "n_modes": n_modes[i] if isinstance(n_modes, list) else n_modes,
            }
            for i, n in enumerate(n_imaginary)
        ],
    }


def test_constant_mode_count_estimate_has_zero_fraction():
    payload = _payload([40.0, 43.0, 46.0], [0.0, -0.1, -0.2], [0, 0, 0], 40.0)
    result = V.scan("X", payload, 1000.0)

    assert result["n_mesh_imaginary_modes"] == [0, 0, 0]
    assert result["n_modes"] == [336, 336, 336]
    assert result["n_mesh_samples_after_soft_mode_filter"] == [336, 336, 336]
    estimate = result["mesh_mode_count_estimate"]
    assert "unweighted" in estimate["scope"]
    assert "q-weight integrated mode count" in estimate["scope"]
    assert estimate["count_semantics"] == "unweighted_irreducible_qpoint_frequency_samples"
    assert estimate["not_equivalent_to"] == "phonopy_q_weight_integrated_mode_count"
    assert estimate["nonpositive_samples_within_tolerance_may_remain"] is True
    assert estimate["n_mesh_imaginary_modes_cutoff_THz"] == pytest.approx(-1e-4)
    assert estimate["by_volume"][0]["n_mesh_samples_after_soft_mode_filter"] == 336
    assert estimate["min"] == 336
    assert estimate["max"] == 336
    assert estimate["delta"] == 0
    assert estimate["fraction"] == pytest.approx(0.0)


def test_mode_fraction_above_threshold_is_counted_by_applicability():
    payload = _payload([40.0, 43.0], [0.0, -0.1], [80, 0], 40.0)
    result = V.scan("X", payload, 1000.0)

    assert result["qha_applicability"] == "finite_q_soft_mode"
    assert result["n_mesh_samples_after_soft_mode_filter"] == [256, 336]
    estimate = result["mesh_mode_count_estimate"]
    assert estimate["min"] == 256
    assert estimate["max"] == 336
    assert estimate["delta"] == 80
    assert estimate["fraction"] == pytest.approx(80 / 336)

    summary = V.summarize_mode_fraction([result], threshold=0.05)
    assert summary["n_mode_fraction_above_threshold"] == 1
    assert summary["n_mode_fraction_above_threshold_by_applicability"] == {
        "finite_q_soft_mode": 1
    }
    assert V.summarize_mode_fraction([result], threshold=0.25)[
        "n_mode_fraction_above_threshold"
    ] == 0

    markdown = V.markdown_table([result], 1000.0, 0.05)
    assert "mesh 样本估计 min–max" in markdown
    assert "无权不可约 q 点计数" in markdown
    assert "256–336 (Δ80, 23.8%)" in markdown


def test_mesh_diagnostics_pair_by_sorted_volume_position_not_spawn_index():
    payload = _payload([40.0, 43.0, 46.0], [0.0, -0.1, -0.2], [80, 0, 40], 40.0)
    # QHA emits diagnostics in sorted-volume order but retains the original
    # spawn index. The values must follow list position, not these indices.
    payload["mesh_diagnostics"] = [
        {"index": 1, "n_modes": 336, "n_mesh_imaginary_modes": 80},
        {"index": 0, "n_modes": 336, "n_mesh_imaginary_modes": 0},
        {"index": 2, "n_modes": 336, "n_mesh_imaginary_modes": 40},
    ]

    result = V.scan("X", payload, 1000.0)

    assert result["n_mesh_imaginary_modes"] == [80, 0, 40]
    assert result["n_mesh_samples_after_soft_mode_filter"] == [256, 336, 296]


@pytest.mark.parametrize(
    ("diagnostics", "expected_after", "expected_n_with_estimate"),
    [
        (None, [None, None, None], 0),
        (
            [
                {"index": 0, "n_modes": 336, "n_mesh_imaginary_modes": 80},
                {"index": 1, "n_mesh_imaginary_modes": 2},
                "not-a-record",
            ],
            [256, None, None],
            1,
        ),
    ],
)
def test_missing_or_incomplete_mode_diagnostics_do_not_crash(
    diagnostics, expected_after, expected_n_with_estimate
):
    payload = _payload([40.0, 43.0, 46.0], [0.0, -0.1, -0.2], [80, 0, 0], 40.0)
    if diagnostics is None:
        payload.pop("mesh_diagnostics")
    else:
        payload["mesh_diagnostics"] = diagnostics

    result = V.scan("X", payload, 1000.0)
    assert result is not None
    assert result["n_mesh_samples_after_soft_mode_filter"] == expected_after
    estimate = result["mesh_mode_count_estimate"]
    assert estimate["n_volumes_with_estimate"] == expected_n_with_estimate
    assert estimate["complete"] is False
    assert estimate["fraction"] is None
    summary = V.summarize_mode_fraction([result])
    assert summary["n_endpoints_mode_fraction_unavailable"] == 1
    assert summary["n_mode_fraction_above_threshold"] == 0


def test_main_summary_threshold_is_configurable(tmp_path, monkeypatch, capsys):
    varying = _payload([40.0, 43.0], [0.0, -0.1], [80, 0], 40.0)
    constant = _payload([40.0, 43.0], [0.0, -0.1], [0, 0], 40.0)
    constant["qha_applicability"] = "harmonic_QHA_applicable"
    index = {
        "A": (0.0, tmp_path / "A-dfpt-qha.json", varying),
        "B": (0.0, tmp_path / "B-dfpt-qha.json", constant),
    }
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": ["A", "B"]}))
    monkeypatch.setattr(V, "analysis_index", lambda: index)
    monkeypatch.setattr(V, "POOL", pool)

    assert V.main([]) == 0
    default_summary = json.loads(capsys.readouterr().out)
    assert default_summary["mode_fraction_threshold"] == pytest.approx(0.05)
    assert default_summary["mesh_imaginary_count_cutoff_THz"] == pytest.approx(-1e-4)
    assert default_summary["n_mode_fraction_above_threshold"] == 1
    assert default_summary["n_mode_fraction_above_threshold_by_applicability"] == {
        "finite_q_soft_mode": 1
    }

    assert V.main(["--mode-fraction-threshold", "0.25"]) == 0
    custom_summary = json.loads(capsys.readouterr().out)
    assert custom_summary["mode_fraction_threshold"] == pytest.approx(0.25)
    assert custom_summary["n_mode_fraction_above_threshold"] == 0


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



def test_explicit_volume_pairing_overrides_record_order_and_rejects_duplicates():
    payload = _payload([40.0, 43.0], [0.0, -0.1], [80, 0], 40.0)
    payload["mesh_diagnostics"] = [
        {"index": 0, "volume_angstrom3": 43.0, "n_modes": 336, "n_mesh_imaginary_modes": 0},
        {"index": 1, "volume_angstrom3": 40.0, "n_modes": 336, "n_mesh_imaginary_modes": 80},
    ]
    assert V.scan("X", payload, 1000.0)["n_imaginary"] == [80, 0]
    payload["mesh_diagnostics"][1]["volume_angstrom3"] = 43.0
    result = V.scan("X", payload, 1000.0)
    assert result["n_imaginary"] == [None, None]
    assert result["mesh_mode_count_estimate"]["fraction"] is None


def test_short_legacy_diagnostics_do_not_guess_a_volume_mapping():
    payload = _payload([40.0, 43.0], [0.0, -0.1], [80, 0], 40.0)
    payload["mesh_diagnostics"] = payload["mesh_diagnostics"][:1]
    result = V.scan("X", payload, 1000.0)
    assert result["n_imaginary"] == [None, None]
    assert result["mesh_mode_count_estimate"]["fraction"] is None
