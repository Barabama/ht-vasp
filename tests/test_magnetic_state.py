"""Tests for reading the converged magnetic state out of an archived OUTCAR.

The point of the script is a distinction that a naive reader gets wrong: a net
moment of zero is not the same as a nonmagnetic cell.  These tests pin that
down, plus the OUTCAR parsing that feeds it.
"""
from __future__ import annotations

import gzip
import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import extract_magnetic_state as M  # noqa: E402

BLOCK = """ magnetization (x)

# of ion       s       p       d       tot
------------------------------------------
{rows}
--------------------------------------------------
tot          {tot}
"""

def _outcar(tmp_path: Path, moments: list[float], extra_blocks: int = 0) -> Path:
    """An OUTCAR holding ``extra_blocks`` earlier blocks then ``moments``."""
    def block(values):
        rows = "\n".join(f"    {i + 1}      0.01   0.02   0.00  {v:8.3f}"
                         for i, v in enumerate(values))
        return BLOCK.format(rows=rows, tot=f"{sum(values):8.3f}")
    text = "".join(block([9.0] * len(moments)) for _ in range(extra_blocks))
    text += block(moments)
    path = tmp_path / "OUTCAR.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path

def test_last_block_wins(tmp_path):
    """The final ionic step is the answer; earlier ones are history."""
    path = _outcar(tmp_path, [1.1, -1.1], extra_blocks=2)
    assert M.per_site_moments(path) == pytest.approx([1.1, -1.1])

def test_zero_net_with_large_abs_is_antiferromagnetic():
    record = M.classify([1.134, -1.134])
    assert record["kind"] == "antiferromagnetic"
    assert record["net_moment_muB"] == pytest.approx(0.0, abs=1e-9)
    assert record["mean_abs_muB"] == pytest.approx(1.134)
    # IHJ still needs a magnitude, and the sign of the ordering lives on TC
    assert record["bmagn_ihj_muB"] == pytest.approx(1.134)
    assert record["tc_sign"] == -1

def test_zero_net_with_zero_abs_is_nonmagnetic():
    record = M.classify([0.0, -0.0])
    assert record["kind"] == "nonmagnetic"
    assert record["tc_sign"] == 0

def test_ferromagnetic_keeps_its_sign_convention():
    record = M.classify([2.5, -0.04])
    assert record["kind"] == "ferromagnetic"
    assert record["tc_sign"] == 1
    assert record["bmagn_ihj_muB"] == pytest.approx((2.5 + 0.04) / 2)

def test_initial_moments_are_read_from_the_incar(tmp_path):
    path = _outcar(tmp_path, [1.0, 2.0])
    with gzip.open(tmp_path / "INCAR.gz", "wt") as handle:
        handle.write("ALGO = Normal\nMAGMOM = 1*1.0 1*3.0\n")
    assert M.initial_moments(path) == "1*1.0 1*3.0"

def test_missing_magnetization_block_is_reported_not_guessed(tmp_path):
    path = tmp_path / "OUTCAR.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("no magnetization here\n")
    assert M.per_site_moments(path) is None

def test_a_collapsed_magnetic_run_is_flagged(tmp_path, monkeypatch):
    """A recipe that expects magnetism but gets 0 mu_B must not pass silently."""
    run = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
           / "runs" / "r" / "1-EOS_equilibrium_relaxation")
    run.mkdir(parents=True)
    _outcar(run, [0.0, 0.0])
    with gzip.open(run / "INCAR.gz", "wt") as handle:
        handle.write("MAGMOM = 2*3.0\n")

    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "confirmed_branch"}}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2"]) == 0
    record = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                         / "magnetic-state.json").read_text())
    assert record["kind"] == "nonmagnetic"
    assert "expects a magnetic branch" in record["warning"]

# --------------------------------------------------------------------------
# Volume scan (schema v2)
# --------------------------------------------------------------------------

def _volume_outcar(root: Path, run_id: str, index: int, moments: list[float],
                   cell_volume: float, n_ions: int) -> Path:
    """A volume job's OUTCAR holding one magnetization block and its cell volume.

    ``volume of cell`` is printed for the primitive cell first and the
    calculation cell last (the largest value), which is what the scanner reads.
    """
    directory = (root / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
                 / "runs" / run_id / f"{index}-DFPT_volume_{index}" / "7")
    directory.mkdir(parents=True, exist_ok=True)
    rows = "\n".join(f"    {i + 1}      0.00   0.00   0.00  {v:8.3f}"
                     for i, v in enumerate(moments))
    text = (
        "  volume of cell :      9.860\n"
        f"  volume of cell :  {cell_volume:10.2f}\n"
        f"   number of dos      NEDOS =    301   number of ions     NIONS = {n_ions}\n"
        " magnetization (x)\n\n# of ion       s       p       d       tot\n"
        "------------------------------------------\n"
        f"{rows}\n"
        "--------------------------------------------------\n"
    )
    path = directory / "OUTCAR.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


def _analysis(root: Path, run_id: str, volumes: list[float],
              n_mesh: list[int], n_modes: list[int], n_atoms_cell: int = 2) -> Path:
    run = (root / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
           / "runs" / run_id)
    run.mkdir(parents=True, exist_ok=True)
    payload = {
        "ok": True,
        "schema_version": "htvasp-dfpt-qha-analysis/v1",
        "temperatures": [0.0, 1000.0],
        "volumes": volumes,
        "n_atoms_cell": n_atoms_cell,
        "qha_applicability": "finite_q_soft_mode",
        "equilibrium_volume_angstrom3": [volumes[-1], volumes[-1]],
        "mesh_diagnostics": [
            {"index": i, "n_mesh_imaginary_modes": a, "n_modes": b}
            for i, (a, b) in enumerate(zip(n_mesh, n_modes))
        ],
        "volume_stability": [
            {"index": i, "status": "finite_q_soft_mode"} for i in range(len(volumes))
        ],
        "free_energies_eV": [[0.0, 0.0] for _ in volumes],
    }
    path = run / "BCC-X-X-2-dfpt-qha.json"
    path.write_text(json.dumps(payload))
    return path


def test_volume_scan_is_opt_in_and_leaves_v1_default(tmp_path, monkeypatch):
    """Without --volume-scan the record must stay exactly the old schema."""
    run = "r1"
    _volume_outcar(tmp_path, run, 1, [0.0, 0.0], 30.0, 2)
    (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow" / "runs"
     / run / "1-EOS_equilibrium_relaxation").mkdir(parents=True)
    eos = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
           / "runs" / run / "1-EOS_equilibrium_relaxation" / "OUTCAR.gz")
    with gzip.open(eos, "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00     0.000\n"
                     "    2      0.00   0.00   0.00     0.000\n")
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "nonmagnetic"}, "n_atoms": 2}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2"]) == 0
    record = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                         / "magnetic-state.json").read_text())
    assert record["schema"] == "htvasp-magnetic-state/v1"
    assert "volume_scan" not in record


def test_volume_scan_records_peak_and_flags_equilibrium_only_verdict(tmp_path, monkeypatch):
    """A nonmagnetic equilibrium cell with a magnetic volume must be flagged."""
    run = "r2"
    _analysis(tmp_path, run, [40.0, 43.0, 46.0], [80, 2, 0], [336, 336, 336])
    _volume_outcar(tmp_path, run, 1, [0.0, 0.0], 40.0 * 8, 16)
    _volume_outcar(tmp_path, run, 2, [0.384] * 8 + [0.817] * 8, 43.0 * 8, 16)
    _volume_outcar(tmp_path, run, 3, [0.433] * 8 + [0.956] * 8, 46.0 * 8, 16)
    eos_dir = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
               / "runs" / run / "1-EOS_equilibrium_relaxation")
    eos_dir.mkdir(parents=True)
    with gzip.open(eos_dir / "OUTCAR.gz", "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00    -0.000\n"
                     "    2      0.00   0.00   0.00    -0.000\n")
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "nonmagnetic"}, "n_atoms": 2}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2", "--volume-scan"]) == 0
    record = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                         / "magnetic-state.json").read_text())
    assert record["schema"] == "htvasp-magnetic-state/v2"
    scan = record["volume_scan"]
    assert scan["available"] is True
    assert scan["n_volumes_scanned"] == 3
    assert scan["peak_abs_muB_any_volume"] == pytest.approx(0.956)
    assert scan["peak_volume_index"] == 2
    assert scan["volumes"][2]["n_imaginary"] == 0
    assert scan["volumes"][0]["n_imaginary"] == 80
    assert "volume_scan_warning" in record
    assert record["kind"] == "nonmagnetic"


def test_volume_scan_skips_gracefully_without_outcars(tmp_path, monkeypatch):
    """Only the analysis JSON mirrored: no volume OUTCAR, but no crash."""
    run = "r3"
    _analysis(tmp_path, run, [40.0, 43.0], [10, 0], [336, 336])
    eos_dir = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
               / "runs" / run / "1-EOS_equilibrium_relaxation")
    eos_dir.mkdir(parents=True)
    with gzip.open(eos_dir / "OUTCAR.gz", "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00     0.000\n"
                     "    2      0.00   0.00   0.00     0.000\n")
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "nonmagnetic"}, "n_atoms": 2}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2", "--volume-scan"]) == 0
    record = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                         / "magnetic-state.json").read_text())
    assert record["volume_scan"]["available"] is False
    assert "no per-volume OUTCAR" in record["volume_scan"]["reason"]


def test_volume_scan_follows_the_newest_analysis_run(tmp_path, monkeypatch):
    """The scan must read the run the equilibrium record came from, not another."""
    _analysis(tmp_path, "old", [50.0], [1], [20])
    _volume_outcar(tmp_path, "old", 1, [1.5, 1.5], 50.0 * 8, 16)
    newer = _analysis(tmp_path, "new", [40.0], [7], [20])
    os.utime(newer, (2_000_000_000, 2_000_000_000))
    _volume_outcar(tmp_path, "new", 1, [0.0, 0.0], 40.0 * 8, 16)
    eos_dir = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
               / "runs" / "new" / "1-EOS_equilibrium_relaxation")
    eos_dir.mkdir(parents=True)
    with gzip.open(eos_dir / "OUTCAR.gz", "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00     0.000\n"
                     "    2      0.00   0.00   0.00     0.000\n")
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "nonmagnetic"}, "n_atoms": 2}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2", "--volume-scan"]) == 0
    record = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                         / "magnetic-state.json").read_text())
    assert record["volume_scan"]["run_id"] == "new"
    assert record["volume_scan"]["peak_abs_muB_any_volume"] == pytest.approx(0.0)


def test_plain_rerun_carries_a_previous_volume_scan_forward(tmp_path, monkeypatch):
    """Without --volume-scan the record must keep the scan a previous run wrote.

    ``magnetic-state.json`` is untracked data: regenerating it with ``--pool``
    would otherwise drop the only record of the six non-equilibrium volumes.
    """
    run = "r4"
    _analysis(tmp_path, run, [40.0, 43.0], [80, 0], [336, 336])
    _volume_outcar(tmp_path, run, 1, [0.0, 0.0], 40.0 * 8, 16)
    _volume_outcar(tmp_path, run, 2, [0.9, 0.9], 43.0 * 8, 16)
    eos_dir = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
               / "runs" / run / "1-EOS_equilibrium_relaxation")
    eos_dir.mkdir(parents=True)
    with gzip.open(eos_dir / "OUTCAR.gz", "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00     0.000\n"
                     "    2      0.00   0.00   0.00     0.000\n")
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "nonmagnetic"}, "n_atoms": 2}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2", "--volume-scan"]) == 0
    scanned = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                          / "magnetic-state.json").read_text())
    assert scanned["volume_scan"]["peak_abs_muB_any_volume"] == pytest.approx(0.9)

    # A later plain rerun (no --volume-scan) must not lose it.
    assert M.main(["-n", "BCC-X-X-2"]) == 0
    carried = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                          / "magnetic-state.json").read_text())
    assert carried["schema"] == "htvasp-magnetic-state/v2"
    assert carried["volume_scan"]["peak_abs_muB_any_volume"] == pytest.approx(0.9)
    assert carried["volume_scan"]["carried_forward"] is True
    assert "volume_scan_warning" in carried


def test_carried_forward_scan_is_marked_stale_when_the_run_changed(tmp_path, monkeypatch):
    """A different run must not inherit an old volume series silently."""
    old_run = "old"
    _analysis(tmp_path, old_run, [40.0], [10], [20])
    _volume_outcar(tmp_path, old_run, 1, [1.5, 1.5], 40.0 * 8, 16)
    eos_dir = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
               / "runs" / old_run / "1-EOS_equilibrium_relaxation")
    eos_dir.mkdir(parents=True)
    with gzip.open(eos_dir / "OUTCAR.gz", "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00     1.500\n"
                     "    2      0.00   0.00   0.00     1.500\n")
    pool = tmp_path / "pool.json"
    pool.write_text(json.dumps({"endpoints": {"BCC-X-X-2": {
        "recipe": {"magnetic_policy": "confirmed_branch"}, "n_atoms": 2}}}))
    monkeypatch.setattr(M, "POOL", pool)
    monkeypatch.setattr(M, "ROOT", tmp_path)

    assert M.main(["-n", "BCC-X-X-2", "--volume-scan"]) == 0
    # A newer run appears with its own (nonmagnetic) relaxation.
    eos_dir2 = (tmp_path / "data" / "endpoints" / "BCC-X-X-2" / "dfpt-qhaflow"
                / "runs" / "new" / "1-EOS_equilibrium_relaxation")
    eos_dir2.mkdir(parents=True)
    with gzip.open(eos_dir2 / "OUTCAR.gz", "wt") as handle:
        handle.write(" magnetization (x)\n\n# of ion       s       p       d       tot\n"
                     "------------------------------------------\n"
                     "    1      0.00   0.00   0.00     0.000\n"
                     "    2      0.00   0.00   0.00     0.000\n")
    import time
    time.sleep(0.01)
    assert M.main(["-n", "BCC-X-X-2"]) == 0
    carried = json.loads((tmp_path / "data" / "endpoints" / "BCC-X-X-2"
                          / "magnetic-state.json").read_text())
    assert carried["volume_scan"]["carried_forward"] is True
    assert carried["volume_scan"]["stale"] is True
    assert "old" in carried["volume_scan"]["note"]
