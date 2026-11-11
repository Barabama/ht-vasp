"""Offline tests for the Layer-3 32-site SQS ISIF driver.

These tests load ``scripts/sqs_isif_matrix32.py`` by path so they exercise the
recipe, the k-mesh derivation and the built manifest without importing the
CLI as a package module.  They never run VASP and never submit to Slurm.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "scripts" / "sqs_isif_matrix32.py"
MANIFEST = REPO_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v5-32site" / "tasks.json"


@pytest.fixture(scope="module")
def driver():
    spec = importlib.util.spec_from_file_location("sqs_isif_matrix32", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_recipe_is_layer_3_contract(driver):
    recipe = driver._recipe()
    assert recipe["recipe_version"] == "sqs-32site-v1"
    assert recipe["layer"] == 3
    assert recipe["isif_variants"] == [3, 8]
    assert recipe["n_sites"] == 32
    assert recipe["composition"]["x_A"] == 0.5
    assert recipe["composition"]["site_counts"] == {"Al": 16, "Nb": 16}
    assert recipe["realizations"] == [0, 1]
    assert recipe["supercell"] == [4, 2, 2]
    # the recipe must NOT silently inherit the Layer-1 mesh
    assert recipe["kpoints"]["grid"] != [4, 4, 4]


def test_recipe_reuses_the_frozen_relax_settings(driver):
    incar = driver.GLOBAL_INCAR
    assert incar["ENCUT"] == 520
    assert incar["PREC"] == "Accurate"
    assert incar["ALGO"] == "Normal"
    assert incar["ISYM"] == 2
    assert incar["EDIFF"] == 1e-6
    assert incar["MAGMOM"] == {"Al": 0.0, "Nb": 0.0}
    assert driver.RELAX_BASE["EDIFFG"] == -0.05
    assert driver.RELAX_BASE["NSW"] == 200


def test_kmesh_is_folding_equivalent_not_a_copy(driver):
    derivation = driver._kpoint_derivation()
    assert derivation["mesh"] == [2, 4, 4]
    assert derivation["conventional_mesh"] == [8, 8, 8]
    assert derivation["supercell_factor"] == [4, 2, 2]
    # n_i = n_conventional_i / supercell_factor_i
    for n_conv, factor, n in zip(derivation["conventional_mesh"],
                                 derivation["supercell_factor"],
                                 derivation["mesh"]):
        assert n * factor == n_conv
    assert derivation["fold_check"]["identical_point_sets"] is True
    assert derivation["fold_check"]["n_kpoints_16site"] == 64
    assert derivation["fold_check"]["n_kpoints_32site"] == 32


def test_supercell_has_32_sites_at_vegard_volume(driver):
    structure = driver._supercell(driver._vegard_vpa(0.5))
    assert len(structure) == 32
    assert structure.composition.get_el_amt_dict() == {"Al": 32}
    assert structure.volume / 32 == pytest.approx(17.18705, abs=1e-6)
    lengths = [sum(row[i] ** 2 for row in structure.lattice.matrix) ** 0.5 for i in range(3)]
    assert lengths[0] == pytest.approx(2 * lengths[1], rel=1e-9)
    geometry = driver._geometry(structure)
    assert geometry["cubic_equivalent_axis_ratio"] == pytest.approx(1.0, abs=1e-9)
    assert geometry["max_offdiag_cosine"] == pytest.approx(0.0, abs=1e-9)


def test_build_writes_a_four_task_manifest_with_distinct_realizations(driver):
    if not MANIFEST.is_file():
        pytest.skip("run `python scripts/sqs_isif_matrix32.py --build` first")
    payload = json.loads(MANIFEST.read_text())
    tasks = payload["tasks"]
    assert len(tasks) == 4
    assert {t["task_id"] for t in tasks} == {
        "pt-x0.50-r0-isif3", "pt-x0.50-r0-isif8",
        "pt-x0.50-r1-isif3", "pt-x0.50-r1-isif8",
    }
    assert {t["isif"] for t in tasks} == {3, 8}
    assert all(t["n_sites"] == 32 for t in tasks)

    r0 = next(t for t in tasks if t["task_id"] == "pt-x0.50-r0-isif3")
    r1 = next(t for t in tasks if t["task_id"] == "pt-x0.50-r1-isif3")
    # the two realizations must be genuinely different structures
    assert r0["structure_checksum"] != r1["structure_checksum"]
    assert len(r0["structure_checksum"]) == 64
    # ISIF=3/8 for one realization share one start structure
    r0_8 = next(t for t in tasks if t["task_id"] == "pt-x0.50-r0-isif8")
    assert r0_8["structure_checksum"] == r0["structure_checksum"]

    for task in tasks:
        assert Path(MANIFEST.parent / task["structure"]).is_file()


def test_manifest_endpoints_are_reused_not_recomputed(driver):
    if not MANIFEST.is_file():
        pytest.skip("run `python scripts/sqs_isif_matrix32.py --build` first")
    payload = json.loads(MANIFEST.read_text())
    endpoints = {ep["element"]: ep for ep in payload["endpoint_references"]}
    assert set(endpoints) == {"Al", "Nb"}
    assert endpoints["Al"]["energy_eV_per_atom"] == pytest.approx(-3.65316636125)
    assert endpoints["Nb"]["energy_eV_per_atom"] == pytest.approx(-10.2155564225)
    assert all(ep["reused_from"].endswith("BCC-Al-Nb-v3-controlled") for ep in endpoints.values())


def test_16site_baseline_shape_term_matches_the_documented_values(driver):
    baseline = driver._load_16site_baseline()
    assert baseline["shape_term_meV_per_atom"]["r0"] == pytest.approx(-43.148, abs=5e-3)
    assert baseline["shape_term_meV_per_atom"]["r1"] == pytest.approx(-54.648, abs=5e-3)
    # v4 re-ran the same protocols on the same structures; it must agree with v3
    if baseline["cross_check_v4"] is not None:
        assert baseline["cross_check_v4"]["max_abs_diff_meV_per_atom"] < 0.2


def test_submit_is_gated_behind_confirm(driver, monkeypatch, capsys):
    monkeypatch.setattr(driver, "_load_tasks", lambda: {"tasks": []})
    assert driver.submit(dry_run=False, confirm=False) == 2
    assert "Refusing to submit" in capsys.readouterr().out


def _stage_manifest(driver, monkeypatch, tmp_path):
    """Copy the built manifest + structures into a scratch root."""

    source = MANIFEST.parent
    shutil.copy2(MANIFEST, tmp_path / "tasks.json")
    shutil.copytree(source / "structures", tmp_path / "structures")
    results = tmp_path / "results"
    results.mkdir()
    monkeypatch.setattr(driver, "ROOT", tmp_path)
    monkeypatch.setattr(driver, "RESULTS", results)
    monkeypatch.setattr(driver, "RUNS", tmp_path / "runs")
    return json.loads(MANIFEST.read_text()), results


def _fake_result(task, energy_per_atom):
    from pymatgen.core import Structure

    structure = Structure.from_file(MANIFEST.parent / task["structure"])
    return {
        "task_id": task["task_id"],
        "task": task,
        "observation": {
            "energy_per_atom_eV": energy_per_atom,
            "final_structure": structure.as_dict(),
        },
    }


def test_collect_flags_persisting_shape_term(driver, monkeypatch, tmp_path):
    """End-to-end collect on synthetic results: a 32-site shape term equal to the
    16-site one must be reported as 'persists', not as an artifact."""

    manifest, results = _stage_manifest(driver, monkeypatch, tmp_path)
    reference = 0.5 * -3.65316636125 + 0.5 * -10.2155564225
    # copy the 16-site Hmix values so dS_32 == dS_16 exactly
    baseline = driver._load_16site_baseline()["h_mix_meV_per_atom"]
    for task in manifest["tasks"]:
        key = f"r{task['realization']}-isif{task['isif']}"
        energy = reference + baseline[key] / 1000.0
        (results / f"{task['task_id']}.json").write_text(
            json.dumps(_fake_result(task, energy))
        )

    assert driver.collect() == 0
    comparison = json.loads((tmp_path / "comparison.json").read_text())
    for item in comparison["shape_term_comparison"]:
        assert item["retention_ratio"] == pytest.approx(1.0, abs=1e-6)
    assert "persists" in comparison["provisional_verdict"]
    # Hmix in both units, and the 16-site baseline carried into the record
    for row in comparison["rows"]:
        assert row["h_mix_J_per_mol_atom"] == pytest.approx(
            row["h_mix_eV_per_atom"] * 96485.33212331002
        )
    assert comparison["baseline_16site"]["shape_term_meV_per_atom"]["r0"] < 0


def test_collect_flags_shrinking_shape_term(driver, monkeypatch, tmp_path):
    manifest, results = _stage_manifest(driver, monkeypatch, tmp_path)
    reference = 0.5 * -3.65316636125 + 0.5 * -10.2155564225
    baseline = driver._load_16site_baseline()["h_mix_meV_per_atom"]
    for task in manifest["tasks"]:
        key = f"r{task['realization']}-isif{task['isif']}"
        h = baseline[key]
        if task["isif"] == 3:  # 32-site shape term shrunk to 20% of the 16-site one
            h = baseline[f"r{task['realization']}-isif8"] + 0.2 * (
                baseline[key] - baseline[f"r{task['realization']}-isif8"]
            )
        (results / f"{task['task_id']}.json").write_text(
            json.dumps(_fake_result(task, reference + h / 1000.0))
        )
    assert driver.collect() == 0
    comparison = json.loads((tmp_path / "comparison.json").read_text())
    assert all(
        item["retention_ratio"] == pytest.approx(0.2, abs=1e-6)
        for item in comparison["shape_term_comparison"]
    )
    assert "shrinks" in comparison["provisional_verdict"]
