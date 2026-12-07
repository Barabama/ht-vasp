#!/usr/bin/env python3
"""Audit the actual first-pass VASP inputs for a main_sqs-v4 run.

This is deliberately a preflight sidecar writer, not an SQS submitter.  It uses
the same ``RelaxSetGenerator`` path as ``SqsCalculationMaker`` and writes all
four VASP files through pymatgen.  The second-pass k-mesh is geometry-dependent
under ``reciprocal_density=200`` and is therefore marked for post-run audit
rather than guessed here.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path
from typing import Any

from atomate2.vasp.sets.core import RelaxSetGenerator
from pymatgen.core import Structure

from htvasp.model import MAGMOM_BY_ELEMENT
from htvasp.sqs.orchestrator import SqsOrchestrator

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RUN_ROOT = (
    PROJECT_ROOT
    / "data/endmembers/BCC-Al-Nb/sqsflow/runs/tdb-sqs-v4-20261117-alnb-prod-a"
)
PRE54_ROOT = Path("/nfs_ssd/documents/potpaw_PBE")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _jsonable_incar(incar: Any) -> dict[str, Any]:
    return {
        key: value
        for key, value in incar.as_dict().items()
        if value is not None and not str(key).startswith("@")
    }


def _kpoints_payload(vis: Any) -> dict[str, Any]:
    kpoints = vis.kpoints
    grid = [int(value) for value in kpoints.kpts[0]]
    shift = [float(value) for value in kpoints.kpts_shift]
    if len(shift) != 3:
        raise ValueError(f"KPOINTS shift must have three entries: {shift}")
    return {
        "requested_reciprocal_density": 200,
        "style_name": getattr(kpoints.style, "name", str(kpoints.style)),
        "style_value": getattr(kpoints.style, "value", None),
        "grid": grid,
        "shift": shift,
        "n_kpoints": int(math.prod(grid)),
    }


def _potcar_payload(vis: Any, written: Path) -> dict[str, Any]:
    members: list[dict[str, str]] = []
    expected = bytearray()
    for symbol in vis.potcar.symbols:
        source = PRE54_ROOT / symbol / "POTCAR"
        if not source.is_file():
            raise FileNotFoundError(f"Expected pre-54 POTCAR is absent: {source}")
        if not str(source).startswith(str(PRE54_ROOT) + "/"):
            raise ValueError(f"Unexpected POTCAR root: {source}")
        expected.extend(source.read_bytes())
        person = next(item for item in vis.potcar if item.symbol == symbol)
        members.append(
            {
                "symbol": symbol,
                "titl": person.TITEL,
                "library": source.parent.parent.name,
                "subdir": source.parent.name,
                "source_path": str(source),
                "source_sha256": _sha(source),
            }
        )
    actual = written.read_bytes()
    if actual != bytes(expected):
        raise ValueError(
            f"Written POTCAR does not match concatenated pre-54 sources for {written}"
        )
    return {
        "functional": "PBE",
        "library_root": str(PRE54_ROOT),
        "members": members,
        "written_potcar_sha256": _sha(written),
    }


def _generator(calculation: dict[str, Any], *, second_pass: bool) -> RelaxSetGenerator:
    relax_incar = dict(calculation["relax_incar"])
    if second_pass:
        relax_incar = {
            **relax_incar,
            "ISTART": 1,
            **dict(calculation.get("second_relax_incar", {})),
        }
    return RelaxSetGenerator(
        user_potcar_functional="PBE",
        user_kpoints_settings={"reciprocal_density": 200},
        user_incar_settings={
            **dict(calculation["global_incar"]),
            "LWAVE": True,
            **relax_incar,
        },
    )


def _assert_recipe(calculation: dict[str, Any]) -> None:
    if calculation.get("recipe_version") != "main_sqs-v4":
        raise ValueError(f"Expected main_sqs-v4, got {calculation.get('recipe_version')!r}")
    if calculation["workflow"].get("flow") != "double_relax":
        raise ValueError("Expected double_relax workflow")
    if int(calculation["kpoints"]["relax_reciprocal_density"]) != 200:
        raise ValueError("Expected reviewed reciprocal_density=200")
    if int(calculation["relax_incar"]["ISIF"]) != 8:
        raise ValueError("Expected ISIF=8")
    if int(calculation["relax_incar"]["ISPIN"]) != 2:
        raise ValueError("Expected ISPIN=2")
    if int(calculation["second_relax_incar"]["ISTART"]) != 1:
        raise ValueError("Expected second-pass ISTART=1")


def build_preflight(run_root: Path, *, replace: bool = False) -> dict[str, Any]:
    run_root = run_root.resolve()
    orchestrator = SqsOrchestrator(run_root)
    manifest = orchestrator.load()
    calculation = dict(manifest.calculation)
    _assert_recipe(calculation)
    specs = [record.spec for record in manifest.endpoints]
    specs.extend(point.spec for system in manifest.systems for point in system.points)
    pair = manifest.systems[0].system_id
    is_cr_pair = "Cr" in pair
    magnetic_branch = (
        {
            "status": "magnetic_reference_unresolved/provisional",
            "scientific_admission": False,
            "initial_moment_source": "MAGMOM_BY_ELEMENT element dictionary",
            "ispin": 2,
            "afm_site_property_used": False,
            "note": "nominal spin branch only; actual converged magnetic order must be recorded post-run",
        }
        if is_cr_pair
        else {
            "status": "noncr_pool",
            "scientific_admission": "not gated by Cr magnetic-reference issue",
            "initial_moment_source": "MAGMOM_BY_ELEMENT element dictionary",
            "ispin": 2,
            "afm_site_property_used": False,
        }
    )

    records: list[dict[str, Any]] = []
    for spec in specs:
        structure = Structure.from_file(run_root / spec.structure.path)
        task_dir = run_root / "preflight" / spec.kind / spec.calculation_id
        if task_dir.exists():
            if not replace:
                raise FileExistsError(f"Preflight input already exists: {task_dir}")
            shutil.rmtree(task_dir)
        vis = _generator(calculation, second_pass=False).get_input_set(structure)
        vis.write_input(task_dir)
        incar_actual = _jsonable_incar(vis.incar)
        # Validate the actual generated input, not only the manifest.  GGA is
        # serialized by pymatgen as ``Pe`` even though the requested tag is PE.
        actual_checks = {
            "GGA": str(incar_actual.get("GGA", "")).upper() == "PE",
            "ISPIN": int(incar_actual.get("ISPIN", -1)) == 2,
            "ISIF": int(incar_actual.get("ISIF", -1)) == 8,
            "ENCUT": float(incar_actual.get("ENCUT", -1)) == 520.0,
            "PREC": str(incar_actual.get("PREC", "")) == "Accurate",
        }
        magmom = incar_actual.get("MAGMOM")
        if not isinstance(magmom, list) or len(magmom) != len(structure):
            raise ValueError(
                f"Generated MAGMOM length does not match {len(structure)} sites: {magmom!r}"
            )
        expected_magmom = [float(MAGMOM_BY_ELEMENT[str(site.specie)]) for site in structure]
        if [float(value) for value in magmom] != expected_magmom:
            raise ValueError(
                "Generated MAGMOM does not follow the structure species order: "
                f"actual={magmom!r}, expected={expected_magmom!r}"
            )
        actual_checks["MAGMOM_length_and_species_order"] = True
        if not all(actual_checks.values()):
            raise ValueError(f"Actual INCAR checks failed: {actual_checks}")
        # LAECHG/ENAUG are generator defaults, not the human-frozen recipe.
        # Record them verbatim and avoid promoting an Al-Nb observation into a
        # pool-wide hard gate.
        if "NCORE" in incar_actual or "KPAR" in incar_actual:
            raise ValueError("NCORE/KPAR unexpectedly entered the reviewed recipe")
        second_vis = _generator(calculation, second_pass=True).get_input_set(structure)
        records.append(
            {
                "calculation_id": spec.calculation_id,
                "kind": spec.kind,
                "magnetic_branch": magnetic_branch,
                "n_sites": len(structure),
                "structure_checksum": spec.structure.structure_checksum,
                "input_dir": str(task_dir),
                "first_pass_actual": {
                    "incar": incar_actual,
                    "actual_checks": actual_checks,
                    "generator_defaults_recorded_only": {
                        "LAECHG": incar_actual.get("LAECHG"),
                        "ENAUG": incar_actual.get("ENAUG"),
                    },
                    "magmom_by_site": [
                        {
                            "site_index": index,
                            "species": str(site.specie),
                            "magmom": float(magmom[index]),
                        }
                        for index, site in enumerate(structure)
                    ],
                    "kpoints": _kpoints_payload(vis),
                    "potcar": _potcar_payload(vis, task_dir / "POTCAR"),
                },
                "second_pass": {
                    "status": "planned_not_actual_until_first_pass_finishes",
                    "planned_incar_on_initial_geometry": _jsonable_incar(second_vis.incar),
                    "actual_kpoints_requirement": (
                        "after first pass, record the generated second-pass "
                        "KPOINTS grid/style/shift from its task directory"
                    ),
                },
            }
        )

    probe = subprocess.run(
        [
            "bash",
            "-lc",
            ". /etc/profile.d/modules.sh; ulimit -s unlimited; "
            "module purge; module load vasp-cpu; command -v vasp_std",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    payload = {
        "schema_version": 1,
        "campaign": "tdb-sqs",
        "pair": pair,
        "magnetic_branch": magnetic_branch,
        "run_root": str(run_root),
        "manifest_batch_fingerprint": manifest.batch_fingerprint,
        "settings_fingerprint": calculation["settings_fingerprint"],
        "recipe_version": calculation["recipe_version"],
        "workflow": calculation["workflow"],
        "slurm_requested": {
            "partition": "partCPU",
            "nodes": 1,
            "ntasks": 32,
            "memory": "64G",
            "time_limit": "48:00:00",
            "nodelist": None,
        },
        "ncore_kpar": {
            "NCORE": None,
            "KPAR": None,
            "explicit": False,
            "note": "not frozen in main_sqs-v4; VASP defaults apply",
        },
        "records": records,
        "launch_probe": {
            "returncode": probe.returncode,
            "stdout": probe.stdout.strip(),
            "stderr": probe.stderr.strip(),
        },
    }
    payload["preflight_ok"] = (
        probe.returncode == 0 and "vasp_std" in probe.stdout and len(records) > 0
    )
    if not payload["preflight_ok"]:
        raise RuntimeError(f"Launch preflight failed: {payload['launch_probe']}")
    destination = run_root / "preflight" / "input-preflight.json"
    destination.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return payload


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-root", type=Path, default=DEFAULT_RUN_ROOT)
    parser.add_argument("--replace", action="store_true")
    args = parser.parse_args()
    payload = build_preflight(args.run_root, replace=args.replace)
    print(
        json.dumps(
            {
                "pair": payload["pair"],
                "run_root": payload["run_root"],
                "settings_fingerprint": payload["settings_fingerprint"],
                "preflight_ok": payload["preflight_ok"],
                "calculations": [
                    {
                        "id": item["calculation_id"],
                        "grid": item["first_pass_actual"]["kpoints"]["grid"],
                        "style": item["first_pass_actual"]["kpoints"]["style_name"],
                        "shift": item["first_pass_actual"]["kpoints"]["shift"],
                        "potcar_sha256": item["first_pass_actual"]["potcar"][
                            "written_potcar_sha256"
                        ],
                    }
                    for item in payload["records"]
                ],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
