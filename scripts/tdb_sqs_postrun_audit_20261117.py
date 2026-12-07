#!/usr/bin/env python3
"""Record actual archived INCAR/KPOINTS/POTCAR for SQS post-run rounds."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

from pymatgen.core import Structure
from pymatgen.io.vasp import Incar, Kpoints, Outcar, Potcar

from htvasp.model import MAGMOM_BY_ELEMENT
from htvasp.model.templates import structure_checksum
from htvasp.sqs.orchestrator import SqsOrchestrator

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PRE54_ROOT = Path("/nfs_ssd/documents/potpaw_PBE")


def _sha_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()



def _magnetic_record(task_dir: Path, structure: Structure) -> dict[str, Any]:
    """Read final energy and site magnetization with pymatgen only."""

    outcar = Outcar(str(task_dir / "OUTCAR.gz"))
    magnetization = list(outcar.magnetization)
    if len(magnetization) != len(structure):
        raise ValueError(
            f"OUTCAR magnetization length {len(magnetization)} does not match "
            f"{len(structure)} sites in {task_dir}"
        )
    contcar = task_dir / "CONTCAR.gz"
    final_structure = Structure.from_file(contcar) if contcar.is_file() else structure
    return {
        "source": "pymatgen.io.vasp.Outcar",
        "energy_total_eV": float(outcar.final_energy),
        "energy_per_atom_eV": float(outcar.final_energy) / len(structure),
        "total_mag": None if outcar.total_mag is None else float(outcar.total_mag),
        "n_atoms": len(structure),
        "species_order": [str(site.specie) for site in structure],
        "site_moments": [
            {
                "index": index,
                "species": str(site.specie),
                "s": float(moment.get("s", 0.0)),
                "p": float(moment.get("p", 0.0)),
                "d": float(moment.get("d", 0.0)),
                "f": float(moment.get("f", 0.0)),
                "tot": float(moment.get("tot", 0.0)),
            }
            for index, (site, moment) in enumerate(zip(structure, magnetization))
        ],
        "converged_structure_checksum": structure_checksum(final_structure),
        "converged_structure_path": str(contcar) if contcar.is_file() else str(task_dir / "POSCAR.gz"),
    }

def _round_record(task_dir: Path, *, second_pass: bool) -> dict[str, Any]:
    incar = Incar.from_file(task_dir / "INCAR.gz")
    kpoints = Kpoints.from_file(task_dir / "KPOINTS.gz")
    structure = Structure.from_file(task_dir / "POSCAR.gz")
    potcar = Potcar.from_file(task_dir / "POTCAR.gz")
    incar_data = {
        key: value
        for key, value in incar.as_dict().items()
        if value is not None and not str(key).startswith("@")
    }
    grid = [int(value) for value in kpoints.kpts[0]]
    shift = [float(value) for value in kpoints.kpts_shift]
    magmom = incar_data.get("MAGMOM")
    if not isinstance(magmom, list) or len(magmom) != len(structure):
        raise ValueError(f"MAGMOM length mismatch in {task_dir}")
    expected_magmom = [float(MAGMOM_BY_ELEMENT[str(site.specie)]) for site in structure]
    if [float(value) for value in magmom] != expected_magmom:
        raise ValueError(f"MAGMOM species order mismatch in {task_dir}")

    sources: list[dict[str, str]] = []
    expected_potcar = bytearray()
    for symbol in potcar.symbols:
        source = PRE54_ROOT / symbol / "POTCAR"
        if not source.is_file():
            raise FileNotFoundError(source)
        expected_potcar.extend(source.read_bytes())
        single = next(item for item in potcar if item.symbol == symbol)
        sources.append(
            {
                "symbol": symbol,
                "titl": single.TITEL,
                "library": source.parent.parent.name,
                "subdir": source.parent.name,
                "source_sha256": _sha_bytes(source.read_bytes()),
            }
        )
    with gzip.open(task_dir / "POTCAR.gz", "rb") as handle:
        written_potcar = handle.read()
    if written_potcar != bytes(expected_potcar):
        raise ValueError(f"Archived POTCAR differs from pre-54 sources in {task_dir}")

    checks = {
        "GGA=PE": str(incar_data.get("GGA", "")).upper() == "PE",
        "ISPIN=2": int(incar_data.get("ISPIN", -1)) == 2,
        "ISIF=8": int(incar_data.get("ISIF", -1)) == 8,
        "ENCUT=520": float(incar_data.get("ENCUT", -1)) == 520.0,
        "PREC=Accurate": str(incar_data.get("PREC", "")) == "Accurate",
        "MAGMOM_length_and_species_order": True,
        "ISTART_expected": int(incar_data.get("ISTART", -1)) == (1 if second_pass else 0),
        "POTCAR_pre54_bytes": True,
    }
    if not all(checks.values()):
        raise ValueError(f"Actual input checks failed in {task_dir}: {checks}")
    return {
        "task_dir": str(task_dir),
        "incar": incar_data,
        "kpoints": {
            "style_name": getattr(kpoints.style, "name", str(kpoints.style)),
            "style_value": getattr(kpoints.style, "value", None),
            "grid": grid,
            "shift": shift,
            "n_kpoints": int(__import__("math").prod(grid)),
        },
        "structure": {
            "n_sites": len(structure),
            "lattice_a": float(structure.lattice.a),
            "lattice_b": float(structure.lattice.b),
            "lattice_c": float(structure.lattice.c),
        },
        "potcar": {
            "members": sources,
            "written_sha256": _sha_bytes(written_potcar),
        },
        "checks": checks,
        "generator_defaults_recorded_only": {
            "LAECHG": incar_data.get("LAECHG"),
            "ENAUG": incar_data.get("ENAUG"),
        },
    }


def audit_run(run_root: Path) -> dict[str, Any]:
    run_root = run_root.resolve()
    manifest = SqsOrchestrator(run_root).load()
    expected = [record.spec.calculation_id for record in manifest.endpoints]
    expected.extend(point.spec.calculation_id for system in manifest.systems for point in system.points)
    tasks: list[dict[str, Any]] = []
    for task_root in sorted((run_root / "runs").glob("*/*")):
        if not task_root.is_dir():
            continue
        calculation_id = task_root.name
        first = task_root / "1-sqs_relax_1"
        second = task_root / "2-sqs_relax_2"
        record: dict[str, Any] = {
            "calculation_id": calculation_id,
            "kind": task_root.parent.name,
            "status": "pending",
        }
        if not first.is_dir():
            tasks.append(record)
            continue
        if not second.is_dir():
            record["status"] = "first_pass_archived_second_pass_pending"
            record["first_pass"] = _round_record(first, second_pass=False)
            tasks.append(record)
            continue
        record["first_pass"] = _round_record(first, second_pass=False)
        record["second_pass"] = _round_record(second, second_pass=True)
        second_structure = Structure.from_file(second / "POSCAR.gz")
        record["magnetic_actual"] = _magnetic_record(second, second_structure)
        record["magnetic_reference_status"] = (
            "magnetic_reference_unresolved/provisional"
            if "Cr" in manifest.systems[0].system_id
            else "noncr_pool"
        )
        record["status"] = "complete"
        tasks.append(record)
    payload = {
        "schema_version": 1,
        "pair": manifest.systems[0].system_id,
        "run_root": str(run_root),
        "settings_fingerprint": manifest.calculation["settings_fingerprint"],
        "manifest_batch_fingerprint": manifest.batch_fingerprint,
        "expected_calculation_ids": expected,
        "tasks": tasks,
        "postrun_complete": len(tasks) == len(expected)
        and all(task["status"] == "complete" for task in tasks),
    }
    output = run_root / "preflight" / "postrun-actual-inputs.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--campaign", type=Path)
    parser.add_argument("--run-root", type=Path, action="append", default=[])
    args = parser.parse_args()
    roots = list(args.run_root)
    if args.campaign:
        campaign = json.loads(args.campaign.read_text(encoding="utf-8"))
        roots.extend(Path(pair["root"]) for pair in campaign["pairs"])
    if not roots:
        raise SystemExit("provide --campaign or --run-root")
    summaries = []
    for root in roots:
        payload = audit_run(root)
        summaries.append(
            {
                "pair": payload["pair"],
                "tasks_recorded": len(payload["tasks"]),
                "expected": len(payload["expected_calculation_ids"]),
                "postrun_complete": payload["postrun_complete"],
                "sidecar": str(Path(payload["run_root"]) / "preflight/postrun-actual-inputs.json"),
            }
        )
    print(json.dumps(summaries, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
