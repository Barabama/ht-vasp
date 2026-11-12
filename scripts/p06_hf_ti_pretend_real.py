#!/usr/bin/env python
"""P0.6 - recompute F_vib with ``pretend_real=True`` for BCC-Hf-Ti-2.

Question
--------
The archived DFPT-QHA analysis skips non-positive frequencies when it integrates
the vibrational free energy.  At the equilibrium volume (39.4064 A^3), phonopy's
12x12x12 mesh has 2,416 of 10,368 q-weighted modes omitted, leaving 7,952
integrated; at 43.0604 A^3, 48 are omitted and 10,320 integrated.  The separate
80/336 and 2/336 figures are unweighted counts over irreducible-q-point samples.
The archived dF_vib(1000 K) between those two volumes is -143.49 meV/atom, and
that number is what makes 43.0604 A^3 the high-temperature argmin.

Two labels that are easy to swap, and are kept straight by volume rather than
by directory name: the "78 negative samples / 258 positive samples" pair
quoted in earlier notes belongs to V = 38.2360 A^3, not to the equilibrium cell;
these are unweighted irreducible-q-point counts, not integrated-mode counts.
The store's
``index`` is the spawn order, so index 0 is the equilibrium volume while
index 3 is the fourth volume on the ascending scan.

If the imaginary modes are instead treated as real (|omega|), does the free
energy ordering change, and does the argmin move back towards the equilibrium
volume?

``pretend_real=True`` is phonopy's standard switch for this.  It is a
**diagnostic**, not a production setting: substituting |omega| is not a
physical treatment of an unstable mode; it removes the unequal omission of
2,416 versus 48 q-weighted modes under the zero-frequency cutoff.

Construction rules
------------------
* The VASP POSCAR is read with ``pymatgen.io.vasp.inputs.Poscar``; the cell is
  a pymatgen ``Structure``.  No hand-written POSCAR parsing.
* The phonopy supercell ordering is asserted against the archived 16-atom
  supercell *and* against the POSCAR on disk, via the project's
  ``ordering_fingerprint``.  A mismatch would still give plausible frequencies,
  so it fails loudly.
* Volumes are paired with their jobs by **lattice volume**, not by
  ``index``.  The store's ``index`` is the spawn order (0 = the equilibrium
  relaxation, 1..6 = deformations 0..5), which is *not* the volume rank on the
  ascending scan.
* Baseline (``pretend_real=False``) must reproduce the archived
  ``free_energy_kJ_per_mol`` to 1 meV/atom; otherwise the script stops.

Usage
-----
    .conda/bin/python scripts/p06_hf_ti_pretend_real.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from pymatgen.io.vasp.inputs import Poscar

from htvasp.dfpt_qha.phonons import (
    as_structure,
    ordering_fingerprint,
    phonopy_for,
)

REPO = Path(__file__).resolve().parents[1]
ENDPOINT = "BCC-Hf-Ti-2"
RUN = "dfpt-qha-2f0149fd8ab866028c8c"
STORE = REPO / "data/endpoints" / ENDPOINT / "dfpt-qhaflow/runs" / RUN / "store.json"
OUTDIR = REPO / "data/diagnostics/p06-hf-ti-pretend-real"

MESH = (12, 12, 12)
TEMPERATURES = tuple(float(t) for t in range(0, 1001, 100))
EV_PER_ATOM_TO_KJ_PER_MOL = 96.48533212331002
SOFT_TOL_THz = -1e-2
#: Prior back-of-the-envelope estimate supplied with the task, kept only so the
#: report can show where it went wrong.  Not used in any computation.
LINEAR_EXTRAPOLATION = {
    "vol3_meV_per_atom": -504.65,
    "vol5_meV_per_atom": -534.17,
    "delta_meV_per_atom": -29.52,
}


def load_entries(store_path: Path) -> dict:
    """Pull the four relevant job outputs out of the jobflow store."""
    entries = json.loads(store_path.read_text())
    collect = thermal = analysis = stability = None
    for entry in entries:
        out = entry.get("output")
        if not isinstance(out, dict):
            continue
        if "volumes" in out and out["volumes"] and isinstance(out["volumes"][0], dict):
            if "force_constants" in out["volumes"][0] and collect is None:
                collect = out
        if out.get("schema_version") == "htvasp-dfpt-qha-analysis/v1":
            analysis = out
        if out.get("schema_version") == "htvasp-dfpt-stability/v1":
            stability = out
        elif "reports" in out and "supercell_matrix" in out:
            stability = out
        if "requested_temperatures" in out and "volumes" in out:
            thermal = out
    missing = [
        n
        for n, v in (
            ("collect", collect),
            ("thermal", thermal),
            ("analysis", analysis),
            ("stability", stability),
        )
        if v is None
    ]
    if missing:
        raise SystemExit(f"store is missing job outputs: {missing}")
    return {
        "collect": collect,
        "thermal": thermal,
        "analysis": analysis,
        "stability": stability,
    }


def index_poscars(run_dir: Path) -> list[dict]:
    """Every DFPT volume POSCAR on disk, keyed by its own lattice volume.

    Reading the POSCAR rather than trusting a directory name is deliberate:
    the archived directory index is the spawn order, and pairing it with the
    volume rank is the mistake this function exists to avoid.
    """

    found = []
    for path in sorted(run_dir.glob("*-DFPT_volume_*/**/POSCAR.gz")):
        structure = Poscar.from_file(str(path)).structure
        found.append(
            {
                "path": str(path.relative_to(REPO)),
                "n_atoms": len(structure),
                "volume_supercell": float(structure.volume),
                "volume_per_cell": float(structure.volume / len(structure) * 2),
                "fingerprint": ordering_fingerprint(structure),
                "structure": structure,
                "job_dir": path.parent.parent.name,
            }
        )
    return found


def pair_by_volume(records: list[dict], poscars: list[dict]) -> None:
    for record in records:
        target = float(record["volume_angstrom3"])
        hits = [p for p in poscars if abs(p["volume_per_cell"] - target) < 1e-3]
        if len(hits) != 1:
            raise SystemExit(
                f"volume {target} matched {len(hits)} POSCARs on disk; "
                "refusing to guess a pairing"
            )
        hit = hits[0]
        if hit["n_atoms"] != 16:
            raise SystemExit(f"{hit['path']} has {hit['n_atoms']} atoms, expected 16")
        record["poscar"] = {k: v for k, v in hit.items() if k != "structure"}
        record["poscar_structure"] = hit["structure"]


def thermal_properties(phonon, pretend_real: bool) -> dict:
    phonon.run_thermal_properties(
        t_min=0, t_max=1000, t_step=100, pretend_real=pretend_real
    )
    thermal = phonon.thermal_properties
    curve = np.array(thermal.thermal_properties, dtype=float)
    if curve.shape != (4, len(TEMPERATURES)):
        raise SystemExit(f"unexpected thermal_properties shape {curve.shape}")
    if not np.allclose(curve[0], TEMPERATURES):
        raise SystemExit(f"phonopy evaluated {curve[0]} K, expected {TEMPERATURES}")
    return {
        "free_energy_kJ_per_mol": curve[1].tolist(),
        "entropy_J_per_mol_K": curve[2].tolist(),
        "heat_capacity_J_per_mol_K": curve[3].tolist(),
        "zero_point_energy_kJ_per_mol": float(thermal.zero_point_energy),
        "number_of_modes": int(thermal.number_of_modes),
        "number_of_integrated_modes": int(thermal.number_of_integrated_modes),
    }


def mode_free_energy_eV(
    frequencies_THz: np.ndarray,
    temperature_K: float,
    *,
    absolute: bool = True,
) -> np.ndarray:
    """Per-mode harmonic Helmholtz free energy in eV.

    Same expression phonopy uses (``mode_F``): ``0.5 h nu + kT ln(1-exp(-h nu/kT))``.
    Written out here only so the sensitivity band can reweight modes without
    re-running phonopy; the numbers are checked against the phonopy curve below.
    ``absolute=True`` reproduces ``pretend_real``. ``absolute=False`` requires
    strictly positive frequencies and is used for the archived zero-cutoff sum.
    """

    import phonopy.units as units

    frequencies = np.asarray(frequencies_THz, dtype=float)
    if not absolute and np.any(frequencies <= 0.0):
        raise ValueError("non-absolute harmonic free energy needs positive frequencies")
    energy = (np.abs(frequencies) if absolute else frequencies) * units.THzToEv
    zpe = 0.5 * energy
    if temperature_K <= 0:
        return zpe
    kt = units.Kb * temperature_K
    return zpe + kt * np.log(-np.expm1(-energy / kt))


def weighted_mode_counts(
    frequencies_THz: np.ndarray, qpoint_weights: np.ndarray
) -> dict[str, float]:
    """Return phonopy-style total and cutoff-integrated mode counts.

    The production thermal-properties path uses a zero-frequency cutoff and
    multiplies each irreducible q-point by its mesh multiplicity. This differs
    from the unweighted ``frequencies.size`` diagnostic count.
    """
    frequencies = np.asarray(frequencies_THz, dtype=float)
    weights = np.asarray(qpoint_weights, dtype=float)
    if frequencies.ndim != 2 or weights.ndim != 1:
        raise ValueError("frequencies must be (n_qpoints, n_bands), weights 1-D")
    if frequencies.shape[0] != weights.size:
        raise ValueError("q-point weights must match the frequency q-point axis")
    if not np.isfinite(frequencies).all() or not np.isfinite(weights).all():
        raise ValueError("frequencies and q-point weights must be finite")
    if np.any(weights < 0):
        raise ValueError("q-point weights must be non-negative")

    total = float(weights.sum() * frequencies.shape[1])
    integrated = float(
        (weights * (frequencies > 0.0).sum(axis=1)).sum()
    )
    return {
        "total": total,
        "integrated": integrated,
        "omitted_at_zero_cutoff": total - integrated,
    }


def anharmonic_band(
    mesh_frequencies: np.ndarray,
    mesh_weights: np.ndarray,
    n_atoms_cell: int,
    index: int,
) -> dict:
    """Compare two conditional mode-sum conventions.

    Neither endpoint is physics: the archived curve silently deletes those
    modes, and ``pretend_real`` puts them back at ``|omega|``.  A real
    anharmonic treatment requires a finite-temperature treatment of the
    unstable branch. The two rows here are diagnostic conventions:

    * ``drop`` -- the archived zero-frequency cutoff (all ``f <= 0`` omitted);
    * ``abs``  -- every mode at ``|omega|`` (phonopy's ``pretend_real``).
    """

    out = {}
    for label in ("drop", "abs"):
        per_t = []
        for t in TEMPERATURES:
            transformed = mesh_frequencies if label == "drop" else np.abs(mesh_frequencies)
            mask = transformed > 0.0  # phonopy also omits exact zero in abs mode
            frequencies = transformed[mask]
            weights = np.broadcast_to(mesh_weights[:, None], mesh_frequencies.shape)[mask]
            values = mode_free_energy_eV(frequencies, t, absolute=False)
            weighted = (values * weights).sum() / mesh_weights.sum()
            per_t.append(float(weighted / n_atoms_cell * 1000.0))
        out[label] = per_t
    return out


def mesh_soft_spectra(per_volume: list[dict]) -> list[dict]:
    """The spectrum at each volume's softest mesh q point.

    The stability verdict is made on supercell-commensurate q points, which are
    half-integer and therefore NOT on the 12x12x12 mesh. The mesh spectrum is
    reported only as local diagnostic context; it does not bound the
    finite-temperature renormalized frequency.
    """

    out = []
    for record in sorted(per_volume, key=lambda r: r["volume_rank"]):
        mesh = record["_mesh"]
        frequencies = mesh["frequencies"]
        # The mode minimum, and the q point it occurs at.
        flat = int(np.argmin(frequencies))
        q_index, band = np.unravel_index(flat, frequencies.shape)
        out.append(
            {
                "volume_rank": record["volume_rank"],
                "index": record["index"],
                "volume_angstrom3": record["volume_angstrom3"],
                "q_fractional": [float(x) for x in mesh["qpoints"][q_index]],
                "weight": float(mesh["weights"][q_index]),
                "min_frequency_THz": float(frequencies[q_index, band]),
                "n_imaginary_at_q": int((frequencies[q_index] < SOFT_TOL_THz).sum()),
                "frequencies_THz": [float(f) for f in np.sort(frequencies[q_index])],
            }
        )
    return out


def replacement_sweep(per_volume: list[dict], n_atoms_cell: int) -> dict:
    """What vol5 needs from the imaginary branch to keep the high-T minimum.

    ``pretend_real`` fixes one arbitrary choice (replace omega by |omega|).
    This sweep replaces every strictly negative mesh frequency by a single
    positive trial frequency and asks where the conditional grid minimum sits.
    The crossing is a property of this replacement model, not a bound on a
    physical anharmonic frequency.
    """

    mesh = {}
    for record in per_volume:
        mesh[record["index"]] = record["_mesh"]

    def vibrational(index: int, nu: float, temperature: float = 1000.0) -> float:
        frequencies = mesh[index]["frequencies"]
        weights = mesh[index]["weights"]
        replaced = np.where(frequencies < 0.0, nu, frequencies)
        positive = replaced > 0.0
        values = mode_free_energy_eV(replaced[positive], temperature, absolute=False)
        selected_weights = np.broadcast_to(weights[:, None], replaced.shape)[positive]
        per_primitive = (values * selected_weights).sum() / weights.sum()
        return float(per_primitive / n_atoms_cell * 1000.0)

    static_mev = {
        r["index"]: r["static_energy_eV"] / n_atoms_cell * 1000.0 for r in per_volume
    }
    rows = []
    for nu in (0.05, 0.2, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 12.0):
        values = {
            r["index"]: static_mev[r["index"]] + vibrational(r["index"], nu)
            for r in per_volume
        }
        best = min(values, key=values.get)
        rows.append(
            {
                "replacement_THz": nu,
                "free_energy_meV_per_atom": {
                    str(r["volume_rank"]): round(values[r["index"]] - values[best], 3)
                    for r in per_volume
                },
                "argmin_volume_angstrom3": next(
                    r["volume_angstrom3"] for r in per_volume if r["index"] == best
                ),
            }
        )

    # Crossing: the replacement frequency at which vol5 (rank 5) recovers the
    # minimum.  The competitor is whatever is lowest just below the crossing
    # (vol4, not vol3, once the soft modes are pushed up), so both crossings are
    # reported rather than assuming which volume vol5 has to beat.
    from scipy.optimize import brentq

    def gap(nu: float, opponent_rank: int) -> float:
        values = {
            r["index"]: static_mev[r["index"]] + vibrational(r["index"], nu)
            for r in per_volume
        }
        by_rank = {r["volume_rank"]: values[r["index"]] for r in per_volume}
        return by_rank[5] - by_rank[opponent_rank]

    def first_crossing(opponent_rank: int):
        grid = np.linspace(0.5, 20.0, 400)
        values = [gap(x, opponent_rank) for x in grid]
        for lo, hi, flo, fhi in zip(grid[:-1], grid[1:], values[:-1], values[1:]):
            if flo * fhi < 0:
                return float(brentq(lambda x: gap(x, opponent_rank), lo, hi))
        return None

    threshold = first_crossing(3)
    threshold_vs_competitor = first_crossing(4)

    real_frequencies = np.concatenate(
        [
            mesh[r["index"]]["frequencies"][mesh[r["index"]]["frequencies"] > 0.0]
            for r in per_volume
        ]
    )
    imaginary = np.concatenate(
        [
            np.abs(mesh[r["index"]]["frequencies"][mesh[r["index"]]["frequencies"] < SOFT_TOL_THz])
            for r in per_volume
        ]
    )
    return {
        "rows": rows,
        "threshold_vs_vol3_THz": threshold,
        "threshold_vs_vol4_THz": threshold_vs_competitor,
        "real_mode_frequency_THz": {
            "median": float(np.median(real_frequencies)),
            "p10": float(np.percentile(real_frequencies, 10)),
            "p90": float(np.percentile(real_frequencies, 90)),
            "mean": float(real_frequencies.mean()),
        },
        "imaginary_mode_magnitude_THz": {
            "n": int(imaginary.size),
            "mean": float(imaginary.mean()),
            "median": float(np.median(imaginary)),
            "max": float(imaginary.max()),
        },
    }


def run_endpoint() -> dict:
    jobs = load_entries(STORE)
    collect, thermal, analysis, stability = (
        jobs["collect"],
        jobs["thermal"],
        jobs["analysis"],
        jobs["stability"],
    )
    supercell_matrix = np.array(stability["supercell_matrix"], dtype=float)
    run_dir = STORE.parent

    records = [dict(r) for r in collect["volumes"]]
    pair_by_volume(records, index_poscars(run_dir))
    records.sort(key=lambda r: r["volume_angstrom3"])
    for rank, record in enumerate(records):
        record["volume_rank"] = rank

    archived_thermal = {int(v["index"]): v for v in thermal["volumes"]}
    archived_analysis = {
        round(float(v), 6): i for i, v in enumerate(analysis["volumes"])
    }
    stability_reports = {int(r["index"]): r for r in stability["reports"]}
    n_atoms_cell = int(analysis["n_atoms_cell"])

    per_volume = []
    for record in records:
        index = int(record["index"])
        cell = as_structure(record["cell"])
        phonon = phonopy_for(cell, supercell_matrix)

        # Two independent ordering assertions: the archived 16-atom supercell,
        # and the POSCAR VASP actually read.
        from pymatgen.core import Structure

        phonopy_supercell = Structure(
            np.array(phonon.supercell.cell),
            list(phonon.supercell.symbols),
            [np.array(p) for p in phonon.supercell.scaled_positions],
            coords_are_cartesian=False,
        )
        for label, structure in (
            ("archived supercell", as_structure(record["supercell"])),
            ("POSCAR", record["poscar_structure"]),
        ):
            if ordering_fingerprint(structure) != ordering_fingerprint(phonopy_supercell):
                raise SystemExit(
                    f"volume {record['volume_angstrom3']}: {label} ordering does "
                    "not match phonopy's supercell; attaching the force "
                    "constants here would mis-index every element"
                )

        fc = np.array(record["force_constants"], dtype=float)
        if fc.shape != (16, 16, 3, 3):
            raise SystemExit(f"force constants have shape {fc.shape}, expected (16,16,3,3)")
        phonon.force_constants = fc

        phonon.run_mesh(list(MESH), with_eigenvectors=False)
        mesh = phonon.get_mesh_dict()
        frequencies = np.array(mesh["frequencies"])
        weights = np.array(mesh["weights"], dtype=float)
        n_imag_raw = int((frequencies < SOFT_TOL_THz).sum())
        weighted_modes = weights.sum() * frequencies.shape[1]
        weighted_imag = float(
            (weights * (frequencies < SOFT_TOL_THz).sum(axis=1)).sum()
        )

        skip = thermal_properties(phonon, pretend_real=False)
        pretend = thermal_properties(phonon, pretend_real=True)
        # phonopy's production cutoff is zero: frequencies <= 0 are omitted,
        # with irreducible q-points multiplied by their mesh weights.  This is
        # distinct from the unweighted diagnostic sample count above and from
        # n_imaginary_weighted, which uses the project's -0.01 THz soft-mode
        # reporting tolerance.
        if int(weighted_modes) != skip["number_of_modes"]:
            raise SystemExit(
                f"volume {record['volume_angstrom3']}: mesh-weight total "
                "does not match phonopy ThermalProperties.number_of_modes"
            )
        weighted_counts = weighted_mode_counts(frequencies, weights)
        weighted_integrated_modes = int(weighted_counts["integrated"])
        if weighted_integrated_modes != skip["number_of_integrated_modes"]:
            raise SystemExit(
                f"volume {record['volume_angstrom3']}: q-weighted positive-mode "
                "count does not match phonopy ThermalProperties.number_of_integrated_modes"
            )

        # Sanity: the hand-written mode sum must match phonopy's thermal curve,
        # otherwise the sensitivity band below would be arithmetic on its own.
        band = anharmonic_band(frequencies, weights, n_atoms_cell, index)
        if abs(band["abs"][-1] - (pretend["free_energy_kJ_per_mol"][-1] / EV_PER_ATOM_TO_KJ_PER_MOL / n_atoms_cell * 1000.0)) > 1e-3:
            raise SystemExit(
                f"volume {record['volume_angstrom3']}: hand-written mode sum does "
                "not reproduce phonopy's pretend_real curve"
            )

        # Baseline gate: the archived curve is the production path.
        arch_kj = np.array(archived_thermal[index]["free_energy_kJ_per_mol"])
        dev_mev_per_atom = float(
            np.abs(np.array(skip["free_energy_kJ_per_mol"]) - arch_kj).max()
            / EV_PER_ATOM_TO_KJ_PER_MOL
            / n_atoms_cell
            * 1000.0
        )
        if dev_mev_per_atom > 1.0:
            raise SystemExit(
                f"volume {record['volume_angstrom3']}: baseline deviates from the "
                f"archived free energy by {dev_mev_per_atom:.3f} meV/atom (>1); "
                "the reproduction is wrong, not the archive"
            )
        arch_cell = np.array(
            analysis["free_energies_eV"][archived_analysis[round(float(record["volume_angstrom3"]), 6)]]
        )
        dev_cell = float(
            np.abs(np.array(skip["free_energy_kJ_per_mol"]) / EV_PER_ATOM_TO_KJ_PER_MOL - arch_cell).max()
            * 1000.0
        )

        report = stability_reports[index]
        soft_q = [
            {
                "q_fractional": q["q_fractional"],
                "min_frequency_THz": q["min_frequency_THz"],
                "n_imaginary": q["n_imaginary"],
            }
            for q in report["commensurate_qpoints"]
            if q["min_frequency_THz"] < -1e-3
        ]

        per_volume.append(
            {
                "index": index,
                "volume_rank": record["volume_rank"],
                "volume_angstrom3": float(record["volume_angstrom3"]),
                "static_energy_eV": float(record["static_energy_eV"]),
                "poscar": record["poscar"],
                "n_atoms_cell": n_atoms_cell,
                "n_atoms_supercell": 16,
                "n_modes_raw": int(frequencies.size),
                "n_imaginary_raw": n_imag_raw,
                "n_modes_weighted": weighted_modes,
                "n_imaginary_weighted": weighted_imag,
                "n_modes_integrated_weighted": weighted_integrated_modes,
                "n_modes_omitted_weighted": int(weighted_modes)
                - weighted_integrated_modes,
                "min_frequency_THz": float(frequencies.min()),
                "stability_status": report["status"],
                "stability_reason": report["reason"],
                "soft_qpoints": soft_q,
                "skip": skip,
                "pretend_real": pretend,
                "archived_free_energy_kJ_per_mol": arch_kj.tolist(),
                "baseline_max_abs_dev_meV_per_atom": dev_mev_per_atom,
                "baseline_max_abs_dev_meV_per_cell": dev_cell,
                "_mesh": {
                    "frequencies": frequencies,
                    "weights": weights,
                    "qpoints": np.array(mesh["qpoints"]),
                },
                "anharmonic_band_meV_per_atom": band,
                "free_energy_meV_per_atom": {
                    "skip": [
                        x / EV_PER_ATOM_TO_KJ_PER_MOL / n_atoms_cell * 1000.0
                        for x in skip["free_energy_kJ_per_mol"]
                    ],
                    "pretend_real": [
                        x / EV_PER_ATOM_TO_KJ_PER_MOL / n_atoms_cell * 1000.0
                        for x in pretend["free_energy_kJ_per_mol"]
                    ],
                },
            }
        )

    volumes = np.array([r["volume_angstrom3"] for r in per_volume], dtype=float)
    static = np.array([r["static_energy_eV"] for r in per_volume], dtype=float)

    def gibbs_table(key: str) -> dict:
        # Convert meV/atom to eV/cell exactly once inside the table helper.
        field = "anharmonic_band_meV_per_atom" if key in ("drop", "abs") else "free_energy_meV_per_atom"
        free = np.array([r[field][key] for r in per_volume], dtype=float)
        return gibbs_argmin_table(volumes, static, free, n_atoms_cell)

    ranked = {r["volume_rank"]: r for r in per_volume}
    vol3 = ranked[3]
    vol5 = ranked[5]

    def val(record: dict, key: str, temperature_index: int = -1) -> float:
        return record["free_energy_meV_per_atom"][key][temperature_index]

    comparison = {
        "temperature_K": TEMPERATURES[-1],
        "vol3_volume_angstrom3": vol3["volume_angstrom3"],
        "vol5_volume_angstrom3": vol5["volume_angstrom3"],
        "archived": {
            "vol3_meV_per_atom": val(vol3, "skip"),
            "vol5_meV_per_atom": val(vol5, "skip"),
            "delta_meV_per_atom": val(vol5, "skip") - val(vol3, "skip"),
        },
        "pretend_real": {
            "vol3_meV_per_atom": val(vol3, "pretend_real"),
            "vol5_meV_per_atom": val(vol5, "pretend_real"),
            "delta_meV_per_atom": val(vol5, "pretend_real") - val(vol3, "pretend_real"),
        },
        "linear_extrapolation_prior": LINEAR_EXTRAPOLATION,
        "anharmonic_band": {
            "vol3_meV_per_atom": [
                vol3["anharmonic_band_meV_per_atom"]["drop"][-1],
                vol3["anharmonic_band_meV_per_atom"]["abs"][-1],
            ],
            "vol5_meV_per_atom": [
                vol5["anharmonic_band_meV_per_atom"]["drop"][-1],
                vol5["anharmonic_band_meV_per_atom"]["abs"][-1],
            ],
            "delta_meV_per_atom": [
                vol5["anharmonic_band_meV_per_atom"]["drop"][-1] - vol3["anharmonic_band_meV_per_atom"]["drop"][-1],
                vol5["anharmonic_band_meV_per_atom"]["abs"][-1] - vol3["anharmonic_band_meV_per_atom"]["abs"][-1],
            ],
            "is_physical_bound": False,
            "note": "drop = archived zero-frequency cutoff; abs = pretend_real; neither bounds the true anharmonic free energy",
        },
        "shift_from_pretend_real": {
            "vol3_meV_per_atom": val(vol3, "pretend_real") - val(vol3, "skip"),
            "vol5_meV_per_atom": val(vol5, "pretend_real") - val(vol5, "skip"),
        },
    }

    # The archived Gibbs curve is the production arithmetic; if the table here
    # disagrees with it, the unit handling above is wrong rather than the archive.
    archived_gibbs = np.array(analysis.get("gibbs_eV_conditional") or analysis.get("gibbs_eV", []))
    own_gibbs = np.array(gibbs_table("skip")["gibbs_eV_per_cell"])
    if archived_gibbs.size == own_gibbs.size:
        if not np.allclose(archived_gibbs, own_gibbs, atol=1e-9):
            raise SystemExit(
                "recomputed G(T) does not match the archived gibbs_eV: "
                f"max dev {np.abs(archived_gibbs - own_gibbs).max():.3e} eV"
            )
    archived_argmin = analysis.get("equilibrium_volume_angstrom3")
    if archived_argmin is not None:
        if not np.allclose(
            archived_argmin, gibbs_table("skip")["argmin_volume_angstrom3"], atol=1e-6
        ):
            raise SystemExit(
                "recomputed argmin schedule does not match the archived "
                "equilibrium_volume_angstrom3"
            )

    sweep = replacement_sweep(per_volume, n_atoms_cell)
    spectra = mesh_soft_spectra(per_volume)
    for record in per_volume:
        record["_mesh"] = None
        record.pop("_mesh", None)
        record.pop("poscar_structure", None)

    return {
        "schema": "htvasp-p06-pretend-real/v1",
        "endpoint": ENDPOINT,
        "store": str(STORE.relative_to(REPO)),
        "mesh": list(MESH),
        "temperatures": list(TEMPERATURES),
        "supercell_matrix": supercell_matrix.astype(int).tolist(),
        "n_atoms_cell": n_atoms_cell,
        "backend": {
            "phonopy": __import__("phonopy").__version__,
            "pymatgen_used_for": "POSCAR and Structure parsing",
        },
        "volumes": per_volume,
        "gibbs": {
            "skip": gibbs_table("skip"),
            "pretend_real": gibbs_table("pretend_real"),
            "band_drop": gibbs_table("drop"),
            "band_abs": gibbs_table("abs"),
        },
        "comparison": comparison,
        "replacement_sweep": sweep,
        "mesh_soft_spectra": spectra,
        "pool": scan_pool(),
    }


def scan_pool() -> dict:
    """Which endpoints have archived force constants, i.e. can run this check."""

    rows = []
    for path in sorted((REPO / "data/endpoints").glob("*/*/runs/*/store.json")):
        parts = path.relative_to(REPO).parts
        name, flow = parts[2], parts[3]
        try:
            entries = json.loads(path.read_text())
        except Exception as exc:  # noqa: BLE001 - an unreadable store is a finding
            rows.append({"endpoint": name, "flow": flow, "error": str(exc)})
            continue
        n_volumes = 0
        applicability = None
        for entry in entries:
            out = entry.get("output")
            if not isinstance(out, dict):
                continue
            if out.get("schema_version") == "htvasp-dfpt-qha-analysis/v1":
                applicability = out.get("qha_applicability")
            volumes = out.get("volumes")
            if isinstance(volumes, list) and volumes and isinstance(volumes[0], dict):
                if "force_constants" in volumes[0]:
                    n_volumes = max(n_volumes, len(volumes))
        if n_volumes:
            rows.append(
                {
                    "endpoint": name,
                    "flow": flow,
                    "store": str(path.relative_to(REPO)),
                    "n_volume_records": n_volumes,
                    "qha_applicability": applicability,
                }
            )

    by_endpoint: dict[str, dict] = {}
    for row in rows:
        name = row["endpoint"]
        best = by_endpoint.get(name)
        if best is None or row.get("n_volume_records", 0) > best.get("n_volume_records", 0):
            by_endpoint[name] = row

    statuses: dict[str, int] = {}
    for row in by_endpoint.values():
        key = row.get("qha_applicability") or "no_analysis"
        statuses[key] = statuses.get(key, 0) + 1

    no_fc = [
        p.relative_to(REPO).parts[2]
        for p in sorted((REPO / "data/endpoints").glob("*/dfpt-qhaflow/runs/*/store.json"))
        if p.relative_to(REPO).parts[2] not in by_endpoint
    ]
    seven = [r for r in by_endpoint.values() if r.get("n_volume_records", 0) >= 7]
    return {
        "n_endpoints_with_force_constants": len(by_endpoint),
        "n_endpoints_with_7_volumes": len(seven),
        "n_endpoints_dfpt_flow_without_force_constants": len(set(no_fc)),
        "endpoints_dfpt_flow_without_force_constants": sorted(set(no_fc)),
        "qha_applicability_counts": dict(sorted(statuses.items())),
        "endpoints": dict(sorted(by_endpoint.items())),
    }


def fmt(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}"


def gibbs_argmin_table(
    volumes: np.ndarray,
    static_energies_eV: np.ndarray,
    free_energies_meV_per_atom: np.ndarray,
    n_atoms_cell: int,
) -> dict:
    """Build a conditional G(V,T) table from per-cell and per-atom terms."""
    volumes = np.asarray(volumes, dtype=float)
    static = np.asarray(static_energies_eV, dtype=float)
    free = np.asarray(free_energies_meV_per_atom, dtype=float) * n_atoms_cell
    if n_atoms_cell <= 0 or free.ndim != 2 or free.shape[0] != volumes.size or static.shape != volumes.shape:
        raise ValueError("volume, static, and free-energy dimensions do not match")
    total = static[:, None] + free / 1000.0
    argmin = total.argmin(axis=0)
    return {
        "argmin_volume_angstrom3": [float(volumes[i]) for i in argmin],
        "argmin_rank": [int(i) for i in argmin],
        "gibbs_eV_per_cell": [float(total[i, j]) for j, i in enumerate(argmin)],
        "delta_gibbs_meV_per_atom": [
            [
                float((total[i, j] - total[argmin[j], j]) * 1000.0 / n_atoms_cell)
                for i in range(len(volumes))
            ]
            for j in range(free.shape[1])
        ],
    }


def write_markdown(result: dict) -> str:
    cmp_ = result["comparison"]
    lines = []
    lines.append("# P0.6 BCC-Hf-Ti-2: F_vib with imaginary modes treated as real\n")
    lines.append(
        f"Source: `{result['store']}`, mesh {result['mesh']}, "
        f"{len(result['temperatures'])} temperatures 0-1000 K.\n"
    )
    lines.append("Diagnostic conventions only; these are not bounds on physical anharmonic free energy.\n")
    lines.append("## Per-volume mode budget\n")
    lines.append(
        "| rank | index | V (A^3) | soft samples (<−0.01 THz) / raw total | q-weight omitted / total (cutoff=0 THz) | q-weight integrated | soft samples weighted (<−0.01 THz) | min freq (THz) | status |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for record in result["volumes"]:
        lines.append(
            "| {rank} | {idx} | {vol} | {ni}/{nm} | {omitted}/{total} | {integrated} | {wi:.1f} | {mn} | {st} |".format(
                rank=record["volume_rank"],
                idx=record["index"],
                vol=fmt(record["volume_angstrom3"], 4),
                ni=record["n_imaginary_raw"],
                nm=record["n_modes_raw"],
                omitted=record["n_modes_omitted_weighted"],
                total=int(record["n_modes_weighted"]),
                integrated=record["n_modes_integrated_weighted"],
                wi=record["n_imaginary_weighted"],
                mn=fmt(record["min_frequency_THz"], 3),
                st=record["stability_status"],
            )
        )
    lines.append("")
    lines.append("## The three estimates of F_vib(1000 K)\n")
    lines.append("| scheme | vol3 (39.4064) | vol5 (43.0604) | dF(5-3) |")
    lines.append("|---|---|---|---|")
    a, p = cmp_["archived"], cmp_["pretend_real"]
    e = cmp_["linear_extrapolation_prior"]
    lines.append(
        f"| archived (`pretend_real=False`, imaginary modes skipped) | {fmt(a['vol3_meV_per_atom'])} | "
        f"{fmt(a['vol5_meV_per_atom'])} | {fmt(a['delta_meV_per_atom'])} |"
    )
    lines.append(
        f"| **`pretend_real=True`** (\\|omega\\| as real) | {fmt(p['vol3_meV_per_atom'])} | "
        f"{fmt(p['vol5_meV_per_atom'])} | {fmt(p['delta_meV_per_atom'])} |"
    )
    lines.append(
        f"| prior linear extrapolation (mean mode x missing count) | {fmt(e['vol3_meV_per_atom'])} | "
        f"{fmt(e['vol5_meV_per_atom'])} | {fmt(e['delta_meV_per_atom'])} |"
    )
    lines.append("")
    lines.append("All values in meV/atom, 2-atom cell.\n")
    lines.append("## Gibbs energy and argmin volume\n")
    temps = result["temperatures"]
    skip = result["gibbs"]["skip"]
    pr = result["gibbs"]["pretend_real"]
    lines.append("| T (K) | argmin skip | argmin \\|w\\| | dG(vol3) skip | dG(vol3) \\|w\\| | dG(vol5) skip | dG(vol5) \\|w\\| |")
    lines.append("|---|---|---|---|---|---|---|")
    for j, t in enumerate(temps):
        lines.append(
            "| {t:.0f} | {a0} | {a1} | {b0} | {b1} | {c0} | {c1} |".format(
                t=t,
                a0=fmt(skip["argmin_volume_angstrom3"][j], 4),
                a1=fmt(pr["argmin_volume_angstrom3"][j], 4),
                b0=fmt(skip["delta_gibbs_meV_per_atom"][j][3]),
                b1=fmt(pr["delta_gibbs_meV_per_atom"][j][3]),
                c0=fmt(skip["delta_gibbs_meV_per_atom"][j][5]),
                c1=fmt(pr["delta_gibbs_meV_per_atom"][j][5]),
            )
        )
    lines.append("")
    lines.append("dG columns are meV/atom above the argmin at that temperature.\n")
    sweep = result["replacement_sweep"]
    lines.append("## What would vol5 need? (replacement-frequency sweep)\n")
    lines.append(
        "Every strictly negative frequency replaced by one trial frequency, "
        "then G(1000 K) recomputed. Values are meV/atom above the argmin.\n"
    )
    lines.append("| replacement (THz) | vol3 (39.41) | vol4 (40.60) | vol5 (43.06) | argmin |")
    lines.append("|---|---|---|---|---|")
    for row in sweep["rows"]:
        f = row["free_energy_meV_per_atom"]
        lines.append(
            f"| {row['replacement_THz']} | {f['3']} | {f['4']} | {f['5']} | "
            f"{fmt(row['argmin_volume_angstrom3'], 4)} |"
        )
    lines.append("")
    lines.append(
        f"- vol5 beats vol3 only above **{fmt(sweep['threshold_vs_vol3_THz'])} THz** "
        f"and beats vol4 (the actual |omega| winner) only above "
        f"**{fmt(sweep['threshold_vs_vol4_THz'])} THz** "
        f"(real modes: median {fmt(sweep['real_mode_frequency_THz']['median'])} THz, "
        f"p90 {fmt(sweep['real_mode_frequency_THz']['p90'])} THz).\n"
        f"- imaginary modes have |omega| mean "
        f"{fmt(sweep['imaginary_mode_magnitude_THz']['mean'])} THz, "
        f"max {fmt(sweep['imaginary_mode_magnitude_THz']['max'])} THz.\n"
    )
    lines.append("## Spectrum at each volume's softest mesh q point\n")
    lines.append(
        "The stability verdict uses half-integer commensurate q points, which "
        "are not on the 12x12x12 mesh; this is the locally softest point the "
        "mesh does sample. The neighbouring branches provide context, not bounds "
        "on renormalized soft-mode frequencies.\n"
    )
    lines.append("| V (A^3) | q | min (THz) | full spectrum at q (THz) |")
    lines.append("|---|---|---|---|")
    for entry in result["mesh_soft_spectra"]:
        lines.append(
            f"| {fmt(entry['volume_angstrom3'], 4)} | {entry['q_fractional']} | "
            f"{fmt(entry['min_frequency_THz'])} | "
            f"{', '.join(fmt(f) for f in entry['frequencies_THz'])} |"
        )
    lines.append("")
    pool = result["pool"]
    lines.append("## Pool feasibility\n")
    lines.append(
        f"- endpoints with archived force constants: **{pool['n_endpoints_with_force_constants']}**\n"
        f"- of which a 7-volume run exists: **{pool['n_endpoints_with_7_volumes']}**\n"
        f"- DFPT flows without force constants: {pool['n_endpoints_dfpt_flow_without_force_constants']} "
        f"({', '.join(pool['endpoints_dfpt_flow_without_force_constants']) or 'none'})\n"
    )
    for key, count in pool["qha_applicability_counts"].items():
        lines.append(f"- `{key}`: {count}")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=OUTDIR)
    args = parser.parse_args()

    result = run_endpoint()
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "p06_hf_ti_pretend_real.json").write_text(
        json.dumps(result, indent=1) + "\n"
    )
    (args.outdir / "p06_hf_ti_pretend_real.md").write_text(write_markdown(result))

    cmp_ = result["comparison"]
    print("baseline max dev (meV/atom):", max(r["baseline_max_abs_dev_meV_per_atom"] for r in result["volumes"]))
    print("archived     vol3/vol5/dF:", *(fmt(cmp_["archived"][k]) for k in ("vol3_meV_per_atom", "vol5_meV_per_atom", "delta_meV_per_atom")))
    print("pretend_real vol3/vol5/dF:", *(fmt(cmp_["pretend_real"][k]) for k in ("vol3_meV_per_atom", "vol5_meV_per_atom", "delta_meV_per_atom")))
    print("argmin skip         :", result["gibbs"]["skip"]["argmin_volume_angstrom3"])
    print("argmin pretend_real :", result["gibbs"]["pretend_real"]["argmin_volume_angstrom3"])
    print("threshold vol5>vol3 (THz):", round(result["replacement_sweep"]["threshold_vs_vol3_THz"], 3))
    print("threshold vol5>vol4 (THz):", round(result["replacement_sweep"]["threshold_vs_vol4_THz"], 3))
    print("pool endpoints with FC:", result["pool"]["n_endpoints_with_force_constants"])


if __name__ == "__main__":
    main()
