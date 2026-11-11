#!/usr/bin/env python
"""Layer 3 of the SQS ISIF validation matrix: 32-site finite-size spot-check.

NOTE (main_sqs-v4): the flow these scripts drove was ``Relax -> Static``; the
worker now runs ``Relax -> Relax``.  The ``static_incar`` / ``static_kpoints``
arguments they pass are accepted but ignored (with a warning), because their
archived results are published evidence and rewriting the drivers would rewrite
that provenance for nothing.  A re-run does NOT reproduce the archived numbers:
it relaxes twice instead of running one static point.  Treat the output under
``data/sqs_mixing/`` as the record.

This is **Layer 3 of the 3-layer validation matrix**, not a production run and
not a production recipe.  It re-does the ISIF=3 vs ISIF=8 comparison of the
16-site controlled rerun (``BCC-Al-Nb-v3-controlled``) and the Layer-1
decomposition (``BCC-Al-Nb-v4-isif-matrix``) on a **32-site** SQS supercell at
x=0.50, two realizations, to test whether the 43-55 meV/atom *shape term*

    dS = Hmix(ISIF=3) - Hmix(ISIF=8)

is a finite-size artifact (if it shrinks with cell size) or real physics (if it
does not).

What is held fixed (so cell size is the only variable)
------------------------------------------------------
* Same ``GLOBAL_INCAR`` / ``RELAX_BASE`` as ``scripts/sqs_controlled_rerun.py``
  (ENCUT=520, PREC=Accurate, ISMEAR=1/SIGMA=0.2, ALGO=Normal, NELM=200,
  NELMIN=6, NELMDL=-6, ISPIN=2, ISYM=2, LREAL=False, LASPH=True, LMAXMIX=4,
  LORBIT=10, EDIFF=1e-6, MAGMOM={Al:0,Nb:0}; IBRION=2, NSW=200, POTIM=0.2,
  EDIFFG=-0.05).
* Same Vegard start volume ``vpa(x)=x*16.1160+(1-x)*18.2581`` Ang^3/atom.
* Same two ISIF protocols (3 and 8) started from the *same* structure.
* Same **absolute reciprocal-space sampling** as the 16-site runs.  The 16-site
  2x2x2 supercell used a 4x4x4 mesh, i.e. the folding image of an 8x8x8 mesh on
  the 2-atom conventional cell.  A 4x2x2 supercell (32 sites) is a 16x
  conventional cell, so the folding-equivalent mesh is

      n_i = n_conv / s_i = (8/4, 8/2, 8/2) = (2, 4, 4)

  Equivalently, holding the absolute k-spacing ``2*pi/(L_i n_i)`` equal to the
  16-site one (``2*pi/(2 a0 * 4)``) gives ``L_i n_i = 8 a0 = const`` ->
  (2, 4, 4).  This is **not** a blind copy of the 16-site 4x4x4: that mesh on a
  4x2x2 cell would sample the 4x axis 2x too densely (64 vs 32 k-points).

Supercell choice
----------------
BCC supercells with 2*n^3 atoms can be cubic; 32 is not of that form
(n=2 -> 16, n=3 -> 54), so no cubic 32-site cell exists.  ``4x2x2`` (identical
to ``2x2x4`` up to axis relabelling) is the minimal rectangular bcc supercell
with 32 sites.  Its three lattice vectors are ``(4 a0, 2 a0, 2 a0)``, so the
raw supercell axis ratio is 2.0 by construction and is NOT a shape-brokenness
metric.  Geometry is therefore reported both raw and as "cubic-equivalent
parameters" ``(Lx/4, Ly/2, Lz/2)``: these are equal to ``a0`` for an undistorted
cubic lattice, so

    cubic_equivalent_axis_ratio == 1.0  <=>  the underlying lattice is cubic

ISIF=8 scales the cell isotropically and must keep this ratio at 1.0000;
ISIF=3 may break it, exactly as on the 16-site cell (1.249 / 1.285).

Endpoints are NOT recomputed: ep-Al / ep-Nb are reused from
``BCC-Al-Nb-v3-controlled`` (same recipe, and the endpoints are cubic under
ISIF=3, so ISIF=3 == ISIF=8 there; see Layer-2 audit in the doc).

This driver never submits VASP itself.  ``--build`` writes the task manifest,
``--submit --dry-run`` prints the submission objects, and a real submission
needs ``--submit --confirm`` after the user has reviewed the plan.

Usage
-----
    python scripts/sqs_isif_matrix32.py --build
    python scripts/sqs_isif_matrix32.py --submit --dry-run
    python scripts/sqs_isif_matrix32.py --submit --confirm
    python scripts/sqs_isif_matrix32.py --run-task <id>
    python scripts/sqs_isif_matrix32.py --status
    python scripts/sqs_isif_matrix32.py --collect
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp.inputs import Kpoints

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from htvasp.model.sqs import SqsCompositionPoint  # noqa: E402
from htvasp.model.templates import structure_checksum  # noqa: E402
from htvasp.sqs.generator import SqsgeneratorAdapter  # noqa: E402
from htvasp.slurm import SlurmJobManager  # noqa: E402

SCHEMA = "sqs-isif-matrix32/v1"
RECIPE_VERSION = "sqs-32site-v1"
SYSTEM = ("Al", "Nb")
SYSTEM_NAME = "BCC-Al-Nb"
ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v5-32site"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
STRUCTURES = ROOT / "structures"

# Read-only sources: 16-site baselines (Layer 1 / controlled rerun) and the
# endpoint references.  Never written by this driver.
V3_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v3-controlled"
V4_ROOT = PROJECT_ROOT / "data" / "sqs_mixing" / "BCC-Al-Nb-v4-isif-matrix"

# BCC volumes per atom (same pool values as v3/v4; recorded for provenance).
BCC_VPA = {"Al": 16.1160, "Nb": 18.2581}

X_A = 0.50
REALIZATIONS = (0, 1)
ISIF_VARIANTS = (3, 8)
SUPERCELL = (4, 2, 2)          # 4x2x2 of the 2-atom bcc conventional cell
N_SITES = 32                    # 2 * prod(SUPERCELL)
#: NOTE: this mesh is the *exploratory* density (reciprocal_density ~32),
#: kept deliberately so these runs stay comparable with v3-v6.  It is NOT
#: the production mesh: as of 2026-11-07 production uses
#: ``main_sqs.SQS_RELAX_RECIPROCAL_DENSITY = 200`` (atomate2's metal
#: default).  The convergence run showed this density is not converged
#: (see docs/SQS-收敛性测试-20261107.md).
MESH = (2, 4, 4)               # folding-equivalent to 4x4x4@16-site / 8x8x8@2-atom
CONVENTIONAL_MESH = (8, 8, 8)  # the 2-atom conventional-cell mesh it matches
ITERATIONS = 10000
SEED = 0

# Expected 16-site values, used only for sanity flags in --collect.
EXPECTED_16SITE = {
    "h_mix_isif3_meV_per_atom_range": (-274.0, -264.0),
    "h_mix_isif8_meV_per_atom_range": (-221.0, -219.0),
    "shape_term_meV_per_atom": {-1: -54.7, 0: -43.2},  # realization -> dS
}

# Measured cost anchors from the 16-site v4 ISIF matrix (never recomputed here;
# recorded so the extrapolation is auditable rather than invented).
COST_ANCHOR_16SITE: dict[str, Any] = {
    "source": "data/sqs_mixing/BCC-Al-Nb-v4-isif-matrix/runs/pt-x0.50-r{0,1}-isif{3,8}",
    "cores": 32,
    "nkpts": 32,
    "nbands": 96,
    "nplwv": 110592,
    "cpu_seconds_per_scf_iteration": {
        "pt-x0.50-r0-isif8": 13.98,
        "pt-x0.50-r0-isif3": 14.16,
        "pt-x0.50-r1-isif8": 13.95,
        "pt-x0.50-r1-isif3": 14.34,
    },
    "scf_iterations_per_ionic_step": {
        "pt-x0.50-r0-isif8": 10.7,
        "pt-x0.50-r0-isif3": 11.4,
        "pt-x0.50-r1-isif8": 10.8,
        "pt-x0.50-r1-isif3": 12.0,
    },
    "ionic_steps": {
        "pt-x0.50-r0-isif8": 33,
        "pt-x0.50-r0-isif3": 23,
        "pt-x0.50-r1-isif8": 17,
        "pt-x0.50-r1-isif3": 30,
    },
    "static_scf_iterations": {
        "pt-x0.50-r0-isif8": 20,
        "pt-x0.50-r0-isif3": 19,
        "pt-x0.50-r1-isif8": 20,
        "pt-x0.50-r1-isif3": 19,
    },
}

GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": 520,
    "PREC": "Accurate",
    "ISMEAR": 1,
    "SIGMA": 0.2,
    "ALGO": "Normal",
    "NELM": 200,
    "NELMIN": 6,
    "NELMDL": -6,
    "ISPIN": 2,
    "ISYM": 2,
    "LREAL": False,
    "LASPH": True,
    "LMAXMIX": 4,
    "LORBIT": 10,
    "LWAVE": False,
    "LCHARG": False,
    "EDIFF": 1e-6,
    "MAGMOM": {"Al": 0.0, "Nb": 0.0},
}
RELAX_BASE: dict[str, Any] = {"IBRION": 2, "NSW": 200, "POTIM": 0.2, "EDIFFG": -0.05}
STATIC_INCAR: dict[str, Any] = {}

KPOINTS = Kpoints(
    comment=f"32-site ISIF matrix {MESH[0]}x{MESH[1]}x{MESH[2]} MP "
            f"(equiv {CONVENTIONAL_MESH[0]}x{CONVENTIONAL_MESH[1]}x{CONVENTIONAL_MESH[2]} conventional)",
    style=Kpoints.supported_modes.Monkhorst,
    kpts=(MESH,),
    kpts_shift=(0.0, 0.0, 0.0),
)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _vegard_vpa(x_a: float) -> float:
    return x_a * BCC_VPA["Al"] + (1.0 - x_a) * BCC_VPA["Nb"]


def _conventional_a0(vpa: float) -> float:
    """Lattice parameter of the 2-atom bcc conventional cell for a given vpa."""

    return (2.0 * vpa) ** (1.0 / 3.0)


def _base_coords() -> list[list[float]]:
    """32 bcc sites in supercell fractional coordinates, shape 4x2x2.

    Corner sublattice at ``(i/nx, j/ny, k/nz)`` and body-centre sublattice at
    ``((i+.5)/nx, (j+.5)/ny, (k+.5)/nz)``.  This is the same construction as the
    16-site ``2x2x2`` cell in ``scripts/sqs_controlled_rerun.py``, generalised
    to any ``SUPERCELL``.
    """

    nx, ny, nz = SUPERCELL
    coords: list[list[float]] = []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for offset in ((0.0, 0.0, 0.0), (0.5, 0.5, 0.5)):
                    coords.append([
                        (i + offset[0]) / nx,
                        (j + offset[1]) / ny,
                        (k + offset[2]) / nz,
                    ])
    return coords


BASE_COORDS = _base_coords()
assert len(BASE_COORDS) == N_SITES


def _supercell(vpa: float) -> Structure:
    a0 = _conventional_a0(vpa)
    lattice = Lattice([[SUPERCELL[0] * a0, 0.0, 0.0],
                       [0.0, SUPERCELL[1] * a0, 0.0],
                       [0.0, 0.0, SUPERCELL[2] * a0]])
    structure = Structure(lattice, ["Al"] * N_SITES, BASE_COORDS)
    assert abs(structure.volume / N_SITES - vpa) < 1e-8
    return structure


def _mp_axis(L: float, n: int) -> np.ndarray:
    """VASP shift-0 Monkhorst-Pack values on a cell of length ``L`` (a0 units).

    VASP's even-n shift ``0 0 0`` grid is the half-shifted MP grid
    ``(2j+1)/(2n)``; the result is in Cartesian units of ``2*pi/a0``.
    """

    frac = (2 * np.arange(n) + 1) / (2.0 * n)
    frac = np.where(frac > 0.5, frac - 1.0, frac)
    return frac / L


def _folding_check() -> dict[str, Any]:
    """Prove the 32-site (2,4,4) mesh folds onto the 16-site 4x4x4 mesh."""

    k16 = {
        (round(x, 9), round(y, 9), round(z, 9))
        for x in _mp_axis(2.0, 4)
        for y in _mp_axis(2.0, 4)
        for z in _mp_axis(2.0, 4)
    }
    k32 = {
        (round(x, 9), round(y, 9), round(z, 9))
        for x in _mp_axis(SUPERCELL[0], MESH[0])
        for y in _mp_axis(SUPERCELL[1], MESH[1])
        for z in _mp_axis(SUPERCELL[2], MESH[2])
    }
    gx = 1.0 / SUPERCELL[0]  # reciprocal vector of the long 32-site axis, in 2*pi/a0
    folded = {(round(x - round(x / gx) * gx, 9), y, z) for x, y, z in k16}
    return {
        "n_kpoints_16site": len(k16),
        "n_kpoints_32site": len(k32),
        "n_after_folding": len(folded),
        "identical_point_sets": folded == k32,
    }


def _kpoint_derivation() -> dict[str, Any]:
    """Document how (2,4,4) was derived (do not copy the 16-site 4x4x4 blindly)."""

    a0 = _conventional_a0(_vegard_vpa(X_A))
    return {
        "rule": "n_i = n_conventional_i / supercell_factor_i (folding-equivalent mesh)",
        "conventional_mesh": list(CONVENTIONAL_MESH),
        "supercell_factor": list(SUPERCELL),
        "mesh": list(MESH),
        "equivalent_statement": "L_i * n_i = 8 * a0 = const (same absolute k-spacing)",
        "a0_conventional_ang": a0,
        "absolute_spacing_per_axis": "2*pi/(L_i*n_i) = 2*pi/(8*a0) on 16-site and 32-site",
        "rejected": {
            "4x4x4": "copied from the 16-site cell; samples the 4a0 axis 2x too densely "
                     "(64 vs 32 k-points) and is not folding-equivalent",
            "8x4x4": "holds n_i proportional to L_i (fixed k-spacing per unit reciprocal "
                     "length); 4x denser along the long axis, 128 k-points, unnecessary",
        },
        "shift": [0.0, 0.0, 0.0],
        "expected_nkpts": "computed at --build time by spglib, VASP shift convention",
        "fold_check": _folding_check(),
        "note": "4x2x2 is not a cubic supercell; MESH is anisotropic for that reason",
        "vasp_shift_convention": (
            "KPOINTS shift 0 0 0 on an even mesh = half-shifted MP grid; VASP IBZKPT "
            "on the 16-site 4x4x4 starts at 0.125, confirming this convention"
        ),
    }


def _recipe() -> dict[str, Any]:
    point = SqsCompositionPoint.from_fraction(X_A, N_SITES)
    return {
        "recipe_version": RECIPE_VERSION,
        "layer": 3,
        "global_incar": GLOBAL_INCAR,
        "relax_incar": RELAX_BASE,
        "static_incar": STATIC_INCAR,
        "isif_variants": list(ISIF_VARIANTS),
        "isif_semantics": {
            3: {"relax": ["ions", "full lattice"], "lattice_constraint": "none",
                "role": "shape-free control"},
            8: {"relax": ["ions", "uniform volume"], "lattice_constraint": "shape locked",
                "role": "frozen main protocol (Ghosh 2008 Step II equivalent)"},
        },
        "composition": {
            "x_A": X_A,
            "site_counts": {SYSTEM[0]: point.element_a_count, SYSTEM[1]: point.element_b_count},
        },
        "realizations": list(REALIZATIONS),
        "supercell": list(SUPERCELL),
        "n_sites": N_SITES,
        "supercell_rationale": (
            "32 sites cannot form a cubic bcc supercell (2*n^3: 16, 54, ...); "
            "4x2x2 is the minimal rectangular bcc supercell with 32 sites and is a "
            "16x conventional cell. 2x2x4 is equivalent by axis relabelling."
        ),
        "kpoints": {
            "style": "Monkhorst-Pack",
            "grid": list(MESH),
            "shift": [0.0, 0.0, 0.0],
            "derivation": _kpoint_derivation(),
        },
        "iterations": ITERATIONS,
        "seed": SEED,
        "seed_applied": False,
        "seed_note": "sqsgenerator 0.5.6 rejects a seed key; realizations are independent calls",
        "bcc_volume_per_atom": BCC_VPA,
        "endpoint_reuse": {
            "source": "data/sqs_mixing/BCC-Al-Nb-v3-controlled",
            "note": "ep-Al/ep-Nb NOT recomputed; layer-2 audit: endpoints stay cubic under "
                    "ISIF=3, so ISIF=3 == ISIF=8 for the references",
        },
        "cost_estimate": _cost_estimate(),
        "layer3_decision_rule": {
            "quantity": "dS = Hmix(ISIF=3) - Hmix(ISIF=8), per realization",
            "artifact_if": "|dS_32| shrinks substantially vs |dS_16| (both realizations)",
            "real_physics_if": "|dS_32| comparable to |dS_16| (both realizations)",
            "caveat": "one cell-size step (16 -> 32 sites, 2x volume) and two realizations; "
                      "a 3rd size (54 sites) would be needed to fit a scaling law",
            "expected_16site": EXPECTED_16SITE,
        },
    }


def _write_structure(task_id: str, structure: Structure) -> str:
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    path = STRUCTURES / f"{task_id}.vasp"
    structure.to(filename=path, fmt="poscar")
    return str(path.relative_to(ROOT))


def _irreducible_kpoints(structure: Structure) -> dict[str, Any]:
    """Expected NKPTS for MESH, in VASP's shift convention.

    VASP's ``KPOINTS`` shift ``0 0 0`` on an even mesh means the **half-shifted**
    Monkhorst-Pack grid (verified against the v4 IBZKPT: first point 0.125 on a
    4x4x4 mesh).  spglib's equivalent flag is ``is_shift=[1, 1, 1]``; passing
    ``0`` there computes a different (Gamma-including) grid and would misreport
    NKPTS, so both are recorded to make the convention explicit.
    """

    try:
        import spglib

        cell = (
            np.asarray(structure.lattice.matrix),
            np.asarray(structure.frac_coords),
            [int(site.specie.Z) for site in structure],
        )
        out: dict[str, Any] = {"mesh": list(MESH), "vasp_shift": [0, 0, 0],
                               "total_kpoints": int(np.prod(MESH))}
        # Time-reversal reduction only.  VASP's KPOINTS shift 0 0 0 on an even
        # mesh is the half-shifted MP grid; time reversal maps (k1,k2,k3) ->
        # (-k1,-k2,-k3), so 32 points reduce to 16.  Crystal symmetry is NOT
        # applied here: an SQS decoration is P1, so VASP's ISYM=2 will see the
        # same 16 points (plus possibly a few symmetry-equivalent merges).
        out["nkpts_time_reversal_only"] = out["total_kpoints"] // 2
        try:
            mapping, _ = spglib.get_ir_reciprocal_mesh(MESH, cell, is_shift=[1, 1, 1])
            out["nkpts_spglib_vasp_half_shifted"] = int(len(set(np.asarray(mapping).tolist())))
        except Exception:
            out["nkpts_spglib_vasp_half_shifted"] = None
        out["expected_nkpts"] = out["nkpts_time_reversal_only"]
        out["note"] = (
            "expected NKPTS = total/2 by time reversal; VASP ISYM=2 cannot reduce "
            "further for a P1 SQS decoration except by accidental degeneracy"
        )
        return out
    except Exception:  # pragma: no cover - diagnostic only
        return {"mesh": list(MESH), "expected_nkpts": None}


def _equivalent(a: Structure, b: Structure) -> bool:
    """StructureMatcher check so two realizations are not permutations of one SQS."""

    from pymatgen.analysis.structure_matcher import StructureMatcher

    matcher = StructureMatcher(ltol=0.2, stol=0.2, angle_tol=5)
    return bool(matcher.fit(a, b))


def _generate_realizations(x_a: float, count: int) -> list[tuple[Structure, dict[str, Any]]]:
    adapter = SqsgeneratorAdapter()
    template = _supercell(_vegard_vpa(x_a))
    point = SqsCompositionPoint.from_fraction(x_a, N_SITES)
    seen: set[str] = set()
    out: list[tuple[Structure, dict[str, Any]]] = []
    attempts = 0
    while len(out) < count:
        attempts += 1
        if attempts > 20 * count:
            raise RuntimeError(f"Could not obtain {count} distinct realizations for x={x_a}")
        generated = adapter.generate(
            template,
            point,
            element_a=SYSTEM[0],
            element_b=SYSTEM[1],
            iterations=ITERATIONS,
            seed=SEED,
            engine_config={},
        )
        checksum = structure_checksum(generated.structure)
        if checksum in seen:
            continue
        # Cheap check on top of the checksum: reject a permuted copy of an
        # already accepted realization (32-site x=0.50 should differ clearly,
        # but this is the guard the layer-3 design asks for).
        if any(_equivalent(generated.structure, other) for other, _ in out):
            continue
        seen.add(checksum)
        out.append((generated.structure, dict(generated.provenance)))
    return out


def _cost_estimate() -> dict[str, Any]:
    """Extrapolate the 32-site cost from the measured 16-site per-iteration cost.

    Model (plane-wave SCF, diagonalisation-dominated):

        t_iter ~ N_k * N_bands^2 * N_PW

    with the 32-site values ``N_k = 16`` (half of the 16-site 32, by the folding
    equivalence), ``N_bands ~ 192`` (256 valence electrons vs 128: VASP's
    NELECT/2 + NIONS/2 rounded up grows 96 -> ~192) and ``N_PW`` doubling with
    the cell volume at fixed ENCUT=520.  That gives ``0.5 * 4 * 2 = 4x`` the
    measured ~14 s per SCF iteration.

    Ionic-step and per-step SCF counts are NOT predicted: the measured 16-site
    counts per realization/protocol are carried over unchanged and the range
    across those four measured tasks is reported as the uncertainty band.
    """

    n_k_ratio = 16.0 / 32.0
    # NBANDS is chosen by VASP and not fixed in the INCAR.  Measured anchors:
    # 128 e- / 16 sites -> 96 bands (v4); 96 e- / 32 sites -> 96 bands and
    # 336 e- / 32 sites -> 256 bands (FCC-Al-Al-4 / FCC-Al-Nb-4 DFPT).  For
    # 256 e- / 32 sites the band count is therefore estimate 160-192.
    n_bands_low, n_bands_high = 160.0, 192.0
    n_pw_ratio = 2.0
    scale_low = n_k_ratio * (n_bands_low / 96.0) ** 2 * n_pw_ratio
    scale_high = n_k_ratio * (n_bands_high / 96.0) ** 2 * n_pw_ratio

    per_task: list[dict[str, Any]] = []
    anchor = COST_ANCHOR_16SITE
    for task_id, t_iter in anchor["cpu_seconds_per_scf_iteration"].items():
        ionic = anchor["ionic_steps"][task_id]
        per_ionic = anchor["scf_iterations_per_ionic_step"][task_id]
        static_scf = anchor["static_scf_iterations"][task_id]
        t_low = t_iter * scale_low
        t_high = t_iter * scale_high
        relax_low = (ionic * per_ionic + static_scf) * t_low
        relax_high = (ionic * per_ionic + static_scf) * t_high
        per_task.append({
            "counterpart_16site_task": task_id,
            "assumed_ionic_steps": ionic,
            "assumed_scf_per_ionic_step": per_ionic,
            "assumed_static_scf_iterations": static_scf,
            "estimated_cpu_seconds_per_scf_iteration_32site": [t_low, t_high],
            "estimated_total_cpu_seconds": [relax_low, relax_high],
            "estimated_total_hours": [relax_low / 3600.0, relax_high / 3600.0],
        })
    total_low = sum(item["estimated_total_cpu_seconds"][0] for item in per_task)
    total_high = sum(item["estimated_total_cpu_seconds"][1] for item in per_task)
    return {
        "anchor": anchor,
        "scaling": {
            "formula": "t_iter_32 = t_iter_16 * (Nk_32/Nk_16) * (Nbands_32/Nbands_16)^2 * (NPW_32/NPW_16)",
            "nkpts_ratio": n_k_ratio,
            "nbands_assumed_band": [n_bands_low, n_bands_high],
            "npw_ratio": n_pw_ratio,
            "scale_band": [scale_low, scale_high],
            "assumptions": [
                "NKPTS 32-site = 16 (folding-equivalent mesh, P1 + time reversal)",
                "NBANDS 32-site = 160-192 for 256 valence electrons (estimate; VASP chooses it)",
                "NPLWV doubles with cell volume at fixed ENCUT=520",
                "static stage cost = static_scf_iterations * t_iter",
                "same 32 cores; VASP 'Total CPU time used' ~ wall clock on this cluster",
            ],
        },
        "per_task": per_task,
        "total_estimated_cpu_hours": [total_low / 3600.0, total_high / 3600.0],
        "uncertainty": (
            "ionic-step counts are carried over from the 16-site runs and could differ by "
            "~2x on a larger cell; treat the total as a factor-2 band, not a prediction"
        ),
        "scheduling_note": (
            "429e has 48 cores; a 32-core task cannot share the node with a second one, "
            "so the four tasks run serially"
        ),
    }


def _kpoint_provenance(provenance: dict[str, Any]) -> Any:
    info = provenance.get("irreducible_kpoints") or {}
    return info.get("expected_nkpts")


def _load_tasks_v3() -> list[dict[str, Any]]:
    path = V3_ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"Missing v3 tasks.json: {path}")
    return json.loads(path.read_text())["tasks"]


def _load_v3_result(task_id: str) -> dict[str, Any]:
    path = V3_ROOT / "results" / f"{task_id}.json"
    if not path.is_file():
        raise SystemExit(f"Missing v3 result: {path}")
    return json.loads(path.read_text())


def _load_v3_comparison() -> dict[str, Any]:
    path = V3_ROOT / "comparison.json"
    if not path.is_file():
        raise SystemExit(f"Missing v3 comparison.json: {path}")
    return json.loads(path.read_text())


def _endpoint_references() -> list[dict[str, Any]]:
    ref_e = _load_v3_comparison()["references_eV_per_atom"]
    endpoints: list[dict[str, Any]] = []
    for element in SYSTEM:
        v3_task = next(t for t in _load_tasks_v3() if t["task_id"] == f"ep-{element}")
        v3_record = _load_v3_result(f"ep-{element}")
        final = Structure.from_dict(v3_record["observation"]["final_structure"])
        endpoints.append({
            "element": element,
            "vpa_start_ang3_per_atom": v3_task["vpa"],
            "vpa_relaxed_ang3_per_atom": float(final.volume / len(final)),
            "energy_eV_per_atom": float(ref_e[element]),
            "source_task": f"ep-{element}",
            "reused_from": "data/sqs_mixing/BCC-Al-Nb-v3-controlled",
        })
    return endpoints


def build() -> dict[str, Any]:
    if ROOT.exists():
        raise SystemExit(
            f"Experiment root already exists: {ROOT}. Move it aside before rebuilding; "
            "this driver never overwrites prior evidence."
        )
    for path in (RUNS, RESULTS, LOGS, STRUCTURES):
        path.mkdir(parents=True, exist_ok=True)

    point = SqsCompositionPoint.from_fraction(X_A, N_SITES)
    endpoints = _endpoint_references()

    tasks: list[dict[str, Any]] = []
    realizations = _generate_realizations(X_A, len(REALIZATIONS))
    checksums = [structure_checksum(s) for s, _ in realizations]
    if len(set(checksums)) != len(checksums):
        raise SystemExit(f"Realizations share a checksum: {checksums}")

    for realization, (structure, provenance) in enumerate(realizations):
        geometry = _geometry(structure)
        provenance = dict(provenance)
        provenance["irreducible_kpoints"] = _irreducible_kpoints(structure)
        provenance["space_group"] = geometry["space_group"]
        provenance["start_geometry"] = geometry
        for isif in ISIF_VARIANTS:
            task_id = f"pt-x{X_A:.2f}-r{realization}-isif{isif}"
            rel = _write_structure(task_id, structure)
            tasks.append({
                "task_id": task_id,
                "kind": "point",
                "x_A": X_A,
                "site_counts": {
                    SYSTEM[0]: point.element_a_count,
                    SYSTEM[1]: point.element_b_count,
                },
                "realization": realization,
                "isif": isif,
                "structure": rel,
                "structure_checksum": structure_checksum(structure),
                "n_sites": N_SITES,
                "supercell": list(SUPERCELL),
                "vpa_start_ang3_per_atom": _vegard_vpa(X_A),
                "sqs": provenance,
            })

    payload = {
        "schema": SCHEMA,
        "created_at": _now(),
        "system": SYSTEM_NAME,
        "elements": list(SYSTEM),
        "endpoint_references": endpoints,
        "recipe": _recipe(),
        "tasks": tasks,
    }
    (ROOT / "tasks.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"built {len(tasks)} tasks under {ROOT}")
    print("endpoint references (reused from v3, NOT recomputed):")
    for ep in endpoints:
        print(f"  ep-{ep['element']}: V_start={ep['vpa_start_ang3_per_atom']:.4f} "
              f"V_relaxed={ep['vpa_relaxed_ang3_per_atom']:.4f} "
              f"E={ep['energy_eV_per_atom']:.8f} eV/atom")
    print("SQS realizations (must be distinct):")
    for realization, task_provenance in enumerate([t["sqs"] for t in tasks if t["isif"] == ISIF_VARIANTS[0]]):
        print(f"  r{realization}: checksum={task_provenance['structure_checksum']} "
              f"objective={task_provenance.get('objective')} "
              f"sg={task_provenance.get('space_group')} "
              f"nkpts_expected={_kpoint_provenance(task_provenance)}")
    for task in tasks:
        print(f"  {task['task_id']:28s} r={task['realization']} isif={task['isif']} "
              f"checksum={task['structure_checksum'][:12]}")
    return payload


def _load_tasks() -> dict[str, Any]:
    path = ROOT / "tasks.json"
    if not path.is_file():
        raise SystemExit(f"Run --build first; missing {path}")
    return json.loads(path.read_text())


def run_task(task_id: str) -> int:
    from htvasp.workflows import SqsMixingWorker

    payload = _load_tasks()
    task = next((item for item in payload["tasks"] if item["task_id"] == task_id), None)
    if task is None:
        raise SystemExit(f"Unknown task: {task_id}")
    structure = Structure.from_file(ROOT / task["structure"])
    if structure_checksum(structure) != task["structure_checksum"]:
        raise SystemExit(f"Structure checksum mismatch for {task_id}")

    worker = SqsMixingWorker(
        worker_name=task_id,
        vasp_args={"vasp_cmd": "srun vasp_std"},
        potcar_functional="PBE",
        global_incar=dict(GLOBAL_INCAR),
        relax_incar={**RELAX_BASE, "ISIF": int(task["isif"])},
        static_incar=dict(STATIC_INCAR),
        relax_kpoints=KPOINTS,
        static_kpoints=KPOINTS,
        calculation_id=task_id,
    )
    worker.run_flow(
        name=task_id,
        structure=structure,
        flow_dir=Path("/nfs_ssd/tmp"),
        flow_dir_name=task_id,
        store_dir=RUNS / task_id,
        resume=True,
        ensure_success=True,
        raise_immediately=False,
    )
    output = worker.get_result()
    if not output:
        raise RuntimeError(f"No observation output for {task_id}")
    record = {
        "schema": SCHEMA,
        "task_id": task_id,
        "task": task,
        "observation": output,
        "finished_at": _now(),
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{task_id}.json").write_text(json.dumps(record, indent=2) + "\n")
    return 0


def status() -> int:
    payload = _load_tasks()
    done = {p.stem for p in RESULTS.glob("*.json")} if RESULTS.exists() else set()
    for task in payload["tasks"]:
        mark = "done" if task["task_id"] in done else "pending"
        print(f"  {task['task_id']:28s} {mark}")
    print(f"{len(done)}/{len(payload['tasks'])} complete")
    return 0 if len(done) == len(payload["tasks"]) else 1


def _geometry(structure: Structure) -> dict[str, Any]:
    """Cell metrics, raw and reduced to the underlying cubic conventional cell."""

    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    matrix = np.asarray(structure.lattice.matrix)
    lengths = [float(np.linalg.norm(row)) for row in matrix]
    unit = matrix / np.linalg.norm(matrix, axis=1)[:, None]
    cosines = [abs(float(unit[i] @ unit[j])) for i in range(3) for j in range(i + 1, 3)]
    cubic_equiv = [lengths[i] / SUPERCELL[i] for i in range(3)]
    return {
        "volume_per_atom_ang3": float(structure.volume / len(structure)),
        "cell_lengths_ang": lengths,
        "cell_angles_deg": [float(value) for value in structure.lattice.angles],
        "supercell_axis_ratio": float(max(lengths) / min(lengths)),
        "cubic_equivalent_abc_ang": cubic_equiv,
        "cubic_equivalent_axis_ratio": float(max(cubic_equiv) / min(cubic_equiv)),
        "max_offdiag_cosine": float(max(cosines)),
        "space_group": SpacegroupAnalyzer(structure, symprec=1e-3).get_space_group_symbol(),
    }


def _stage_diagnostics(stage_dir: Path) -> dict[str, Any]:
    """Convergence / cost evidence from one VASP stage directory."""

    import gzip

    out: dict[str, Any] = {"available": False}
    oszicar = stage_dir / "OSZICAR.gz"
    outcar = stage_dir / "OUTCAR.gz"
    if oszicar.is_file():
        lines = gzip.open(oszicar, "rt").read().splitlines()
        out["ionic_steps"] = sum(1 for line in lines if "F=" in line)
        out["electronic_steps"] = sum(1 for line in lines if line.startswith(("DAV:", "RMM:")))
        out["available"] = True
    if not outcar.is_file():
        return out
    lines = gzip.open(outcar, "rt").read().splitlines()
    out["reached_required_accuracy"] = sum(1 for line in lines if "reached required accuracy" in line)
    out["reached_nelm"] = sum(1 for line in lines if "reached NELM" in line)
    out["edi_endings"] = sum(1 for line in lines if "aborting loop because EDIFF is reached" in line)
    cpu = [line for line in lines if "Total CPU time used" in line]
    wall = [line for line in lines if "Elapsed time (sec)" in line]
    if cpu:
        out["total_cpu_seconds"] = float(cpu[-1].split(":")[-1].strip())
    if wall:
        out["elapsed_seconds"] = float(wall[-1].split(":")[-1].strip())
    force_index = [i for i, line in enumerate(lines) if "TOTAL-FORCE" in line]
    if force_index:
        values = []
        for line in lines[force_index[-1] + 2: force_index[-1] + 202]:
            parts = line.split()
            if len(parts) >= 6:
                try:
                    values.append([float(x) for x in parts[3:6]])
                except ValueError:
                    break
        if values:
            arr = np.asarray(values)
            out["max_force_eV_per_ang"] = float(np.max(np.linalg.norm(arr, axis=1)))
            out["n_ions_in_force_block"] = int(len(arr))
    return out


def _relax_convergence(task_id: str) -> dict[str, Any]:
    task_dir = RUNS / task_id
    return {
        "relax": _stage_diagnostics(task_dir / "1-sqs_relax"),
        "static": _stage_diagnostics(task_dir / "2-sqs_static"),
    }


def _row(task: dict[str, Any], energy: float, reference: float,
         record: dict[str, Any]) -> dict[str, Any]:
    final = Structure.from_dict(record["observation"]["final_structure"])
    h_ev = energy - reference
    return {
        "task_id": task["task_id"],
        "x_A": task["x_A"],
        "realization": task["realization"],
        "isif": task["isif"],
        "n_sites": task["n_sites"],
        "energy_per_atom_eV": energy,
        "h_mix_eV_per_atom": h_ev,
        "h_mix_meV_per_atom": h_ev * 1000.0,
        "h_mix_J_per_mol_atom": h_ev * 96485.33212331002,
        "structure_checksum": task["structure_checksum"],
        "start_geometry": _geometry(Structure.from_file(ROOT / task["structure"])),
        "final_geometry": _geometry(final),
        "convergence": _relax_convergence(task["task_id"]),
    }


def _load_16site_baseline() -> dict[str, Any]:
    """16-site Hmix (v3 controlled rerun) and optional v4 cross-check."""

    comparison = _load_v3_comparison()
    ref = comparison["references_eV_per_atom"]
    rows = [r for r in comparison["rows"] if r["x_A"] == X_A and r["isif"] in ISIF_VARIANTS]
    baseline = {
        "source": str((V3_ROOT / "comparison.json").relative_to(PROJECT_ROOT)),
        "references_eV_per_atom": ref,
        "h_mix_meV_per_atom": {},
        "shape_term_meV_per_atom": {},
        "cross_check_v4": None,
    }
    for row in rows:
        baseline["h_mix_meV_per_atom"][f"r{row['realization']}-isif{row['isif']}"] = float(
            row["h_mix_meV_per_atom"]
        )
    for realization in REALIZATIONS:
        h3 = baseline["h_mix_meV_per_atom"][f"r{realization}-isif3"]
        h8 = baseline["h_mix_meV_per_atom"][f"r{realization}-isif8"]
        baseline["shape_term_meV_per_atom"][f"r{realization}"] = h3 - h8

    # v4 re-ran the same protocols on the same structures; if its results exist,
    # confirm the two 16-site datasets agree before using either as baseline.
    v4_results = sorted(
        path for path in V4_ROOT.glob(f"results/pt-x{X_A:.2f}-r*-isif*.json")
        if path.stem.rsplit("isif", 1)[-1] in {str(v) for v in ISIF_VARIANTS}
    )
    if len(v4_results) == len(REALIZATIONS) * len(ISIF_VARIANTS):
        diffs = []
        for path in v4_results:
            record = json.loads(path.read_text())
            task = record["task"]
            key = f"r{task['realization']}-isif{task['isif']}"
            h = float(record["observation"]["energy_per_atom_eV"]) - (
                X_A * ref[SYSTEM[0]] + (1.0 - X_A) * ref[SYSTEM[1]]
            )
            diffs.append(abs(h * 1000.0 - baseline["h_mix_meV_per_atom"][key]))
        baseline["cross_check_v4"] = {
            "source": str(V4_ROOT.relative_to(PROJECT_ROOT)),
            "max_abs_diff_meV_per_atom": max(diffs),
        }
    return baseline


def collect() -> int:
    payload = _load_tasks()
    for task in payload["tasks"]:
        if not (RESULTS / f"{task['task_id']}.json").is_file():
            raise SystemExit(f"Missing result for {task['task_id']}")

    ref = {ep["element"]: ep["energy_eV_per_atom"] for ep in payload["endpoint_references"]}
    reference = X_A * ref[SYSTEM[0]] + (1.0 - X_A) * ref[SYSTEM[1]]

    rows: list[dict[str, Any]] = []
    for task in payload["tasks"]:
        record = json.loads((RESULTS / f"{task['task_id']}.json").read_text())
        energy = float(record["observation"]["energy_per_atom_eV"])
        rows.append(_row(task, energy, reference, record))

    def h(realization: int, isif: int) -> float:
        return next(r["h_mix_meV_per_atom"] for r in rows
                    if r["realization"] == realization and r["isif"] == isif)

    baseline = _load_16site_baseline()
    shape_terms: list[dict[str, Any]] = []
    for realization in REALIZATIONS:
        d32 = h(realization, 3) - h(realization, 8)
        d16 = float(baseline["shape_term_meV_per_atom"][f"r{realization}"])
        shape_terms.append({
            "realization": realization,
            "shape_term_32site_meV_per_atom": d32,
            "shape_term_16site_meV_per_atom": d16,
            "retention_ratio": d32 / d16 if d16 else None,
            "shrinking_fraction": 1.0 - d32 / d16 if d16 else None,
        })

    ratios = [s["retention_ratio"] for s in shape_terms if s["retention_ratio"] is not None]
    if ratios and all(0.0 <= r <= 0.5 for r in ratios):
        verdict = "shrinks: finite-size artifact (supports ISIF=8)"
    elif ratios and all(r >= 0.8 for r in ratios):
        verdict = "persists: not a simple finite-size artifact (re-examine ISIF=8)"
    else:
        verdict = "partial / inconclusive: needs a third cell size"

    sanity: list[dict[str, Any]] = []
    for row in rows:
        key = f"h_mix_isif{row['isif']}_meV_per_atom_range"
        lo, hi = EXPECTED_16SITE[key]
        sanity.append({
            "task_id": row["task_id"],
            "h_mix_meV_per_atom": row["h_mix_meV_per_atom"],
            "outside_16site_band_30meV": not (lo - 30.0 <= row["h_mix_meV_per_atom"] <= hi + 30.0),
            "converged": bool(row["convergence"]["relax"].get("reached_required_accuracy")),
            "nelm_hit": bool(row["convergence"]["relax"].get("reached_nelm")),
            "isif8_keeps_cubic": (
                abs(row["final_geometry"]["cubic_equivalent_axis_ratio"] - 1.0) < 1e-4
                if row["isif"] == 8 else None
            ),
        })

    out = {
        "schema": SCHEMA,
        "collected_at": _now(),
        "system": SYSTEM_NAME,
        "composition": {"x_A": X_A, "n_sites": N_SITES, "supercell": list(SUPERCELL)},
        "references_eV_per_atom": ref,
        "endpoint_references": payload["endpoint_references"],
        "rows": rows,
        "shape_term_comparison": shape_terms,
        "provisional_verdict": verdict,
        "sanity": sanity,
        "baseline_16site": baseline,
        "recipe": payload["recipe"],
    }
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"reference E(x=0.50) = {reference:.8f} eV/atom")
    print(f"\n{'task_id':>28s} {'ISIF':>4} {'Hmix meV/at':>13} {'V/at':>8} "
          f"{'cub-ratio':>10} {'max|F|':>8} {'conv':>5}")
    for row in rows:
        conv = row["convergence"]["relax"]
        mf = conv.get("max_force_eV_per_ang")
        print(f"{row['task_id']:>28s} {row['isif']:>4d} "
              f"{row['h_mix_meV_per_atom']:>13.3f} "
              f"{row['final_geometry']['volume_per_atom_ang3']:>8.4f} "
              f"{row['final_geometry']['cubic_equivalent_axis_ratio']:>10.5f} "
              f"{(f'{mf:.4f}' if mf is not None else 'NA'):>8s} "
              f"{str(conv.get('reached_required_accuracy')):>5s}")
    print("\nshape term dS = Hmix(ISIF=3) - Hmix(ISIF=8):")
    for item in shape_terms:
        print(f"  r{item['realization']}: 32-site={item['shape_term_32site_meV_per_atom']:+.3f} meV/atom "
              f" 16-site={item['shape_term_16site_meV_per_atom']:+.3f} "
              f" retention={item['retention_ratio']:.3f}")
    print(f"\nprovisional verdict: {verdict}")
    print(f"wrote {ROOT / 'comparison.json'}")
    return 0


def submit(dry_run: bool = False, confirm: bool = False) -> int:
    if not dry_run and not confirm:
        print("Refusing to submit: this layer is user-gated.")
        print("  inspect : python scripts/sqs_isif_matrix32.py --submit --dry-run")
        print("  submit  : python scripts/sqs_isif_matrix32.py --submit --confirm")
        return 2
    payload = _load_tasks()
    manager = SlurmJobManager()
    ledger_path = ROOT / "slurm_submissions.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {"entries": []}
    for task in payload["tasks"]:
        task_id = task["task_id"]
        if (RESULTS / f"{task_id}.json").is_file():
            print(f"  {task_id:28s} already complete; skip")
            continue
        existing = [entry for entry in ledger["entries"]
                    if entry.get("task_id") == task_id and entry.get("state") == "submitted"]
        if existing:
            print(f"  {task_id:28s} already submitted as {existing[-1]['job_id']}; skip")
            continue
        config = manager.get_cpu_config(
            job_name=f"sqs32-{task_id}",
            output_log=str(LOGS / f"{task_id}.log"),
            ntasks=32,
            memory="64G",
            time_limit="48:00:00",
            partition="partCPU",
            nodelist="429e",
        )
        command = f"{sys.executable} {PROJECT_ROOT / 'scripts' / 'sqs_isif_matrix32.py'} --run-task {task_id}"
        if dry_run:
            print(f"  [dry-run] nodelist={config.nodelist} partition={config.partition} "
                  f"ntasks={config.ntasks} memory={config.memory} time={config.time_limit}")
            print(f"            {command}")
            continue
        job_id = manager.submit_command(
            command=command,
            config=config,
            conda_env=str(PROJECT_ROOT / ".conda"),
            module_name="vasp-cpu",
            work_dir=PROJECT_ROOT,
            intent_key=f"sqs-isif-matrix32:{task_id}",
        )
        state = "submitted" if job_id else "failed"
        ledger["entries"].append({
            "task_id": task_id, "job_id": job_id, "state": state,
            "command": command, "submitted_at": _now(),
        })
        ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"  {task_id:28s} {state} job_id={job_id}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--confirm", action="store_true",
                        help="required with --submit to actually call sbatch")
    parser.add_argument("--run-task")
    parser.add_argument("--status", action="store_true")
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args(argv)
    if args.build:
        build()
        return 0
    if args.run_task:
        return run_task(args.run_task)
    if args.submit:
        return submit(dry_run=args.dry_run, confirm=args.confirm)
    if args.status:
        return status()
    if args.collect:
        return collect()
    parser.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
