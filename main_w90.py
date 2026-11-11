#!/usr/bin/env python3
"""HT-VASP TB2J portal for the 84-endmember pool (Al-Cr-Hf-Ta-Ti-Zr-Nb).

This is the NEW-POOL portal.  The Co-Fe-Mn-Ni 8-element pipeline that produced
the 44 archived ``data/endmembers/*/tb2jflow`` runs is preserved verbatim in
``main_w90_old.py``; nothing here touches that tree, its resume behaviour or
its ``main_w90-v2`` recipe fingerprint.

What is different
-----------------
The new pool's magnetic endpoints are already relaxed by ``main_dfpt_qha``: the
relaxed cell sits in ``data/endpoints/<name>/dfpt-qhaflow/runs/*/1-EOS_equilibrium_relaxation``
(either locally, with a ``CONTCAR.gz``, or only in the ``data/remote/B5070``
mirror, where the ``CONTCAR`` is absent and the geometry has to be rebuilt from
the ``OUTCAR``).  Re-relaxing is therefore not just wasteful -- it can land on a
different branch than the one whose magnetic state was measured.  This portal
starts the Wannier90 SCF from the archived relaxed cell, so the J parameters
belong to the cell the ``magnetic-state.json`` describes.

That is also why the R3 relaxation is skipped: ``Tb2jMaker.make(structure,
prev_dir=None)`` runs a fresh Wannier90 SCF directly.

Which endpoints
---------------
Only endpoints whose magnetic state is confirmed belong here.  The evidence for
that is ``data/endpoints/<name>/magnetic-state.json`` (produced from the relaxed
OUTCAR) and ``spin-screen.json``.  ``TB2J_ENDPOINTS`` below is that list, with
the moment that justifies each entry; ``--dry-run`` prints it and refuses any
endpoint the RCA did not admit.

Usage
-----
    python main_w90.py --list                       # show the admitted endpoints
    python main_w90.py --dry-run                    # build every flow, no VASP
    python main_w90.py --name BCC-Al-Cr-2 --slurm   # submit one endpoint to 429e
    python main_w90.py --slurm                      # submit every admitted endpoint
    python main_w90.py --check                      # summarise completed runs

Parallelism (run-critical): the W90 SCF must run with NCORE=1 / KPAR=1
(Wannier90/PEAD interface), so NPAR = NTASKS and NBANDS is pre-rounded to a
multiple of NTASKS by ``Tb2jInputSetGenerator.get_num_bands``.  ``--ntasks`` on
the CLI and ``SlurmConfig.ntasks`` must be the same value; a mismatch lets VASP
silently change NBANDS and desync it from ``wannier90.win``'s ``num_bands``.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import shlex
import sys
from pathlib import Path
from typing import Any

from pymatgen.core import Structure

from htvasp.model.dfpt_qha_recipe import Recipe
from htvasp.model.magmom import MAGMOM_BY_ELEMENT
from htvasp.tb2j.basis_override import WannierBasisOverrides
from htvasp.tb2j.magmom_source import resolve_initial_moments
from htvasp.slurm import (
    SlurmJobManager,
    new_run_id,
    payload_fingerprint,
    stable_run_id,
)
from htvasp.tb2j.context import build_magnetic_context, context_summary
from htvasp.tb2j.recipe import EndpointRecipe, WindowRecipe, POLICY_ARCHIVED
from htvasp.tb2j.maker import Tb2jMaker
from htvasp.tb2j.input_set import Tb2jInputSetGenerator
from htvasp.utils.outcar_structure import structure_from_outcar
from htvasp.workflows import Tb2jWorker

logging.basicConfig(level=logging.INFO, format="%(asctime)s[%(levelname)s]%(message)s")
log = logging.getLogger(__name__)

root_dir = Path(__file__).resolve().parent
ENDPOINTS_DIR = root_dir / "data" / "endpoints"
REMOTE_DIR = root_dir / "data" / "remote" / "B5070" / "data" / "endpoints"
POOL_RECIPES = Path("/nfs_ssd/tmp/legacy-qha-pool/stage0/pool_recipes.json")
POOL_STRUCTURES = Path("/nfs_ssd/tmp/legacy-qha-pool/stage0/pool_structures.json")
FLOW_DIR = Path("/nfs_ssd/tmp")
LOGS_DIR = root_dir / "logs"

# VASP launcher (module purge + vasp-cpu, as in main_w90_old.py / main_dfpt_qha.py)
VASP_ARGS = {
    "vasp_cmd": "/bin/bash -c '. /etc/profile.d/modules.sh && module purge && module load vasp-cpu && srun vasp_std'",
    "vasp_gamma_cmd": "/bin/bash -c '. /etc/profile.d/modules.sh && module purge && module load vasp-cpu && srun vasp_gam'",
}

#: FALLBACK initial moments, by element -- the project-wide table, not a copy.
#:
#: Used only for the Wannier90 SCF's ``MAGMOM`` when an endpoint has no per-site
#: list to start from.  ``htvasp.model.magmom`` is the single source of truth
#: (main_qha / main_dfpt_qha / main_sqs / main_spin_screen all read it); this
#: file used to carry its own copy that had drifted to ``Cr 3.0`` and every
#: other element ``0.0``.
#:
#: Element-keyed moments CANNOT express the recipe's actual start.  Both sites
#: of BCC-Cr-Cr-2 get the same value, so an antiferromagnetic ``1*3.0 1*-3.0``
#: collapses to ``2*3.0`` -- which is what happened on 2026-11-02: BCC-Cr-Cr-2
#: converged to 0.001 muB and its TB2J J values are meaningless.  Same for the
#: 3 Hf in an L1_2 Cr-Hf cell, whose recipe start is ``1.0``.
#:
#: Whenever a per-site start is available, ``build_worker`` passes it as
#: ``moments=`` and the generator drops this dict entirely, so the two can never
#: be in effect at once.  See ``_resolve_moments``.
MAGMOM: dict[str, float] = dict(MAGMOM_BY_ELEMENT)

#: INCAR for the Wannier90 SCF.  Physics identical to main_w90_old.py's
#: GLOBAL_INCAR (verified submit_tb2j.sh values); the ionic keys that only
#: mattered for the R3 relaxation are dropped because this portal starts from
#: an already-relaxed cell and never relaxes.
GLOBAL_INCAR: dict[str, Any] = {
    "ENCUT": 520,
    "ISTART": 0,
    "ICHARG": 2,
    "ISMEAR": 1,
    "SIGMA": 0.2,
    "ALGO": "Normal",
    "NELM": 200,
    "NELMIN": 6,
    "NELMDL": -6,
    "EDIFF": 1e-6,
    # Magnetism
    "ISPIN": 2,
    "MAGMOM": MAGMOM,
    "ISYM": 0,
    "LREAL": False,
    "PREC": "Accurate",
    "SYMPREC": 1e-5,
    # Output
    "LWAVE": False,
    "LCHARG": False,
    "LORBIT": 11,
    "GGA": "PE",
    # Wannier90 interface requires KPAR=1 and NCORE=1 (PEAD)
    "KPAR": 1,
    "NCORE": 1,
}

#: The endpoints this portal will run, with the measured moment that admits
#: them.  Everything else in the 84-endmember pool is either nonmagnetic (no
#: magnetic reference state -> LKAG is undefined) or still unresolved.  See
#: docs/TB2J适用性RCA-84端基-20261101.md and docs/TB2J数据方案-84端基-20261101.md.
#:
#: Which endpoints this portal admits, and with which recipe.
#:
#: Both live in ``data/endpoints/<name>/tb2j-recipe.json`` -- the studied object
#: declares itself, and the portal only reads.  Adding an endpoint is a data
#: change; the gates that decide whether a run is usable are in
#: :mod:`htvasp.tb2j.gates` and know nothing about any particular cell.
#:
#: Tier A (general recipe): Cr on 1a/1b, moment >= 1.4 muB.
#: Tier B (weaker 3c-Cr, keep but label low-confidence): 0.5 <= m < 1.4 muB.
#: Tier C (AFM: the MFA Curie formula gives a Neel temperature): kept, flagged.
RECIPE_SCHEMA = "htvasp-tb2j-recipe/v1"


def recipe_path(name: str) -> Path:
    return ENDPOINTS_DIR / name / "tb2j-recipe.json"


def load_recipe(name: str) -> EndpointRecipe | None:
    """The declared recipe for ``name``, or None when it declares none."""

    path = recipe_path(name)
    if not path.is_file():
        return None
    payload = json.loads(path.read_text())
    schema = payload.get("schema")
    if schema != RECIPE_SCHEMA:
        raise ValueError(
            f"{path}: unexpected recipe schema {schema!r} (want {RECIPE_SCHEMA!r})"
        )
    return EndpointRecipe.from_dict(name, payload)


def load_recipes() -> dict[str, EndpointRecipe]:
    """Every endpoint that declares a recipe, in sorted order."""

    found: dict[str, EndpointRecipe] = {}
    if not ENDPOINTS_DIR.is_dir():
        return found
    for directory in sorted(ENDPOINTS_DIR.iterdir()):
        recipe = load_recipe(directory.name)
        if recipe is not None:
            found[directory.name] = recipe
    return found


#: Admitted endpoints, as ``{name: {m_cr, order, tier}}`` for the legacy call
#: sites.  Built from the recipe files rather than typed in here.
TB2J_ENDPOINTS: dict[str, dict[str, Any]] = {
    name: {"m_cr": recipe.m_cr, "order": recipe.order, "tier": recipe.tier}
    for name, recipe in load_recipes().items()
}


#: Files that make a relaxation directory usable.  A directory can exist and
#: still hold nothing (the B5070 mirror keeps the geometry only in OUTCAR; the
#: local tree keeps a bare ``1-EOS_equilibrium_relaxation`` for some endpoints
#: whose results live on B5070).  Picking the first *existing* directory is how
#: BCC-Cr-Cr-2 would have resolved to an empty local path while its real
#: geometry sat in the mirror, so usable content is what decides.
_GEOMETRY_FILES = ("CONTCAR.gz", "CONTCAR", "OUTCAR.gz", "OUTCAR")

#: Per-endpoint override for the relaxation directory, set by
#: ``--geometry-dir``.  Needed when the geometry is usable but the DFPT-QHA run
#: that produced it failed later in the flow: the cell itself is a converged
#: EOS relaxation, yet ``_relaxation_dir`` will not find it if it was staged
#: outside the two default trees.  Empty by default.
_GEOMETRY_DIR_OVERRIDE: dict[str, Path] = {}


def _display_path(path: Path) -> str:
    """The path relative to the repo when it is inside it, else absolute.

    A ``--geometry-dir`` can point outside the repository (a repair staging
    directory), so ``relative_to(root_dir)`` would raise there.
    """

    try:
        return str(path.relative_to(root_dir))
    except ValueError:
        return str(path)


def _relaxation_dir(name: str) -> Path | None:
    """The archived ``1-EOS_equilibrium_relaxation`` directory for ``name``."""

    override = _GEOMETRY_DIR_OVERRIDE.get(name)
    if override is not None:
        if not override.is_dir():
            raise FileNotFoundError(
                f"{name}: --geometry-dir {override} is not a directory"
            )
        if not any((override / f).is_file() for f in _GEOMETRY_FILES):
            raise FileNotFoundError(
                f"{name}: --geometry-dir {override} holds none of "
                f"{_GEOMETRY_FILES}"
            )
        return override

    for base in (ENDPOINTS_DIR / name, REMOTE_DIR / name):
        runs = base / "dfpt-qhaflow" / "runs"
        if not runs.is_dir():
            continue
        candidates = sorted(
            (run / "1-EOS_equilibrium_relaxation" for run in runs.iterdir()),
            reverse=True,
        )
        for candidate in candidates:
            if candidate.is_dir() and any((candidate / f).is_file() for f in _GEOMETRY_FILES):
                return candidate
    return None


def relaxed_structure(name: str) -> tuple[Structure, Path]:
    """The relaxed cell, with a note on how it was obtained.

    ``CONTCAR.gz`` is authoritative when present.  The B5070 mirror keeps only
    ``INCAR.gz`` + ``OUTCAR.gz`` for several endpoints, so the geometry is
    rebuilt from the OUTCAR's final ``direct lattice vectors`` / ``POSITION``
    blocks (see :mod:`htvasp.utils.outcar_structure`).
    """

    directory = _relaxation_dir(name)
    if directory is None:
        raise FileNotFoundError(f"{name}: no 1-EOS_equilibrium_relaxation directory")

    contcar = directory / "CONTCAR.gz"
    if contcar.is_file():
        import gzip

        with gzip.open(contcar, "rt", errors="replace") as handle:
            return Structure.from_str(handle.read(), fmt="poscar"), directory
    contcar = directory / "CONTCAR"
    if contcar.is_file():
        return Structure.from_file(contcar), directory

    outcar = directory / "OUTCAR.gz"
    if outcar.is_file():
        return structure_from_outcar(outcar), directory
    outcar = directory / "OUTCAR"
    if outcar.is_file():
        return structure_from_outcar(outcar), directory

    raise FileNotFoundError(f"{name}: no CONTCAR or OUTCAR in {directory}")


#: Endpoints that must KEEP the archived windows.  Measured, not assumed:
#: each converges with both spins under the archived recipe and fails to
#: converge under OUTER (see docs/TB2J新池执行状态-20261102.md §8).
#:
#:   BCC-Cr-Cr-2   archived 1363/1399 converge -> OUTER s1 hits the 2000 cap
#:   FCC-Cr-Nb-4   archived  995/995  converge -> OUTER both spins hit the cap
#:   FCC-Nb-Cr-4   archived 1305/1344 converge -> OUTER s1 hits the cap
#:
#: Their orbital partitions are correct under either recipe; this is purely a
#: convergence matter, so keeping the archived windows costs nothing.
#:
#: CAVEAT for BCC-Cr-Cr-2: every window measurement for this endpoint -- the
#: archived "1363/1399 converge" above included -- was made on a NONMAGNETIC
#: electronic structure.  Its archived W90 run started from MAGMOM = 2*3.0 (a
#: ferromagnetic start) while the correct state is antiferromagnetic
#: (1*3.0 1*-3.0 -> [+1.13, -1.13]); the SCF collapsed to [+0.00, +0.00].  An
#: FM start cannot reach an AFM solution, so the archived .eig/.mmn describe
#: the wrong state and no window conclusion transfers to the real one.  It has
#: to be re-run from the per-site start before any of this applies.  The other
#: 11 endpoints were audited the same way and ARE on their magnetic ground
#: state (per-site |diff| < 0.15 muB).
def resolve_recipe(name: str) -> WindowRecipe:
    """The window recipe ``name`` declares, falling back to the archived one."""

    declared = load_recipe(name)
    return declared.window if declared is not None else WindowRecipe.from_policy(POLICY_ARCHIVED)


def use_archived_windows(name: str) -> bool:
    """Whether this endpoint's declared recipe is the archived one."""

    return resolve_recipe(name).policy == POLICY_ARCHIVED


def disentanglement_windows(name: str) -> dict[str, float | int] | None:
    """The ``OUTER`` disentanglement windows for one endpoint, from the archive.

    Returns ``(dis_win_min, dis_win_max, dis_froz_min, dis_froz_max)``:
    an E_F-relative OUTER window with the ARCHIVED frozen window::

        dis_win  = [E_F - 40, E_F + 55]     (per cell: needs E_F)
        dis_froz = [-10, 10]                (fixed, the archived recipe)

    Only the outer window moves.  That is the outcome of an offline replay
    sweep over the archived ``mmn/amn/eig`` (``scripts/w90/newpool_w90_sweep.py``,
    configurations BASE / A2 / A3 / OUTER), which separated the two windows:

        variant                     BCC-Cr-Zr-2   FCC-Cr-Al-4   FCC-Cr-Hf-4
        archived (-50..50 / -10..10)  Zr 10/Cr 8   27/9   868 it  Hf 28/Cr 8
        A3 outer + archived frozen    9/9  1405 it  27/9   348 it  27/9  271 it
        archived outer + A3 frozen   10/8   465 it  27/9  1293 it  27/9  829 it

    So the outer window is what repairs the orbital partition; the frozen
    window contributes nothing to that repair and costs convergence time.  A
    narrower E_F-relative outer window (``E_F - 25 .. E_F + 45``) is worse than
    either: it broke the partition on 10/10 channels.  Hence 95 eV wide, not
    70 eV.

    Measured coverage over all 12 endpoints that have an archived W90 run:
    20/24 channels pass both gates.  The four failures are all convergence
    only -- their partitions are correct -- and all three affected endpoints
    (BCC-Cr-Cr-2, FCC-Cr-Nb-4, FCC-Nb-Cr-4) converge under the archived
    windows, so :func:`use_archived_windows` lists them and the caller keeps
    the generator defaults there.

    Returns None when the archived ``.eig``/``.win``/``OUTCAR`` are not
    available, so the caller can fall back to the archived defaults.  Needs the
    archived W90 directory: this portal does not re-run wannier90 before the
    SCF, so E_F is only known from a previous run.  A first-ever TB2J run for
    an endpoint therefore gets the archived windows, which is the known-good
    fallback.
    """

    recipe = resolve_recipe(name)
    if recipe.policy == POLICY_ARCHIVED:
        # Nothing to derive: the recipe is absolute and needs no archived band
        # structure.  The caller keeps the generator's defaults.
        return None

    directory = artifact_path(name).parent / "runs"
    if not directory.is_dir():
        return None
    static_dirs = sorted(directory.glob("*/2-w90_static"), reverse=True)
    for static in static_dirs:
        eig = static / "wannier90.1.eig"
        win = static / "wannier90.1.win"
        if not (eig.is_file() and win.is_file()):
            continue
        num_wann = None
        for line in win.read_text(errors="replace").splitlines():
            key, sep, value = line.partition("=")
            if sep and key.strip() == "num_wann":
                num_wann = int(value)
                break
        if not num_wann:
            continue
        efermi = _efermi_from_outcar(static)
        # min_k E(band=num_wann): the lowest the num_wann-th band gets, which
        # is where the d manifold ends and the frozen window must close.
        auto = None
        for line in eig.read_text(errors="replace").splitlines():
            fields = line.split()
            if len(fields) < 3:
                continue
            try:
                band, energy = int(fields[0]), float(fields[2])
            except ValueError:
                continue
            if band == num_wann and (auto is None or energy < auto):
                auto = energy
        if efermi is None or auto is None:
            continue
        log.info(
            "%s: disentanglement windows from %s (E_F=%.3f, "
            "min_k E(num_wann)=%.3f)",
            name,
            _display_path(static),
            efermi,
            auto,
        )
        try:
            return recipe.resolve(efermi=efermi, d_manifold_top=auto)
        except ValueError as exc:
            log.warning("%s: %s; keeping the archived defaults", name, exc)
            return None
    return None


def _efermi_from_outcar(static: Path) -> float | None:
    """Last ``E-fermi`` in the archived OUTCAR (the converged SCF value)."""

    import gzip
    import re

    for name in ("OUTCAR.gz", "OUTCAR"):
        path = static / name
        if not path.is_file():
            continue
        opener = gzip.open if name.endswith(".gz") else open
        last = None
        with opener(path, "rt", errors="replace") as handle:
            for line in handle:
                match = re.search(r"E-fermi\s*:\s*([-\d.]+)", line)
                if match:
                    last = float(match.group(1))
        return last
    return None


def _magmom_from_incar(directory: Path) -> str | None:
    """The ``MAGMOM`` line from a relaxation directory's INCAR, verbatim."""

    import gzip
    import re

    for name in ("INCAR.gz", "INCAR"):
        path = directory / name
        if not path.is_file():
            continue
        opener = gzip.open if name.endswith(".gz") else open
        with opener(path, "rt", errors="replace") as handle:
            text = handle.read()
        match = re.search(r"^\s*MAGMOM\s*=\s*(.+)$", text, re.M)
        if match:
            return match.group(1).strip()
    return None


def _species_order_from_outcar(path: Path) -> list[str] | None:
    """Per-site species, in the order VASP's own OUTCAR lists them.

    Derived from ``TITEL = PAW_PBE <element>`` repeated once per species in
    ``ions per type``.  This is the order that ``MAGMOM`` in the same run's
    INCAR follows, and therefore the order an ``initial_moments`` string is
    written in.
    """

    import gzip
    import re

    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt", errors="replace") as handle:
            text = handle.read()
    except OSError:
        return None

    titles = re.findall(r"TITEL\s*=\s*PAW_PBE\s+(\S+)", text)
    if not titles:
        return None
    species = [t.split("_")[0] for t in titles]
    counts = re.search(r"ions per type\s*=\s*([\d\s]+)", text)
    if not counts:
        return None
    try:
        per_type = [int(value) for value in counts.group(1).split()]
    except ValueError:
        return None
    if len(per_type) != len(species):
        return None
    return [element for element, count in zip(species, per_type) for _ in range(count)]


def _species_order_from_incar_magmom(directory: Path) -> list[str] | None:
    """Best-effort species order when only the relaxation INCAR is available.

    The INCAR's ``MAGMOM`` carries counts but no element labels, so the order has
    to come from the same directory's POSCAR/CONTCAR.  Preferred over OUTCAR
    because a VASP restart can rewrite ``TITEL`` but not the POSCAR the run read.
    """

    for name in ("POSCAR", "POSCAR.gz", "CONTCAR", "CONTCAR.gz"):
        path = directory / name
        if not path.is_file():
            continue
        return _species_order_from_poscar(path)
    for name in ("OUTCAR.gz", "OUTCAR"):
        path = directory / name
        if path.is_file():
            return _species_order_from_outcar(path)
    return None


def _species_order_from_poscar(path: Path) -> list[str] | None:
    import gzip

    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt", errors="replace") as handle:
            lines = handle.read().splitlines()
    except OSError:
        return None
    if len(lines) < 7:
        return None
    symbols = lines[5].split()
    try:
        counts = [int(value) for value in lines[6].split()]
    except ValueError:
        return None
    if len(symbols) != len(counts):
        return None
    return [element for element, count in zip(symbols, counts) for _ in range(count)]


def per_site_moments(name: str, structure: Structure) -> list[float] | None:
    """The recipe's own per-site starting moments, order-checked.

    Two sources, in order:

    1. ``data/endpoints/<name>/magnetic-state.json`` ``initial_moments`` -- the
       MAGMOM the EOS relaxation actually used.
    2. the ``MAGMOM`` line of the relaxation directory's own ``INCAR``.  This
       covers an endpoint whose DFPT-QHA run failed after a converged EOS
       relaxation, so no ``magnetic-state.json`` was ever written
       (FCC-Cr-Zr-4: ``1*3.0 3*1.0``).

    Why the order has to be checked
    ------------------------------
    A MAGMOM string carries only counts (``"1*3.0 1*1.0"``), never element
    labels, so expanding it produces a list that is meaningful **only** in the
    species order of the calculation that wrote it.  That order is the source
    run's POTCAR order, which for these cells happens to match the relaxation
    directory this portal reads -- but nothing enforced that, and the two can
    drift apart: ``magnetic-state.json`` may point at an older B5070 run while
    :func:`relaxed_structure` picks a newer local one, or a future recipe may
    reorder the POSCAR.  Getting it wrong would put a 3.0 mu_B start on a
    non-magnetic element -- silently, because the list still has the right
    length.

    So the source order is read and compared against ``structure``.  A mismatch
    raises rather than guessing a permutation: an element-level swap is exactly
    the failure this guards against, and reordering by inference would hide it.

    Returns None when neither source exists, so the caller can fall back to the
    element-keyed ``MAGMOM``.
    """

    text = None
    source_order: list[str] | None = None
    source_label = ""

    path = ENDPOINTS_DIR / name / "magnetic-state.json"
    if path.is_file():
        record = json.loads(path.read_text())
        text = record.get("initial_moments")
        outcar = record.get("source_outcar")
        if text and outcar:
            outcar_path = Path(outcar)
            if not outcar_path.is_absolute():
                outcar_path = root_dir / outcar_path
            if outcar_path.is_file():
                source_order = _species_order_from_outcar(outcar_path)
                source_label = outcar

    if not text:
        directory = _relaxation_dir(name)
        if directory is not None:
            text = _magmom_from_incar(directory)
            if text:
                source_order = _species_order_from_incar_magmom(directory)
                source_label = str(directory)

    if not text:
        return None

    moments: list[float] = []
    for token in str(text).split():
        count, sep, value = token.partition("*")
        if sep:
            moments.extend([float(value)] * int(count))
        else:
            moments.append(float(token))

    target_order = [site.specie.symbol for site in structure]
    if len(moments) != len(target_order):
        raise ValueError(
            f"{name}: the recipe lists {len(moments)} initial moments but the "
            f"relaxed cell has {len(target_order)} sites; the record describes "
            f"a different cell ({source_label or path})"
        )

    if source_order is not None and source_order != target_order:
        raise ValueError(
            f"{name}: the initial-moment string was written in the species "
            f"order {source_order} but this portal's cell is ordered "
            f"{target_order}.  A MAGMOM string carries no element labels, so "
            f"expanding it here would put the wrong start on the wrong site.  "
            f"Source: {source_label}."
        )

    return moments


def _recipe(name: str) -> Recipe:
    recipes = json.loads(POOL_RECIPES.read_text())["endpoints"]
    if name not in recipes:
        raise KeyError(f"{name} is absent from {POOL_RECIPES}")
    return Recipe.from_dict(recipes[name]["recipe"])


# --------------------------------------------------------------------------
# Paths and artefacts
# --------------------------------------------------------------------------
def artifact_path(name: str, run_id: str | None = None) -> Path:
    base = ENDPOINTS_DIR / name / "tb2jflow"
    if run_id:
        return base / "runs" / run_id / f"{name}-tb2j.json"
    return base / f"{name}-tb2j.json"


def store_dir(name: str, run_id: str | None = None) -> Path:
    base = ENDPOINTS_DIR / name / "tb2jflow"
    return base / "runs" / run_id if run_id else base


def magnetic_elements(structure: Structure) -> list[str]:
    """Species handed to ``TB2J --elements``, in POSCAR site order.

    Every distinct species, not just Cr.  TB2J computes exchange between the
    listed sites, so restricting the list to the only strongly magnetic element
    would leave a single site and therefore no pairs at all: the partner
    element's moment is Cr-induced (Al -0.041 muB next to Cr +2.535 muB in
    B2-AlCr) and it is exactly the Cr-partner coupling CALPHAD needs.  This
    also matches how the 44 archived runs were invoked -- their ``exchange.out``
    command line lists every species (``--elements Al V``, ``--elements Ti V``).
    """

    seen: list[str] = []
    for site in structure:
        symbol = str(site.specie)
        if symbol not in seen:
            seen.append(symbol)
    return seen


def build_worker(
    name: str,
    structure: Structure,
    *,
    ntasks: int = 32,
    kmesh: tuple[int, int, int] = (9, 9, 9),
    kpoints: tuple[int, int, int] = (8, 8, 8),
    recipe_windows: bool = False,
    basis: WannierBasisOverrides | None = None,
    num_bands_extra: int | None = None,
) -> Tb2jWorker:
    """A ``Tb2jWorker`` configured for one pool endpoint.

    Args:
        recipe_windows: Draw the disentanglement windows from the archived
            band structure (:func:`disentanglement_windows`) instead of using
            the generator's archived defaults.  Off by default because it is
            not yet proven safe for the whole pool -- see that function; it is
            opt-in per endpoint until the sweep settles which cells it breaks.
        basis: One-off changes to how the Wannier basis is built (``ISYM``,
            SCDM).  An experiment, not a recipe: it never reaches
            ``tb2j-recipe.json`` and always shows up in ``--dry-run``.
        num_bands_extra: Override the generator's headroom above ``num_wann``
            before the NPAR rounding.  The default is 20, which is what keeps
            NBANDS > num_wann and therefore keeps wannier90's iterative
            disentanglement ON (3.1.0 ``parameters.F90:1617``).  Setting it to
            0 asks for NBANDS == num_wann -- i.e. a pure one-shot
            Wannierisation with no disentanglement -- which only succeeds when
            ``num_wann`` is already a multiple of ``ntasks``.
    """

    context = build_magnetic_context(name, structure)
    moments = per_site_moments(name, structure)
    resolution = resolve_initial_moments(
        [site.specie.symbol for site in structure], moments
    )
    if resolution["mode"] == "site":
        # Per-site start: the generator drops the element table itself and
        # attaches this list as a ``magmom`` site property, so only one
        # representation is ever in effect.
        base_incar = GLOBAL_INCAR
    else:
        # Same element -> same start everywhere (B2 / L1_2 endmembers).  The
        # project table is the single source; this file keeps no copy.
        base_incar = {**GLOBAL_INCAR, "MAGMOM": resolution["magmom"]}

    if basis is not None and basis.active:
        base_incar = {**base_incar, **basis.incar()}

    worker = Tb2jWorker(
        vasp_args=VASP_ARGS,
        potcar_functional="PBE",
        global_incar=base_incar,
        elements=magnetic_elements(structure),
        kmesh=kmesh,
        kpoints=kpoints,
        ntasks=ntasks,
        magnetic_context=context,
        # Per-site start wins over the element-keyed MAGMOM when the recipe's
        # own list is archived (see MAGMOM's comment: the dict cannot express
        # AFM order or a non-zero non-Cr sublattice).
        moments=moments,
    )
    if num_bands_extra is not None:
        worker.tb2j_maker.input_set_generator.num_bands_extra = num_bands_extra

    # A declared ISYM is part of the endpoint's settled recipe (see
    # EndpointRecipe.isym): it repaired the symmetry break on FCC-Ta-Cr-4 and
    # is not an experiment.  Read it unconditionally -- gating it behind
    # ``recipe_windows`` would make a re-run without that flag silently revert
    # to ISYM=0 and reproduce the defect the recipe exists to prevent.
    # An explicit ``--isym`` (basis override) still wins, so an experiment can
    # always override the declared value.
    if not (basis is not None and basis.isym is not None):
        declared = load_recipe(name)
        declared_isym = declared.isym if declared is not None else None
        if declared_isym is not None:
            worker.tb2j_maker.input_set_generator.user_incar_settings[
                "ISYM"
            ] = declared_isym
            log.info("%s: recipe ISYM=%d", name, declared_isym)

    if recipe_windows:
        declared = resolve_recipe(name)
        resolved = disentanglement_windows(name)
        if resolved is None:
            # Either the declared policy is the archived one (nothing to
            # derive), or the archive lacks the .eig/OUTCAR an E_F-relative
            # window needs.  Both land on the generator's archived defaults.
            log.info(
                "%s: keeping the ARCHIVED disentanglement recipe (policy=%s)",
                name,
                declared.policy,
            )
        else:
            generator = worker.tb2j_maker.input_set_generator
            for key, value in resolved.items():
                setattr(generator, key, value)
            log.info(
                "%s: recipe policy=%s -> %s",
                name,
                declared.policy,
                {k: round(v, 4) if isinstance(v, float) else v
                 for k, v in resolved.items()},
            )
    if basis is not None and basis.lscdm:
        # SCDM builds the basis in one shot; a non-zero dis_num_iter lets
        # wannier90's disentanglement replace it, which would silently undo the
        # experiment.  VASP wiki, "Constructing Wannier orbitals".
        generator = worker.tb2j_maker.input_set_generator
        generator.dis_num_iter = basis.dis_num_iter(generator.dis_num_iter)
        log.info(
            "%s: SCDM on, dis_num_iter set to %d",
            name,
            generator.dis_num_iter,
        )

    if moments is None:
        log.warning(
            "%s: no magnetic-state.json initial_moments -- falling back to the "
            "element-keyed MAGMOM %s, which cannot express AFM order",
            name,
            {el: MAGMOM.get(el) for el in magnetic_elements(structure)},
        )
    return worker


# --------------------------------------------------------------------------
# Commands
# --------------------------------------------------------------------------
def list_endpoints() -> None:
    print(f"{'endpoint':<14}{'order':<6}{'tier':<6}{'m_Cr (muB)':>11}  relaxed cell")
    for name, meta in TB2J_ENDPOINTS.items():
        try:
            _, directory = relaxed_structure(name)
            where = _display_path(directory)
        except FileNotFoundError as exc:
            where = f"MISSING ({exc})"
        print(
            f"{name:<14}{meta['order']:<6}{meta['tier']:<6}{meta['m_cr']:>11.3f}  {where}"
        )


def dry_run(names: list[str], *, ntasks: int = 32, recipe_windows: bool = False,
            basis: WannierBasisOverrides | None = None,
            num_bands_extra: int | None = None) -> None:
    missing: list[str] = []
    for name in names:
        try:
            structure, directory = relaxed_structure(name)
        except FileNotFoundError as exc:
            log.error("%s: SKIPPED -- %s", name, exc)
            missing.append(name)
            continue
        meta = TB2J_ENDPOINTS[name]
        log.info("=" * 70)
        log.info("%s  (%s, tier %s, Cr %+0.3f muB)", name, meta["order"], meta["tier"], meta["m_cr"])
        log.info("  relaxed cell: %s", _display_path(directory))
        log.info("  formula=%s  atoms=%d  abc=%s", structure.formula, len(structure),
                 tuple(round(v, 4) for v in structure.lattice.abc))
        log.info("  species (site order): %s", [str(site.specie) for site in structure])

        worker = build_worker(name, structure, ntasks=ntasks,
                              recipe_windows=recipe_windows, basis=basis,
                              num_bands_extra=num_bands_extra)
        context = worker.magnetic_context
        log.info("  magnetic context: %s", context_summary(context))

        # Build the W90 -> TB2J flow only: this portal never relaxes.
        flow = worker.tb2j_maker.make(structure)
        generator = worker.tb2j_maker.input_set_generator
        # BUILTIN: pass num_wann explicitly -- get_num_bands() has no structure
        # here (the flow carries an OutputReference), and the generator only
        # auto-derives num_wann when it is handed one.
        num_wann = generator.get_num_wann(structure)
        log.info(
            "  elements=%s  num_wann=%d  num_bands=%d  kmesh=%s  dis_num_iter=%d  dis_conv_tol=%g\n"
            "  dis windows: win=[%g, %g]  froz=[%g, %g]",
            worker.tb2j_maker.elements,
            num_wann,
            generator.get_num_bands(num_wann),
            worker.kmesh,
            generator.dis_num_iter,
            generator.dis_conv_tol,
            generator.dis_win_min,
            generator.dis_win_max,
            generator.dis_froz_min,
            generator.dis_froz_max,
        )
        if basis is not None and basis.active:
            log.info("  basis override (experiment, not a recipe): %s", basis.incar())
        log.info("  jobs: %s", [job.name for job in flow.jobs])
    if missing:
        log.warning(
            "%d endpoint(s) have no archived relaxed cell and cannot run: %s",
            len(missing), ", ".join(missing),
        )


def run_local(
    name: str,
    force: bool = False,
    run_id: str | None = None,
    *,
    ntasks: int = 32,
    recipe_windows: bool = False,
    basis: WannierBasisOverrides | None = None,
    num_bands_extra: int | None = None,
) -> None:
    """Run one endpoint in this process (no Slurm).  Needs VASP on the node.

    ``ntasks`` must be the same value the Slurm job was launched with: with
    KPAR=1 and NCORE=1 VASP uses NPAR = NTASKS, and NBANDS is pre-rounded to a
    multiple of it.  A mismatch is not benign -- it changes NBANDS, and NBANDS
    decides whether wannier90's disentanglement turns on at all
    (``num_bands > num_wann``, 3.1.0 ``parameters.F90:1617``).  It is a
    keyword of the *submitted* command for exactly that reason.
    """

    structure, _ = relaxed_structure(name)
    worker = build_worker(name, structure, ntasks=ntasks,
                          recipe_windows=recipe_windows, basis=basis,
                          num_bands_extra=num_bands_extra)
    target = artifact_path(name, run_id)
    if target.exists() and not force:
        log.info("%s: already done (%s); use --rerun", name, target)
        return
    worker.run_flow(
        name=name,
        structure=structure,
        flow_dir=FLOW_DIR,
        store_dir=store_dir(name, run_id),
        resume=not force,
        flow_dir_name=run_id,
    )
    output = worker.get_result()
    worker.write_result(data=output, json_path=target)
    log.info("%s: wrote %s", name, target)


def submit(
    names: list[str],
    force: bool = False,
    ntasks: int = 32,
    nodelist: str = "429e",
    *,
    recipe_windows: bool = False,
    geometry_dir: Path | None = None,
    memory: str = "180G",
    basis: WannierBasisOverrides | None = None,
    num_bands_extra: int | None = None,
) -> None:
    """Submit each endpoint as its own Slurm job.

    ``geometry_dir`` and ``recipe_windows`` are part of the command line, not
    just of this process: the Slurm job re-invokes this script with
    ``--name X --run-id Y`` and must reconstruct the same input set.  Leaving
    them out here would silently run the job on the archived geometry with the
    archived windows.
    """

    manager = SlurmJobManager()
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    # submitted jobs re-enter this script with the same --geometry-dir, so the
    # local pre-flight must see the same cell the job will see.
    if geometry_dir is not None:
        for name in names:
            _GEOMETRY_DIR_OVERRIDE[name] = geometry_dir
    for name in names:
        try:
            relaxed_structure(name)
        except FileNotFoundError as exc:
            log.error("%s: SKIPPED -- %s", name, exc)
            continue
        meta = TB2J_ENDPOINTS[name]
        payload = {
            "system": name,
            "stage": "tb2j-newpool",
            "recipe": "main_w90-newpool-v1",
            "vasp": VASP_ARGS,
            "incar": GLOBAL_INCAR,
            "kmesh": (9, 9, 9),
            "kpoints": (8, 8, 8),
            "ntasks": ntasks,
            "m_cr": meta["m_cr"],
        }
        # A basis experiment is a different calculation and needs its own run
        # id.  Added ONLY when active: an unconditional ``"basis": None`` would
        # change the fingerprint of every endpoint and orphan the archived
        # runs that a plain re-submit is supposed to resume.
        if basis is not None and basis.active:
            payload["basis"] = basis.incar()
        run_id = new_run_id("w90np") if force else stable_run_id("w90np", payload)
        command = (
            f"{shlex.quote(str(root_dir / '.conda' / 'bin' / 'python'))} "
            f"{shlex.quote(str(Path(__file__).resolve()))} "
            f"--name {shlex.quote(name)} --run-id {shlex.quote(run_id)}"
        )
        if force:
            command += " --rerun"
        # ntasks changes NBANDS (see run_local), so the re-entering job must be
        # told: without it the job would rebuild the input set at the default
        # 32 while Slurm gives it a different rank count.
        command += f" --ntasks {int(ntasks)}"
        if num_bands_extra is not None:
            # NBANDS decides whether disentanglement turns on at all, so the
            # re-entering job must reproduce it (see build_worker).
            command += f" --num-bands-extra {int(num_bands_extra)}"
        if recipe_windows:
            command += " --recipe-windows"
        if geometry_dir is not None:
            command += f" --geometry-dir {shlex.quote(str(geometry_dir))}"
        # The override changes the INCAR and the win, so the job that re-enters
        # this script must be told about it; otherwise it silently rebuilds the
        # default basis and the experiment measures nothing.
        if basis is not None and basis.active:
            if basis.isym is not None:
                command += f" --isym {int(basis.isym)}"
            if basis.lscdm:
                command += " --scdm"
            if basis.cutoff_type is not None:
                command += f" --cutoff-type {shlex.quote(basis.cutoff_type)}"
            if basis.cutoff_sigma is not None:
                command += f" --cutoff-sigma {basis.cutoff_sigma}"
            if basis.cutoff_mu is not None:
                command += f" --cutoff-mu {basis.cutoff_mu}"

        config = manager.get_cpu_config(
            job_name=f"{name}-tb2j",
            output_log=f"logs/{name}-tb2j.log",
            ntasks=ntasks,
            memory=memory,
            time_limit="24:00:00",
            module_name="vasp-cpu",
            nodelist=nodelist,
        )
        result = manager.submit_intent(
            system_name=name,
            stage="tb2j-newpool",
            recipe_version="main_w90-newpool-v1",
            settings_fingerprint=payload_fingerprint(
                {"vasp": VASP_ARGS, "incar": GLOBAL_INCAR, "kmesh": (9, 9, 9),
                 "kpoints": (8, 8, 8), "ntasks": ntasks,
                 "num_bands_extra": num_bands_extra,
                 "recipe_windows": recipe_windows,
                 "geometry_dir": str(geometry_dir) if geometry_dir else None,
                 "basis": basis.incar() if basis is not None else None,
                 "dis_num_iter": (basis.dis_num_iter(0) if basis is not None
                                  and basis.active else None)}
            ),
            manifest_fingerprint=payload_fingerprint(payload),
            command=command,
            config=config,
            ledger_path=ENDPOINTS_DIR / name / "tb2jflow" / "slurm_submissions.json",
            conda_env="htvasp",
            work_dir=root_dir,
            run_id=run_id,
            retry=force,
            artifact_path=artifact_path(name, run_id),
        )
        if not result.ok:
            log.error("%s: submit failed", name)
        else:
            log.info("%s: submitted %s (%s)", name, result.job_id, result.state)


def check(names: list[str]) -> None:
    for name in names:
        path = artifact_path(name)
        if not path.is_file():
            candidates = sorted((ENDPOINTS_DIR / name / "tb2jflow" / "runs").glob(f"*/{name}-tb2j.json"))
            path = candidates[-1] if candidates else path
        if not path.is_file():
            log.info("%s: not run", name)
            continue
        data = json.loads(path.read_text())
        pairs = data.get("j_pairs") or []
        j_max = max((abs(p.get("J_iso_meV", 0.0)) for p in pairs), default=0.0)
        j_sum = sum(abs(p.get("J_iso_meV", 0.0)) for p in pairs)
        observables = data.get("magnetic_observables") or {}
        converged = data.get("wannier_converged")
        log.info(
            "%-14s pairs=%5d  max|J|=%9.4f meV  sum|J|=%10.2f  TC=%s  wannier_converged=%s",
            name, len(pairs), j_max, j_sum, observables.get("TC"), converged,
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--name", "-n", help="one endpoint from TB2J_ENDPOINTS")
    parser.add_argument("--list", action="store_true", help="show the admitted endpoints")
    parser.add_argument("--dry-run", action="store_true", help="build flows, no VASP")
    parser.add_argument("--slurm", "-s", action="store_true", help="submit to Slurm")
    parser.add_argument("--local", action="store_true", help="run in this process (needs VASP)")
    parser.add_argument("--check", action="store_true", help="summarise finished runs")
    parser.add_argument("--rerun", "-r", action="store_true", help="ignore an existing artifact")
    parser.add_argument("--run-id", help="explicit immutable run id")
    parser.add_argument("--ntasks", type=int, default=32, help="MPI ranks (must match the job)")
    parser.add_argument(
        "--num-bands-extra",
        type=int,
        default=None,
        metavar="N",
        help="Headroom above num_wann before the NPAR rounding (generator "
             "default 20).  This is what decides whether wannier90's "
             "disentanglement is ON: 3.1.0 parameters.F90:1617 turns it on iff "
             "num_bands > num_wann.  Use 0 with --ntasks equal to num_wann for "
             "a one-shot NBANDS == num_wann run.",
    )
    parser.add_argument("--nodelist", default="429e", help="Slurm --nodelist (default 429e)")
    parser.add_argument(
        "--memory",
        default=None,
        help="Slurm --mem per job.  Defaults to 180G on 429e; 429pro has only "
             "128G, so pass 96G there (180G is rejected by sbatch).",
    )
    parser.add_argument(
        "--geometry-dir",
        metavar="DIR",
        help="use this 1-EOS_equilibrium_relaxation directory as the relaxed "
             "cell for --name, instead of the two default trees.  For a "
             "geometry whose DFPT-QHA run failed after a converged EOS "
             "relaxation (FCC-Cr-Zr-4).  Requires --name.",
    )
    parser.add_argument(
        "--isym",
        type=int,
        default=None,
        metavar="N",
        help="ISYM for the W90 SCF of this run only (0 or 2).  Default keeps the "
             "portal's 0.  ISYM=0 also disables charge/force symmetrisation, so "
             "equivalent sites may diverge; ISYM=2 keeps it.",
    )
    parser.add_argument(
        "--scdm",
        action="store_true",
        help="Use SCDM (LSCDM=.TRUE.): a one-shot SVD Wannierisation with no "
             "iterative disentanglement, so there is no basin to fall into. "
             "Forces dis_num_iter=0 (otherwise disentanglement overwrites it).",
    )
    parser.add_argument(
        "--cutoff-sigma",
        type=float,
        default=None,
        metavar="EV",
        help="SCDM broadening sigma in eV (VASP default 0.1).",
    )
    parser.add_argument(
        "--cutoff-mu",
        type=float,
        default=None,
        metavar="EV",
        help="SCDM cutoff position in eV.  VASP's default is 0.8x the Fermi "
             "level a system with NUM_WANN occupied orbitals WOULD have, not "
             "the real E_F (BCC-Cr-Hf-2: 10.74 vs 5.31 eV), which lands the "
             "cutoff inside the d manifold.  Set it inside the gap above the "
             "d states instead.",
    )
    parser.add_argument(
        "--cutoff-type",
        default=None,
        metavar="NAME",
        help="SCDM cutoff function (VASP default erfc).",
    )
    parser.add_argument(
        "--recipe-windows",
        action="store_true",
        help="apply the measured per-endpoint window recipe: OUTER "
             "(E_F-40..E_F+55) with the archived frozen window, except for "
             "ARCHIVED_WINDOW_ENDPOINTS which keep -50/50 + -10/10.  Without "
             "this flag every endpoint keeps the archived windows.",
    )
    args = parser.parse_args(argv)

    basis = WannierBasisOverrides(
        isym=args.isym,
        lscdm=args.scdm,
        cutoff_type=args.cutoff_type,
        cutoff_sigma=args.cutoff_sigma,
        cutoff_mu=args.cutoff_mu,
    )

    if args.geometry_dir:
        if not args.name:
            parser.error("--geometry-dir requires --name")
        _GEOMETRY_DIR_OVERRIDE[args.name] = Path(args.geometry_dir).resolve()

    if args.name:
        if args.name not in TB2J_ENDPOINTS:
            parser.error(
                f"{args.name!r} is not an admitted TB2J endpoint.  "
                f"Admitted: {', '.join(TB2J_ENDPOINTS)}.  "
                "See docs/TB2J适用性RCA-84端基-20261101.md."
            )
        names = [args.name]
    else:
        names = list(TB2J_ENDPOINTS)

    if args.list:
        list_endpoints()
        return 0
    if args.check:
        check(names)
        return 0
    if args.dry_run:
        dry_run(names, ntasks=args.ntasks, recipe_windows=args.recipe_windows,
                basis=basis, num_bands_extra=args.num_bands_extra)
        return 0
    if args.slurm:
        submit(
            names,
            force=args.rerun,
            ntasks=args.ntasks,
            nodelist=args.nodelist,
            recipe_windows=args.recipe_windows,
            basis=basis,
            geometry_dir=(
                Path(args.geometry_dir).resolve() if args.geometry_dir else None
            ),
            memory=args.memory or ("96G" if args.nodelist == "429pro" else "180G"),
            num_bands_extra=args.num_bands_extra,
        )
        return 0
    if args.local:
        for name in names:
            run_local(
                name,
                force=args.rerun,
                run_id=args.run_id,
                ntasks=args.ntasks,
                recipe_windows=args.recipe_windows,
                basis=basis,
                num_bands_extra=args.num_bands_extra,
            )
        return 0
    if args.name:
        # Bare ``--name X --run-id Y`` (no mode flag): the Slurm job's own
        # dispatch.  ``submit()`` builds exactly this command, so a job that
        # reached the compute node must run the flow in this process.  The old
        # portal's contract is the same (``elif args.name: run_tick(...)``);
        # without this branch every submitted job silently printed ``--help``
        # and exited 0, producing no artifact.
        run_local(
            args.name,
            force=args.rerun,
            run_id=args.run_id,
            ntasks=args.ntasks,
            recipe_windows=args.recipe_windows,
            basis=basis,
            num_bands_extra=args.num_bands_extra,
        )
        return 0

    parser.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
