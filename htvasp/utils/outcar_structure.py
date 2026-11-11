"""Recover the final structure from a VASP ``OUTCAR`` alone.

Why this exists
---------------
Several archived runs (the ``data/remote/B5070`` mirror and the BCC-Cr-*
endpoints) carry only ``INCAR.gz`` + ``OUTCAR.gz`` in their
``1-EOS_equilibrium_relaxation`` directory -- no ``CONTCAR``, no ``POSCAR``.
The magnetic-state evidence for those endpoints was extracted from those
OUTCARs, so the same file is the authoritative record of the relaxed cell.

pymatgen's ``Outcar`` parses energies, magnetizations and Drift, but not the
final geometry, so the two blocks are read directly:

* ``direct lattice vectors`` -- the last occurrence holds the final cell.  Note
  the rows are lattice vectors, so the 3x3 block is read row-major (this is
  NOT the column-major trap that the wannier90 ``.chk`` file has).
* ``POSITION ... TOTAL-FORCE`` -- the last occurrence holds the final
  fractional-free Cartesian positions, in Angstrom, in POTCAR species order.

Species are taken from ``TITEL`` (``PAW_PBE Cr_pv ...`` -> ``Cr``) and the
per-species counts from the last ``ions per type`` line.  POTCAR variant
suffixes (``_pv``, ``_sv``, ``_h``, ``3``, ``2``) are stripped because a
pymatgen ``Structure`` names species by element, not by POTCAR label.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

from pymatgen.core import Structure

__all__ = ["read_outcar_text", "structure_from_outcar", "species_from_outcar"]

#: POTCAR label suffixes that are not part of the element symbol.
_VARIANT_SUFFIX = re.compile(r"(_pv|_sv|_h|\d+)$")


def read_outcar_text(path: str | Path) -> str:
    """Read an ``OUTCAR`` or ``OUTCAR.gz`` as text."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", errors="replace") as handle:
            return handle.read()
    return path.read_text(errors="replace")


def species_from_outcar(text: str) -> list[tuple[str, int]]:
    """``[(element, count), ...]`` in POTCAR order, e.g. ``[("Cr", 1), ("Hf", 1)]``."""

    raw = [_VARIANT_SUFFIX.sub("", label) for label in re.findall(r"TITEL\s*=\s*PAW_\w+\s+(\S+)", text)]
    counts_match = None
    for counts_match in re.finditer(r"ions per type\s*=\s*((?:\s+\d+)+)", text):
        pass  # keep the last
    if counts_match is None:
        raise ValueError("no 'ions per type' line in the OUTCAR")
    counts = [int(value) for value in counts_match.group(1).split()]

    # TITEL appears once per species in POTCAR order, but a spin-polarised
    # OUTCAR repeats the whole POTCAR for the down channel, so take the first
    # len(counts) distinct labels in order.
    ordered: list[str] = []
    for label in raw:
        if label not in ordered:
            ordered.append(label)
    if len(ordered) != len(counts):
        raise ValueError(
            f"TITEL lists {len(ordered)} species {ordered} but 'ions per type' "
            f"lists {len(counts)} counts {counts}"
        )
    return list(zip(ordered, counts))


def _last_block(text: str, marker: str) -> str:
    index = text.rfind(marker)
    if index < 0:
        raise ValueError(f"marker {marker!r} not found in the OUTCAR")
    return text[index:]


def structure_from_outcar(path: str | Path) -> Structure:
    """Rebuild the final (relaxed) structure from an OUTCAR."""

    text = read_outcar_text(path)

    lattice_block = _last_block(text, "direct lattice vectors")
    vectors: list[list[float]] = []
    for line in lattice_block.splitlines()[1:]:
        parts = line.split()
        if len(parts) >= 6:
            try:
                vectors.append([float(parts[0]), float(parts[1]), float(parts[2])])
            except ValueError:
                continue
        if len(vectors) == 3:
            break
    if len(vectors) != 3:
        raise ValueError(f"could not read 3 lattice vectors from {path}")

    position_block = _last_block(text, "POSITION")
    coords: list[list[float]] = []
    total = sum(count for _, count in species_from_outcar(text))
    started = False
    for line in position_block.splitlines():
        if line.strip().startswith("---"):
            if started:
                break
            started = True
            continue
        if not started:
            continue
        parts = line.split()
        if len(parts) >= 3:
            try:
                coords.append([float(parts[0]), float(parts[1]), float(parts[2])])
            except ValueError:
                continue
        if len(coords) == total:
            break
    if len(coords) != total:
        raise ValueError(f"read {len(coords)} positions, expected {total} from {path}")

    species: list[str] = []
    for element, count in species_from_outcar(text):
        species.extend([element] * count)

    return Structure(
        lattice=vectors,
        species=species,
        coords=coords,
        coords_are_cartesian=True,
    )
