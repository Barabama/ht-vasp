"""Recovering the relaxed cell from an OUTCAR alone.

Several archived endpoints (the B5070 mirror in particular) keep only
``INCAR.gz`` + ``OUTCAR.gz`` in their relaxation directory.  The magnetic-state
evidence came from those OUTCARs, so the geometry has to be read from the same
file or the J parameters would belong to a different cell than the moment.

These tests pin the two things that silently go wrong in such a parser: the
lattice rows must be read row-major (unlike the wannier90 ``.chk``, which is
column-major), and the POTCAR label must lose its variant suffix
(``Cr_pv`` -> ``Cr``) or pymatgen rejects the species.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from htvasp.utils.outcar_structure import (
    species_from_outcar,
    structure_from_outcar,
)

ROOT = Path(__file__).resolve().parents[1]

#: One BCC and one L1_2 OUTCAR, both geometry-only (no CONTCAR archived).
CASES = [
    (
        "data/remote/B5070/data/endpoints/BCC-Cr-Cr-2/dfpt-qhaflow/runs/"
        "dfpt-qha-51d09ea96b88d43d3e00/1-EOS_equilibrium_relaxation/OUTCAR.gz",
        {"Cr": 2},
        (2.871089009, 2.871089009, 2.871089009),
    ),
    (
        "data/remote/B5070/data/endpoints/FCC-Nb-Cr-4/dfpt-qhaflow/runs/"
        "dfpt-qha-236f848959e036d3f234/1-EOS_equilibrium_relaxation/OUTCAR.gz",
        {"Nb": 1, "Cr": 3},
        (3.8015, 3.8015, 3.8015),
    ),
]


def _case(path: str):
    full = ROOT / path
    if not full.is_file():
        pytest.skip(f"archived OUTCAR not present: {path}")
    return full


@pytest.mark.parametrize("path,expected,abc", CASES)
def test_structure_from_outcar(path, expected, abc):
    structure = structure_from_outcar(_case(path))

    counts: dict[str, int] = {}
    for site in structure:
        counts[str(site.specie)] = counts.get(str(site.specie), 0) + 1
    assert counts == expected

    for got, want in zip(structure.lattice.abc, abc):
        assert abs(got - want) < 1e-4, (structure.lattice.abc, abc)

    # Cubic: the row-major vs column-major misreading would leave this exact,
    # so the L1_2 case additionally checks that the cell is still cubic after
    # a non-trivial site pattern was parsed.
    assert structure.lattice.angles == pytest.approx((90.0, 90.0, 90.0), abs=1e-4)


def test_species_variant_suffix_is_stripped(tmp_path):
    """``Cr_pv`` must become ``Cr``; ``Nb_pv`` is a real pool variant."""

    outcar = tmp_path / "OUTCAR"
    outcar.write_text(
        "   TITEL  = PAW_PBE Cr_pv 07Sep2000\n"
        "   TITEL  = PAW_PBE Nb_pv 07Sep2000\n"
        "   ions per type =               1   1\n"
    )
    assert species_from_outcar(outcar.read_text()) == [("Cr", 1), ("Nb", 1)]


def test_missing_blocks_raise(tmp_path):
    outcar = tmp_path / "OUTCAR"
    outcar.write_text("nothing useful here\n")
    with pytest.raises(ValueError, match="marker"):
        structure_from_outcar(outcar)


def test_reads_gzipped_and_plain(tmp_path):
    body = (
        "   TITEL  = PAW_PBE Cr_pv 07Sep2000\n"
        "   ions per type =               1\n"
        "direct lattice vectors                 reciprocal lattice vectors\n"
        "     2.000000000  0.000000000  0.000000000     0.5 0.0 0.0\n"
        "     0.000000000  2.000000000  0.000000000     0.0 0.5 0.0\n"
        "     0.000000000  0.000000000  2.000000000     0.0 0.0 0.5\n"
        "POSITION                                       TOTAL-FORCE (eV/Angst)\n"
        " -------------------------------------------------------------------\n"
        "      0.00000      0.00000      0.00000       0.0 0.0 0.0\n"
        " -------------------------------------------------------------------\n"
    )
    plain = tmp_path / "OUTCAR"
    plain.write_text(body)
    packed = tmp_path / "OUTCAR.gz"
    with gzip.open(packed, "wt") as handle:
        handle.write(body)

    from_plain = structure_from_outcar(plain)
    from_gz = structure_from_outcar(packed)
    assert from_plain.lattice.abc == from_gz.lattice.abc == (2.0, 2.0, 2.0)
    assert [str(s.specie) for s in from_plain] == ["Cr"]
