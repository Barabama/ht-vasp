"""Tests for the initial-moment chain: recipe string -> per-site list -> INCAR.

The failure this guards against is silent.  A MAGMOM string like
``"1*3.0 1*1.0"`` carries counts but no element labels, so it can be expanded
into a list of the right *length* while putting the moments on the wrong
*elements* -- and pymatgen will happily write it.

Two real incidents motivate the tests:

* ``BCC-Cr-Cr-2`` collapsed to 0.001 muB because an element-keyed table turned
  the antiferromagnetic ``1*3.0 1*-3.0`` into ``2*3.0``.
* The archived ``BCC-Cr-Hf-2`` / ``BCC-Cr-Ti-2`` / ``BCC-Cr-Zr-2`` runs put the
  moment on the *second* site regardless of which element sat there, which for
  a ``[Hf, Cr]`` cell means the 3.0 start landed on Hf.
"""

from __future__ import annotations

import gzip
import json

import pytest

import main_w90
from htvasp.tb2j.magmom_source import resolve_initial_moments


def _outcar(path, species, counts, magmom_values):
    """A minimal OUTCAR carrying only what the order check reads."""

    titels = "".join(
        f"   TITEL  = PAW_PBE {element} 07Sep2000\n" for element in species
    )
    body = (
        titels
        + "\n   ions per type =  " + " ".join(str(c) for c in counts) + "\n"
    )
    with gzip.open(path, "wt") as handle:
        handle.write(body)


def _poscar(path, species, counts, fracs):
    lines = ["test", "1.0", " 3.0 0.0 0.0", " 0.0 3.0 0.0", " 0.0 0.0 3.0"]
    lines.append(" ".join(species))
    lines.append(" ".join(str(c) for c in counts))
    lines.append("direct")
    for frac in fracs:
        lines.append(f"  {frac[0]:.6f} {frac[1]:.6f} {frac[2]:.6f}")
    path.write_text("\n".join(lines) + "\n")


def test_moments_follow_the_source_species_order(tmp_path, monkeypatch):
    """The string is written in the source run's POTCAR order, which is checked."""

    endpoint = "TEST-Cr-Hf"
    run_dir = tmp_path / endpoint
    run_dir.mkdir()
    outcar = run_dir / "OUTCAR.gz"
    _outcar(outcar, ["Cr_pv", "Hf_pv"], [1, 1], [3.0, 1.0])
    (run_dir / "magnetic-state.json").write_text(
        json.dumps({"initial_moments": "1*3.0 1*1.0", "source_outcar": str(outcar)})
    )

    monkeypatch.setattr(main_w90, "ENDPOINTS_DIR", tmp_path)
    monkeypatch.setattr(main_w90, "_relaxation_dir", lambda _name: run_dir)

    from pymatgen.core import Lattice, Structure

    structure = Structure(
        Lattice.cubic(3.2), ["Cr", "Hf"], [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]
    )
    assert main_w90.per_site_moments(endpoint, structure) == [3.0, 1.0]


def test_moments_raise_when_the_source_order_disagrees(tmp_path, monkeypatch):
    """Right length, wrong elements -- the one failure a length check misses."""

    endpoint = "TEST-Hf-Cr"
    run_dir = tmp_path / endpoint
    run_dir.mkdir()
    outcar = run_dir / "OUTCAR.gz"
    # Source ran as [Cr, Hf], portal is about to compute [Hf, Cr].
    _outcar(outcar, ["Cr_pv", "Hf_pv"], [1, 1], [3.0, 1.0])
    (run_dir / "magnetic-state.json").write_text(
        json.dumps({"initial_moments": "1*3.0 1*1.0", "source_outcar": str(outcar)})
    )

    monkeypatch.setattr(main_w90, "ENDPOINTS_DIR", tmp_path)
    monkeypatch.setattr(main_w90, "_relaxation_dir", lambda _name: run_dir)

    from pymatgen.core import Lattice, Structure

    structure = Structure(
        Lattice.cubic(3.2), ["Hf", "Cr"], [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]
    )
    with pytest.raises(ValueError, match="was written in the species order"):
        main_w90.per_site_moments(endpoint, structure)


def test_moments_raise_on_length_mismatch(tmp_path, monkeypatch):
    endpoint = "TEST-Len"
    run_dir = tmp_path / endpoint
    run_dir.mkdir()
    outcar = run_dir / "OUTCAR.gz"
    _outcar(outcar, ["Cr_pv"], [1], [3.0])
    (run_dir / "magnetic-state.json").write_text(
        json.dumps({"initial_moments": "1*3.0", "source_outcar": str(outcar)})
    )
    monkeypatch.setattr(main_w90, "ENDPOINTS_DIR", tmp_path)
    monkeypatch.setattr(main_w90, "_relaxation_dir", lambda _name: run_dir)

    from pymatgen.core import Lattice, Structure

    structure = Structure(
        Lattice.cubic(3.2), ["Cr", "Cr"], [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]
    )
    with pytest.raises(ValueError, match="different cell"):
        main_w90.per_site_moments(endpoint, structure)


def test_incar_fallback_reads_order_from_the_same_directory(tmp_path, monkeypatch):
    """A failed DFPT-QHA run has no magnetic-state.json, only the INCAR."""

    endpoint = "TEST-Incar"
    run_dir = tmp_path / endpoint
    run_dir.mkdir()
    with gzip.open(run_dir / "INCAR.gz", "wt") as handle:
        handle.write("ISPIN = 2\nMAGMOM = 1*3.0 3*1.0\n")
    _poscar(
        run_dir / "POSCAR",
        ["Cr", "Zr"],
        [1, 3],
        [(0.0, 0.0, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)],
    )

    monkeypatch.setattr(main_w90, "ENDPOINTS_DIR", tmp_path)
    monkeypatch.setattr(main_w90, "_relaxation_dir", lambda _name: run_dir)

    from pymatgen.core import Lattice, Structure

    structure = Structure(
        Lattice.cubic(4.4),
        ["Cr", "Zr", "Zr", "Zr"],
        [
            (0.0, 0.0, 0.0),
            (0.0, 0.5, 0.5),
            (0.5, 0.0, 0.5),
            (0.5, 0.5, 0.0),
        ],
    )
    assert main_w90.per_site_moments(endpoint, structure) == [3.0, 1.0, 1.0, 1.0]


def test_missing_sources_return_none(tmp_path, monkeypatch):
    """No magnetic-state.json and no INCAR: the caller falls back to the table."""

    endpoint = "TEST-None"
    run_dir = tmp_path / endpoint
    run_dir.mkdir()
    monkeypatch.setattr(main_w90, "ENDPOINTS_DIR", tmp_path)
    monkeypatch.setattr(main_w90, "_relaxation_dir", lambda _name: run_dir)

    from pymatgen.core import Lattice, Structure

    structure = Structure(
        Lattice.cubic(3.2), ["Cr", "Cr"], [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]
    )
    assert main_w90.per_site_moments(endpoint, structure) is None


# --------------------------------------------------------------------------
# The resolver that decides between an element table and a per-site list
# --------------------------------------------------------------------------
def test_resolver_uses_the_element_table_when_every_site_agrees():
    resolved = resolve_initial_moments(["Hf", "Cr"])
    assert resolved["mode"] == "element"
    assert resolved["magmom"] == {"Cr": 3.0, "Hf": 1.0}


def test_resolver_keeps_a_per_site_list_for_an_antiferromagnet():
    """An element table expands *Cr* to 2*3.0 and can never reach a staggered state."""

    resolved = resolve_initial_moments(["Cr", "Cr"], [3.0, -3.0])
    assert resolved["mode"] == "site"
    assert resolved["magmom"] == [3.0, -3.0]
    # The table must not be present alongside the list.
    assert not isinstance(resolved["magmom"], dict)


def test_resolver_rejects_a_length_mismatch():
    with pytest.raises(ValueError, match="per-site moments"):
        resolve_initial_moments(["Cr", "Cr"], [3.0])


def test_resolver_rejects_an_element_absent_from_the_table():
    with pytest.raises(KeyError, match="no initial magnetic moment"):
        resolve_initial_moments(["Xx"])