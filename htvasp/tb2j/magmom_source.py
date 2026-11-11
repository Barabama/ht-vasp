"""How the initial magnetic moments reach the INCAR, and the guard that makes
it unambiguous.

Background
----------
pymatgen writes ``MAGMOM`` in ``VaspInputSet.incar`` with a precedence that is
easy to get wrong:

* ``user_incar_settings["MAGMOM"]`` -- a ``{element: moment}`` dict -- is
  consulted FIRST, per site, and only falls back when the element has no truthy
  entry;
* otherwise ``site.properties["magmom"]`` is used.

This file also documents the consequence: an element-keyed table is both more
permissive and a trap.

The route we now enforce
-------------------------
``MAGMOM_BY_ELEMENT`` is the project table.  For "same element, same start"
cells it travels as ``GLOBAL_INCAR["MAGMOM"]`` -- i.e. as the dict.

A recipe that needs a site-dependent start (AFM, an inequivalent sublattice)
goes as ``moments=``.  When one is given it is the ONLY source: the generator
drops the dict, so the two can never both be in effect.  That removes the silent
override which would otherwise put a ferromagnetic ``2*3.0`` on a cell whose
recipe asks for ``1*3.0 1*-3.0``.
"""

from __future__ import annotations

from typing import Any, Sequence

from htvasp.model.magmom import MAGMOM_BY_ELEMENT


def resolve_initial_moments(
    species: Sequence[str],
    per_site: Sequence[float] | None = None,
    *,
    element_table: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Decide which MAGMOM representation a cell should carry.

    Exactly one of two representations comes out, never both:

    ``{"mode": "element", "magmom": {element: moment}}``
        Every site of an element shares a start (B2/L1_2 ordered endmembers).
        Derived from ``MAGMOM_BY_ELEMENT``, so it cannot drift.

    ``{"mode": "site", "magmom": [m0, m1, ...]}``
        A site already carries its own start, e.g. an antiferromagnetic order
        or a sublattice that is inequivalent to other sites of the same
        element.  The list is returned instead of the table -- never both --
        because pymatgen would otherwise prefer the dict and silently restore
        the ferromagnetic start.
    """

    table = element_table if element_table is not None else MAGMOM_BY_ELEMENT
    elements = [str(s) for s in species]
    missing = sorted({element for element in elements if element not in table})
    if missing:
        raise KeyError(
            f"no initial magnetic moment for {missing}; add it to "
            "htvasp.model.magmom.MAGMOM_BY_ELEMENT (or pass a per-site list)"
        )

    if per_site is None:
        return {
            "mode": "element",
            "magmom": {element: table[element] for element in sorted(set(elements))},
            "source": "htvasp.model.magmom",
        }

    if len(per_site) != len(elements):
        raise ValueError(
            f"per-site moments has {len(per_site)} entries but the cell has "
            f"{len(elements)} sites"
        )

    by_element: dict[str, set[float]] = {}
    for element, moment in zip(elements, per_site):
        by_element.setdefault(element, set()).add(float(moment))
    return {
        "mode": "site",
        "magmom": [float(moment) for moment in per_site],
        "source": "recipe",
        # Diagnostic: a site list that happens to give every site of an element
        # the same value carries no more information than the element table.
        "constant_elements": sorted(
            element for element, values in by_element.items() if len(values) == 1
        ),
    }


def assert_single_magmom_source(incar: dict[str, Any], *, allow_absent: bool = True) -> None:
    """Fail if an INCAR could receive MAGMOM from two places at once.

    Used by the generator right before the INCAR is merged: with a per-site
    list in ``moments``, an element dict left in ``user_incar_settings`` would
    win and put a ferromagnetic start on an antiferromagnetic recipe.
    """

    has_dict = isinstance(incar.get("MAGMOM"), dict)
    has_list = isinstance(incar.get("MAGMOM"), (list, tuple))
    if has_dict and has_list:
        raise ValueError(
            "INCAR carries MAGMOM as both an element table and a per-site list; "
            "pymatgen prefers the table, so the per-site start would be silently "
            "dropped"
        )
    if allow_absent:
        return


__all__ = ["assert_single_magmom_source", "resolve_initial_moments"]
