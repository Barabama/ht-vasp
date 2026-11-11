"""Single source of truth for initial magnetic moments (MAGMOM).

Every production entry point in this repository (QHA, DFPT-QHA, SQS-mixing,
Wannier90, spin screening) must read its initial moments from here.  Before
this module existed the table was copy-pasted into five scripts, and the copies
had already drifted apart:

* ``main_w90.py`` forced every non-Cr pool element to ``0.0``;
* ``main_sqs.py`` carried no MAGMOM at all, so VASP fell back to its own
  default of 1.0 muB on *every* atom (``reader.F``: ``AINI=1``);
* ``scripts/sqs_controlled_rerun.py`` hard-coded ``{"Al": 0.0, "Nb": 0.0}``.

Values are initial guesses only -- they do not assert the magnetic ground
state.  They exist so that a magnetic solution is reachable at all: starting
from zero lets a magnetic system converge to a non-magnetic local minimum.  The
measured cost of getting this wrong is large: B2 Al-Cr converges 283.7 meV/atom
too high from a zero start, and BCC-Cr-Cr-2 converged to 0.001 muB from an
element-keyed ferromagnetic start, which made its TB2J J values meaningless.

For antiferromagnetic orders an element-keyed table cannot work at all: pymatgen
expands ``{"Cr": 3.0}`` to ``2*3.0``, which is a ferromagnetic start and can
never reach a staggered solution.  Use a per-site ``magmom`` list for those, and
let it win over this table (pymatgen's INCAR writer prefers
``site.properties["magmom"]``).
"""

from __future__ import annotations

#: Initial moment per element, in mu_B.  Ordered as a plain dict so callers can
#: pass it straight into ``user_incar_settings["MAGMOM"]``.
MAGMOM_BY_ELEMENT: dict[str, float] = {
    "Al": 1.0,
    "Co": 3.0,
    "Cr": 3.0,
    "Cu": 5.0,
    "Fe": 5.0,
    "Hf": 1.0,
    "Mn": 5.0,
    "Mo": 3.0,
    "Nb": 3.0,
    "Ni": 2.0,
    "Re": 1.0,
    "Ta": 3.0,
    "Ti": 3.0,
    "V": 3.0,
    "W": 3.0,
    "Zr": 1.0,
}

#: The seven elements of the current endmember pool (Al-Cr-Hf-Nb-Ta-Ti-Zr).
POOL_ELEMENTS: tuple[str, ...] = ("Al", "Cr", "Hf", "Nb", "Ta", "Ti", "Zr")


def magmom_table(elements: set[str] | tuple[str, ...] | None = None) -> dict[str, float]:
    """Return the initial-moment table, optionally restricted to ``elements``.

    Raises ``KeyError`` for an element that has no entry rather than silently
    emitting a zero: a missing element means the recipe is wrong, not that the
    element is non-magnetic.
    """

    if elements is None:
        return dict(MAGMOM_BY_ELEMENT)
    missing = sorted(set(map(str, elements)) - set(MAGMOM_BY_ELEMENT))
    if missing:
        raise KeyError(
            f"no initial magnetic moment for {missing}; add it to "
            f"{__name__}.MAGMOM_BY_ELEMENT"
        )
    return {str(element): MAGMOM_BY_ELEMENT[str(element)] for element in elements}


def missing_moments(elements: set[str] | tuple[str, ...]) -> list[str]:
    """Elements in ``elements`` that have no entry in the table."""

    return sorted(set(map(str, elements)) - set(MAGMOM_BY_ELEMENT))


def staggered_moments(
    species: list[str],
    *,
    magnetic_element: str = "Cr",
    moment: float = 3.0,
) -> list[float]:
    """Per-site list staggering ``moment`` by site index on ``magnetic_element``.

    Site order is the convention the spin screen used (``main_spin_screen.py``)
    and the one the archive records for BCC-Cr-Cr-2 / SER-Cr-1, so a
    relaxation started this way begins from the state that was measured lowest.
    """

    return [
        (moment if index % 2 == 0 else -moment)
        if element == magnetic_element
        else 0.0
        for index, element in enumerate(map(str, species))
    ]


__all__: list[str] = [
    "MAGMOM_BY_ELEMENT",
    "POOL_ELEMENTS",
    "magmom_table",
    "missing_moments",
    "staggered_moments",
]
