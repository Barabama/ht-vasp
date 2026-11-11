"""TB2J Input Set Generator - VASP inputs for SCF + Wannier90 magnetic exchange."""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

from atomate2.vasp.sets.base import VaspInputGenerator
from pymatgen.core import Structure
from pymatgen.io.vasp import Kpoints
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from htvasp.tb2j.magmom_source import assert_single_magmom_source

if TYPE_CHECKING:
    from pymatgen.io.vasp import VaspInput

log = logging.getLogger(__name__)

# Number of Wannier orbitals assumed per atom (s + p + d = 1 + 3 + 5).
# Validated for 3d magnetic systems: NUM_WANN = n_atoms * 9.
ORBITALS_PER_ATOM = 9

# Wannier90-interface INCAR settings (from verified submit_tb2j.sh INCAR_W90).
# These are merged into the INCAR on top of the inherited user_incar_settings,
# so a user may still override any of them. NUM_WANN / NBANDS are set
# dynamically in get_input_set().
W90_INCAR_DEFAULTS: dict[str, Any] = {
    "LWANNIER90": True,  # run the Wannier90 interface inside VASP
    "LWANNIER90_RUN": True,  # execute wannier90.x from VASP
    "LWRITE_MMN_AMN": True,  # write overlap/projection files for TB2J
    "KPAR": 1,  # Wannier90 interface requires KPAR = 1
    "LREAL": False,  # reciprocal-space projections
    "NSW": 0,  # static SCF only
    "IBRION": -1,  # static SCF only
    "NELM": 200,
    "LORBIT": 11,
}


@dataclass
class Tb2jInputSetGenerator(VaspInputGenerator):
    """Generator for SCF + Wannier90 input sets feeding a TB2J exchange run.

    Inherits from :class:`VaspInputGenerator` for atomate2 compatibility. The
    ``get_input_set`` override injects the Wannier90-interface INCAR keys
    (LWANNIER90, KPAR=1, NUM_WANN, NBANDS, ...) and passes the ``wannier90.win``
    body through the INCAR ``WANNIER90_WIN`` tag so VASP's Wannier90 interface
    picks up the explicit orbital projections (VASP's auto-generated win lacks
    ``begin projections`` and fails with "No projection mode").

    The tag, not a pre-written ``wannier90.win`` file, on purpose: a non-empty
    ``wannier90.win`` on disk with no ``WANNIER90_WIN`` tag puts the interface in
    *legacy mode* (VASP 6.4.3 ``mlwf.F:308-311``), which disables VASP's own win
    writer and with it ``LWANNIER90_AUTO_WINDOW``.  With the tag present VASP
    writes the win itself, keeps our ``dis_win_*`` / ``dis_froz_min`` /
    projections, and may override ``dis_froz_max``.

    Args:
        moments: Per-site initial moments, one per POSCAR site, in the SAME
            order as the structure handed to ``get_input_set``.  When set they
            are attached to the symmetrized structure as a ``magmom`` site
            property, which pymatgen turns into the INCAR ``MAGMOM`` -- so an
            antiferromagnetic start (``[3.0, -3.0]``) survives.  Leave it None
            to fall back to the element-keyed ``MAGMOM`` in
            ``user_incar_settings``; note that the element-keyed dict cannot
            express AFM order at all, because both sites of a Cr-Cr cell share
            one element.
        elements: Magnetic elements used for the TB2J ``--elements`` flag and,
            when no structure is available, as the fallback projection list.
        num_wann: Number of Wannier orbitals. If None, auto-derived as
            ``n_atoms * ORBITALS_PER_ATOM`` (9 orbitals per spd atom).
        num_bands_extra: Extra bands above num_wann before the NPAR rounding
            (``nbands_min = num_wann + this``, see ``get_num_bands``).
        ntasks: Number of MPI ranks the SCF runs on. With KPAR=1 and NCORE=1
            (forced by the Wannier90 interface) VASP uses ``NPAR = NTASKS`` and
            checks that NBANDS is divisible by NPAR, silently bumping it to the
            next multiple otherwise. NBANDS is therefore pre-rounded to a
            multiple of ``ntasks`` so the INCAR NBANDS always equals the
            wannier90.win ``num_bands`` (no ``The number of bands has been
            changed`` drift / win mismatch).
        kpoints_grid: Explicit k-mesh grid for the Wannier90 SCF. Wannier90
            requires an explicit, isotropic k-mesh (the atomate2 auto-kspacing /
            reciprocal-density mesh can be non-isotropic and fails with
            ``kmesh_get_bvector: Not enough bvectors found``). Defaults to the
            verified 8x8x8 Gamma-centered grid from ``tb2j_test/SER-Co/W90``.
    """

    moments: list[float] | None = None
    elements: list[str] = field(default_factory=list)
    num_wann: int | None = None
    num_bands_extra: int = 20
    ntasks: int = 32
    # NOTE: not named `kpoints` - the base VaspInputSet exposes a read-only
    # `kpoints` property (generates the KPOINTS file via kpoints_updates). A
    # dataclass field with that name would shadow it with a plain tuple.
    kpoints_grid: tuple = (8, 8, 8)
    # Disentanglement budget.  wannier90's defaults are dis_num_iter=200 and
    # dis_conv_tol=1e-10, and 200 is not enough for these cells: all 44 archived
    # endpoints hit the cap at 200.  An offline replay sweep over the pool
    # (44 endpoints x 2 spins, scripts/w90/w90sweep.py) showed 2000 / 1e-6
    # converges 81/88 channels and 39/44 endpoints, with a median of only 192
    # iterations -- so 2000 is headroom, not the typical cost.
    #: Disentanglement windows, in eV.  The defaults are the archived recipe
    #: that produced the 44 old-pool runs and the first 12 new-pool runs.  They
    #: are NOT a universal optimum: an offline replay sweep over the new-pool
    #: cells (scripts/w90/newpool_w90_sweep.py) showed that
    #:
    #:   * the archived outer window (-50..50) is essentially "everything" and
    #:     is what kept 5 endpoints usable;
    #:   * an E_F-relative outer window (E_F-25 .. E_F+45) destroyed the orbital
    #:     partition on 10/10 channels -- including cells that were correct
    #:     before -- so narrowing the outer window is not a safe knob;
    #:   * anchoring the frozen window on the d manifold
    #:     ([min_k E(num_wann) - 12, min_k E(num_wann)]) fixed a Zr 10/Cr 8 and
    #:     a Hf 28/Cr 8 orbital-partition defect and rescued 3 unconverged
    #:     cells, but regressed FCC-Cr-Al-4 from converged at 868 iterations to
    #:     the 2000-iteration cap.
    #:
    #: So the frozen window is the knob that matters, and it is per-cell: the
    #: right value depends on where the d manifold sits, which the replay sweep
    #: computes from the archived .eig.  Left at the archived values here so a
    #: caller that has not measured its own cell keeps the known-good recipe.
    dis_win_min: float = -50.0
    dis_win_max: float = 50.0
    dis_froz_min: float = -10.0
    dis_froz_max: float = 10.0
    dis_num_iter: int = 2000
    dis_conv_tol: float = 1e-6
    #: Mixing ratio for the disentanglement iterations.  None = wannier90's
    #: default (0.5).  It is a numerical knob, but not a neutral one: on
    #: FCC-Cr-Zr-4 the default 0.5 drifted into a subspace whose TB2J moments
    #: came out with the wrong sign, and 0.7 landed on the right one.
    #:
    #: This field exists because the recipe resolved it and nobody wrote it:
    #: ``Recipe.resolve`` returned ``dis_mix_ratio: 0.7``, ``build_worker``
    #: did ``setattr(generator, "dis_mix_ratio", 0.7)`` -- which on a dataclass
    #: with no such field just attaches an unused attribute -- and the win
    #: writer never emitted the key.  Job 63672 ran at 0.500 while the log said
    #: the recipe was applied.
    dis_mix_ratio: float | None = None

    def __post_init__(self) -> None:
        super().__post_init__()

    @property
    def kpoints_updates(self) -> Kpoints:
        """Override the atomate2 auto k-mesh with an explicit Gamma grid.

        Wannier90 needs an explicit, isotropic k-mesh. The atomate2 default
        (``reciprocal_density`` based, ``auto_kspacing``) produces a symmetry-
        reduced mesh such as 10x10x6 for HCP SER-Co, which breaks the W90
        interface with ``kmesh_get_bvector: Not enough bvectors found``. Returning
        a ``Kpoints`` object from this property makes pymatgen use it directly
        (``kpoints_updates`` accepts a dict or a ``Kpoints`` object) and ensures
        KSPACING is unset in the INCAR (KPOINTS file takes precedence).

        Note: ignored if ``user_kpoints_settings`` is set explicitly.
        """
        return Kpoints.gamma_automatic(kpts=tuple(self.kpoints_grid))

    def get_num_wann(self, structure: Structure | None = None) -> int:
        """Resolve the number of Wannier orbitals.

        Priority: explicit ``num_wann`` > auto ``n_atoms * ORBITALS_PER_ATOM``.

        Args:
            structure: Structure used for auto-derivation.

        Returns:
            Number of Wannier orbitals.
        """
        if self.num_wann is not None:
            return self.num_wann
        if structure is None:
            structure = self.structure
        if structure is None:
            raise ValueError(
                "Cannot derive NUM_WANN: no structure and num_wann not set. "
                "Provide a structure or set num_wann explicitly."
            )
        return len(structure) * ORBITALS_PER_ATOM

    def get_num_bands(self, num_wann: int | None = None) -> int:
        """Resolve NBANDS rounded up to a multiple of NPAR (= NTASKS).

        VASP requires NBANDS to be divisible by NPAR. With the Wannier90
        interface (KPAR=1, NCORE=1) ``NPAR = NTASKS``, and VASP silently bumps
        an indivisible NBANDS up to the next multiple, printing ``number of
        bands changed``. Because wannier90.win ``num_bands`` is a fixed value,
        that drift makes the INCAR NBANDS and the win disagree. Pre-rounding
        here (``NBANDS = ceil((num_wann + num_bands_extra) / ntasks) * ntasks``)
        keeps VASP from changing bands, so the INCAR and the win always match.

        Args:
            num_wann: Number of Wannier orbitals. If None, resolved via
                ``get_num_wann`` (requires an explicit ``num_wann`` or a
                structure).

        Returns:
            NBANDS as the smallest multiple of ``ntasks`` >= num_wann + extra.
        """
        num_wann = self.get_num_wann() if num_wann is None else num_wann
        npar = self.ntasks  # KPAR=1, NCORE=1 -> NPAR = NTASKS
        nbands_min = num_wann + self.num_bands_extra
        return int(math.ceil(nbands_min / npar) * npar)

    def _projection_elements(self, structure: Structure | None = None) -> list[str]:
        """Get element symbols for the win projections in POSCAR site order.

        Args:
            structure: Structure to read element order from.

        Returns:
            List of element symbols (one entry per distinct element, site order).
        """
        if structure is not None:
            seen: list[str] = []
            for site in structure:
                sym = site.species_string
                if sym not in seen:
                    seen.append(sym)
            return seen
        if self.elements:
            return list(self.elements)
        raise ValueError(
            "Cannot build wannier90.win projections: provide a structure or "
            "set the `elements` list."
        )

    @staticmethod
    def _restore_site_order(refined: Structure, original: Structure) -> Structure:
        """Return ``refined`` re-permuted into ``original``'s site order.

        ``SpacegroupAnalyzer.get_refined_structure()`` reorders sites -- it
        iterates species and then the symmetry-equivalent orbits within each
        species, so a POSCAR written as ``Cr Hf`` comes back as ``Hf Cr``.
        Verified on 6 of the 12 admitted endpoints (BCC-Cr-Hf-2, BCC-Cr-Ti-2,
        BCC-Cr-Zr-2, FCC-Cr-Al-4, FCC-Cr-Hf-4, FCC-Cr-Nb-4); the other six
        already agree with the refinement and come back untouched.

        The permutation matters because the site list is the index that every
        per-site quantity hangs off: a per-site ``MAGMOM``, a site index in
        ``site_to_sublattice``, the ``POSCAR`` line a relaxed moment is pasted
        onto.  ``Structure`` equality ignores order, so this is silent.

        Each original site claims the nearest same-species refined site by
        minimum-image distance; a refined site can be claimed only once.  If
        any original site finds no counterpart (the refinement changed the
        cell, not just its order) the refinement is returned as-is -- the
        caller's atom-count guard is the only contract here.

        Site properties (notably ``magmom``) are taken from ``original`` in
        original order.  ``get_refined_structure`` drops them unless asked, and
        the per-site ``magmom`` is what carries an antiferromagnetic start into
        the INCAR; losing it silently turns an AFM endpoint ferromagnetic.
        """
        remaining = list(range(len(refined)))
        order: list[int] = []
        for site in original:
            symbol = site.species_string
            best: tuple[float, int] | None = None
            for index in remaining:
                candidate = refined[index]
                if candidate.species_string != symbol:
                    continue
                distance = refined.lattice.get_distance_and_image(
                    site.frac_coords, candidate.frac_coords
                )[0]
                if best is None or distance < best[0]:
                    best = (distance, index)
            if best is None:
                log.debug(
                    "Cannot restore site order: %s site %s has no counterpart in "
                    "the refined structure; keeping the refined order",
                    symbol,
                    site.frac_coords,
                )
                return refined
            remaining.remove(best[1])
            order.append(best[1])
        site_properties: dict[str, list[Any]] = {
            key: list(original.site_properties[key]) for key in original.site_properties
        }
        for key in refined.site_properties:
            if key not in site_properties:
                site_properties[key] = [
                    refined[index].properties[key] for index in order
                ]
        return Structure(
            refined.lattice,
            [refined[index].species for index in order],
            [refined[index].frac_coords for index in order],
            site_properties=site_properties or None,
            coords_are_cartesian=False,
        )

    def _with_moments(self, structure: Structure) -> Structure:
        """Attach ``self.moments`` as a per-site ``magmom`` property.

        pymatgen's INCAR writer prefers ``site.properties["magmom"]`` over the
        element-keyed ``MAGMOM`` dict, so this is what actually reaches VASP.
        An element-keyed dict cannot express an antiferromagnet: both sites of
        a Cr-Cr cell carry the same element, so ``{"Cr": 3.0}`` gives
        ``2*3.0`` and the SCF relaxes to the ferromagnetic state regardless of
        what the recipe asked for.

        The length is checked rather than broadcast: a silently truncated or
        padded list would put a moment on the wrong site, which is exactly the
        failure mode a per-site start is here to avoid.
        """
        moments = list(self.moments or [])
        if len(moments) != len(structure):
            raise ValueError(
                f"moments has {len(moments)} entries but the structure has "
                f"{len(structure)} sites; per-site moments must be given in "
                "POSCAR site order, one per site"
            )
        tagged = structure.copy()
        tagged.add_site_property("magmom", [float(value) for value in moments])
        return tagged

    def _symmetrize_structure(self, structure: Structure) -> Structure:
        """Snap a near-symmetric lattice to the detected spacegroup symmetry.

        The preceding R3 relaxation can leave a tiny numerical asymmetry in
        the relaxed lattice (e.g. HCP SER-Co at a1.y = -3e-6, angle 120.0001
        deg instead of 120 deg). This is most pronounced when ISYM=0 is left
        in the global INCAR; the Tb2jWorker now forces ISYM=1 for the R3
        relax, but the guard is kept as a safety net for any residual
        numerical noise (and for callers that do not force ISYM=1).
        wannier90's k-mesh setup then splits otherwise-degenerate neighbour
        shells and fails with ``kmesh_get_bvector: Not enough bvectors
        found`` even for the explicit Gamma 8x8x8 grid. Refining to the
        detected spacegroup restores the shell degeneracy (verified: perfect
        hexagonal lattice passes wannier90 kmesh setup for the same grid).

        The refinement is applied only when it preserves the cell (same number
        of sites and same composition); otherwise the structure is used as-is
        so genuinely low-symmetry cells are not altered.

        The symmetry tolerance is escalated (1e-3 -> 2e-2) only when the tight
        tolerance changes the atom count: a tight tolerance can detect a
        spuriously low-symmetry group for a slightly distorted high-symmetry
        cell. E.g. an R3-relaxed BCC Fe cell whose angle gamma drifted from the
        ideal 109.47 deg to 109.89 deg is detected as Fmmm (69) at symprec=1e-3,
        whose conventional cell holds 4 atoms (so the atom-count guard rejects
        it and wannier90 still fails with ``kmesh_get_bvector``). At symprec=2e-2
        the same cell is detected as Im-3m (229), and ``get_refined_structure``
        returns the clean 2-atom cubic conventional BCC cell with all 8 NN
        shells exactly degenerate (verified). The first tolerance that preserves
        the atom count is accepted.

        Args:
            structure: Structure to symmetrize (typically the R3-relaxed one).

        Returns:
            Symmetrized structure, or the input unchanged if no refinement
            preserves the cell.
        """
        for symprec in (1e-3, 5e-3, 1e-2, 2e-2):
            try:
                refined = SpacegroupAnalyzer(
                    structure, symprec=symprec
                ).get_refined_structure()
            except Exception:
                log.debug(
                    f"Spacegroup refinement failed at symprec={symprec}",
                    exc_info=True,
                )
                continue
            if (
                len(refined) != len(structure)
                or refined.composition != structure.composition
            ):
                log.debug(
                    f"Symmetrization at symprec={symprec} would change the cell "
                    f"({len(structure)} -> {len(refined)} sites); trying looser "
                    f"tolerance"
                )
                continue
            if refined.lattice != structure.lattice:
                log.debug(
                    f"Symmetrized lattice (symprec={symprec}): "
                    f"{structure.lattice.abc} / {structure.lattice.angles} -> "
                    f"{refined.lattice.abc} / {refined.lattice.angles}"
                )
            before = [site.species_string for site in structure]
            restored = self._restore_site_order(refined, structure)
            after = [site.species_string for site in restored]
            if before != after:
                log.debug(
                    f"Restored site order after symmetrization at "
                    f"symprec={symprec}: {before} -> {after}"
                )
            return restored
        log.debug("No symmetry refinement preserved the cell; using structure as-is")
        return structure

    def get_wannier90_win_string(
        self,
        structure: Structure | None = None,
        num_wann: int | None = None,
    ) -> str:
        """Generate the ``wannier90.win`` content.

        Template validated on SER-Co / BCC-Co-Ni / FCC-Fe-Mn (submit_tb2j.sh).
        ``dis_num_iter`` / ``dis_conv_tol`` are always written explicitly: they
        used to be left at wannier90's defaults (200 / 1e-10), which no endpoint
        in the pool converges under.

        Args:
            structure: Structure used for projection order and num_wann derivation.
            num_wann: Explicit num_wann override (else resolved via get_num_wann).

        Returns:
            wannier90.win file content as a string.
        """
        num_wann = self.get_num_wann(structure) if num_wann is None else num_wann
        # NBANDS pre-rounded to a multiple of NPAR (= ntasks) so VASP never
        # changes it, keeping win num_bands identical to the INCAR NBANDS.
        num_bands = self.get_num_bands(num_wann)
        elements = self._projection_elements(structure)

        lines = [
            f"num_wann = {num_wann}",
            f"num_bands = {num_bands}",
            f"dis_win_min = {self.dis_win_min:g}",
            f"dis_win_max = {self.dis_win_max:g}",
            f"dis_froz_min = {self.dis_froz_min:g}",
            f"dis_froz_max = {self.dis_froz_max:g}",
            f"dis_num_iter = {self.dis_num_iter}",
            f"dis_conv_tol = {self.dis_conv_tol:g}",
        ]
        if self.dis_mix_ratio is not None:
            lines.append(f"dis_mix_ratio = {self.dis_mix_ratio:g}")
        lines += [
            "begin projections",
        ]
        lines.extend(f"{el}: s,p,d" for el in elements)
        lines.extend(
            [
                "end projections",
                "write_hr = .true.",
                "write_xyz = .true.",
                "",
            ]
        )
        return "\n".join(lines)

    def get_input_set(
        self,
        structure: Structure | None = None,
        prev_dir: str | Path | None = None,
        potcar_spec: bool = False,
    ) -> VaspInput:
        """Get the VASP input set for an SCF + Wannier90 calculation.

        Merges the Wannier90-interface INCAR defaults with ``user_incar_settings``
        (user settings win) and carries the ``wannier90.win`` body in the INCAR
        ``WANNIER90_WIN`` tag.  No file is written here: VASP generates
        ``wannier90.win`` itself once the tag is present (see class docstring).

        Args:
            structure: Input structure.
            prev_dir: Previous calculation directory.
            potcar_spec: Use POTCAR.spec symbols instead of POTCAR files.

        Returns:
            VaspInput with the Wannier90 INCAR settings applied.
        """
        if structure is None:
            structure = self.structure
        # The k-mesh setup needs the symmetrized cell (see
        # _symmetrize_structure).  get_wannier90_win_string applies it itself
        # so the win is always built from the symmetrized cell; symmetrization
        # is idempotent, so the second call just returns its input.
        sym_structure = self._symmetrize_structure(structure)
        self.symmetrized_structure = sym_structure
        if self.moments is not None:
            sym_structure = self._with_moments(sym_structure)
        num_wann = self.get_num_wann(sym_structure)

        win_string = self.get_wannier90_win_string(structure=sym_structure, num_wann=num_wann)
        base_settings = dict(self.user_incar_settings)
        if self.moments is not None:
            # pymatgen's MAGMOM writer checks the element-keyed dict FIRST and
            # only falls back to site.properties["magmom"] when the dict has no
            # truthy entry for that element.  Leaving the dict in place would
            # therefore override the per-site list it is meant to replace.
            base_settings.pop("MAGMOM", None)

        # The two representations must never coexist.  With a per-site list the
        # dict is gone (above); with a dict, reject a list built through any
        # other route, because pymatgen would silently prefer the dict and put a
        # ferromagnetic start on an antiferromagnetic recipe.
        assert_single_magmom_source(
            {"MAGMOM": base_settings.get("MAGMOM", self.user_incar_settings.get("MAGMOM"))}
        )

        merged_incar = {
            **W90_INCAR_DEFAULTS,
            **base_settings,
            "NUM_WANN": num_wann,
            "NBANDS": self.get_num_bands(num_wann),
            # Quoted: VASP reads everything between the quotes as one multi-line
            # string (PROCESS_INCAR).  num_wann / num_bands lines are filtered
            # out again by VASP's FILTER_WIN_FILE, which writes its own.
            "WANNIER90_WIN": '"' + win_string.rstrip("\n") + '"',
        }
        original = self.user_incar_settings
        self.user_incar_settings = merged_incar
        try:
            input_set = super().get_input_set(
                structure=sym_structure,
                prev_dir=prev_dir,
                potcar_spec=potcar_spec,
            )
        finally:
            # restore so repeated calls always recompute NUM_WANN / NBANDS
            self.user_incar_settings = original

        log.debug(
            f"wannier90.win body sent via WANNIER90_WIN (num_wann={num_wann}, "
            f"num_bands={self.get_num_bands(num_wann)}, "
            f"projections={self._projection_elements(sym_structure)})"
        )

        return input_set
