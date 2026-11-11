"""Experimental overrides for a Wannier90 basis, carried on the command line.

Why these are not part of the recipe file
-----------------------------------------
``data/endpoints/<name>/tb2j-recipe.json`` records what a *validated* endpoint
uses.  ``WannierBasisOverrides`` is the opposite: a one-off change applied to
test a hypothesis before anything is written to a recipe.

Conflating them would let an untested idea leak into a declared recipe.  Keeping
the override separate means an experiment is always visible in the command
line (and therefore in the Slurm record) and can never be mistaken for the
endpoint's settled configuration.

Two knobs, both from the VASP wiki
---------------------------------
``--isym``
    The W90 SCF uses ``ISYM = 0`` because wannier90 needs the full-BZ k-grid and
    ``ISYM = 1`` compresses it (and trips ``mkpoints_change.F:794`` on
    high-symmetry cells).  ``ISYM = 0`` also switches OFF charge-density and
    force symmetrisation, so symmetry-equivalent sites are free to diverge --
    which is what the ``symmetry_gate`` catches on 5 endpoints (up to 1.076 muB
    between three equivalent Cr).  The wiki documents ``ISYM = 2`` as a cheaper
    symmetrisation than 1; whether it also keeps the full k-grid is exactly what
    this override exists to measure.

``--lsdm`` (``LSCDM``)
    The selected-columns-of-the-density-matrix method: a ONE-SHOT SVD
    Wannierisation with no iterative disentanglement, so there is no
    basin-of-attraction to fall into.  That is the failure mode this project
    spent weeks fighting -- FCC-Cr-Zr-4's archived basis had the LOWEST
    ``Omega_I`` (33.48) and the worst partition.  Requires
    ``dis_num_iter = 0``, otherwise wannier90's disentanglement overwrites the
    SCDM result (VASP wiki, "Constructing Wannier orbitals": "When using the
    SCDM method together with Wannier90, it is recommended to set
    ``dis_num_iter = 0``").
"""

from __future__ import annotations

from dataclasses import dataclass

#: ``ISYM`` values this portal is willing to run.  0 and 2 are the two that keep
#: every k-point; 1 compresses the mesh and 3 is for hybrid functionals.
ALLOWED_ISYM = (0, 2)

#: SCDM cutoff function, from the VASP wiki defaults.  ``erfc`` with
#: ``sigma = 0.1`` eV is the documented starting point; a wider ``sigma`` gives
#: the SVD more freedom to accommodate the Bloch states.
DEFAULT_CUTOFF_TYPE = "erfc"
DEFAULT_CUTOFF_SIGMA = 0.1

#: Whether this VASP build accepts the ``CUTOFF_*`` tags at all.
#:
#: MEASURED, and it is not a matter of opinion.  ``vasp.6.4.3 19Mar24`` (the
#: deploy used here) aborts on ``CUTOFF_MU`` with
#: ``Error reading item CUTOFF_MU from file INCAR.  Error code was IERR= 5``.
#: Job 63673 died exactly there -- in the W90 step, not the relaxation, so the
#: W90 interface does not make the tag acceptable either.  The earlier SCDM
#: runs (``w90np-20261109T065705Z``, ``...T121141Z``, ``...T121446Z``) set only
#: ``LSCDM`` and ran fine.
#:
#: The VASP wiki snapshot this project ships documents ``CUTOFF_MU`` /
#: ``CUTOFF_SIGMA`` / ``CUTOFF_TYPE`` without any version note, so the snapshot
#: cannot tell us which release introduced them.  Trust the binary.
CUTOFF_TAGS_SUPPORTED = False


@dataclass(frozen=True)
class WannierBasisOverrides:
    """One-off changes to how the Wannier basis is built."""

    #: ``ISYM`` for the W90 SCF step.  None keeps the portal default (0).
    isym: int | None = None
    #: Enable SCDM (``LSCDM = .TRUE.``).
    lscdm: bool = False
    #: SCDM cutoff function and broadening; None keeps the VASP defaults.
    cutoff_type: str | None = None
    cutoff_sigma: float | None = None
    #: SCDM cutoff position in eV.  ``None`` keeps VASP's default, which is
    #: ``0.8 * (the Fermi level a system with NUM_WANN occupied orbitals would
    #: have)`` -- NOT the self-consistent E_F (VASP wiki, CUTOFF_MU).  For
    #: BCC-Cr-Hf-2 that default evaluates to ~10.7 eV against a real E_F of
    #: 5.31 eV, i.e. the erfc edge sits inside the d manifold.  Worth testing
    #: because that edge is what decides which states SCDM is allowed to use.
    #:
    #: NOT yet a demonstrated cause of anything: the one SCDM run so far
    #: (w90np-20261109T065705Z-9ff8673265) selected bands 1-18, which is the
    #: correct s,p,d manifold for this cell (Cr_pv 12 + Hf_pv 10 = 22 electrons:
    #: six semicore p bands at -38/-24 eV plus twelve valence bands).  That run
    #: failed on the orbital PARTITION (Cr 10 / Hf 8), not on band selection.
    cutoff_mu: float | None = None

    def __post_init__(self) -> None:
        if self.isym is not None and self.isym not in ALLOWED_ISYM:
            raise ValueError(
                f"--isym {self.isym} is not allowed: this portal only runs "
                f"{ALLOWED_ISYM}.  ISYM=1 compresses the k-mesh wannier90 needs "
                "and can trip mkpoints_change.F:794; ISYM=3 is for hybrids."
            )
        if self.cutoff_sigma is not None and not 0.0 < self.cutoff_sigma <= 5.0:
            raise ValueError(
                f"--cutoff-sigma {self.cutoff_sigma} is outside (0, 5] eV"
            )
        if self.cutoff_mu is not None and self.cutoff_mu <= -50.0:
            raise ValueError(
                f"--cutoff-mu {self.cutoff_mu} is below the dis_win_min (-50 eV)"
            )

    @property
    def active(self) -> bool:
        return (
            self.isym is not None
            or self.lscdm
            or self.cutoff_type is not None
            or self.cutoff_sigma is not None
            or self.cutoff_mu is not None
        )

    def incar(self) -> dict[str, object]:
        """The INCAR keys this override adds or changes."""

        settings: dict[str, object] = {}
        if self.isym is not None:
            settings["ISYM"] = self.isym
        if self.lscdm:
            settings["LSCDM"] = True
            for key, value in (
                ("CUTOFF_TYPE", self.cutoff_type),
                ("CUTOFF_SIGMA", self.cutoff_sigma),
                ("CUTOFF_MU", self.cutoff_mu),
            ):
                if value is None:
                    continue
                if not CUTOFF_TAGS_SUPPORTED:
                    raise ValueError(
                        f"{key} cannot be used: this VASP build rejects it "
                        f"(measured on vasp.6.4.3: 'Error reading item "
                        f"CUTOFF_MU from file INCAR', IERR=5, job 63673).  "
                        f"SCDM works without it -- set only LSCDM."
                    )
                settings[key] = value
        return settings

    def dis_num_iter(self, default: int) -> int:
        """``dis_num_iter`` to write into the win.

        SCDM produces its basis in one shot; leaving the iterative
        disentanglement on would replace that basis with whatever Omega_I
        converges to, which is the whole point of the experiment.
        """

        if self.lscdm:
            return 0
        return default

    def label(self) -> str:
        """Short tag for run ids and log lines."""

        parts = []
        if self.isym is not None:
            parts.append(f"isym{self.isym}")
        if self.lscdm:
            parts.append("scdm")
            if self.cutoff_sigma is not None:
                parts.append(f"sig{self.cutoff_sigma:g}")
            if self.cutoff_mu is not None:
                parts.append(f"mu{self.cutoff_mu:g}")
        return "-".join(parts) if parts else "default"

    def as_dict(self) -> dict[str, object]:
        return {
            "isym": self.isym,
            "lscdm": self.lscdm,
            "cutoff_type": self.cutoff_type,
            "cutoff_sigma": self.cutoff_sigma,
            "cutoff_mu": self.cutoff_mu,
            "label": self.label(),
        }


__all__ = [
    "ALLOWED_ISYM",
    "DEFAULT_CUTOFF_SIGMA",
    "DEFAULT_CUTOFF_TYPE",
    "WannierBasisOverrides",
]