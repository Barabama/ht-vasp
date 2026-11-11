"""Per-endpoint wannier90 recipe, kept out of the entry point on purpose.

Why this module exists
----------------------
The window recipe is a property of a *studied object* (one endmember), not of
the TB2J machinery.  Hard-coding a set of endpoint names in ``main_w90.py``
coupled the two: adding an endpoint meant editing the portal, and the gates
that decide whether a run is usable lived in three different files with no
single source of truth.

This module holds the *mechanism* -- the recipe record, how a policy resolves
to concrete wannier90 keywords, and which policies exist.  It contains no
endpoint names.  The endpoint-to-recipe binding is data, read from
``data/endpoints/<name>/tb2j-recipe.json``.

What a recipe has to say
------------------------
Measured on this pool (docs/TB2J新池执行状态-20261102.md §6-§8):

* The **outer** window decides the orbital partition.  An archive-wide
  ``[-50, 50]`` admits semicore bands on cells whose d manifold sits far above
  E_F; an E_F-relative outer window of ~95 eV scattered the partition on 10/10
  channels when narrowed to 70 eV.
* The **frozen** window contributes nothing to that repair, but it costs
  convergence time when moved (full A3 regressed FCC-Cr-Al-4 from 868 to 3146
  iterations).
* ``dis_num_iter`` and ``dis_mix_ratio`` are numerical convergence knobs, not
  physical selectors -- except that on at least one endpoint (FCC-Cr-Zr-4) the
  default 0.5 drifts into a subspace whose TB2J moments have the wrong *sign*,
  and 0.7 lands on the right one.  So they belong in the record.

A recipe is therefore a small parameter set, and the three "policies" below are
just named presets for it.  New evidence should extend the parameters, not add
another if-branch in the portal.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any


#: Policy names.  A recipe file names one, or spells out its own parameters.
POLICY_ARCHIVED = "archived"
POLICY_OUTER = "outer"
POLICY_D_MANIFOLD = "d_manifold"

#: The archived recipe every usable run so far came from.
#:
#: ``dis_win`` spans essentially the whole eigenvalue range (semicore
#: included), the frozen window is a fixed absolute window.  Kept as the
#: default because it produced every artifact that exists, and because a first
#: run of a new endpoint has no archived ``.eig`` to derive anything else from.
_ARCHIVED = dict(
    win_relative_to_efermi=False,
    win_min=-50.0,
    win_max=50.0,
    froz_relative_to_d_manifold=False,
    froz_min=-10.0,
    froz_max=10.0,
    dis_num_iter=2000,
    dis_mix_ratio=None,  # wannier90's default (0.5)
)

#: E_F-relative outer window, archived frozen window.
#:
#: Passes 20/24 channels across the 12 endpoints with an archived W90 run; the
#: four failures were convergence-only (partitions correct) and their endpoints
#: converge under the archived windows.
_OUTER = dict(
    _ARCHIVED,
    win_relative_to_efermi=True,
    win_offset_min=-40.0,
    win_offset_max=55.0,
)

#: Frozen window anchored on the d manifold instead of a fixed absolute energy.
#:
#: ``dis_froz_max = min_k E(band=num_wann)``, ``dis_froz_min = that - 12 eV``.
#: Repaired a Zr 10/Cr 8 and a Hf 28/Cr 8 partition defect, but regressed
#: FCC-Cr-Al-4.  Kept as a policy because the split-window experiment needs it.
_D_MANIFOLD = dict(
    _ARCHIVED,
    win_relative_to_efermi=True,
    win_offset_min=-40.0,
    win_offset_max=55.0,
    froz_relative_to_d_manifold=True,
    froz_offset_min=-12.0,
    froz_offset_max=0.0,
)

POLICIES: dict[str, dict[str, Any]] = {
    POLICY_ARCHIVED: _ARCHIVED,
    POLICY_OUTER: _OUTER,
    POLICY_D_MANIFOLD: _D_MANIFOLD,
}


@dataclass(frozen=True)
class WindowRecipe:
    """Everything the generator needs to write one ``wannier90.win``.

    The relative flags are not cosmetic: an E_F-relative window cannot be
    written without the archived ``.eig``/``OUTCAR``, so a recipe that needs it
    must fail loudly rather than silently fall back to absolute numbers.
    """

    policy: str = POLICY_ARCHIVED
    #: Outer window: either absolute eV, or ``E_F + offset``.
    win_relative_to_efermi: bool = False
    win_min: float = -50.0
    win_max: float = 50.0
    win_offset_min: float = -40.0
    win_offset_max: float = 55.0
    #: Frozen window: either absolute eV, or anchored on ``min_k E(num_wann)``.
    froz_relative_to_d_manifold: bool = False
    froz_min: float = -10.0
    froz_max: float = 10.0
    froz_offset_min: float = -12.0
    froz_offset_max: float = 0.0
    dis_num_iter: int = 2000
    dis_mix_ratio: float | None = None
    #: Disentanglement convergence tolerance.  ``None`` keeps the generator's
    #: pool-wide value.
    #:
    #: Per-endpoint because the run budget and the tolerance interact: on
    #: FCC-Cr-Zr-4 at dis_mix_ratio=0.7 the Delta was still falling
    #: monotonically when dis_num_iter=4000 ran out, reaching 9.985e-07 on the
    #: LAST step.  wannier90 needs ``dis_conv_window`` consecutive steps below
    #: the tolerance, so that run missed convergence by two iterations -- a
    #: budget question, not a physics question.
    dis_conv_tol: float | None = None

    @classmethod
    def from_policy(cls, policy: str) -> WindowRecipe:
        try:
            params = POLICIES[policy]
        except KeyError:
            raise ValueError(
                f"unknown recipe policy {policy!r}; known: {sorted(POLICIES)}"
            ) from None
        return cls(policy=policy, **params)

    def resolve(
        self,
        efermi: float | None = None,
        d_manifold_top: float | None = None,
    ) -> dict[str, float | int]:
        """Concrete eV values for ``wannier90.win``.

        Raises when the recipe needs a reference the caller does not have:
        falling back to absolute numbers would silently compute a different
        recipe from the one that was validated.
        """

        if self.win_relative_to_efermi:
            if efermi is None:
                raise ValueError(
                    f"recipe policy {self.policy!r} needs E_F (an archived "
                    ".eig/OUTCAR); pass efermi or use the archived policy"
                )
            win_min = efermi + self.win_offset_min
            win_max = efermi + self.win_offset_max
        else:
            win_min, win_max = self.win_min, self.win_max

        if self.froz_relative_to_d_manifold:
            if d_manifold_top is None:
                raise ValueError(
                    f"recipe policy {self.policy!r} needs min_k E(band=num_wann); "
                    "pass d_manifold_top or use the archived policy"
                )
            froz_min = d_manifold_top + self.froz_offset_min
            froz_max = d_manifold_top + self.froz_offset_max
        else:
            froz_min, froz_max = self.froz_min, self.froz_max

        resolved: dict[str, float | int] = {
            "dis_win_min": win_min,
            "dis_win_max": win_max,
            "dis_froz_min": froz_min,
            "dis_froz_max": froz_max,
            "dis_num_iter": self.dis_num_iter,
        }
        if self.dis_mix_ratio is not None:
            resolved["dis_mix_ratio"] = self.dis_mix_ratio
        if self.dis_conv_tol is not None:
            resolved["dis_conv_tol"] = self.dis_conv_tol
        return resolved

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class EndpointRecipe:
    """A studied object's declaration: which recipe, and how far it was verified.

    ``verified`` is deliberately not defaulted to true.  A recipe that has only
    ever been *assumed* (because the archived run happened to finish) is not the
    same as one whose TB2J moments were checked against VASP.  For
    FCC-Cr-Zr-4 the archived windows produced a converged run whose Zr moments
    had the wrong sign -- proof that "it finished" is not evidence.
    """

    name: str
    window: WindowRecipe = field(default_factory=WindowRecipe)
    #: Magnetic classification used to admit the endpoint in the first place.
    m_cr: float = 0.0
    order: str = "FM"
    tier: str = "A"
    #: Gates this endpoint's recipe has actually passed, e.g.
    #: ``["disentanglement", "partition"]``.
    gates_passed: list[str] = field(default_factory=list)
    #: True only when the TB2J moments reproduce the VASP self-consistent ones
    #: (magnitude AND sign).  This is the gate that caught the archived
    #: FCC-Cr-Zr-4 windows producing +0.006/+0.014 muB on Zr where VASP says
    #: -0.087.
    moments_verified: bool = False
    #: Where the evidence is, so a later reader can re-derive it.
    verified_by: str = ""
    notes: str = ""

    #: ``ISYM`` for the W90 SCF.  ``None`` keeps the portal default of 0.
    #:
    #: This started life as a pure experiment switch (``basis_override``) and
    #: became a recipe parameter on 2026-11-09 because the measurement says it
    #: is not optional for cells with symmetry-equivalent magnetic sites.
    #: ``FCC-Ta-Cr-4`` with ``ISYM=0`` gave its three equivalent Cr
    #: 0.064 / 1.140 / 0.523 muB (spread 1.0755) against a VASP value of
    #: 0.559 x3; the same cell with ``ISYM=2`` gave 0.578 / 0.578 / 0.578
    #: (spread 0.0002).  ``ISYM=0`` switches off charge/force symmetrisation,
    #: so nothing stops the basis from leaking moment between sites the crystal
    #: makes equivalent.
    #:
    #: The cost is real and measured: Omega_I went 22.90 -> 28.45 Ang^2, i.e.
    #: a less localised basis.  For TB2J that is the right trade -- a spread
    #: basis still gives per-site J, whereas site leakage attributes J to the
    #: wrong atom pair.
    isym: int | None = None

    @property
    def verified(self) -> bool:
        """Ready for production: both Wannier gates plus the moment check."""

        return (
            {"disentanglement", "partition"} <= set(self.gates_passed)
            and self.moments_verified
        )

    def as_dict(self) -> dict[str, Any]:
        payload = {
            "name": self.name,
            "window": self.window.as_dict(),
            "m_cr": self.m_cr,
            "order": self.order,
            "tier": self.tier,
            "gates_passed": list(self.gates_passed),
            "moments_verified": self.moments_verified,
            "verified_by": self.verified_by,
            "notes": self.notes,
            "isym": self.isym,
        }
        return payload

    @classmethod
    def from_dict(cls, name: str, payload: dict[str, Any]) -> EndpointRecipe:
        window_payload = dict(payload.get("window") or {})
        policy = window_payload.pop("policy", POLICY_ARCHIVED)
        base = WindowRecipe.from_policy(policy).as_dict()
        base.pop("policy", None)
        # A file may override individual fields; anything it does not mention
        # keeps the policy's value, so a partial override cannot silently zero
        # a parameter.
        base.update({k: v for k, v in window_payload.items() if k in base})
        return cls(
            name=name,
            window=WindowRecipe(policy=policy, **base),
            m_cr=float(payload.get("m_cr", 0.0)),
            order=str(payload.get("order", "FM")),
            tier=str(payload.get("tier", "A")),
            gates_passed=list(payload.get("gates_passed") or []),
            moments_verified=bool(payload.get("moments_verified", False)),
            verified_by=str(payload.get("verified_by", "")),
            notes=str(payload.get("notes", "")),
            isym=payload.get("isym"),
        )


__all__ = [
    "POLICIES",
    "POLICY_ARCHIVED",
    "POLICY_D_MANIFOLD",
    "POLICY_OUTER",
    "EndpointRecipe",
    "WindowRecipe",
]