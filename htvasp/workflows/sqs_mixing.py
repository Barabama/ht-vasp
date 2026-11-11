"""SQS-mixing Worker for one structure."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

from jobflow import Flow
from pymatgen.core import Structure

from htvasp.model.sqs import SqsCalculationSpec
from htvasp.sqs.maker import SqsCalculationMaker
from htvasp.workflows.base import Worker

log = logging.getLogger(__name__)


class SqsMixingWorker(Worker):
    """Execute one SQS endpoint or point ``DoubleRelax -> observation`` Flow.

    There is no static stage.  ``static_incar`` / ``static_kpoints`` /
    ``static_reciprocal_density`` are still accepted so the archived v3-v9
    probe scripts keep loading, but they are ignored with a warning; any other
    unexpected keyword raises ``TypeError``.
    """

    def __init__(
        self,
        worker_name: str = "sqs-mixing-worker",
        vasp_args: dict[str, Any] | None = None,
        potcar_functional: str = "PBE",
        global_incar: dict[str, Any] | None = None,
        relax_incar: dict[str, Any] | None = None,
        second_relax_incar: dict[str, Any] | None = None,
        relax_reciprocal_density: int | None = None,
        relax_kpoints: Any | None = None,
        calculation_spec: SqsCalculationSpec | None = None,
        calculation_id: str | None = None,
        static_incar: dict[str, Any] | None = None,
        static_kpoints: Any | None = None,
        static_reciprocal_density: int | None = None,
        **kwargs: Any,
    ) -> None:
        # ------------------------------------------------------------------
        # ``static_*`` are the one deliberately retired API.
        #
        # The flow used to be ``Relax -> Static``; it is now ``Relax -> Relax``
        # (see ``htvasp/sqs/maker.py`` for why: a static at ``NSW=0`` can only
        # restate the geometry's energy, so it could not catch a relaxation
        # that stopped on a force criterion).  There is no static stage left to
        # configure.
        #
        # Rejecting these names outright would break the six probe scripts in
        # ``scripts/`` whose *archived output is published evidence* (v3-v9).
        # Rewriting those scripts to drop the arguments is a change to the
        # provenance of results that are cited elsewhere, for no gain: the
        # arguments never influenced anything but the static stage.  So the
        # names stay, the values are dropped, and the drop is stated loudly.
        # What must NOT happen is the old behaviour -- ``**kwargs`` swallowing
        # them in silence, which is how a caller could believe it had pinned a
        # static recipe that no longer exists.
        # ------------------------------------------------------------------
        self.retired_static_settings = {
            name: value
            for name, value in (
                ("static_incar", static_incar),
                ("static_kpoints", static_kpoints),
                ("static_reciprocal_density", static_reciprocal_density),
            )
            if value not in (None, {}, (), "")
        }
        if self.retired_static_settings:
            log.warning(
                "Ignoring retired SQS static-stage settings %s: the flow is "
                "Relax -> Relax since main_sqs-v4 and has no static stage.  "
                "Archived runs produced with these settings used the old "
                "Relax -> Static flow and cannot be reproduced by re-running "
                "this worker.",
                sorted(self.retired_static_settings),
            )
        if kwargs:
            raise TypeError(
                "SqsMixingWorker got unexpected keyword argument(s) "
                f"{sorted(kwargs)}; the v4 flow accepts no static-stage "
                "settings and forwards nothing to the base Worker implicitly"
            )
        # ``relax_incar`` must carry the relaxation protocol, ISIF included.
        # There is deliberately no fallback: a caller inheriting a silent
        # default is how one entry point's recipe ends up in another's data.
        if not relax_incar or "ISIF" not in relax_incar:
            raise ValueError(
                "SqsMixingWorker requires relax_incar with an explicit 'ISIF'; "
                "the relaxation protocol belongs to the calling recipe, not "
                "to this workflow module"
            )
        super().__init__(
            worker_name=worker_name,
            vasp_args=vasp_args,
            potcar_functional=potcar_functional,
            global_incar=global_incar,
        )
        if calculation_spec is not None and calculation_id is not None:
            raise ValueError("Pass calculation_spec or calculation_id, not both")
        self.calculation_spec = calculation_spec
        self.calculation_id = calculation_id or (
            calculation_spec.stable_id if calculation_spec is not None else worker_name
        )
        self.flow_maker = SqsCalculationMaker(
            name="sqs calculation",
            run_vasp_kwargs=self.run_vasp_kwargs,
            potcar_functional=self.potcar_functional,
            global_incar=self.global_incar,
            relax_incar=relax_incar,
            second_relax_incar=second_relax_incar or {},
            relax_reciprocal_density=relax_reciprocal_density,
            relax_kpoints=relax_kpoints,
        )

    def _make_flow(self, structure: Structure, prev_dir: Path | str | None = None) -> Flow:
        return self.flow_maker.make(
            structure,
            calculation_spec=self.calculation_spec,
            calculation_id=self.calculation_id,
            prev_dir=prev_dir,
        )

    def get_result(self, output_job_name: str = "sqs observation") -> dict[str, Any] | None:
        return super().get_result(output_job_name)


__all__ = ["SqsMixingWorker"]
