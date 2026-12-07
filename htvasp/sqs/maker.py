"""Atomate2 Maker for one SQS double-relaxation calculation."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from atomate2.vasp.flows.core import DoubleRelaxMaker
from atomate2.vasp.jobs.core import RelaxMaker
from atomate2.vasp.sets.core import RelaxSetGenerator
from jobflow import Flow, Maker
from pymatgen.core import Structure

from htvasp.sqs.jobs import make_static_observation


SQS_PARALLEL_TRIAL_ENV = "HTVASP_SQS_PARALLEL_TRIAL"
SQS_PARALLEL_TRIAL_ID = "tdb-sqs-20261117-kpar2-ncore8"
SQS_PARALLEL_TRIAL_TAGS = {"KPAR": 2, "NCORE": 8}


@dataclass
class SqsCalculationMaker(Maker):
    """Build a ``DoubleRelaxMaker -> observation`` Flow.

    Two consecutive relaxations, then the observation.  Why two relaxations
    rather than the ``Relax -> Static`` pair this used to build:

    * The static stage carried ``IBRION=-1``/``NSW=0``, so its ``ISIF`` was
      inert -- it was a single SCF at whatever geometry the relax had already
      chosen.  It never improved that geometry, only re-evaluated its energy.
    * What it did do was expose relax failures: v2 stopped on a force
      criterion while still holding ~0.585 eV/A, and the ISIF=8 runs stopped
      at ~3 kB residual pressure.  Neither is fixed by a second SCF; a second
      relaxation pass from the first one's CONTCAR and WAVECAR is.
    * Restarting the old static from the relax WAVECAR was ruled out on the
      grounds that the relax changes "the lattice, cutoff and k-point mesh".
      That is true of a variable-cutoff recipe, not this one: ``ENCUT`` is
      fixed at 520 and the mesh is an explicit KPOINTS file.

    Both passes therefore use the same ``ISIF``, ``ENCUT`` and k-mesh.
    """

    name: str = "sqs calculation"
    run_vasp_kwargs: dict[str, Any] = field(default_factory=dict)
    potcar_functional: str = "PBE"
    global_incar: dict[str, Any] = field(default_factory=dict)
    relax_incar: dict[str, Any] = field(default_factory=dict)
    #: INCAR for the *second* pass only.  Empty by default.
    second_relax_incar: dict[str, Any] = field(default_factory=dict)
    relax_reciprocal_density: int | None = None
    #: Optional explicit mesh.  When supplied it takes precedence over the
    #: reciprocal-density path so every endpoint and point in a controlled
    #: comparison can share one fixed mesh.
    relax_kpoints: Any | None = None

    def _kpoints_settings(self) -> Any:
        if self.relax_kpoints is not None:
            return self.relax_kpoints
        if self.relax_reciprocal_density is not None:
            return {"reciprocal_density": self.relax_reciprocal_density}
        return {}

    def _relax_maker(self, extra_incar: dict[str, Any]) -> RelaxMaker:
        incar = {**self.global_incar, "LWAVE": True, **self.relax_incar, **extra_incar}
        if os.environ.get(SQS_PARALLEL_TRIAL_ENV) == SQS_PARALLEL_TRIAL_ID:
            from atomate2 import SETTINGS

            # Enable only in the replacement jobs. Keep the archived recipe
            # and its fingerprints independent of the execution layout.
            if os.environ.get("SLURM_NTASKS") != "32":
                raise ValueError("The tdb-sqs parallel trial requires 32 MPI tasks")
            if os.environ.get("OMP_NUM_THREADS") != "1":
                raise ValueError("The tdb-sqs parallel trial requires OMP_NUM_THREADS=1")
            conflicts = {"KPAR", "NCORE", "NPAR"} & (
                incar.keys() | SETTINGS.VASP_INCAR_UPDATES.keys()
            )
            if conflicts:
                raise ValueError(f"Parallel trial would override existing tags: {sorted(conflicts)}")
            incar.update(SQS_PARALLEL_TRIAL_TAGS)
        return RelaxMaker(
            name="sqs relax",
            run_vasp_kwargs=self.run_vasp_kwargs,
            stop_children_kwargs={"handle_unsuccessful": False},
            # Keep the WAVECAR and the relaxed structure: the second pass starts
            # from both, which is what makes it cheap.
            copy_vasp_kwargs={"additional_vasp_files": ("WAVECAR",)},
            input_set_generator=RelaxSetGenerator(
                user_potcar_functional=self.potcar_functional,
                user_kpoints_settings=self._kpoints_settings(),
                user_incar_settings=incar,
            ),
        )

    def make(
        self,
        structure: Structure,
        calculation_spec: Any | None = None,
        *,
        calculation_id: str | None = None,
        prev_dir: str | Path | None = None,
    ) -> Flow:
        """Create the Flow for one endpoint or SQS composition point.

        ``calculation_spec`` is metadata only.  It may be an
        ``SqsCalculationSpec`` or a mapping containing ``calculation_id``.
        For compatibility, a string passed as the second positional argument
        is treated as ``calculation_id``.
        """

        if isinstance(calculation_spec, str) and calculation_id is None:
            calculation_id = calculation_spec
            calculation_spec = None
        spec_id = _calculation_id_from_spec(calculation_spec)
        if calculation_id is not None and spec_id is not None and calculation_id != spec_id:
            raise ValueError(
                "calculation_id does not match calculation_spec.calculation_id"
            )
        resolved_id = calculation_id or spec_id or "sqs-calculation"
        metadata = _spec_metadata(calculation_spec)

        # Same construction as htvasp/workflows/qha.py: the double-relax maker
        # builds the flow of the two passes, starting pass 2 from pass 1's
        # CONTCAR and WAVECAR (ISTART=1 below).
        relax_flow = DoubleRelaxMaker(
            name=self.name,
            relax_maker1=self._relax_maker({}),
            relax_maker2=self._relax_maker({"ISTART": 1, **self.second_relax_incar}),
        ).make(structure, prev_dir=prev_dir)

        observation_job = make_static_observation(
            relax_flow.output,
            calculation_id=resolved_id,
            batch_fingerprint=metadata.get("batch_fingerprint"),
            intent_key=metadata.get("intent_key"),
        )
        observation_job.name = "sqs observation"
        # Append into the double-relax flow itself rather than wrapping its jobs
        # in a new one: a Job carries a single ``host`` flow id, and re-parenting
        # the two relax jobs raises "already belongs to another flow" (jobflow
        # core/flow.py add()).  Extending the same flow keeps one host.
        relax_flow.add_jobs(observation_job)
        relax_flow.output = observation_job.output
        relax_flow.name = self.name
        return relax_flow


def _calculation_id_from_spec(spec: Any | None) -> str | None:
    if spec is None:
        return None
    if isinstance(spec, dict):
        value = spec.get("calculation_id")
    else:
        value = getattr(spec, "calculation_id", None)
    if value is None:
        raise ValueError("calculation_spec must provide calculation_id")
    value = str(value).strip()
    if not value:
        raise ValueError("calculation_spec.calculation_id must be non-empty")
    return value


def _spec_metadata(spec: Any | None) -> dict[str, Any]:
    if spec is None:
        return {}
    if isinstance(spec, dict):
        return dict(spec.get("metadata", {}))
    return dict(getattr(spec, "metadata", {}) or {})


__all__ = ["SqsCalculationMaker"]
