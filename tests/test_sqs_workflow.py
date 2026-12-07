"""Offline tests for the SQS calculation Flow and observation job."""

from __future__ import annotations

import hashlib
import json

import pytest
from jobflow.core.reference import OutputReference
from pymatgen.core import Lattice, Structure

from htvasp.sqs.jobs import make_static_observation
from htvasp.sqs.maker import (
    SQS_PARALLEL_TRIAL_ENV,
    SQS_PARALLEL_TRIAL_ID,
    SQS_PARALLEL_TRIAL_TAGS,
    SqsCalculationMaker,
)
from htvasp.sqs.task_doc import SqsStaticObservation
from htvasp.workflows import SqsMixingWorker

#: The relaxation protocol the worker refuses to invent for itself: both passes
#: run it, differing only in ISTART.  Mirrors main_sqs.DEFAULT_GLOBAL_INCAR /
#: DEFAULT_RELAX_INCAR for the keys that matter here.
RELAX_INCAR = {"ISIF": 8, "EDIFFG": -0.01, "EDIFF": 1e-6, "NSW": 200, "POTIM": 0.2}


def _structure() -> Structure:
    return Structure(Lattice.cubic(2.86), ["Fe", "Fe"], [[0, 0, 0], [0.5, 0.5, 0.5]])


def _fake_static(state: str = "successful") -> dict:
    return {
        "state": state,
        "energy": -20.0,
        "structure": _structure().as_dict(),
        "dir_name": "/tmp/static",
    }


def _contains_reference(value, uuid: str, attribute: str) -> bool:
    if isinstance(value, OutputReference):
        expected = () if attribute == "output" else (("a", attribute),)
        return value.uuid == uuid and value.attributes == expected
    if isinstance(value, dict):
        return any(_contains_reference(item, uuid, attribute) for item in value.values())
    if isinstance(value, (list, tuple)):
        return any(_contains_reference(item, uuid, attribute) for item in value)
    return False


def _worker(**kwargs) -> SqsMixingWorker:
    kwargs.setdefault("relax_incar", dict(RELAX_INCAR))
    return SqsMixingWorker(vasp_args={"vasp_cmd": "echo test"}, **kwargs)


def _vasp_settings(job) -> dict:
    """The INCAR overrides a job will hand to VASP, read off its bound maker."""

    maker = getattr(job.function, "__self__", None)
    generator = getattr(maker, "input_set_generator", None)
    return dict(getattr(generator, "user_incar_settings", None) or {})


def _isifs(flow) -> list[int]:
    """ISIF values that actually reach VASP, one per relaxation job."""

    found = []
    for job in flow.jobs:
        settings = _vasp_settings(job)
        if "ISIF" in settings:
            found.append(settings["ISIF"])
    return found


def test_worker_builds_double_relax_observation_flow():
    """Relax -> Static became Relax -> Relax -> observation.

    The second pass is what the static used to be worth: the old static ran at
    ``NSW=0``, so it could only restate the energy of whatever geometry the
    relax had stopped on -- which is how a 0.585 eV/A residual force came to be
    labelled converged.  Relaxing twice cannot do that.
    """

    flow = _worker(calculation_id="BCC-Al-Nb-x0.25")._make_flow(_structure())
    assert len(flow.jobs) == 3
    assert flow.jobs[2].name == "sqs observation"
    assert flow.output.uuid == flow.jobs[2].uuid


def test_both_passes_use_the_same_shape_locked_protocol():
    """Black box: whatever the flow builds, both relaxations must be ISIF=8.

    ISIF=8 is the production protocol because a finite SQS cell relaxed with the
    shape free (ISIF=3) falls into a non-cubic minimum whose energy is a 1/N
    finite-size effect.  ISIF=3 stays available as the sensitivity control part
    of the same module, so it is enough that the protocol is honoured verbatim:
    the recipe says 8, both passes run 8.
    """

    assert _isifs(_worker()._make_flow(_structure())) == [8, 8]
    assert _isifs(
        _worker(relax_incar={**RELAX_INCAR, "ISIF": 3})._make_flow(_structure())
    ) == [3, 3]


def test_parallel_trial_overrides_both_relax_inputs_only(monkeypatch):
    monkeypatch.setenv(SQS_PARALLEL_TRIAL_ENV, SQS_PARALLEL_TRIAL_ID)
    monkeypatch.setenv("SLURM_NTASKS", "32")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")

    flow = _worker(global_incar={"ENCUT": 520})._make_flow(_structure())
    relax_settings = [_vasp_settings(job) for job in flow.jobs[:2]]
    assert len(relax_settings) == 2
    for settings in relax_settings:
        assert {tag: settings[tag] for tag in SQS_PARALLEL_TRIAL_TAGS} == SQS_PARALLEL_TRIAL_TAGS
        assert "NPAR" not in settings
        assert settings["ENCUT"] == 520
    assert [settings["ISTART"] for settings in relax_settings] == [0, 1]


def test_parallel_trial_requires_the_reviewed_resource_shape(monkeypatch):
    monkeypatch.setenv(SQS_PARALLEL_TRIAL_ENV, SQS_PARALLEL_TRIAL_ID)
    monkeypatch.setenv("SLURM_NTASKS", "16")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    with pytest.raises(ValueError, match="32 MPI tasks"):
        _worker()._make_flow(_structure())

    monkeypatch.setenv("SLURM_NTASKS", "32")
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    with pytest.raises(ValueError, match="OMP_NUM_THREADS=1"):
        _worker()._make_flow(_structure())


def test_worker_refuses_a_recipe_without_isif():
    """No silent fallback: a default would be a recipe leaking into a module."""

    with pytest.raises(ValueError, match="ISIF"):
        SqsMixingWorker(vasp_args={"vasp_cmd": "echo test"})
    with pytest.raises(ValueError, match="ISIF"):
        SqsMixingWorker(vasp_args={"vasp_cmd": "echo test"}, relax_incar={"EDIFFG": -0.01})


def test_tightened_tolerances_reach_vasp():
    """Black box: the recipe's own tolerances are what reaches VASP."""

    flow = _worker(global_incar={"ENCUT": 520, "PREC": "Accurate"})._make_flow(_structure())
    seen = {}
    for job in flow.jobs:
        seen.update({k: v for k, v in _vasp_settings(job).items() if k not in seen})
    for key, value in RELAX_INCAR.items():
        assert seen[key] == value, (key, seen.get(key), value)
    assert seen["ENCUT"] == 520
    assert seen["PREC"] == "Accurate"


def test_observation_standardizes_static_task_document():
    task = _fake_static()
    response = make_static_observation(task, calculation_id="BCC-Al-Nb-x0.25").function(
        task, "BCC-Al-Nb-x0.25"
    )
    observation = SqsStaticObservation.model_validate(response)
    assert observation.energy_total_eV == -20.0
    assert observation.energy_per_atom_eV == -10.0
    assert observation.n_sites == 2
    assert len(observation.task_document_sha256) == 64
    canonical = json.dumps(
        {
            "state": "successful",
            "energy": -20.0,
            "structure": _structure().as_dict(),
            "dir_name": "/tmp/static",
        },
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    ).encode("utf-8")
    assert observation.task_document_sha256 == hashlib.sha256(canonical).hexdigest()


def test_observation_accepts_nested_model_dump_shape():
    task = {"output": _fake_static()}
    response = make_static_observation(task, calculation_id="ref-Fe").function(task, "ref-Fe")
    assert response["calculation_id"] == "ref-Fe"


@pytest.mark.parametrize(
    "task, message",
    [
        ({**_fake_static("failed")}, "did not succeed"),
        ({"state": "successful", "energy": -1.0}, "no final structure"),
        ({"state": "successful", "structure": _structure().as_dict()}, "no total"),
    ],
)
def test_observation_rejects_invalid_static_task(task, message):
    job = make_static_observation(task, calculation_id="bad")
    with pytest.raises(ValueError, match=message):
        job.function(task, "bad")


def test_worker_uses_observation_as_default_result_name():
    worker = SqsMixingWorker(vasp_args={"vasp_cmd": "echo test"}, relax_incar=dict(RELAX_INCAR))
    assert worker.get_result.__defaults__ == ("sqs observation",)


def test_maker_accepts_calculation_spec_metadata():
    maker = SqsCalculationMaker(run_vasp_kwargs={"vasp_cmd": "echo test"}, relax_incar=dict(RELAX_INCAR))
    flow = maker.make(_structure(), {"calculation_id": "endpoint-Fe"})
    assert flow.jobs[-1].function_kwargs["calculation_id"] == "endpoint-Fe"


def test_retired_static_settings_are_accepted_but_warned(caplog):
    """The v3-v9 probe scripts pass ``static_*``; they must still load.

    Their archived output is published evidence, so the argument names stay
    accepted.  What must change is the silence: dropping a pinned static recipe
    without saying so is how a caller comes to believe it re-ran a recipe the
    module no longer builds.
    """

    with caplog.at_level("WARNING", logger="htvasp.workflows.sqs_mixing"):
        worker = _worker(
            static_incar={"ENCUT": 520},
            static_kpoints={"length": 40},
        )
    assert set(worker.retired_static_settings) == {"static_incar", "static_kpoints"}
    assert "retired" in caplog.text
    # Nothing from the static block reached the maker.
    assert not hasattr(worker.flow_maker, "static_incar")
    names = [job.name for job in worker._make_flow(_structure()).jobs]
    assert [name.split()[1] for name in names] == ["relax", "relax", "observation"]


def test_empty_static_settings_do_not_warn(caplog):
    """``static_incar={}`` is what the old default was; it is not a claim."""

    with caplog.at_level("WARNING", logger="htvasp.workflows.sqs_mixing"):
        _worker(static_incar={}, static_kpoints=None)
    assert "retired" not in caplog.text


def test_unknown_keywords_raise_instead_of_being_swallowed():
    """``**kwargs`` used to hide a typo behind a silently built flow."""

    with pytest.raises(TypeError, match="unexpected keyword"):
        _worker(static_incard={"ENCUT": 520})

