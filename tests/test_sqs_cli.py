"""CLI smoke tests for the non-VASP SQS stages."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


def _run(repo_root, *args):
    return subprocess.run(
        [sys.executable, "main_sqs.py", *args],
        cwd=repo_root,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )


def _require_current_batch(name="BCC-Al-Nb"):
    """Skip when the committed SQS batch predates the current recipe.

    These tests exercise the CLI *surface* against a real batch tree.  A
    recipe bump (``SQS_RECIPE_VERSION`` / settings fingerprint) makes the
    on-disk manifest stale, and the manifest gate then rejects it -- which is
    the gate working, not a CLI regression.  Regenerating requires running
    sqsgenerator (minutes), which is not something a unit test should do, so
    the honest outcome here is a skip with the reason stated.
    """

    import pytest

    import main_sqs

    manifest_path = (
        Path(__file__).resolve().parents[1]
        / "data" / "endmembers" / name / "sqsflow" / "batch.json"
    )
    if not manifest_path.is_file():
        pytest.skip(f"no SQS batch committed for {name}")

    manifest = json.loads(manifest_path.read_text())
    calculation = dict(manifest.get("calculation") or {})
    _, _, _, fingerprint = main_sqs._calculation_settings()
    if (
        calculation.get("recipe_version") != main_sqs.SQS_RECIPE_VERSION
        or calculation.get("settings_fingerprint") != fingerprint
    ):
        pytest.skip(
            f"{name} batch was generated with recipe "
            f"{calculation.get('recipe_version')!r}; current is "
            f"{main_sqs.SQS_RECIPE_VERSION!r}. Regenerate with "
            f"`python main_sqs.py generate --name {name} --rerun`."
        )


def test_positional_command_interface_is_accepted():
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(repo_root, "generate", "--name", "BCC-Al-Nb", "--dry-run")
    assert result.returncode == 0, result.stderr
    assert json.loads(result.stdout)["name"] == "BCC-Al-Nb"


def test_positional_command_defaults_to_batch():
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(repo_root, "generate", "--dry-run")
    assert result.returncode == 0, result.stderr
    payloads = [json.loads(line) for line in result.stdout.splitlines() if line.strip()]
    assert [item["name"] for item in payloads] == [
        "BCC-Al-Cr",
        "BCC-Al-Hf",
        "BCC-Al-Nb",
        "BCC-Al-Ta",
        "BCC-Al-Ti",
        "BCC-Al-Zr",
        "BCC-Cr-Hf",
        "BCC-Cr-Nb",
        "BCC-Cr-Ta",
        "BCC-Cr-Ti",
        "BCC-Cr-Zr",
        "BCC-Hf-Nb",
        "BCC-Hf-Ta",
        "BCC-Hf-Ti",
        "BCC-Hf-Zr",
        "BCC-Nb-Ta",
        "BCC-Nb-Ti",
        "BCC-Nb-Zr",
        "BCC-Ta-Ti",
        "BCC-Ta-Zr",
        "BCC-Ti-Zr",
    ]


def test_positional_status_and_validate_accept_name():
    _require_current_batch()
    repo_root = Path(__file__).resolve().parents[1]
    status = _run(repo_root, "status", "--name", "BCC-Al-Nb")
    assert status.returncode == 0, status.stderr
    status_payload = json.loads(status.stdout)
    assert status_payload["points_failed"] in {0, 3}
    assert status_payload["points_successful"] + status_payload["points_pending"] + status_payload["points_failed"] == status_payload["points"]

    validate = _run(repo_root, "validate", "--name", "BCC-Al-Nb")
    assert validate.returncode == 0, validate.stderr
    assert validate.stdout.strip() == "SQS manifest valid"


def test_read_only_stage_commands_accept_name_for_default_root():
    _require_current_batch()
    repo_root = Path(__file__).resolve().parents[1]
    expected = repo_root / "data" / "endmembers" / "BCC-Al-Nb" / "sqsflow"
    status = _run(repo_root, "--status", "--name", "BCC-Al-Nb")
    assert status.returncode == 0, status.stderr
    assert json.loads(status.stdout)["endpoints"] == 2
    assert expected.is_dir()


def test_compact_batch_dry_run_uses_configured_structure_names():
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(repo_root, "--batch", "--generate", "--dry-run")
    assert result.returncode == 0, result.stderr
    payloads = [json.loads(line) for line in result.stdout.splitlines() if line.strip()]
    assert [item["name"] for item in payloads] == [
        "BCC-Al-Cr",
        "BCC-Al-Hf",
        "BCC-Al-Nb",
        "BCC-Al-Ta",
        "BCC-Al-Ti",
        "BCC-Al-Zr",
        "BCC-Cr-Hf",
        "BCC-Cr-Nb",
        "BCC-Cr-Ta",
        "BCC-Cr-Ti",
        "BCC-Cr-Zr",
        "BCC-Hf-Nb",
        "BCC-Hf-Ta",
        "BCC-Hf-Ti",
        "BCC-Hf-Zr",
        "BCC-Nb-Ta",
        "BCC-Nb-Ti",
        "BCC-Nb-Zr",
        "BCC-Ta-Ti",
        "BCC-Ta-Zr",
        "BCC-Ti-Zr",
    ]


def test_compact_endpoint_dry_run_is_slurm_safe():
    _require_current_batch()
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(repo_root, "--name", "BCC-Al-Nb", "--slurm", "--endpoints", "--dry-run")
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stage"] == "endpoints"
    assert payload["submit"] is False


def test_positional_endpoint_dry_run_is_slurm_safe():
    _require_current_batch()
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(
        repo_root,
        "endpoints",
        "--slurm",
        "--dry-run",
        "--name",
        "BCC-Al-Nb",
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stage"] == "endpoints"
    assert payload["submit"] is False


def test_positional_points_dry_run_does_not_construct_slurm_manager(monkeypatch):
    _require_current_batch()
    import main_sqs

    class UnexpectedSlurmConstruction:
        def __init__(self, *args, **kwargs):
            raise AssertionError("dry-run must not construct a Slurm submitter")

    monkeypatch.setattr("htvasp.slurm.SlurmJobManager", UnexpectedSlurmConstruction)
    assert main_sqs.main(
        ["points", "--name", "BCC-Al-Nb", "--slurm", "--dry-run"]
    ) == 0


def test_positional_collect_dry_run_is_read_only():
    _require_current_batch()
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(repo_root, "collect", "--name", "BCC-Al-Zr", "--dry-run")
    assert result.returncode == 0, result.stderr
    assert json.loads(result.stdout) == {
        "name": "BCC-Al-Zr",
        "action": "collect",
        "write": False,
    }


def test_compact_help_hides_internal_recipe_parameters():
    repo_root = Path(__file__).resolve().parents[1]
    result = _run(repo_root, "--help")
    assert result.returncode == 0
    assert "--global-incar" not in result.stdout
    assert "--static-incar" not in result.stdout
    assert "--batch" in result.stdout


def test_compact_recipe_is_internal():
    from main_sqs import SQS_RECIPE_VERSION, _calculation_settings, _make_plan

    system, plan, calculation = _make_plan("BCC-Al-Nb")
    _, _, _, fingerprint = _calculation_settings()
    assert system.canonical_name == "BCC-Al-Nb"
    assert plan.supercell == (2, 2, 2)
    assert calculation["recipe_version"] == SQS_RECIPE_VERSION
    assert calculation["settings_fingerprint"] == fingerprint


def test_slurm_uses_one_structure_level_log_without_error_file():
    from main_sqs import _slurm_log_path
    from htvasp.model import SqsSystem

    system = SqsSystem.from_name("BCC-Al-Nb")
    assert _slurm_log_path(system) == (
        Path(__file__).resolve().parents[1]
        / "data"
        / "endmembers"
        / "BCC-Al-Nb"
        / "slurm-sqsflow.log"
    )


def test_points_dependency_gate_rejects_unreconciled_endpoint():
    import main_sqs

    class FakeManager:
        def reconcile_ledger(self, path):
            return []

        def ledger_entries(self, path):
            return [{
                "system_name": "BCC-Al-Nb",
                "stage": "endpoints",
                "manifest_fingerprint": "manifest-a",
                "job_id": "123",
            }]

        def reconcile_entry(self, entry):
            return "active", entry["job_id"]

    with __import__("pytest").raises(Exception, match="not successfully reconciled"):
        main_sqs._endpoint_dependency_job_ids(
            FakeManager(),
            Path("/tmp/unused-ledger.json"),
            name="BCC-Al-Nb",
            manifest_fingerprint="manifest-a",
        )


def test_points_dependency_gate_returns_completed_endpoint_job_ids():
    import main_sqs

    class FakeManager:
        def reconcile_ledger(self, path):
            return []

        def ledger_entries(self, path):
            return [
                {
                    "system_name": "BCC-Al-Nb",
                    "stage": "endpoints",
                    "manifest_fingerprint": "manifest-a",
                    "job_id": "123",
                    "attempt": 1,
                }
            ]

        def reconcile_entry(self, entry):
            return "completed", entry["job_id"]

    assert main_sqs._endpoint_dependency_job_ids(
        FakeManager(),
        Path("/tmp/unused-ledger.json"),
        name="BCC-Al-Nb",
        manifest_fingerprint="manifest-a",
    ) == ["123"]


def test_reconcile_dry_run_does_not_call_scheduler(monkeypatch):
    import main_sqs

    class UnexpectedManager:
        def __init__(self, *args, **kwargs):
            raise AssertionError("dry-run reconcile must not construct scheduler manager")

    monkeypatch.setattr(main_sqs, "SlurmJobManager", UnexpectedManager)
    assert main_sqs.main(["reconcile", "--name", "BCC-Al-Nb", "--dry-run"]) == 0


# ---------------------------------------------------------------------------
# Regression 1 (main_sqs-v4): the executed INCAR must come from the manifest's
# *effective* blocks, not from the overrides.
#
# v4 moved ISIF into the pre-composed ``relax_incar`` field and left
# ``DEFAULT_RELAX_INCAR`` empty, so reading ``relax_incar_overrides`` produced
# ``{}`` in both branches -- and ``SqsMixingWorker`` (correctly) refuses a relax
# block with no ISIF.  Every ``--slurm`` submission goes through ``_run_spec``,
# so this was a hard stop on production.
# ---------------------------------------------------------------------------


def test_resolve_execution_incar_uses_the_effective_v4_blocks():
    import main_sqs

    _, _, _, fingerprint = main_sqs._calculation_settings()
    calculation = main_sqs._calculation_provenance(fingerprint)

    global_incar, relax_incar, second_relax_incar = main_sqs._resolve_execution_incar(
        calculation
    )

    # Identical to the fingerprinted composition: the executed INCAR and the
    # one the fingerprint was taken over cannot diverge.
    assert relax_incar == calculation["relax_incar"]
    assert second_relax_incar == calculation["second_relax_incar"]
    assert relax_incar["ISIF"] == main_sqs.SQS_RELAX_ISIF
    assert second_relax_incar["ISIF"] == main_sqs.SQS_RELAX_ISIF
    assert second_relax_incar["ISTART"] == 1
    assert global_incar["ENCUT"] == 520


def test_resolve_execution_incar_constructs_the_worker_without_running_vasp():
    """The parse path must reach a constructible worker; nothing is executed."""

    import main_sqs
    from htvasp.workflows import SqsMixingWorker

    calculation = main_sqs._calculation_provenance(main_sqs._calculation_settings()[3])
    incars = main_sqs._resolve_execution_incar(calculation)

    worker = SqsMixingWorker(
        worker_name="probe",
        vasp_args={"vasp_cmd": "echo"},
        global_incar=incars[0],
        relax_incar=incars[1],
        second_relax_incar=incars[2],
    )
    assert worker.flow_maker.relax_incar["ISIF"] == main_sqs.SQS_RELAX_ISIF

    # The maker's stack is global -> LWAVE -> relax_incar -> per-pass extras and
    # does not force ISIF, so both passes run the manifest's protocol.
    flow = worker._make_flow(_structure())
    assert len(flow.jobs) == 3
    assert flow.jobs[2].name == "sqs observation"


def _structure():
    from pymatgen.core import Lattice, Structure

    return Structure(Lattice.cubic(2.86), ["Al", "Nb"], [[0, 0, 0], [0.5, 0.5, 0.5]])


def test_resolve_execution_incar_executes_a_v3_manifest_verbatim():
    """A v3 manifest has its own effective blocks and must run as written.

    Its ISIF=3 is history, not drift: the frozen-protocol check is keyed on the
    current recipe version, so an older recipe is executed rather than
    rejected (its results are the reason the protocol was changed).
    """

    import pytest

    import main_sqs

    path = (
        Path(__file__).resolve().parents[1]
        / "data" / "sqs_mixing" / "BCC-Al-Nb-v2" / "batch.json"
    )
    if not path.is_file():
        pytest.skip("the archived v3 batch is not present")
    calculation = json.loads(path.read_text())["calculation"]

    global_incar, relax_incar, second_relax_incar = main_sqs._resolve_execution_incar(
        calculation
    )
    assert global_incar["ENCUT"] == 400
    assert relax_incar == calculation["relax_incar"]
    assert relax_incar["ISIF"] == 3
    assert relax_incar["NSW"] == 80
    assert second_relax_incar["ISTART"] == 1


def test_resolve_execution_incar_composes_overrides_when_no_effective_block():
    """Overrides-only input still composes -- but only this recipe's own.

    Substituting current defaults is safe exactly when they *are* the defaults
    the manifest was fingerprinted against, which is what an absent fingerprint
    (a hand-assembled call) means.
    """

    import main_sqs

    calculation = {
        "workflow": {"worker": "SqsMixingWorker", "flow": "double_relax"},
        "relax_incar_overrides": {"EDIFFG": -0.02},
    }
    _, relax_incar, second_relax_incar = main_sqs._resolve_execution_incar(calculation)

    assert relax_incar["ISIF"] == main_sqs.SQS_RELAX_ISIF
    assert relax_incar["EDIFFG"] == -0.02
    assert relax_incar["ENCUT"] == main_sqs.DEFAULT_GLOBAL_INCAR["ENCUT"]
    assert second_relax_incar["ISTART"] == 1


def test_resolve_execution_incar_keeps_an_explicit_isif():
    """An explicit ``ISIF`` must not be replaced by the frozen protocol.

    ``_effective_relax_incars`` used to assign ``ISIF`` unconditionally, so an
    overrides-only manifest that asked for ``ISIF=3`` silently executed at 8.
    For this module's own recipe that was invisible (``DEFAULT_RELAX_INCAR`` is
    empty, so the frozen value is the one composed and fingerprinted), but for
    a v3-era manifest it is exactly the protocol it was generated with.
    """

    import main_sqs

    calculation = {
        "workflow": {"worker": "SqsMixingWorker", "flow": "double_relax"},
        "global_incar": {"ENCUT": 520},
        "relax_incar_overrides": {"ISIF": 3, "NSW": 80},
    }
    _, relax_incar, _ = main_sqs._resolve_execution_incar(calculation)

    assert relax_incar["ISIF"] == 3
    assert relax_incar["NSW"] == 80
    assert relax_incar["ENCUT"] == 520


def test_resolve_execution_incar_defaults_isif_when_absent():
    """With no explicit value the frozen protocol still applies."""

    import main_sqs

    _, relax_incar, _ = main_sqs._resolve_execution_incar(
        {"relax_incar_overrides": {"EDIFFG": -0.02}}
    )

    assert relax_incar["ISIF"] == main_sqs.SQS_RELAX_ISIF


def test_resolve_execution_incar_rejects_a_recipe_without_isif():
    import pytest

    import main_sqs

    with pytest.raises(main_sqs.SqsOrchestrationError, match="ISIF"):
        main_sqs._resolve_execution_incar(
            {
                "settings_fingerprint": "x",
                "workflow": {"worker": "SqsMixingWorker"},
                "global_incar": {"ENCUT": 400},
                "relax_incar": {"NSW": 80},
            }
        )


def test_resolve_execution_incar_rejects_isif_drift_from_the_frozen_protocol():
    """A current-recipe manifest carrying ISIF=3 is stale, not a variation."""

    import pytest

    import main_sqs

    calculation = main_sqs._calculation_provenance(main_sqs._calculation_settings()[3])
    calculation["relax_incar"] = {**calculation["relax_incar"], "ISIF": 3}
    with pytest.raises(main_sqs.SqsOrchestrationError, match="frozen protocol"):
        main_sqs._resolve_execution_incar(calculation)


def test_resolve_execution_incar_refuses_current_defaults_under_an_old_fingerprint():
    import pytest

    import main_sqs

    with pytest.raises(main_sqs.SqsOrchestrationError, match="fingerprint"):
        main_sqs._resolve_execution_incar(
            {"settings_fingerprint": "not-this-recipe", "relax_incar_overrides": {}}
        )


# ---------------------------------------------------------------------------
# Regression 2 (main_sqs-v4): CalculationProvenance must validate both the v4
# provenance (second_relax_incar, no static_incar) and the v3 manifest shape
# (static_incar present), because collect() validates whatever batch it reads.
# ---------------------------------------------------------------------------


def test_calculation_provenance_accepts_v4_and_v3_shapes():
    import main_sqs
    from htvasp.model import CalculationProvenance

    v4 = main_sqs._calculation_provenance(main_sqs._calculation_settings()[3])
    validated = CalculationProvenance.model_validate(v4)
    assert validated.second_relax_incar["ISIF"] == main_sqs.SQS_RELAX_ISIF
    assert validated.static_incar == {}

    v3 = {
        "settings_fingerprint": "ad111b52",
        "workflow": {"worker": "SqsMixingWorker", "flow": "relax_then_static"},
        "global_incar": {"ENCUT": 400},
        "relax_incar": {"ISIF": 3},
        "static_incar": {"ENCUT": 520, "IBRION": -1, "NSW": 0},
        "relax_incar_overrides": {"NSW": 80},
        "static_incar_overrides": {"ENCUT": 520},
    }
    validated_v3 = CalculationProvenance.model_validate(v3)
    assert validated_v3.static_incar["IBRION"] == -1
    assert validated_v3.second_relax_incar == {}


def test_calculation_provenance_accepts_the_v3_batch_on_disk():
    import pytest

    import main_sqs
    from htvasp.model import CalculationProvenance

    path = (
        Path(__file__).resolve().parents[1]
        / "data" / "sqs_mixing" / "BCC-Al-Nb-v2" / "batch.json"
    )
    if not path.is_file():
        pytest.skip("the archived v3 batch is not present")
    calculation = json.loads(path.read_text())["calculation"]
    validated = CalculationProvenance.model_validate(calculation)
    assert validated.static_incar
    assert validated.relax_incar["ISIF"] == 3
