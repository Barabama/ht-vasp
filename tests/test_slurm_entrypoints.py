"""Offline submission-contract tests for the three production portals."""

from __future__ import annotations

from pathlib import Path


class FakeResult:
    state = "submitted"
    job_id = "9001"
    intent_key = "intent-entrypoint"
    submitted = True
    existing = False
    reconcile_required = False

    @property
    def ok(self):
        return True


class FakeManager:
    all_calls = []

    def __init__(self):
        self.calls = []
        type(self).all_calls.append(self.calls)

    def get_cpu_config(self, **kwargs):
        from htvasp.slurm import SlurmConfig

        return SlurmConfig(**kwargs)

    def submit_intent(self, **kwargs):
        self.calls.append(kwargs)
        return FakeResult()


def test_qha_submission_uses_intent_api(monkeypatch):
    import main_qha

    monkeypatch.setattr(main_qha, "SlurmJobManager", FakeManager)
    main_qha.STRUCTURE_NAMES = ["SER-Al"]
    manager = FakeManager()
    result = main_qha.submit_job("SER-Al", "static", manager)
    assert result == "9001"
    call = manager.calls[-1]
    assert call["stage"] == "static"
    assert call["recipe_version"] == main_qha.QHA_RECIPE_VERSION
    assert call["manifest_fingerprint"]
    assert "--run-id" in call["command"]


def test_w90_submission_uses_intent_api_and_run_id(monkeypatch):
    """The Co-Fe-Mn-Ni portal (``main_w90_old.py``) keeps its recipe contract."""

    import main_w90_old

    monkeypatch.setattr(main_w90_old, "SlurmJobManager", FakeManager)
    FakeManager.all_calls.clear()
    main_w90_old.STRUCTURE_NAMES = ["SER-Co"]
    main_w90_old.submit_jobs(force=False)
    call = FakeManager.all_calls[-1][-1]
    assert call["stage"] == "tb2j"
    assert call["recipe_version"] == "main_w90-v2"
    assert "--run-id" in call["command"]
    assert "--rerun" not in call["command"]


def test_new_pool_w90_portal_submits_to_429e(monkeypatch):
    """The 84-endmember portal pins the node and keeps the recipe contract."""

    import main_w90

    monkeypatch.setattr(main_w90, "SlurmJobManager", FakeManager)
    FakeManager.all_calls.clear()
    main_w90.TB2J_ENDPOINTS = {"BCC-Al-Cr-2": {"m_cr": 2.535, "order": "FM", "tier": "A"}}
    monkeypatch.setattr(main_w90, "relaxed_structure", lambda name: (None, Path("/tmp")))
    main_w90.submit(list(main_w90.TB2J_ENDPOINTS), force=False, ntasks=32)

    call = FakeManager.all_calls[-1][-1]
    assert call["stage"] == "tb2j-newpool"
    assert call["recipe_version"] == "main_w90-newpool-v1"
    assert call["config"].nodelist == "429e"
    assert call["config"].ntasks == 32
    assert "--run-id" in call["command"]
    assert "--rerun" not in call["command"]


def test_new_pool_rejects_unadmitted_endpoint(monkeypatch, capsys):
    """A nonmagnetic endpoint must not be runnable by accident."""

    import main_w90

    exit_code = 0
    try:
        main_w90.main(["--name", "BCC-Al-Nb-2", "--dry-run"])
    except SystemExit as exc:
        exit_code = exc.code
    assert exit_code == 2
    assert "not an admitted TB2J endpoint" in capsys.readouterr().err


def test_new_pool_bare_name_runs_flow(monkeypatch):
    """Bare ``--name X --run-id Y`` (no mode flag) must run the flow.

    ``submit()`` builds exactly that command for the Slurm job.  Without a
    bare-name branch ``main()`` fell through to ``parser.print_help()`` and
    exited 0, so every submitted job printed usage and produced no artifact.
    """

    import main_w90

    calls: list[tuple] = []

    def fake_run_local(name, force=False, run_id=None, ntasks=32,
                       recipe_windows=False, basis=None, num_bands_extra=None):
        calls.append((name, force, run_id, recipe_windows, basis))

    monkeypatch.setattr(main_w90, "run_local", fake_run_local)
    code = main_w90.main(["--name", "BCC-Al-Cr-2", "--run-id", "w90np-test"])
    assert code == 0
    name, force, run_id, windows, basis = calls[0]
    assert (name, force, run_id, windows) == ("BCC-Al-Cr-2", False, "w90np-test", False)
    assert basis is None or not basis.active

    # The window recipe has to survive the trip through the job's own command
    # line: the Slurm job re-invokes this script, so a flag dropped on the way
    # in silently runs the archived windows on the compute node.
    calls.clear()
    code = main_w90.main(
        ["--name", "BCC-Al-Cr-2", "--run-id", "w90np-test", "--recipe-windows"]
    )
    assert code == 0
    assert calls[0][:4] == ("BCC-Al-Cr-2", False, "w90np-test", True)
    assert calls[0][4] is None or not calls[0][4].active


def test_oj_submission_targets_oj_not_relax(monkeypatch):
    import main_oj

    monkeypatch.setattr(main_oj, "SlurmJobManager", FakeManager)
    FakeManager.all_calls.clear()
    main_oj.STRUCTURE_NAMES = ["SER-Co"]
    main_oj.submit_jobs(rerun=False)
    call = FakeManager.all_calls[-1][-1]
    assert call["stage"] == "oj"
    assert "--oj" in call["command"]
    assert "--relax" not in call["command"]
    assert "--run-id" in call["command"]


def test_scdm_override_reaches_the_job_command_line(monkeypatch):
    """``--scdm`` / ``--isym`` must survive into the Slurm job's own command.

    The submitted job re-invokes this script as ``--name X --run-id Y``.  If the
    override is not replayed on that command line the child rebuilds the default
    basis, the INCAR never carries ``LSCDM``, and the experiment measures
    nothing while still reporting success.
    """

    import main_w90

    monkeypatch.setattr(main_w90, "SlurmJobManager", FakeManager)
    FakeManager.all_calls.clear()
    main_w90.TB2J_ENDPOINTS = {"BCC-Al-Cr-2": {"m_cr": 2.535, "order": "FM", "tier": "A"}}
    monkeypatch.setattr(main_w90, "relaxed_structure", lambda name: (None, Path("/tmp")))

    main_w90.main(["--name", "BCC-Al-Cr-2", "--slurm", "--scdm", "--isym", "2"])

    command = FakeManager.all_calls[-1][-1]["command"]
    assert "--scdm" in command
    assert "--isym 2" in command


def test_basis_override_changes_the_run_id(monkeypatch):
    """A basis experiment must not collide with the run it is compared against."""

    import main_w90

    monkeypatch.setattr(main_w90, "SlurmJobManager", FakeManager)
    monkeypatch.setattr(main_w90, "relaxed_structure", lambda name: (None, Path("/tmp")))
    main_w90.TB2J_ENDPOINTS = {"BCC-Al-Cr-2": {"m_cr": 2.535, "order": "FM", "tier": "A"}}

    FakeManager.all_calls.clear()
    main_w90.main(["--name", "BCC-Al-Cr-2", "--slurm"])
    plain = FakeManager.all_calls[-1][-1]

    FakeManager.all_calls.clear()
    main_w90.main(["--name", "BCC-Al-Cr-2", "--slurm", "--scdm"])
    scdm = FakeManager.all_calls[-1][-1]

    assert plain["run_id"] != scdm["run_id"]
    assert plain["settings_fingerprint"] != scdm["settings_fingerprint"]


def test_scdm_forces_dis_num_iter_to_zero(monkeypatch):
    """SCDM is one-shot; leaving disentanglement on would overwrite it."""

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    assert WannierBasisOverrides(lscdm=True).dis_num_iter(2000) == 0
    assert WannierBasisOverrides(isym=2).dis_num_iter(2000) == 2000


def test_basis_override_reaches_the_built_worker(monkeypatch):
    """``build_worker`` must put the override into the INCAR it hands VASP."""

    import main_w90
    from htvasp.tb2j.basis_override import WannierBasisOverrides

    captured = {}

    class FakeGenerator:
        dis_num_iter = 2000

    class FakeMaker:
        input_set_generator = FakeGenerator()

    class FakeWorker:
        tb2j_maker = FakeMaker()

        def __init__(self, **kwargs):
            captured.update(kwargs)
            self.magnetic_context = {}
            self.kmesh = (9, 9, 9)

    monkeypatch.setattr(main_w90, "Tb2jWorker", FakeWorker)
    monkeypatch.setattr(main_w90, "build_magnetic_context", lambda name, s: {})
    monkeypatch.setattr(main_w90, "per_site_moments", lambda name, s: {})
    monkeypatch.setattr(
        main_w90, "resolve_initial_moments",
        lambda symbols, moments: {"mode": "element", "magmom": {"Cr": 3.0}},
    )

    class FakeSite:
        specie = type("S", (), {"symbol": "Cr"})()

    class FakeStructure(list):
        formula = "Cr"
        lattice = type("L", (), {"abc": (1.0, 1.0, 1.0)})()

    main_w90.build_worker(
        "BCC-Al-Cr-2", FakeStructure([FakeSite()]),
        basis=WannierBasisOverrides(lscdm=True, isym=2),
    )

    incar = captured["global_incar"]
    assert incar["LSCDM"] is True
    assert incar["ISYM"] == 2
