"""Tests for the TB2J Wannier quality gates.

Every gate here exists because something passed a looser definition.  The
tests are written around those specific failures so a future simplification
cannot quietly re-admit them.
"""

from __future__ import annotations

import gzip

import pytest

from htvasp.tb2j.gates import (
    GATE_DISENTANGLEMENT,
    GATE_PARTITION,
    per_site_partition_ok,
    site_symbols_from_poscar,
    STRONG_MOMENT_MUB,
    WannierQuality,
    expected_partition,
    inspect_wannier_dir,
    moment_gate,
    moments_from_exchange_out,
    moments_from_outcar,
    symmetry_gate,
)


# --------------------------------------------------------------------------
# Gate 1 + 2: disentanglement and orbital partition
# --------------------------------------------------------------------------
def _write_w90(tmp_path, *, converged, centres, symbols=("Al", "Cr")):
    """Minimal 2-atom cell with controllable .wout verdicts and centres."""

    (tmp_path / "POSCAR").write_text(
        "AlCr\n1.0\n 3.0 0.0 0.0\n 0.0 3.0 0.0\n 0.0 0.0 3.0\n"
        f"{' '.join(symbols)}\n1 1\ndirect\n 0.0 0.0 0.0\n 0.5 0.5 0.5\n"
    )
    for spin in (1, 2):
        verdict = (
            "Disentanglement convergence criteria satisfied"
            if converged[spin - 1]
            else "Disentanglement convergence criteria not satisfied"
        )
        (tmp_path / f"wannier90.{spin}.wout").write_text(verdict + "\n")
        lines = ["", str(sum(centres.values()) + len(symbols))]
        for element, count in centres.items():
            site = (0.0, 0.0, 0.0) if element == "Al" else (1.5, 1.5, 1.5)
            for _ in range(count):
                lines.append(f"X {site[0]:.6f} {site[1]:.6f} {site[2]:.6f}")
        lines.append("Al 0.0 0.0 0.0")
        lines.append("Cr 1.5 1.5 1.5")
        (tmp_path / f"wannier90.{spin}_centres.xyz").write_text("\n".join(lines) + "\n")
    return tmp_path


def test_gates_accept_a_correct_run(tmp_path):
    _write_w90(tmp_path, converged=(True, True), centres={"Al": 9, "Cr": 9})
    quality = inspect_wannier_dir(tmp_path)
    assert quality.ok is True
    assert quality.gates_passed == [GATE_DISENTANGLEMENT, GATE_PARTITION]


def test_gate_two_rejects_a_converged_but_misassigned_basis(tmp_path):
    """FCC-Cr-Hf-4 spin 1 converged in 604 iterations and still gave Hf 28/Cr 8."""

    _write_w90(tmp_path, converged=(True, True), centres={"Al": 10, "Cr": 8})
    quality = inspect_wannier_dir(tmp_path)
    assert quality.converged[1] is True
    assert quality.partition_ok is False
    assert quality.ok is False
    assert any("not one-per-orbital-per-atom" in issue for issue in quality.issues)


def test_gate_one_rejects_an_unconverged_subspace(tmp_path):
    _write_w90(tmp_path, converged=(True, False), centres={"Al": 9, "Cr": 9})
    quality = inspect_wannier_dir(tmp_path)
    assert quality.converged[2] is False
    assert quality.ok is False
    assert any("not converged" in issue for issue in quality.issues)


def test_partition_is_not_double_counted_across_spins(tmp_path):
    """Both channels write a full set; summing them read 18/18 for a good run."""

    _write_w90(tmp_path, converged=(True, True), centres={"Al": 9, "Cr": 9})
    quality = inspect_wannier_dir(tmp_path)
    assert quality.partition == {"Al": 9, "Cr": 9}


def test_expected_partition_follows_element_multiplicity():
    """An L1_2 cell needs 27 Hf + 9 Cr, not 9 of each."""

    symbols = ["Cr", "Hf", "Hf", "Hf"]
    assert expected_partition(symbols) == {"Cr": 9, "Hf": 27}


def test_missing_directory_is_reported_not_passed(tmp_path):
    quality = inspect_wannier_dir(tmp_path)
    assert quality.ok is False
    assert quality.gates_passed == []


# --------------------------------------------------------------------------
# Gate 3: moments
# --------------------------------------------------------------------------
def test_moment_gate_passes_a_good_basis():
    vasp = [3.161, -0.087, -0.087, -0.087]
    wannier = [3.644, -0.126, -0.157, -0.143]  # the MIX07 basis
    result = moment_gate(wannier, vasp)
    assert result["ok"] is True


def test_moment_gate_ignores_induced_moment_sign_noise():
    """Induced moments sit at the same size as the projection error.

    Measured across all 13 archived runs, every one -- including the runs this
    project accepted -- had at least one induced-moment sign disagreement with
    VASP.  Requiring those to match would reject the whole pool.
    """

    vasp = [3.161, -0.087, -0.087, -0.087]
    wannier = [3.688, +0.006, -0.152, +0.014]  # the archived basis
    result = moment_gate(wannier, vasp)
    # The small sites disagree in sign, but none is a "strong" moment.
    assert all(abs(v) < STRONG_MOMENT_MUB for v in vasp[1:])
    assert result["ok"] is True
    assert result["sign_mismatches"]  # still reported, just not fatal
    assert result["strong_sign_mismatches"] == []


def test_moment_gate_fails_a_sign_flip_on_a_strong_moment():
    vasp = [3.161, -0.087, -0.087, -0.087]
    wannier = [-3.6, -0.1, -0.1, -0.1]
    result = moment_gate(wannier, vasp)
    assert result["ok"] is False
    assert result["strong_sign_mismatches"]


def test_moment_gate_fails_a_collapsed_endpoint():
    """No strong site at all means LKAG exchange is undefined."""

    vasp = [0.001, -0.001]
    result = moment_gate(vasp, vasp)
    assert result["ok"] is False
    assert "not magnetic" in result["reason"]


def test_moment_gate_handles_length_mismatch():
    result = moment_gate([3.0], [3.0, -0.1])
    assert result["ok"] is False
    assert "length differs" in result["reason"]


# --------------------------------------------------------------------------
# Gate 3 (stronger form): symmetry-equivalent sites
# --------------------------------------------------------------------------
def test_symmetry_gate_passes_identical_sites():
    symbols = ["Cr", "Zr", "Zr", "Zr"]
    result = symmetry_gate([3.6, -0.126, -0.157, -0.143], symbols)
    assert result["ok"] is True
    assert result["worst_spread"] < 0.15


def test_symmetry_gate_catches_the_archived_fcc_cr_zr_4_basis():
    """VASP gives all three Zr sites -0.087; archived gave two positive values.

    Spread 0.166 across sites the crystal makes equivalent -- that is not
    projection noise, it is the basis distinguishing sites the crystal does not.
    """

    symbols = ["Cr", "Zr", "Zr", "Zr"]
    archived = [3.6883, 0.0059, -0.1517, 0.0144]
    result = symmetry_gate(archived, symbols)
    assert result["ok"] is False
    assert result["worst_element"] == "Zr"
    assert result["worst_spread"] == pytest.approx(0.1661, abs=1e-3)


def test_symmetry_gate_accepts_the_mix07_basis():
    symbols = ["Cr", "Zr", "Zr", "Zr"]
    mix07 = [3.6437, -0.1262, -0.1567, -0.1435]
    result = symmetry_gate(mix07, symbols)
    assert result["ok"] is True
    assert result["worst_spread"] == pytest.approx(0.0305, abs=1e-3)


def test_symmetry_gate_is_not_applicable_to_single_site_elements():
    """A B2 cell has one site per element: symmetry says nothing about it."""

    result = symmetry_gate([3.0, -0.1], ["Cr", "Hf"])
    assert result["ok"] is True
    assert "not testable" in result["reason"]


def test_symmetry_gate_rejects_length_mismatch():
    result = symmetry_gate([1.0], ["Cr", "Zr"])
    assert result["ok"] is False


# --------------------------------------------------------------------------
# Parsers
# --------------------------------------------------------------------------
def test_moments_from_outcar_reads_the_last_block(tmp_path):
    """OUTCAR has one magnetization block per ionic step; the last one counts."""

    outcar = tmp_path / "OUTCAR"
    block = (
        " magnetization (x)\n\n"
        "# of ion       s       p       d     tot\n"
        "------------------------------------------\n"
        "    1     0.0   0.0   1.0   {cr}\n"
        "    2     0.0   0.0   0.0   {zr}\n"
    )
    outcar.write_text(
        "start\n" + block.format(cr="9.999", zr="9.999") + block.format(cr="3.161", zr="-0.087")
    )
    assert moments_from_outcar(outcar) == [3.161, -0.087]


def test_moments_from_exchange_out(tmp_path):
    path = tmp_path / "exchange.out"
    path.write_text(
        "Atom number        x             y             z       w_charge  w_magmom \n"
        "Cr1             0.0           0.0           0.0      7.6399    3.6437\n"
        "Zr1             0.0           2.2           2.2      9.4315   -0.1262\n"
        "\n"
    )
    assert moments_from_exchange_out(path) == [3.6437, -0.1262]


def test_wannier_quality_reports_gate_names_for_the_recipe_record():
    """The recipe file records `gates_passed`; the names must line up."""

    quality = WannierQuality(
        converged={1: True, 2: True},
        partition={"Al": 9, "Cr": 9},
        expected={"Al": 9, "Cr": 9},
        partition_ok=True,
    )
    assert quality.gates_passed == ["disentanglement", "partition"]
    assert quality.as_dict()["converged"] == {"1": True, "2": True}

# --------------------------------------------------------------------------
# Basis overrides (ISYM / SCDM): the experiment switches
# --------------------------------------------------------------------------
def test_isym_override_reaches_the_w90_incar():
    """`--isym` must actually change the INCAR, not just be parsed.

    ``htvasp/workflows/tb2j.py`` used to hard-code ``"ISYM": 0`` AFTER
    ``**self.global_incar``, so a caller's value was silently overwritten.
    The flag parsed fine, the dry-run log printed it, and the INCAR still said
    0 -- the experiment would have measured nothing.
    """

    import main_w90

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    name = "BCC-Al-Cr-2"
    structure, _ = main_w90.relaxed_structure(name)

    baseline = main_w90.build_worker(name, structure, recipe_windows=True)
    incar_default = baseline.tb2j_maker.input_set_generator.get_input_set(
        structure=structure
    ).incar
    assert incar_default["ISYM"] == 0

    overridden = main_w90.build_worker(
        name,
        structure,
        recipe_windows=True,
        basis=WannierBasisOverrides(isym=2),
    )
    incar_override = overridden.tb2j_maker.input_set_generator.get_input_set(
        structure=structure
    ).incar
    assert incar_override["ISYM"] == 2


def test_scdm_forces_dis_num_iter_to_zero():
    """SCDM builds the basis in one shot; disentanglement would replace it.

    VASP wiki, "Constructing Wannier orbitals": "When using the SCDM method
    together with Wannier90, it is recommended to set dis_num_iter = 0".
    """

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    assert WannierBasisOverrides(lscdm=True).dis_num_iter(2000) == 0
    assert WannierBasisOverrides().dis_num_iter(2000) == 2000


def test_scdm_reaches_the_incar_and_the_win():
    import main_w90

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    name = "BCC-Al-Cr-2"
    structure, _ = main_w90.relaxed_structure(name)
    worker = main_w90.build_worker(
        name, structure, basis=WannierBasisOverrides(lscdm=True)
    )
    generator = worker.tb2j_maker.input_set_generator
    incar = generator.get_input_set(structure=structure).incar
    assert incar["LSCDM"] is True
    win = generator.get_wannier90_win_string(structure=structure)
    assert "dis_num_iter = 0" in win


def test_isym_1_is_rejected():
    """ISYM=1 compresses the k-mesh wannier90 needs; refuse it loudly."""

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    with pytest.raises(ValueError, match="not allowed"):
        WannierBasisOverrides(isym=1)


def test_override_label_is_stable_for_run_ids():
    from htvasp.tb2j.basis_override import WannierBasisOverrides

    assert WannierBasisOverrides().label() == "default"
    assert WannierBasisOverrides(isym=2).label() == "isym2"
    assert WannierBasisOverrides(lscdm=True).label() == "scdm"
    assert (
        WannierBasisOverrides(isym=2, lscdm=True, cutoff_sigma=0.2).label()
        == "isym2-scdm-sig0.2"
    )


def test_ntasks_reaches_the_incar_bands():
    """``--ntasks`` must change NBANDS, not just the Slurm rank count.

    NBANDS decides whether wannier90's iterative disentanglement turns on at
    all: 3.1.0 ``parameters.F90:1617`` sets
    ``disentanglement = .false. / if (num_bands > num_wann) disentanglement =
    .true.``.  With num_wann=18, ntasks=32 rounds NBANDS to 64 (ON) while
    ntasks=18 with no extra bands gives exactly 18 (OFF -- the SCDM one-shot
    path).  If ``submit()`` did not forward ``--ntasks`` into the job command,
    the job would rebuild the input set at 32 and silently run a different
    calculation than the one measured.
    """

    import main_w90

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    name = "BCC-Al-Cr-2"
    structure, _ = main_w90.relaxed_structure(name)

    def nbands(ntasks, extra):
        worker = main_w90.build_worker(
            name,
            structure,
            ntasks=ntasks,
            basis=WannierBasisOverrides(isym=2),
        )
        generator = worker.tb2j_maker.input_set_generator
        generator.num_bands_extra = extra
        return generator.get_num_bands(18)

    assert nbands(32, 20) == 64
    assert nbands(18, 20) == 54
    assert nbands(18, 0) == 18


def test_cutoff_mu_is_refused_not_silently_dropped():
    """`CUTOFF_MU` was wired through the CLI, then proved unusable.

    The tag reaches ``WannierBasisOverrides.incar()``, but this VASP build
    rejects it (see ``test_cutoff_tags_are_refused_because_vasp_643_rejects_them``).
    The label still has to account for the value so a run id can tell two
    experiments apart, and ``cutoff_mu`` alone -- without ``LSCDM`` -- must not
    leak a tag into an INCAR that has no SCDM in it.
    """

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    override = WannierBasisOverrides(lscdm=True, cutoff_mu=3.0, cutoff_sigma=0.3)
    assert override.label() == "scdm-sig0.3-mu3"
    with pytest.raises(ValueError, match="cannot be used"):
        override.incar()

    # Without LSCDM the cutoff keys are never even considered.
    assert WannierBasisOverrides(cutoff_mu=3.0).incar() == {}


def test_w90_only_tags_do_not_leak_into_the_relax_incar():
    """`LSCDM`/`CUTOFF_MU` are Wannier90-interface tags; the relax run rejects them.

    Job 63670 (SCDM with CUTOFF_MU=15.5) died in `1-r3_relax` with
    ``Error reading item CUTOFF_MU from file INCAR ... IERR= 5`` because
    ``build_worker`` merges ``basis.incar()`` into ``global_incar``, and
    ``global_incar`` also feeds the R3 relaxation.  The W90 step still needs
    them, so the fix belongs in the relax step's filter, not at the merge.
    """

    from htvasp.workflows.tb2j import (
        W90_ONLY_INCAR_KEYS,
        _relax_incar_without_element_magmom,
    )

    global_incar = {
        "ENCUT": 520,
        "MAGMOM": {"Cr": 3.0},
        "LSCDM": True,
        "CUTOFF_MU": 15.5,
        "CUTOFF_SIGMA": 0.4,
        # ISYM is a legitimate relax tag and must survive
        "ISYM": 2,
    }
    relax = _relax_incar_without_element_magmom(global_incar, [3.0, 1.0])

    assert "LSCDM" not in relax
    assert "CUTOFF_MU" not in relax
    assert "CUTOFF_SIGMA" not in relax
    assert "MAGMOM" not in relax  # per-site list in use
    assert relax["ENCUT"] == 520
    assert relax["ISYM"] == 2  # not a W90-only key

    # And the untouched global_incar still carries them for the W90 step.
    assert global_incar["LSCDM"] is True
    assert "ISYM" not in W90_ONLY_INCAR_KEYS


def test_recipe_loads_from_the_endpoint_directory():
    """`EndpointRecipe.from_dict` must be a classmethod and the portal must load.

    It was not, so ``EndpointRecipe.from_dict(name, payload)`` passed ``name``
    as ``cls`` and raised ``TypeError: missing 1 required positional argument:
    'payload'``.  Because that happens at *module import* of ``main_w90``
    (``TB2J_ENDPOINTS`` is built by ``load_recipes()`` at import time), the
    whole portal was unimportable -- and no test imported it, so nothing caught
    it until an endpoint was loaded by hand.

    This test also pins the round trip, so the recipe record cannot grow a
    field that silently fails to persist (``isym`` did exactly that before
    ``as_dict`` learned about it).
    """

    import main_w90

    from htvasp.tb2j.recipe import EndpointRecipe

    assert len(main_w90.TB2J_ENDPOINTS) > 0

    recipe = EndpointRecipe.from_dict(
        "Test-Cell",
        {"m_cr": 1.5, "policy": "outer", "window": {"policy": "outer"}, "isym": 2},
    )
    assert recipe.name == "Test-Cell"
    assert recipe.isym == 2
    assert recipe.as_dict()["isym"] == 2


def test_isym_is_a_recipe_parameter_not_only_an_override():
    """ISYM=2 became a recipe field after it repaired FCC-Ta-Cr-4.

    With ISYM=0 the three symmetry-equivalent Cr came out
    0.064 / 1.140 / 0.523 muB (spread 1.0755); with ISYM=2 they came out
    0.578 / 0.578 / 0.578 (spread 0.0002).  A setting that changes the answer
    that much is a property of the studied cell, not a one-off experiment knob.
    """

    from htvasp.tb2j.recipe import EndpointRecipe

    assert EndpointRecipe(name="X").isym is None
    assert EndpointRecipe(name="X", isym=2).isym == 2


def test_declared_recipe_isym_reaches_the_incar_and_can_be_overridden():
    """A recipe's ``isym`` must land in the INCAR without any CLI flag.

    `FCC-Ta-Cr-4` declares ``isym: 2`` because ISYM=0 broke its symmetry-
    equivalent Cr sites.  If reading that field were gated behind
    ``recipe_windows``, a plain re-submit would silently revert to ISYM=0 and
    reproduce the defect the recipe exists to prevent -- so it is read
    unconditionally.

    An explicit ``--isym`` still wins: the experiment switch must be able to
    override a settled recipe.
    """

    import main_w90

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    structure, _ = main_w90.relaxed_structure("FCC-Ta-Cr-4")
    worker = main_w90.build_worker("FCC-Ta-Cr-4", structure)
    incar = worker.tb2j_maker.input_set_generator.get_input_set(
        structure=structure
    ).incar
    assert incar["ISYM"] == 2

    # An endpoint without a declared isym keeps the portal default.
    structure2, _ = main_w90.relaxed_structure("BCC-Al-Cr-2")
    worker2 = main_w90.build_worker("BCC-Al-Cr-2", structure2)
    incar2 = worker2.tb2j_maker.input_set_generator.get_input_set(
        structure=structure2
    ).incar
    assert incar2["ISYM"] == 0

    # The experiment override still takes precedence over the recipe.
    worker3 = main_w90.build_worker(
        "FCC-Ta-Cr-4", structure, basis=WannierBasisOverrides(isym=0)
    )
    incar3 = worker3.tb2j_maker.input_set_generator.get_input_set(
        structure=structure
    ).incar
    assert incar3["ISYM"] == 0


def test_recipe_dis_mix_ratio_reaches_the_win():
    """A recipe field the generator does not declare is silently dropped.

    ``Recipe.resolve`` returned ``dis_mix_ratio: 0.7`` for FCC-Cr-Zr-4 and
    ``build_worker`` did ``setattr(generator, "dis_mix_ratio", 0.7)``.  On a
    dataclass without that field, ``setattr`` just attaches an attribute nobody
    reads: the win kept wannier90's default 0.5 and the dry-run log still
    reported the recipe as applied.  Job 63672 ran at 0.500 while claiming 0.7.
    """

    from pathlib import Path

    import main_w90

    path = Path("data/endpoints/FCC-Cr-Zr-4/tb2jflow/runs/"
                "w90np-20261106T073233Z-90797ec829/1-r3_relax").resolve()
    if not path.is_dir():
        pytest.skip("archived FCC-Cr-Zr-4 geometry not present")

    main_w90._GEOMETRY_DIR_OVERRIDE["FCC-Cr-Zr-4"] = path
    structure, _ = main_w90.relaxed_structure("FCC-Cr-Zr-4")
    worker = main_w90.build_worker("FCC-Cr-Zr-4", structure, recipe_windows=True)
    win = worker.tb2j_maker.input_set_generator.get_wannier90_win_string(
        structure=structure
    )
    assert "dis_mix_ratio = 0.7" in win
    assert "dis_num_iter = 8000" in win


def test_dis_mix_ratio_is_omitted_when_unset():
    """No recipe field means wannier90's own default; do not write 0.5."""

    from htvasp.tb2j.input_set import Tb2jInputSetGenerator

    generator = Tb2jInputSetGenerator(num_wann=18)
    assert generator.dis_mix_ratio is None


def test_cutoff_tags_are_refused_because_vasp_643_rejects_them():
    """`CUTOFF_MU` is not a tag this VASP build knows.

    Job 63673 died in the W90 step with
    ``Error reading item CUTOFF_MU from file INCAR ... IERR= 5`` on
    ``vasp.6.4.3 19Mar24``.  Refusing it here turns a 20-minute VASP death into
    an immediate error at argument parsing.  The three SCDM runs that *did*
    work set only ``LSCDM``.
    """

    from htvasp.tb2j.basis_override import WannierBasisOverrides

    assert WannierBasisOverrides(lscdm=True).incar() == {"LSCDM": True}

    for kwargs in (
        {"cutoff_mu": 15.5},
        {"cutoff_sigma": 0.4},
        {"cutoff_type": "erfc"},
    ):
        with pytest.raises(ValueError, match="cannot be used"):
            WannierBasisOverrides(lscdm=True, **kwargs).incar()


def test_recipe_carries_the_convergence_tolerance():
    """`dis_conv_tol` has to be expressible per endpoint.

    On FCC-Cr-Zr-4 at dis_mix_ratio=0.7 the Delta was still falling
    monotonically when dis_num_iter=4000 ran out, hitting 9.985e-07 on the last
    step.  wannier90 needs three consecutive steps under the tolerance, so that
    run missed by two iterations.  The budget and the tolerance are one
    decision, and the recipe is where the decision lives.
    """

    from htvasp.tb2j.recipe import WindowRecipe

    plain = WindowRecipe.from_policy("outer").resolve(efermi=4.3, d_manifold_top=7.9)
    assert "dis_conv_tol" not in plain

    tightened = WindowRecipe(
        policy="outer", dis_conv_tol=5e-7
    ).resolve(efermi=4.3, d_manifold_top=7.9)
    assert tightened["dis_conv_tol"] == 5e-7


def test_per_site_partition_catches_what_the_element_total_hides():
    """FCC-Cr-Zr-4 with ISYM=2 gave Zr 10 / 8 / 9 while the element total was 27.

    The aggregated gate reported "Cr 9, Zr 27 -- correct" and let it through.
    The three Zr sites then came out -0.744 / -0.255 / +0.565 against VASP's
    perfectly symmetric -0.087 x3.  One function missing on one site and
    duplicated on another is exactly that defect, and exactly what the
    element total cannot see.
    """

    from pathlib import Path

    base = Path("data/endpoints/FCC-Cr-Zr-4/tb2jflow/runs")
    isym2 = base / "w90np-20261109T175916Z-977ddd3ecf" / "2-w90_static"
    if not isym2.is_dir():
        pytest.skip("archived FCC-Cr-Zr-4 ISYM=2 run not present")

    symbols = site_symbols_from_poscar(isym2 / "POSCAR")
    ok, counts = per_site_partition_ok(isym2, symbols)
    assert ok is False
    assert counts["Zr"] == [10, 8, 9]
    assert sum(counts["Zr"]) == 27  # the aggregate alone would look fine

    quality = inspect_wannier_dir(isym2)
    assert quality.partition_ok is False
    assert any("per-SITE" in issue for issue in quality.issues)


def test_per_site_partition_accepts_a_correct_run():
    from pathlib import Path

    base = Path("data/endpoints/FCC-Cr-Zr-4/tb2jflow/runs")
    isym0 = base / "w90np-20261109T133437Z-6955780ebd" / "2-w90_static"
    if not isym0.is_dir():
        pytest.skip("archived FCC-Cr-Zr-4 ISYM=0 run not present")

    symbols = site_symbols_from_poscar(isym0 / "POSCAR")
    ok, counts = per_site_partition_ok(isym0, symbols)
    assert ok is True
    assert counts["Zr"] == [9, 9, 9]
