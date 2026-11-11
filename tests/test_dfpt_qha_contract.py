"""Black-box contract tests for the DFPT-QHA analysis JSON.

Why black-box
-------------
The unit tests in ``test_dfpt_qha_analysis.py`` call ``analyze_dfpt_qha`` as a
job and assert on the dict it returns.  That pins what the function *returns*
but not what a consumer *sees*, and the gap is where a real regression lived:
renaming the curves to ``*_conditional`` for non-harmonic endpoints silently
broke ``--refit-vt``, which looked for ``free_energies_eV`` -- and every
function-level test stayed green because none of them read a file from disk.

So these tests start from a JSON document on the filesystem and drive the same
entry points a downstream consumer would:

1. ``analyze_dfpt_qha`` writes a document (the producer boundary).
2. ``continuous_thermal_eos`` is fed that document's own fields -- exactly as
   ``main_dfpt_qha.refit_vt`` does -- and must succeed for both spellings.
3. A consumer that only knows the plain names must fail loudly on a
   conditional endpoint rather than silently fitting a truncated curve.

Nothing here imports the producer's internals to decide what the contract is;
each test states the contract and drives it through public functions.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from maggma.stores import MemoryStore
from jobflow import JobStore

from htvasp.dfpt_qha.qha import analyze_dfpt_qha, continuous_thermal_eos


def _store(tmp_path):
    """A real jobflow store, as the pipeline uses -- not a hand-rolled stub."""

    docs = MemoryStore()
    docs.connect()
    return JobStore(docs)


def _volume(index, volume, energy, free_energy_kj, mesh_min=0.6):
    return {
        "index": index,
        "volume_angstrom3": volume,
        "static_energy_eV": energy,
        "free_energy_kJ_per_mol": list(free_energy_kj),
        "n_atoms_cell": 2,
        "n_atoms_primitive": 2,
        "mesh_diagnostic": {
            "mesh": [12, 12, 12],
            "mesh_min_THz": mesh_min,
            "mesh_min_qpoint": [-0.0417, 0.0417, 0.0417],
            "n_mesh_imaginary_modes": 1 if mesh_min < 0 else 0,
            "note": "interpolated diagnostic only; not a stability verdict",
        },
    }


def _thermal(*, conditional: bool):
    volumes = [
        _volume(i, 30.0 + i, -10.0 + 0.02 * (i - 2) ** 2, [-1.0 - 0.1 * i, -2.0])
        for i in range(5)
    ]
    doc = {"temperatures": [0.0, 300.0], "volumes": volumes}
    if conditional:
        doc["qha_applicability"] = "finite_q_soft_mode"
        doc["non_harmonic_volume_indices"] = [0, 1, 2]
    else:
        doc["qha_applicability"] = "harmonic_QHA_applicable"
        doc["non_harmonic_volume_indices"] = []
    return doc


NAME = "ENDPOINT"


def _produce(tmp_path: Path, *, conditional: bool) -> tuple[Path, dict]:
    """Run the producer and persist what it wrote, as a real run does.

    The file lands where ``main_dfpt_qha._latest_analysis_json`` looks for it,
    so ``refit_vt`` can be driven for real instead of through a copy of its
    logic.
    """

    result = analyze_dfpt_qha(_thermal(conditional=conditional)).run(_store(tmp_path))
    assert result.output["ok"] is True
    run_dir = tmp_path / "data" / "endpoints" / NAME / "dfpt-qhaflow" / "runs" / "run-1"
    run_dir.mkdir(parents=True, exist_ok=True)
    path = run_dir / f"{NAME}-dfpt-qha.json"
    path.write_text(json.dumps(result.output))
    # Re-read from disk: the file is the contract, not the in-memory dict.
    return path, json.loads(path.read_text())


def _drive_refit(tmp_path: Path, monkeypatch, *, conditional: bool) -> dict:
    """Call the real ``main_dfpt_qha.refit_vt`` against the temp tree."""

    import main_dfpt_qha

    _produce(tmp_path, conditional=conditional)
    monkeypatch.setattr(main_dfpt_qha, "root_dir", tmp_path)
    results = main_dfpt_qha.refit_vt([NAME])
    assert len(results) == 1
    vt_path = (tmp_path / "data" / "endpoints" / NAME / "dfpt-qhaflow" / "runs"
               / "run-1" / f"{NAME}-dfpt-qha-vt.json")
    assert vt_path.is_file(), results[0]
    return json.loads(vt_path.read_text())


def _as_refit_reads_it(document: dict) -> dict:
    """The exact field resolution ``main_dfpt_qha.refit_vt`` performs."""

    free = document.get("free_energies_eV")
    if free is None:
        free = document.get("free_energies_eV_conditional")
    assert free is not None, "refit found no free-energy curve in any spelling"
    return continuous_thermal_eos(
        document["volumes"],
        document["static_energies_eV"],
        free,
        document["temperatures"],
        pressure_gpa=float(document.get("pressure_gpa", 0.0)),
        n_atoms_cell=int(document.get("n_atoms_cell", 1)),
    )


# --------------------------------------------------------------------------
# The producer writes a document that survives a round trip through a file.
# --------------------------------------------------------------------------

def test_harmonic_document_round_trips_with_plain_names(tmp_path):
    path, doc = _produce(tmp_path, conditional=False)
    assert path.is_file()
    assert doc["qha_applicability"] == "harmonic_QHA_applicable"
    assert "gibbs_eV" in doc and "free_energies_eV" in doc
    assert "gibbs_eV_conditional" not in doc


def test_conditional_document_round_trips_under_suffixed_names(tmp_path):
    path, doc = _produce(tmp_path, conditional=True)
    assert path.is_file()
    assert doc["qha_applicability"] == "finite_q_soft_mode"
    assert "gibbs_eV_conditional" in doc
    assert "free_energies_eV_conditional" in doc
    assert "gibbs_eV" not in doc


# --------------------------------------------------------------------------
# A naive consumer fails loudly instead of fitting the wrong curve.
# --------------------------------------------------------------------------

def test_naive_consumer_raises_keyerror_on_a_conditional_endpoint(tmp_path):
    """Reading the plain name without checking the label must not work."""

    _, doc = _produce(tmp_path, conditional=True)
    with pytest.raises(KeyError):
        doc["gibbs_eV"]
    with pytest.raises(KeyError):
        _as_refit_reads_it_without_the_fallback(doc)


def _as_refit_reads_it_without_the_fallback(document: dict) -> dict:
    """The pre-fix refit: plain name only, no fallback."""

    return continuous_thermal_eos(
        document["volumes"],
        document["static_energies_eV"],
        document["free_energies_eV"],
        document["temperatures"],
    )


def test_a_consumer_that_checks_the_label_gets_a_usable_curve(tmp_path):
    """The label is enough to branch on: both spellings carry real numbers."""

    _, doc = _produce(tmp_path, conditional=True)
    assert doc["qha_applicability"] != "harmonic_QHA_applicable"
    curve = doc["gibbs_eV_conditional"]
    assert len(curve) == len(doc["temperatures"])
    assert all(isinstance(v, float) for v in curve)
    assert doc["conditional_reason"]


# --------------------------------------------------------------------------
# The refit path works on both, because it is what produces the diagnostics.
# --------------------------------------------------------------------------

@pytest.mark.parametrize("conditional", [False, True])
def test_refit_succeeds_on_both_endpoint_kinds(tmp_path, monkeypatch, conditional):
    """``--refit-vt`` must work on conditional endpoints too.

    It is not a consumer that needs a trustworthy G(T); it computes the BM3
    residual per temperature, which is one of the signals used to judge the
    endpoint.  Breaking it for conditional endpoints removes the diagnostic.

    This drives the real ``refit_vt``.  An earlier version of this test
    re-implemented the field lookup and therefore passed even when the
    production fallback was deleted -- a copy of the logic tests the copy.
    """

    vt = _drive_refit(tmp_path, monkeypatch, conditional=conditional)
    assert len(vt["gibbs_eV"]) == 2
    assert vt["checks"]["max_residual_meV_per_atom"] >= 0.0


def test_refit_output_carries_the_applicability_verdict(tmp_path, monkeypatch):
    """The derived -vt file must not lose the label that qualifies it."""

    vt = _drive_refit(tmp_path, monkeypatch, conditional=True)
    assert vt["qha_applicability"] == "finite_q_soft_mode"
    assert vt["non_harmonic_volume_indices"] == [0, 1, 2]
