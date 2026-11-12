from __future__ import annotations

import numpy as np
import pytest

from scripts.p06_hf_ti_pretend_real import (
    TEMPERATURES, EV_PER_ATOM_TO_KJ_PER_MOL, anharmonic_band,
    gibbs_argmin_table, weighted_mode_counts,
)


def test_weighted_mode_counts_match_zero_cutoff_and_mesh_multiplicity():
    frequencies = np.array([[1.0, -1.0, 0.0], [-2.0, 2.0, 3.0]])
    weights = np.array([2, 1])

    assert weighted_mode_counts(frequencies, weights) == {
        "total": 9.0,
        "integrated": 4.0,
        "omitted_at_zero_cutoff": 5.0,
    }


@pytest.mark.parametrize(
    ("frequencies", "weights"),
    [
        (np.array([1.0, 2.0]), np.array([1, 1])),
        (np.ones((2, 3)), np.ones(1)),
        (np.array([[np.nan]]), np.ones(1)),
        (np.ones((1, 2)), np.array([-1])),
    ],
)
def test_weighted_mode_counts_reject_malformed_mesh_data(frequencies, weights):
    with pytest.raises(ValueError):
        weighted_mode_counts(frequencies, weights)


def test_diagnostic_sums_match_phonopy_for_zero_and_small_negative_frequencies():
    from types import SimpleNamespace
    from phonopy.phonon.thermal_properties import ThermalProperties

    frequencies = np.array([[-0.005, 0.0, 1.0], [2.0, -0.00001, 3.0]])
    weights = np.array([2, 1])
    mesh = SimpleNamespace(
        frequencies=frequencies, weights=weights, eigenvectors=None,
        dynamical_matrix=SimpleNamespace(primitive=SimpleNamespace(Z=1)),
    )
    result = anharmonic_band(frequencies, weights, n_atoms_cell=2, index=0)
    for key, pretend in (("drop", False), ("abs", True)):
        reference = ThermalProperties(mesh, pretend_real=pretend)
        expected = [
            reference.run_free_energy(t) / EV_PER_ATOM_TO_KJ_PER_MOL / 2 * 1000
            for t in TEMPERATURES
        ]
        assert np.isfinite(result[key]).all()
        assert result[key] == pytest.approx(expected, abs=0.001)
        assert reference.number_of_integrated_modes == (4 if not pretend else 7)


def test_gibbs_units_change_the_minimum_without_double_atom_normalization():
    result = gibbs_argmin_table(
        np.array([40.0, 43.0]), np.array([0.0, 0.09]),
        np.array([[0.0, 0.0], [0.0, -60.0]]), n_atoms_cell=2,
    )
    assert result["argmin_volume_angstrom3"] == [40.0, 43.0]
    assert result["gibbs_eV_per_cell"] == pytest.approx([0.0, -0.03])
    assert result["delta_gibbs_meV_per_atom"][1] == pytest.approx([15.0, 0.0])
