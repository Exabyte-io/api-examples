"""Unit tests for band structure parsing and analysis."""

import numpy as np
import pytest
from mat3ra.notebooks_utils.core.entity.property.band_structure_analysis import (
    MEAN_FIELD_METHOD,
    QUASIPARTICLE_METHOD,
    align_to_valence_band_maximum,
    get_band_gaps,
    get_kpoint_path_distances,
    parse_inteqp_band_structure,
)

# Three k-points along a bent path of two steps, each of length 0.5.
KPOINTS = np.array([[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.5, 0.5, 0.0]])
EXPECTED_DISTANCES = np.array([0.0, 0.5, 1.0])

# Mean-field and quasiparticle energies (eV), shape (bands, k-points), for bands 1-3.
MEAN_FIELD_ENERGIES = np.array([[-5.0, -4.0, -3.0], [1.0, 2.0, 1.5], [3.0, 2.5, 4.0]])
QUASIPARTICLE_ENERGIES = np.array([[-5.5, -4.5, -3.5], [0.5, 1.5, 1.0], [3.5, 3.0, 4.5]])
NUMBER_OF_VALENCE_BANDS = 2


def build_inteqp_content(spin: int = 1) -> str:
    """Text of an `inteqp.x` bandstructure.dat with the rows ordered band by band, k-points fastest."""
    lines = ["# spin band kx ky kz emf eqp eqp-emf"]
    for band_index in range(MEAN_FIELD_ENERGIES.shape[0]):
        for kpoint_index, kpoint in enumerate(KPOINTS):
            mean_field = MEAN_FIELD_ENERGIES[band_index, kpoint_index]
            quasiparticle = QUASIPARTICLE_ENERGIES[band_index, kpoint_index]
            values = [spin, band_index + 1, *kpoint, mean_field, quasiparticle, quasiparticle - mean_field]
            lines.append(" ".join(str(value) for value in values))
    return "\n".join(lines)


def test_get_kpoint_path_distances_accumulates_step_lengths():
    np.testing.assert_allclose(get_kpoint_path_distances(KPOINTS), EXPECTED_DISTANCES)


def test_parse_inteqp_band_structure_reshapes_bands_by_kpoints():
    band_structure = parse_inteqp_band_structure(build_inteqp_content())
    np.testing.assert_allclose(band_structure.kpoint_path_distances, EXPECTED_DISTANCES)
    assert band_structure.band_numbers.tolist() == [1, 2, 3]
    np.testing.assert_allclose(band_structure.energies_by_method[MEAN_FIELD_METHOD], MEAN_FIELD_ENERGIES)
    np.testing.assert_allclose(band_structure.energies_by_method[QUASIPARTICLE_METHOD], QUASIPARTICLE_ENERGIES)


def test_parse_inteqp_band_structure_keeps_only_the_requested_spin():
    content = build_inteqp_content(spin=1) + "\n" + build_inteqp_content(spin=2)
    band_structure = parse_inteqp_band_structure(content, spin=2)
    assert band_structure.energies_by_method[MEAN_FIELD_METHOD].shape == MEAN_FIELD_ENERGIES.shape


def test_parse_inteqp_band_structure_rejects_a_missing_spin():
    with pytest.raises(ValueError, match="spin 2"):
        parse_inteqp_band_structure(build_inteqp_content(spin=1), spin=2)


def test_align_to_valence_band_maximum_puts_each_method_vbm_at_zero():
    band_structure = parse_inteqp_band_structure(build_inteqp_content())
    aligned = align_to_valence_band_maximum(band_structure, NUMBER_OF_VALENCE_BANDS)
    for energies in aligned.energies_by_method.values():
        assert np.max(energies[NUMBER_OF_VALENCE_BANDS - 1]) == pytest.approx(0.0)
    np.testing.assert_allclose(band_structure.energies_by_method[MEAN_FIELD_METHOD], MEAN_FIELD_ENERGIES)


def test_get_band_gaps_is_conduction_minimum_minus_valence_maximum():
    band_structure = parse_inteqp_band_structure(build_inteqp_content())
    gaps = get_band_gaps(band_structure, NUMBER_OF_VALENCE_BANDS)
    assert gaps[MEAN_FIELD_METHOD] == pytest.approx(2.5 - 2.0)
    assert gaps[QUASIPARTICLE_METHOD] == pytest.approx(3.0 - 1.5)


def test_get_band_gaps_requires_the_band_above_the_valence_bands():
    band_structure = parse_inteqp_band_structure(build_inteqp_content())
    with pytest.raises(ValueError, match="Bands 3 and 4"):
        get_band_gaps(band_structure, number_of_valence_bands=3)
