"""Band structures along a k-point path: parsing, alignment to the valence band maximum (VBM) and band gaps.

No display. Kept apart from `analysis.py`, which imports pymatgen's phase diagram module at load time;
that module needs tqdm, which JupyterLite does not install.

The parser reads the `bandstructure.dat` file written by BerkeleyGW's `inteqp.x`, which interpolates
the GW quasiparticle corrections from a coarse k-point grid onto a fine k-point path. Each row is

    spin, band, kx, ky, kz, E_mean_field, E_quasiparticle, E_quasiparticle - E_mean_field

with the k-point in Cartesian coordinates and the energies in eV. The rows run over the k-points for the
first band, then over the k-points for the next band, and so on.
"""

import io
from typing import Dict, NamedTuple

import numpy as np

# TODO: move this to Prode

MEAN_FIELD_METHOD = "mean-field"
QUASIPARTICLE_METHOD = "GW"

INTEQP_SPIN_COLUMN = 0
INTEQP_BAND_COLUMN = 1
INTEQP_KPOINT_COLUMNS = slice(2, 5)
INTEQP_MEAN_FIELD_ENERGY_COLUMN = 5
INTEQP_QUASIPARTICLE_ENERGY_COLUMN = 6


class BandStructure(NamedTuple):
    """Band energies of one or more methods on a shared k-point path.

    Attributes:
        kpoint_path_distances: Cumulative distance along the path at each k-point, starting at 0.
        band_numbers: Band number of each row of the energy arrays, in ascending order.
        energies_by_method: Energies (eV) of shape (number of bands, number of k-points), keyed by method name.
    """

    kpoint_path_distances: np.ndarray
    band_numbers: np.ndarray
    energies_by_method: Dict[str, np.ndarray]


def get_kpoint_path_distances(kpoints: np.ndarray) -> np.ndarray:
    """Cumulative distance along a k-point path, the x axis of a band structure plot.

    Args:
        kpoints: Cartesian k-points of shape (number of k-points, 3), in path order.

    Returns:
        Distances of shape (number of k-points,), with 0 at the first k-point.
    """
    steps = np.linalg.norm(np.diff(kpoints, axis=0), axis=1)
    return np.concatenate(([0.0], np.cumsum(steps)))


def parse_inteqp_band_structure(content: str, spin: int = 1) -> BandStructure:
    """Build a band structure from the text of an `inteqp.x` `bandstructure.dat` file.

    Args:
        content: Text of the file; lines starting with "#" are ignored.
        spin: Spin channel to keep (1 or 2).

    Returns:
        BandStructure with the MEAN_FIELD_METHOD and QUASIPARTICLE_METHOD energies.
    """
    data = np.loadtxt(io.StringIO(content), ndmin=2)
    data = data[data[:, INTEQP_SPIN_COLUMN] == spin]
    if len(data) == 0:
        raise ValueError(f"No rows for spin {spin} in the band structure file.")
    # Stable sort by band keeps each band's k-points in path order.
    data = data[np.argsort(data[:, INTEQP_BAND_COLUMN], kind="stable")]
    band_numbers = np.unique(data[:, INTEQP_BAND_COLUMN]).astype(int)
    first_band_rows = data[data[:, INTEQP_BAND_COLUMN] == band_numbers[0]]
    shape = (len(band_numbers), len(first_band_rows))
    if shape[0] * shape[1] != len(data):
        raise ValueError("Every band must be given on the same k-points.")
    return BandStructure(
        kpoint_path_distances=get_kpoint_path_distances(first_band_rows[:, INTEQP_KPOINT_COLUMNS]),
        band_numbers=band_numbers,
        energies_by_method={
            MEAN_FIELD_METHOD: data[:, INTEQP_MEAN_FIELD_ENERGY_COLUMN].reshape(shape),
            QUASIPARTICLE_METHOD: data[:, INTEQP_QUASIPARTICLE_ENERGY_COLUMN].reshape(shape),
        },
    )


def get_valence_band_index(band_structure: BandStructure, number_of_valence_bands: int) -> int:
    """Row of the highest valence band in the energy arrays.

    Args:
        band_structure: Band structure whose band numbers count from 1 at the lowest band of the system.
        number_of_valence_bands: Number of occupied bands, so the band number of the highest valence band.
    """
    rows = np.flatnonzero(band_structure.band_numbers == number_of_valence_bands)
    if len(rows) == 0 or number_of_valence_bands + 1 not in band_structure.band_numbers:
        raise ValueError(
            f"Bands {number_of_valence_bands} and {number_of_valence_bands + 1} are needed for the band edges; "
            f"the band structure has bands {band_structure.band_numbers.tolist()}."
        )
    return int(rows[0])


def align_to_valence_band_maximum(band_structure: BandStructure, number_of_valence_bands: int) -> BandStructure:
    """Shift each method's energies so that its own valence band maximum is at 0 eV.

    Args:
        band_structure: Band structure to shift.
        number_of_valence_bands: Number of occupied bands.

    Returns:
        A new BandStructure; the input is left unchanged.
    """
    valence_band_index = get_valence_band_index(band_structure, number_of_valence_bands)
    aligned_energies = {
        method: energies - np.max(energies[valence_band_index])
        for method, energies in band_structure.energies_by_method.items()
    }
    return band_structure._replace(energies_by_method=aligned_energies)


def get_band_gaps(band_structure: BandStructure, number_of_valence_bands: int) -> Dict[str, float]:
    """Band gap of each method along the path: conduction band minimum minus valence band maximum.

    Args:
        band_structure: Band structure to analyze.
        number_of_valence_bands: Number of occupied bands.

    Returns:
        Band gap (eV) keyed by method name; negative where the bands overlap.
    """
    valence_band_index = get_valence_band_index(band_structure, number_of_valence_bands)
    return {
        method: float(np.min(energies[valence_band_index + 1]) - np.max(energies[valence_band_index]))
        for method, energies in band_structure.energies_by_method.items()
    }
