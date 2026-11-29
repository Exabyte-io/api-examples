from typing import List

from mat3ra.made.material import Material
from mat3ra.wode.context.providers import PointsGridDataProvider
from mat3ra.wode.tools.espresso import apply_planewave_cutoffs, apply_scf_kgrid, patch_workflow_qe_input
from mat3ra.wode.tools.espresso.helpers import FORTRAN_NUMBER_PATTERN
from mat3ra.wode.tools.workflow import set_assignment_value


def kgrid_from_density(material: Material, density: float, periodic_dims: tuple = (0, 1, 2)) -> List[int]:
    """
    `calculate_dimensions_from_density` of the mat3ra.wode PointsGridDataProvider holding the material.
    """
    return PointsGridDataProvider(material=material).calculate_dimensions_from_density(density, periodic_dims)


__all__ = [
    "FORTRAN_NUMBER_PATTERN",
    "apply_planewave_cutoffs",
    "apply_scf_kgrid",
    "kgrid_from_density",
    "patch_workflow_qe_input",
    "set_assignment_value",
]
