import warnings
from importlib.metadata import version

warnings.filterwarnings(
    "ignore",
    message=r"pkg_resources is deprecated as an API",
    category=UserWarning,
    module=r"nglview",
)

__version__ = version("martini-shaker")

__all__ = [
    "__version__",
    "align_mol_to_single_traj",
    "assess_overlap_matrix",
    "bead_neighbours",
    "bonded_estimator",
    "compare_bonded",
    "describe_distribution",
    "dihedral_fitting",
    "estimator",
    "generate_virtual_sites3",
    "generate_virtual_sitesN",
    "helper",
    "iteration_history",
    "itp",
    "list_iterations",
    "map_aa2cg",
    "mapper",
    "measure_bonded_terms",
    "measurer",
    "options",
    "overlap",
    "plot",
    "plot_bonded_distributions",
    "plot_sasa_dir",
    "prepare_setup_water",
    "record_iteration",
    "render",
    "render_2d",
    "render_2dMapping",
    "render_connely_surface",
    "render_ensemble",
    "render_mapping",
    "rigid_units",
    "runSim",
    "run_SASA",
    "sasa",
    "sasa_summary",
    "set_options",
    "system_builders",
    "vsite_frames",
    "vsites",
    "write_initial_CGitp",
]

from . import (
    dihedral_fitting,
    estimator,
    helper,
    itp,
    mapper,
    measurer,
    options,
    overlap,
    plot,
    render,
    render_2d,
    sasa,
    system_builders,
    vsites,
)
from .estimator import bonded_estimator
from .itp import write_initial_CGitp
from .mapper import bead_neighbours, map_aa2cg
from .measurer import measure_bonded_terms
from .options import set_options
from .overlap import assess_overlap_matrix
from .plot import (
    compare_bonded,
    describe_distribution,
    plot_bonded_distributions,
    plot_sasa_dir,
    sasa_summary,
)
from .render import render_connely_surface, render_ensemble, render_mapping
from .render_2d import render_2dMapping
from .sasa import run_SASA
from .system_builders import (
    iteration_history,
    list_iterations,
    prepare_setup_water,
    record_iteration,
    runSim,
)
from .vsites import (
    align_mol_to_single_traj,
    generate_virtual_sites3,
    generate_virtual_sitesN,
    rigid_units,
    vsite_frames,
)
