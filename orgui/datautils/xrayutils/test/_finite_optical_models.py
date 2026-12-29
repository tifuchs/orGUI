"""Finite-film inputs shared by optical-profile regression tests and benchmarks."""

from pathlib import Path

import numpy as np

from ..CTRcalc import SXRDCrystal
from ..CTRdistributions import PoissonProfile
from ..CTRfilm import Film, FiniteFilmBoundary, PoissonSurface
from ..CTRincoherent import SurfaceHeightDomains
from ..CTRutil import generate_surface_termination_cells
from ._poisson_oracle import layered_cell
from .test_CTRwater import _water


def _stack(profile, width, termination, wet=False):
    # Alternating C and O planes, 3 Å apart. For the four-plane terminations,
    # edit only the outer plane of the C-ending variant.
    bank = None
    if termination != "primitive":
        cell = layered_cell(2, "film")
        bank = generate_surface_termination_cells(
            cell.supercell((1, 1, 2)), cell.layer_cycle
        )
        occupancy = {"four-plane": 1.0, "half-top": 0.5, "vacant-top": 0.0}[termination]
        end = bank[0.0]
        outer = end.basis[:, 3] == end.basis[:, 3].max()
        assert outer.sum() == 1
        end.basis[outer, 6] = end.basis_0[outer, 6] = occupancy
    film = Film(layered_cell(2, "film"), width_layers=width, name="film")
    surface = PoissonSurface(bank or film.unitcell, profile=profile, name="surface")
    crystal = SXRDCrystal(
        layered_cell(2, "bulk"), film, surface, stacking=np.array([1, 2])
    )
    if wet:
        surface.attach_water(_water("step_sharp"))
    crystal.setEnergy(10000.0)
    return crystal


def _domain_stack(mean):
    """Dry finite film, two lateral poses and a fitted Maxwell cap."""
    crystal = _stack(PoissonProfile(mean), 38, "primitive")
    crystal.apply_stacking()
    placements = [np.column_stack((np.eye(3), [x, 0., 0.])) for x in (0., .17)]
    crystal.set_component_inc_domains(
        ["film", "surface"], placements, [.65, .35], names=["a", "b"]
    )
    crystal.addFitParameter({
        "film": {"cell": "unitcell", "lattice": "c"},
        "surface": {"cell": "terminations", "lattice": "c"},
    }, (5., 7.), name="film_c")
    crystal.uc_bulk.addFitParameter(([0], "occ"), (0.5, 1.), name="occupancy")
    crystal["surface"].addFitParameter("W", (0., 50.), name="growth")
    # Initialize the fitted termination views before taking a reference.
    crystal.setParameters(crystal.getInitialParameters())
    cap = crystal.dwba.profile.add_layer(
        "cap", anchor=("film", "top"), material="film", interface="maxwell",
        interface_width=1.1, offset=2., roughness=.5, thickness=10.,
        electron_density=.1,
    )
    cap.addFitParameter("thickness", (0., 40.))
    return crystal


def height_model(policy):
    crystal = _stack(PoissonProfile(0, offset=0.35), 40, "primitive")
    crystal.dwba.set_ctr_geometry(alpha_i=0.003)
    return SurfaceHeightDomains(
        crystal, surface="surface", incoherent_fraction=0.205, optical_reference=policy
    )


def finite_ruo2(reference="erf"):
    testdata = Path(__file__).with_name("testdata")
    source = SXRDCrystal.fromFile(
        testdata / "RuO2_TiO2_finite_film_water.xtal"
    )
    surface = source["RuO2surface"]
    assert isinstance(surface.boundary, FiniteFilmBoundary)
    if reference == "layered":
        surface.water.type = "layered"
    else:
        surface.water.optical_reference = reference
    return source
