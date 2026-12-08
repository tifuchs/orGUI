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


def height_model(policy):
    crystal = _stack(PoissonProfile(0, offset=0.35), 40, "primitive")
    crystal.dwba.set_ctr_geometry(alpha_i=0.003)
    return SurfaceHeightDomains(
        crystal, surface="surface", incoherent_fraction=0.205, optical_reference=policy
    )


def finite_ruo2(reference="erf"):
    root = Path(__file__).resolve().parents[4]
    source = SXRDCrystal.fromFile(
        root / "examples/CTR/RuO2_TiO2_finite_film_water.xtal"
    )
    surface = source["RuO2surface"]
    assert isinstance(surface.boundary, FiniteFilmBoundary)
    if reference == "layered":
        surface.water.type = "layered"
    else:
        surface.water.optical_reference = reference
    return source
