"""Independent LaO/NiO2 surface profiles on an illustrative pseudocubic film.

This is an API example, not a refined LaNiO3 structure. Lattice lengths are
Angstrom, reference HKL is in r.l.u., and widths use parent structural layers.
Run from the repository root: ``python -m examples.CTR.sublattice_film_example``.
"""

import numpy as np

from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdistributions import (
    PoissonProfile, RecenteredSkellamProfile,
)
from orgui.datautils.xrayutils.CTRfilm import (
    EpitaxyInterface, Film, PoissonSurface, SkellamSurface, SublatticeFilm,
)
from orgui.datautils.xrayutils.CTRuc import UnitCell


def main():
    """Construct and evaluate a film with independently fitted atomic fronts."""
    lno = UnitCell([3.84, 3.84, 3.84], [90., 90., 90.], name="LaNiO3")
    for species, position in [
        ("La", [0., 0., 0.]), ("O", [.5, .5, 0.]),
        ("Ni", [.5, .5, .5]), ("O", [.5, 0., .5]), ("O", [0., .5, .5]),
    ]:
        lno.addAtom(species, position, .1, .1, 1., layer=int(2*position[2]))
    lno.layerpos = {0.: 0., 1.: .5}
    parts = lno.define_sublattices({"LaO": [0, 1], "NiO2": [2, 3, 4]})

    # An illustrative substrate with the same two-plane geometry.
    substrate = UnitCell([3.84, 3.84, 3.84], [90., 90., 90.], name="substrate")
    substrate.addAtom("Sr", [0., 0., 0.], .1, .1, 1., layer=0)
    substrate.addAtom("Ti", [.5, .5, .5], .1, .1, 1., layer=1)
    substrate.layerpos = {0.: 0., 1.: .5}

    film = SublatticeFilm({
        "LaO": (
            Film(parts["LaO"], width_layers=40),
            SkellamSurface(parts["LaO"], profile=RecenteredSkellamProfile(
                t=1., k_up=.3, k_down=.2))),
        "NiO2": (
            Film(parts["NiO2"], width_layers=40),
            PoissonSurface(parts["NiO2"], profile=PoissonProfile(
                mean_change=-.8, alpha=.2))),
    }, name="film")
    interface = EpitaxyInterface(lno, substrate, name="interface")
    xtal = SXRDCrystal(substrate, interface, film, stacking=np.array([1, 2]))
    xtal.setEnergy(10000.)  # eV
    xtal["film"]["LaO"]["surface"].addFitParameter(
        "k_up", limits=(0., 2.), name="lao_up")
    xtal["film"]["NiO2"]["unitcell"].addFitParameter(
        ([0], ["oDW"]), limits=(0., 2.), name="nio2_dw")

    ell = np.linspace(.12, 1.9, 32)
    h = np.zeros_like(ell)
    k = np.zeros_like(ell)
    print("Fit parameters:", xtal.fitparnames)
    print("First three amplitudes:", xtal.F(h, k, ell)[:3])
    print("Optical profile shape:", xtal.optical_profile().shape)
    xtal.dwba.set_ctr_geometry(alpha_i=.03)
    print("First three DWBA amplitudes:",
          xtal.dwba.evaluate(h, k, ell).total_amplitude[:3])
    # Native text retains membership, branch profiles and the shared parent.
    restored = SXRDCrystal.fromStr(xtal.toStr())
    np.testing.assert_allclose(restored.F(h, k, ell), xtal.F(h, k, ell))


if __name__ == "__main__":
    main()
