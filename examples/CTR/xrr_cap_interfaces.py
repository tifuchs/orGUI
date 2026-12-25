"""Reproduce the two cap figures from the DWBA guide.

Run "python -m examples.CTR.xrr_cap_interfaces" from the repository root.
With orGUI installed, run the downloaded script directly.
Images go to the current directory or the directory supplied as an argument.
The synthetic single-element cell sets the electron count and optical factors.
It is not a structural model of nickel.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal, UnitCell
from orgui.datautils.xrayutils.CTRdistributions import PoissonProfile
from orgui.datautils.xrayutils.CTRfilm import EpitaxyInterface, Film, PoissonSurface
from orgui.datautils.xrayutils.CTRincoherent import SurfaceHeightDomains
from orgui.datautils.xrayutils.CTRopticalfit import OpticalProfileModel
from orgui.datautils.xrayutils.CTRoptics import HC_KEV_ANGSTROM

try:
    from datautils import styles
except ImportError:
    styles = None  # The numerical example also runs without the plot styles.

FILM = 1.896853  # e/Å³
ENERGY = 10.0  # keV
Q = np.linspace(0.005, 0.8, 600)  # Å⁻¹
ALPHA = np.arcsin(Q * HC_KEV_ANGSTROM / (4 * np.pi * ENERGY))  # radians
DZ = 0.005  # Å, plot sampling interval
Z = (np.arange(-1200, 4000) + 0.5) * DZ  # sample between terrace edges


def _cell(name):
    # One 28-electron atom in a 3 Å repeat. Match the desired bulk density.
    a = np.sqrt(28 / (3 * FILM))
    cell = UnitCell([a, a, 3.0], [90.0, 90.0, 90.0], name=name)
    cell.addAtom("Ni", [0.0, 0.0, 0.0], 0.1, 0.1, 1.0, layer=0)
    return cell


def _profile(rough, step=0.025):
    interface = EpitaxyInterface(_cell("top"), _cell("bottom"), name="interface")
    film = Film(_cell("material"), width_layers=10, name="film")
    components = [interface, film]
    if rough:
        components.append(
            PoissonSurface(
                film.unitcell, profile=PoissonProfile(0, offset=0.5), name="surface"
            )
        )
    crystal = SXRDCrystal(
        _cell("substrate"), *components, stacking=np.arange(1, len(components) + 1)
    )
    crystal.setEnergy(1000 * ENERGY)  # setEnergy expects eV
    crystal.apply_stacking()
    source = crystal
    if rough:
        source = SurfaceHeightDomains(
            crystal,
            surface="surface",
            incoherent_fraction=0.0,
            optical_reference="state_specific",
        )
    return OpticalProfileModel.from_model(source, slab_size=step)


def _curves(rough, density, interface):
    profile = _profile(rough)
    states = profile.state_profiles()
    # The substrate is optically identical to the film up to the surface.
    edges = [(s.probability, s.baseline.boundaries[-1]) for s in states]
    z = Z + sum(p * h for p, h in edges)
    film = FILM * sum(p * (z < h) for p, h in edges)
    if interface:
        profile.add_layer(
            "cap",
            anchor=("film", "top"),
            material="film",
            interface=interface,
            interface_width=1.0,
            roughness=2.05,
            electron_density=density,
            offset=0.25,
            equivalent_thickness=10.4,
        )
        summary = profile.layer_summary("cap")
        np.testing.assert_allclose(summary.areal_density, density * 10.4)
        np.testing.assert_allclose(profile.added_areal_density(), density * 10.4)
    _, cap = profile.added_electron_density(z)
    total = film + cap
    # Broaden only the plotted derivative. Propagation uses the original slabs.
    gradient = gaussian_filter1d(np.gradient(total, DZ), 0.10 / DZ)
    return (cap if interface else film), total, gradient, profile.reflectivity(ALPHA)


def _figure(density, filename):
    fig, axes = plt.subplots(4, 2, sharey="row", figsize=(7, 7.6))
    fig.subplots_adjust(
        left=0.116, right=0.98, bottom=0.075, top=0.88, hspace=0.36, wspace=0.13
    )
    title = f"Film {FILM:.3f} e Å$^{{-3}}$     ·     Cap {density:.3f} e Å$^{{-3}}$"
    fig.suptitle(title, fontsize=11, weight="bold", y=0.993)
    lines = [
        (None, "Bare film", "#888888", "-", 1.5),
        ("erf", "Independent erf", "#CC3311", "-", 1.1),
        ("maxwell", "Maxwell", "#0072B2", "--", 1.25),
    ]
    for col, title in enumerate(("Flat film", "Two terraces, 3 Å apart")):
        axes[0, col].set_title(title, fontsize=9, weight="bold")
        for model, label, color, ls, lw in lines:
            values = _curves(bool(col), density, model)
            for row, y in enumerate(values):
                axes[row, col].plot(
                    Q if row == 3 else Z, y, color=color, label=label, ls=ls, lw=lw
                )
        for ax in axes[:3, col]:
            ax.set(xlim=(-5, 18), xticks=[-5, 0, 5, 10, 15])
        axes[0, col].set_ylim(-0.08, 2.2)
        axes[1, col].set_ylim(-0.08, 3.0)
        axes[2, col].set(
            xlabel="Height relative to mean film top (Å)", ylim=(-8.2, 1.3)
        )
        axes[3, col].set(
            yscale="log",
            xlim=(0, 0.8),
            ylim=(1e-9, 2),
            yticks=10.0 ** np.arange(-8, 1, 2),
            xlabel=r"$q_z$ (Å$^{-1}$)",
        )
    labels = [
        "Components (e Å$^{-3}$)",
        "Total (e Å$^{-3}$)",
        "Gradient (e Å$^{-4}$)",
        "Reflectivity",
    ]
    for ax, label in zip(axes[:, 0], labels):
        ax.set_ylabel(label)
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.5, 0.962),
    )
    if styles:
        styles.check_figure_colors(fig)
    fig.savefig(filename, dpi=300)
    plt.close(fig)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=Path.cwd())
    directory = parser.parse_args().directory
    directory.mkdir(parents=True, exist_ok=True)
    if styles:
        styles.use("JACS_comm")
    else:
        plt.rcParams.update({"font.size": 8})
    _figure(FILM, directory / "xrr_cap_matched.png")
    _figure(0.61, directory / "xrr_cap_unequal.png")


if __name__ == "__main__":
    _main()
