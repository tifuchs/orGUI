"""Isolate the finite termination reference-depth bookkeeping change.

Run from the checkout root with ``python -m
benchmarks.termination_footprint.benchmark --output
benchmarks/termination_footprint/results.json``. Only one method is replaced
temporarily; the native binary, all other code and physical inputs are shared.
"""

import argparse
import copy
from contextlib import contextmanager
import hashlib
import inspect
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np
from numpy.testing import assert_allclose

from orgui.datautils.xrayutils import ctr_threads
from orgui.datautils.xrayutils.CTRcalc import SXRDCrystal
from orgui.datautils.xrayutils.CTRdistributions import RecenteredSkellamProfile
from orgui.datautils.xrayutils.CTRfilm import Film, SkellamSurface
from orgui.datautils.xrayutils.CTRuc import CTR_ACCEL_BACKEND, UnitCell
from orgui.datautils.xrayutils.CTRutil import generate_surface_termination_cells
from orgui.datautils.xrayutils._CTRoptical_snapshot import freeze_model
from orgui.datautils.xrayutils import _CTRsurface_states as states


def _old_termination_records(self, height):
    # Exact pre-fix algorithm, self-contained rather than tied to a scratch file.
    surface = self.surface
    film_population = states._motif_population(self.top_film.unitcell)
    depth = max(len(c.crystallinity_layers)
                for c in surface.termination_cells.values())
    if (self.exposure_policy == "native_or_unreconstructed"
            and self._complete_motif(height, depth)):
        geometry = surface._layer_domain_geometry(height-1)
        for role, cell, matrix, weight in (
            ("termination", geometry.surface_uc, geometry.surface_matrix,
             surface._termination_domain_occupancy[geometry.layer_id]),
            ("termination_reference", geometry.reference_uc,
             geometry.reference_matrix, -film_population),
        ):
            yield states._MaterialRecord(
                self.top_film.name, role, cell,
                surface._with_below_translation(matrix, cell), weight,
                0., 0., (role, height))


@contextmanager
def _method(function):
    previous = states._SurfaceStatePlan._termination_records
    states._SurfaceStatePlan._termination_records = function
    try:
        yield
    finally:
        states._SurfaceStatePlan._termination_records = previous


def _cell():
    cell = UnitCell([8., 8., 8.], [90., 90., 90.], name="synthetic")
    for plane in range(4):
        for atom in range(6):
            cell.addAtom("O" if atom % 2 else "Ru",
                         [(atom % 3)/3, (atom//3)/2, plane/4],
                         .3, .3, 1., layer=plane)
    cell.layerpos = {float(i): i/4 for i in range(4)}
    return cell


def _model(repeats):
    cell = _cell()
    slab = cell.supercell((1, 1, repeats))
    # A true reconstructed termination, so surface/reference terms do not
    # simply cancel as identical atom tables during evaluation.
    slab.basis[:, 4:6] += .02
    slab.basis_0 = slab.basis.copy()
    bank = generate_surface_termination_cells(slab, cell)
    surface = SkellamSurface(bank, name="surface",
                             profile=RecenteredSkellamProfile(1., .15, .25, -2.))
    film = Film(cell, width_layers=40, name="film")
    crystal = SXRDCrystal(copy.deepcopy(cell), film, surface,
                          stacking=np.array([1, 2]))
    crystal.setEnergy(10000.)
    crystal.dwba.set_ctr_geometry(alpha_i=.03)
    return crystal


def _rods(count):
    ell = np.linspace(.55, 1.75, count)
    return [(np.full(count, h), np.full(count, k), ell)
            for h, k in ((0., 0.), (1., 0.), (1., 1.))]


def _kinematic(model, rods):
    # Standalone public calls take fresh material snapshots; no profile cache
    # or optimizer object can hide the changed eligibility work.
    return np.concatenate([model.F(*rod) for rod in rods])


def _dwba(model, rods):
    with model.dwba.batch():
        return np.concatenate([model.dwba.evaluate(*rod).total_amplitude
                               for rod in rods])


def _freeze(model):
    return freeze_model(model)


def _check_freeze(actual, reference):
    arrays = []
    for group, old_group in zip(actual.groups, reference.groups, strict=True):
        arrays.extend([(group.common.values, old_group.common.values),
                       (group.common.boundaries, old_group.common.boundaries)])
        for state, old_state in zip(group.states, old_group.states, strict=True):
            assert state.state_id == old_state.state_id
            assert state.probability == old_state.probability
            arrays.extend([(state.profile.values, old_state.profile.values),
                           (state.profile.boundaries, old_state.profile.boundaries)])
            assert state.films.keys() == old_state.films.keys()
            for name, film in state.films.items():
                previous = old_state.films[name]
                for field in ('rho', 'delta_beta', 'material_optics',
                              'growth_heights', 'growth_weights', 'bottom', 'top'):
                    arrays.append((np.asarray(getattr(film, field)),
                                   np.asarray(getattr(previous, field))))
    maximum = 0.
    for value, previous in arrays:
        assert value.shape == previous.shape
        assert_allclose(value, previous, rtol=2e-11, atol=2e-12)
        if value.size:
            maximum = max(maximum, float(np.max(np.abs(value-previous))))
    return {'max_absolute_error': maximum, 'arrays_checked': len(arrays),
            'groups': len(actual.groups),
            'states': sum(len(group.states) for group in actual.groups)}


def _measure(function, work, rounds, repeats):
    samples = {"old": [], "new": []}
    for turn in range(rounds):
        for label in (("old", "new") if turn % 2 == 0 else ("new", "old")):
            with _method(function[label]):
                work()  # Excluded warmup; every timed call still creates snapshots.
                start = perf_counter()
                for _ in range(repeats):
                    work()
                samples[label].append((perf_counter()-start)/repeats)
    medians = {label: median(values) for label, values in samples.items()}
    return {"seconds": medians, "new_over_old": medians["new"]/medians["old"],
            "samples_seconds": samples,
            "paired_ratios": [new/old for old, new in
                              zip(samples["old"], samples["new"], strict=True)]}


def main():
    """Check numerical equivalence, then alternate old/new timed samples."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--points", type=int, default=512)
    parser.add_argument("--slab-repeats", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--modes", nargs="+", default=["eligibility", "kinematic",
                                                     "dwba", "freeze"])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if min(args.rounds, args.repeats, args.points, *args.slab_repeats) < 1:
        parser.error('rounds, repeats, points and slab repeats must be positive')
    current = states._SurfaceStatePlan._termination_records
    functions = {"old": _old_termination_records, "new": current}
    report = {"python": platform.python_version(), "numpy": np.__version__,
              "platform": platform.platform(), "backend": CTR_ACCEL_BACKEND,
              "threads": 1, "rounds": args.rounds, "timed_repeats": args.repeats,
              "points_per_rod": args.points, "rods": 3,
              "current_method_sha256": hashlib.sha256(
                  inspect.getsource(current).encode()).hexdigest(), "results": []}
    with ctr_threads(1):
        for slab_repeats in args.slab_repeats:
            model = _model(slab_repeats)
            plan = model._surface_state_plan()
            _, indices, masses, _ = plan._snapshot()
            heights = [int(i) for i, mass in zip(indices, masses) if mass > 0]
            rods = _rods(args.points)

            def eligibility():
                return [(record.role, record.weight)
                        for height in heights
                        for record in plan._termination_records(height)]

            workloads = {"eligibility": eligibility,
                         "kinematic": lambda: _kinematic(model, rods),
                         "dwba": lambda: _dwba(model, rods),
                         "freeze": lambda: _freeze(model)}
            for mode in args.modes:
                work = workloads[mode]
                with _method(functions["old"]):
                    reference = work()
                with _method(functions["new"]):
                    actual = work()
                if mode == "eligibility":
                    assert reference == actual
                    equivalence = {"exact": True, "emitted_records": len(actual)}
                elif mode == 'freeze':
                    equivalence = _check_freeze(actual, reference)
                else:
                    assert_allclose(actual, reference, rtol=2e-11, atol=2e-12)
                    equivalence = {"max_absolute_error": float(
                        np.max(np.abs(actual-reference))), "rtol": 2e-11,
                        "atol": 2e-12}
                repetitions = 100 if mode == "eligibility" else args.repeats
                row = {"slab_repeats": slab_repeats, "parent_atoms": 24,
                       "parent_planes": 4, "represented_depth": 4*slab_repeats,
                       "nominal_layers": 40, "positive_height_states": len(heights),
                       "mode": mode, "timed_repeats": repetitions,
                       "equivalence": equivalence,
                       **_measure(functions, work, args.rounds, repetitions)}
                report["results"].append(row)
                print(json.dumps({key: value for key, value in row.items()
                                  if key != "samples_seconds"}), flush=True)
    assert states._SurfaceStatePlan._termination_records is current
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
