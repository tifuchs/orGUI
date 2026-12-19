"""Measure atom-partition dispatch only; this is not a surface-model benchmark."""

import json
from statistics import median
from time import perf_counter

import numpy as np
from numpy.testing import assert_allclose

from orgui.datautils.xrayutils.CTRuc import HAS_CPP_ACCEL, UnitCell
from orgui.datautils.xrayutils._CTRthreads import ctr_threads


def main():
    """Compare one native motif with two and three disjoint atom selections."""
    cell = UnitCell([3.84, 3.84, 3.84], [90., 90., 90.], name="LaNiO3_probe")
    for name, position in [
        ("La", [0., 0., 0.]), ("O", [.5, .5, 0.]),
        ("Ni", [.5, .5, .5]), ("O", [.5, 0., .5]), ("O", [0., .5, .5]),
    ]:
        cell.addAtom(name, position, .1, .1, 1.)
    cell.setEnergy(10000.)
    matrices, weights = cell._scattering_domains()
    whole = cell._coherent_basis()
    partitions = [([0, 1], [2, 3, 4]), ([0], [2], [1, 3, 4])]
    selected = []
    for partition in partitions:
        selected.append([
            (whole[0][rows].copy(), whole[1][rows].copy(),
             [whole[2][i] for i in rows], whole[3])
            for rows in partition
        ])
    results = []
    with ctr_threads(1):
        for count in [32, 512, 4096]:
            h = np.full(count, .73)
            k = np.full(count, -.41)
            ell = np.linspace(.11, 5.91, count)

            def evaluate(parts):
                return sum(cell._sum_finite_cell(h, k, ell, matrices, weights, part)
                           for part in parts)

            reference = evaluate([whole])
            for parts in selected:
                assert_allclose(evaluate(parts), reference, rtol=2e-13, atol=2e-12)
            variants = [[whole], *selected]
            for variant in variants:
                evaluate(variant)
            samples = [[] for _ in variants]
            repeats = max(15, 12000 // count)
            for round_index in range(7):
                # Rotate order to reduce systematic warmup/clock bias.
                for offset in range(len(variants)):
                    index = (round_index + offset) % len(variants)
                    start = perf_counter()
                    for _ in range(repeats):
                        evaluate(variants[index])
                    samples[index].append((perf_counter() - start) / repeats)
            timings = [median(sample) for sample in samples]
            results.append(dict(points=count, microseconds=[v * 1e6 for v in timings],
                                ratios=[v / timings[0] for v in timings]))
    print(json.dumps(dict(native=HAS_CPP_ACCEL, threads=1,
                         variants=["whole", "LaO_NiO2", "La_Ni_O"], results=results),
                     indent=2))


if __name__ == "__main__":
    main()
