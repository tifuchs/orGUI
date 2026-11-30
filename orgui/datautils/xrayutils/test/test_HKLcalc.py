# /*##########################################################################
#
# Copyright (c) 2020-2024 Timo Fuchs
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.
#
# ###########################################################################*/
__author__ = "Timo Fuchs"
__copyright__ = "Copyright 2020-2024 Timo Fuchs"
__license__ = "MIT License"
__version__ = "1.0.0"
__maintainer__ = "Timo Fuchs"
__email__ = "fuchs@physik.uni-kiel.de"

import unittest

from .. import HKLVlieg

import numpy as np


class TestRefractionConversions(unittest.TestCase):
    """The refraction helpers must not convert their caller's array."""

    REFRACTION_INDEX = 1.0 - 3.16e-6

    def test_conversions_leave_the_input_alone(self):
        """They used to refract in place, so a reused array drifted.

        Any loop that handed the same incidence angles to more than one
        consumer -- several ROIs sharing one ``mu`` array, say -- refracted
        them once more on every pass, so the first consumer was right and
        every later one was progressively wrong.
        """
        for convert in (
            HKLVlieg.crystalAngles_singleArray,
            HKLVlieg.vacAngles_singleArray,
        ):
            with self.subTest(convert=convert.__name__):
                angles = np.deg2rad(np.array([0.6, 1.3, 2.0]))
                original = angles.copy()

                first = convert(angles, self.REFRACTION_INDEX)
                second = convert(angles, self.REFRACTION_INDEX)

                np.testing.assert_array_equal(angles, original)
                np.testing.assert_array_equal(first, second)
                self.assertFalse(np.shares_memory(first, angles))

    def test_conversions_accept_a_read_only_array(self):
        """Broadcast views are read-only, and are a normal way to pass angles."""
        angles = np.broadcast_to(np.deg2rad(0.6), (3,))
        for convert in (
            HKLVlieg.crystalAngles_singleArray,
            HKLVlieg.vacAngles_singleArray,
        ):
            with self.subTest(convert=convert.__name__):
                result = convert(angles, self.REFRACTION_INDEX)
                self.assertEqual(np.shape(result), (3,))
                self.assertTrue(np.all(np.isfinite(result)))


class TestMuScanAngles(unittest.TestCase):
    """Fixed-azimuth inversion agrees with the forward rotation matrices."""

    def test_round_trip_scalar_and_array(self):
        """Recover measured angles without assuming equal incidence and exit."""
        lattice = HKLVlieg.Lattice([3.9, 4.1, 6.8], [90, 95, 120])
        ub = HKLVlieg.UBCalculator(lattice, 77.0)
        ub.setU(HKLVlieg.Rotation.from_euler("xyz", [0.1, -0.2, 0.3]).as_matrix())
        angles = HKLVlieg.VliegAngles(ub)
        for chi, phi in [(0, 0), (0.03, 0.06), (-0.03, -0.06), (12, -25)]:
            with self.subTest(chi=chi, phi=phi):
                positions = np.deg2rad([
                    [0.2, 2.0, 0.7, 23, chi, phi],
                    [0.5, -3.0, 1.3, 23, chi, phi],
                    [3.0, 5.0, 4.0, 23, chi, phi],
                ])
                hkls = np.array([
                    np.linalg.solve(ub.getUB(),
                                    HKLVlieg.calculate_q_phi(p, ub.getK()))
                    for p in positions
                ])
                solved = angles.anglesMuMode(hkls.T, *positions[0, 3:])
                np.testing.assert_allclose(solved, positions, atol=1e-12)
                np.testing.assert_allclose(
                    np.array(angles.anglesToHkl(*solved.T)).T, hkls, atol=1e-12
                )
                for hkl, expected in zip(hkls, positions):
                    np.testing.assert_allclose(
                        angles.anglesMuMode(hkl, *expected[3:]),
                        expected, atol=1e-12,
                    )

    def test_unreachable_reflection_and_direct_beam(self):
        """Impossible reflections stay invalid; the direct beam stays finite."""
        ub = HKLVlieg.UBCalculator(
            HKLVlieg.Lattice([4, 4, 4], [90, 90, 90]), 77.0
        )
        ub.setU(np.eye(3))
        angles = HKLVlieg.VliegAngles(ub)
        result = angles.anglesMuMode(
            np.array([[0, 10000], [0, 0], [0, 0]]), 0.1, 0.2, 0.3
        )
        np.testing.assert_allclose(result[0], [0, 0, 0, 0.1, 0.2, 0.3])
        self.assertTrue(np.all(np.isnan(result[1, :3])))


class TestBeamParallelDirection(unittest.TestCase):
    def test_direct_lattice_direction_at_fixed_chi_phi(self):
        """The projected direct vector points along +y at the solved omega."""
        lattice = HKLVlieg.Lattice([3.9, 5.1, 7.2], [83, 94, 118])
        ub = HKLVlieg.UBCalculator(lattice, 77.0)
        ub.setU(HKLVlieg.Rotation.from_euler("xyz", [0.1, -0.2, 0.3]).as_matrix())
        angles = HKLVlieg.VliegAngles(ub)
        chi, phi = 0.18, -0.23
        for direction in ([1, 0, 0], [0, 1, 0], [-1, 2, 1], [1, -2, -1]):
            with self.subTest(direction=direction):
                omega = angles.omegaForBeamParallelDirection(
                    direction, chi=chi, phi=phi
                )
                x, y, _ = angles.coordinatesAlpha(direction, omega, phi=phi, chi=chi)[0]
                self.assertAlmostEqual(x, 0)
                self.assertGreater(y, 0)

    def test_missing_orientation_or_undefined_projection(self):
        """A missing U, a surface normal and invalid indices have no azimuth."""
        ub = HKLVlieg.UBCalculator(HKLVlieg.Lattice([4] * 3, [90] * 3), 77)
        angles = HKLVlieg.VliegAngles(ub)
        with self.assertRaisesRegex(ValueError, "matrix U"):
            angles.omegaForBeamParallelDirection([1, 0, 0])
        ub.setU(np.eye(3))
        for direction in ([0, 0, 1], [0, 0, 0], [1, np.nan, 0], [1, 0]):
            with self.subTest(direction=direction), self.assertRaises(ValueError):
                angles.omegaForBeamParallelDirection(direction)


class TestLattice(unittest.TestCase):
    def testCreateLattice(self):
        lat = HKLVlieg.Lattice([3.9242, 3.9242, 3.9242], [90.0000, 90.0000, 120.0000])
        self.assertTrue(np.allclose([3.9242, 3.9242, 3.9242], lat.a))
        self.assertTrue(
            np.allclose(np.deg2rad([90.0000, 90.0000, 120.0000]), lat.alpha)
        )
        self.assertTrue(np.allclose(np.deg2rad([90.0000, 90.0000, 60.0000]), lat.beta))
        self.assertTrue(np.allclose([1.84883478, 1.84883478, 1.60113789], lat.b))

        lat.setLattice([3.9242, 3.9242, 3.9242], [90.0000, 90.0000, 120.0000])
        self.assertTrue(np.allclose([3.9242, 3.9242, 3.9242], lat.a))
        self.assertTrue(
            np.allclose(np.deg2rad([90.0000, 90.0000, 120.0000]), lat.alpha)
        )
        self.assertTrue(np.allclose(np.deg2rad([90.0000, 90.0000, 60.0000]), lat.beta))
        self.assertTrue(np.allclose([1.84883478, 1.84883478, 1.60113789], lat.b))

        lat.a = [3.9242, 3.9242, 3.9242]
        self.assertTrue(np.allclose([3.9242, 3.9242, 3.9242], lat.a))
        self.assertTrue(
            np.allclose(np.deg2rad([90.0000, 90.0000, 120.0000]), lat.alpha)
        )
        self.assertTrue(np.allclose(np.deg2rad([90.0000, 90.0000, 60.0000]), lat.beta))
        self.assertTrue(np.allclose([1.84883478, 1.84883478, 1.60113789], lat.b))

        lat.alpha = np.deg2rad([90.0000, 90.0000, 120.0000])
        self.assertTrue(np.allclose([3.9242, 3.9242, 3.9242], lat.a))
        self.assertTrue(
            np.allclose(np.deg2rad([90.0000, 90.0000, 120.0000]), lat.alpha)
        )
        self.assertTrue(np.allclose(np.deg2rad([90.0000, 90.0000, 60.0000]), lat.beta))
        self.assertTrue(np.allclose([1.84883478, 1.84883478, 1.60113789], lat.b))

    def testIsReciprocal(self):
        lat = HKLVlieg.Lattice([3.9242, 6.9242, 2.9242], [100.0000, 90.0000, 120.0000])

        xyz_rel = (np.arange(100 * 3).reshape((3, 100)) - 150) / 10.0
        hkl = (np.arange(100 * 3).reshape((3, 100)) - 150) / 10.0

        phase = 2 * np.pi * np.sum(xyz_rel * hkl, axis=0)

        xyz_cart = lat.directVectorCart(xyz_rel.T)
        self.assertTrue(np.allclose(xyz_cart, lat.R_mat @ xyz_rel))

        Q_cart = lat.reciprocalVectorCart(hkl.T)
        self.assertTrue(np.allclose(Q_cart, lat.B_mat @ hkl))

        phase_lat = np.sum(xyz_cart * Q_cart, axis=0)

        self.assertTrue(np.allclose(phase_lat, phase))


class TestUBCalculator(unittest.TestCase):
    def testKabschOrientationFit(self):
        q_crystal = np.array(
            [
                [1.0, 0.0, 0.0],
                [0.0, 2.0, 0.0],
                [0.0, 0.0, 3.0],
                [1.0, 2.0, 3.0],
            ]
        )
        expected_u = HKLVlieg.Rotation.from_euler("xyz", [0.2, -0.3, 0.4]).as_matrix()
        q_phi = np.einsum("ij,nj->ni", expected_u, q_crystal)

        fitted_u, rssd = HKLVlieg.UBCalculator.calc_U_kabsch(q_phi, q_crystal)

        self.assertTrue(np.allclose(fitted_u, expected_u))
        self.assertAlmostEqual(rssd, 0.0, places=7)

    def testReflectionMismatch(self):
        lattice = HKLVlieg.Lattice([3.9242, 3.9242, 3.9242], [90.0, 90.0, 90.0])
        ub = HKLVlieg.UBCalculator(lattice, 70.0)
        ub.setU(np.eye(3))

        angles = np.deg2rad(
            [
                [0.2, 4.0, 2.0, 10.0, 1.0, -3.0],
                [0.2, 7.0, -1.0, 15.0, 1.0, -3.0],
            ]
        )
        q_from_angles = np.array(
            [HKLVlieg.calculate_q_phi(pos, ub.getK()).flatten() for pos in angles]
        )
        hkls = np.linalg.solve(ub.getUB(), q_from_angles.T).T

        mismatch = ub.getReflectionMismatch(hkls, angles)

        self.assertTrue(np.allclose(mismatch["q_from_angles"], q_from_angles))
        self.assertTrue(np.allclose(mismatch["q_from_ub"], q_from_angles))
        self.assertTrue(np.allclose(mismatch["angle_mismatch"], 0.0))
        self.assertTrue(np.allclose(mismatch["norm_mismatch"], 0.0))
        self.assertTrue(np.allclose(mismatch["relative_norm_mismatch"], 0.0))

    def testReflectionMismatchDetectsAngleAndNormErrors(self):
        lattice = HKLVlieg.Lattice([3.9242, 3.9242, 3.9242], [90.0, 90.0, 90.0])
        ub = HKLVlieg.UBCalculator(lattice, 70.0)
        ub.setU(np.eye(3))
        angles = np.deg2rad([[0.2, 5.0, 2.0, 10.0, 1.0, -3.0]])
        measured_q = HKLVlieg.calculate_q_phi(angles[0], ub.getK()).flatten()
        expected_q = 1.1 * measured_q
        expected_q[0] += 0.05
        hkl = np.linalg.solve(ub.getUB(), expected_q)

        mismatch = ub.getReflectionMismatch(hkl, angles)
        measured_norm = np.linalg.norm(measured_q)
        expected_norm = np.linalg.norm(expected_q)
        expected_angle = np.arccos(
            np.dot(measured_q, expected_q) / (measured_norm * expected_norm)
        )

        self.assertAlmostEqual(mismatch["angle_mismatch"][0], expected_angle)
        self.assertAlmostEqual(
            mismatch["norm_mismatch"][0],
            abs(measured_norm - expected_norm),
        )
        self.assertAlmostEqual(
            mismatch["relative_norm_mismatch"][0],
            abs(measured_norm - expected_norm) / expected_norm,
        )
