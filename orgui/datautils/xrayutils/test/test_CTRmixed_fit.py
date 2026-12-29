"""Kinematic mixed-resolution data and named constraints in the fit workflow."""

from copy import deepcopy
import pickle

import numpy as np
import pytest
from silx.io.dictdump import dicttonx, nxtodict

from .. import CTRopt, CTRplotutil, CTRresolution
from .test_CTRresolution import FitCrystal, _angles


def _rod():
    centers = [0.45, 0.12, 0.45, 0.45]
    rod = CTRplotutil.CTR(
        (1, 0),
        centers,
        [1.8, 1.1, 1.4, 1.6],
        [0.15, 0.2, 0.1, 0.15],
        resolution_labels=["rock", "image", "rock", "image"],
    )
    rod.angles = _angles([0.2, 0.0, 1.2, 0.4])
    return rod


def _resolutions():
    return {
        "rock": CTRresolution.GaussianResolution(0.25, 0.4),
        "image": CTRresolution.BoxResolution(0.0),
    }


def test_labels_and_unresolved_plot(tmp_path):
    rod = _rod()
    original_labels = ("röck", "image", "röck", "image")
    rod.resolution_labels = original_labels
    with pytest.raises(ValueError):
        rod.resolution_labels = ["short"]
    assert rod.resolution_labels == original_labels
    path = tmp_path / "resolution.nxs"
    dicttonx({"entry": rod.toNXdict()}, str(path))
    restored = CTRplotutil.CTR.fromNXdict(nxtodict(str(path))["entry"])
    restored._select_points([3, 0])
    assert restored.resolution_labels == ("image", "röck")

    class IntensityOnly:
        has_coherent_amplitude = False

        def F(self, h, k, ell):
            raise AssertionError("Unresolved model has no coherent F")

        def F2(self, h, k, ell):
            return np.square(2 + ell)

    rods = CTRplotutil.CTRCollection([rod])
    model = IntensityOnly()
    same = rods.generateCollectionFromXtal(model)[0]
    np.testing.assert_allclose(same.sfI, 2 + rod.l)
    assert same.phi is None and same.resolution_labels == original_labels
    synthetic = rods.generateCollectionFromXtal(model, samples=7)[0]
    assert synthetic.phi is None and synthetic.resolution_labels is None
    individually = deepcopy(rods)
    individually.scaleToXtal(model, omitErrors=True)
    np.testing.assert_allclose(
        individually[0].sfI, rod.sfI * rod.get_scale(model, omitErrors=True)
    )
    rods.scaleToXtal(model, individual=False, lognorm=True)


def test_rectangular_convolution_observation_order_and_one_rod_scale():
    rod = _rod()
    opt = CTRopt.CTROptimizer(FitCrystal(), CTRplotutil.CTRCollection([rod]))
    models = _resolutions()
    source = np.array([0.75, 0.1, 0.0, 0.38, 0.63, 1.0])
    opt.set_resolution(models, "convolve", grid={rod.ctr_id: source})
    opt.prepareFit()
    nodes = np.unique(np.r_[source, rod.l])
    intensity = (1 + nodes**2) ** 2
    mean = []
    for i, (center, label) in enumerate(zip(rod.l, rod.resolution_labels)):
        width = models[label].width(1.0, 0.0, center, rod.angles[i])
        if width == 0:
            mean.append((1 + center**2) ** 2)
        else:
            kernel = models[label].weights(nodes - center, width)
            mean.append(
                np.trapezoid(kernel * intensity, nodes) / np.trapezoid(kernel, nodes)
            )
    prediction = np.sqrt(mean)
    assert prediction[0] != prediction[2]
    weight = rod.err**-2
    scale = np.sum(weight * rod.sfI * prediction) / np.sum(weight * prediction**2)
    np.testing.assert_allclose(opt.flat_prediction(), prediction * scale)
    assert opt._fitted_scale_count() == 1
    original = opt._pointwise_plans[0]
    opt.flat_prediction([1.1])
    assert opt._pointwise_plans[0] is original
    opt.CTRs[0].angles["gamma"][0] = 0.5
    opt.flat_prediction()
    assert opt._pointwise_plans[0] is not original


def test_disabled_angle_correction_needs_only_resolution_angles():
    """A gamma/delta-only acquisition can use both kinematic optimizers."""
    rod = _rod()
    rod.angles = rod.angles[["gamma", "delta"]]
    results = []
    for cls in (CTRopt.CTROptimizer, CTRopt.CTROptAngleCorrection):
        opt = cls(FitCrystal(), CTRplotutil.CTRCollection([rod]))
        if isinstance(opt, CTRopt.CTROptAngleCorrection):
            opt.useAnglecorr = False
        opt.set_resolution(_resolutions(), "convolve", grid={rod.ctr_id: [0., .7]})
        opt.prepareFit()
        results.append(opt.flat_prediction())
    np.testing.assert_array_equal(*results)


def test_mapped_quadrature_repeated_same_label_and_resolution_mode_change():
    rod = _rod()
    opt = CTRopt.CTROptimizer(FitCrystal(), CTRplotutil.CTRCollection([rod]))
    models = _resolutions()
    opt.fit_resolution(models["rock"], [0, 0, 0], [1, 1, 1])
    opt.set_resolution(models, calculation="sample")
    opt.set_scale_policy(rod.ctr_id, "fixed")
    opt.prepareFit()
    assert opt.fitparnames == ["crystal_scale"]
    # E[(1 + L²)²] under a Gaussian displacement around each observed center.
    sigma = np.array(
        [
            models[label].width(1.0, 0.0, rod.l[i], rod.angles[i])
            for i, label in enumerate(rod.resolution_labels)
        ]
    ) / np.sqrt(8 * np.log(2))
    expected = (1 + rod.l**2) ** 2 + (2 + 6 * rod.l**2) * sigma**2 + 3 * sigma**4
    np.testing.assert_allclose(opt.flat_prediction(), np.sqrt(expected))
    with pytest.raises(ValueError, match="kinematical"):
        opt.set_dwba(True)
    with pytest.raises(ValueError, match="convolve"):
        opt.set_resolution(models, calculation="sample", grid={rod.ctr_id: [0.2]})
    np.testing.assert_allclose(opt.flat_prediction(), np.sqrt(expected))


def test_wide_kernel_stream_matches_cached_plan_and_pickles():
    rod = _rod()
    source = np.linspace(0., 1., 31)
    args = (rod, _resolutions(), "convolve", source)
    coords, sparse = CTRresolution._pointwise_resolution_plan(*args, 10000)
    _, streamed = CTRresolution._pointwise_resolution_plan(*args, 0)
    restored = pickle.loads(pickle.dumps(streamed))
    intensity = 1 + coords[2]**2
    np.testing.assert_allclose(restored @ intensity, sparse @ intensity)


@pytest.mark.parametrize("budget", [0, 1, 1000])
def test_compact_windows_keep_original_trapezoids_and_row_order(budget):
    """Removing unused nodes must not bridge gaps in the integration weights."""
    rod = _rod()
    source = np.array([-4., -.5, .01, .11, .16, .29, .42, .48, .49, .6, 2.])
    models = _resolutions()
    coords, kernel = CTRresolution._pointwise_resolution_plan(
        rod, models, "convolve", source, budget, gaussian_cutoff=0.5
    )
    nodes = np.union1d(source, rod.l)
    assert coords[2].size < nodes.size
    assert hasattr(kernel, "nnz") == (budget == 1000)
    expected = []
    for i, (center, label) in enumerate(zip(rod.l, rod.resolution_labels)):
        model = models[label]
        width = model.width(1., 0., center, rod.angles[i])
        if width == 0:
            expected.append(1 + center**2)
            continue
        weights = model.weights(nodes - center, width)
        weights[abs(nodes - center) > 0.5 * width / np.sqrt(8 * np.log(2))] = 0
        expected.append(
            np.trapezoid(weights * (1 + nodes**2), nodes) / np.trapezoid(weights, nodes)
        )
    np.testing.assert_allclose(kernel @ (1 + coords[2]**2), expected, rtol=1e-14)
    np.testing.assert_allclose(kernel @ np.ones_like(coords[2]), 1.)


def test_measured_convolution_reuses_weights_and_allows_full_gaussian_tails():
    """A large peak beyond five sigma can still matter near a minimum."""
    ell = np.array([5.5, 0., 1., -1.])
    rod = CTRplotutil.CTR((1, 0), ell, np.ones(4), np.ones(4))
    opt = CTRopt.CTROptimizer(FitCrystal(), CTRplotutil.CTRCollection([rod]))
    model = CTRresolution.GaussianResolution(np.sqrt(8 * np.log(2)))
    opt.set_resolution(model, "convolve")
    opt.prepareFit()
    kernel = opt._measured_kernels[rod.ctr_id][2]
    # The peak is 5.5 sigma from L=0 and 4.5 sigma from L=1.
    assert kernel.getrow(1).nnz == 3
    assert kernel.getrow(2).nnz == 4
    opt.flat_prediction([1.2])
    assert opt._measured_kernels[rod.ctr_id][2] is kernel
    opt.CTRs[0].l[0] = 7.
    opt.flat_prediction()
    assert opt._measured_kernels[rod.ctr_id][2] is not kernel
    intensity = np.array([1e8, 1., 1., 1.])
    limited = opt._convolve_measured(rod, intensity, None)
    assert limited[1] == pytest.approx(1.)
    opt.set_resolution(model, "convolve", gaussian_cutoff=None, cache_entries=0)
    full = opt._convolve_measured(rod, intensity, None)
    assert full[1] > limited[1]
    np.testing.assert_allclose(
        full, CTRresolution.fast_convolve_intensity(1., 0., ell, intensity, model)
    )


@pytest.mark.parametrize("model", [CTRresolution.GaussianResolution,
                                   CTRresolution.BoxResolution])
def test_measured_convolution_shares_only_matching_grids(model):
    """Share equal built-in widths across rods and preserve live input checks."""
    rods = CTRplotutil.CTRCollection([
        CTRplotutil.CTR((h, 0), [.3, .2, .4], [1.] * 3, [.1] * 3)
        for h in (1, 2)
    ])
    opt = CTRopt.CTROptimizer(FitCrystal(), rods)
    opt.set_resolution(model(.25, .1), "convolve")
    for rod in opt.CTRs:
        rod.angles = _angles([0., .1, .2])
    opt.prepareFit()
    assert opt.cache_info()["resolution_matrices"] == 1
    before = opt.flat_prediction()
    opt.CTRs[1].angles["gamma"][1] += .11
    opt.flat_prediction()
    assert opt.cache_info()["resolution_matrices"] == 2
    opt.CTRs[1].angles = opt.CTRs[0].angles.copy()
    np.testing.assert_array_equal(opt.flat_prediction(), before)
    assert opt.cache_info()["resolution_matrices"] == 1
    opt.set_resolution(model(.25), "convolve", cache_entries=0)
    opt.prepareFit()
    assert opt.cache_info()["resolution_matrices"] == 0


def test_fitted_width_changes_invalidate_measured_kernel():
    """Repeated widths reuse the plan and a new width changes the convolution."""
    rod = _rod()
    rod._select_points([0, 1])
    opt = CTRopt.CTROptimizer(FitCrystal(), CTRplotutil.CTRCollection([rod]))
    opt.fit_resolution(
        CTRresolution.GaussianResolution(.1), [0.] * 3, [1.] * 3,
        "convolve", gaussian_cutoff=1.,
    )
    opt.prepareFit()
    initial = opt._measured_kernels[rod.ctr_id][2]
    assert initial.nnz == 2
    opt.flat_prediction([.1, 0., 0., 1.2])
    assert opt._measured_kernels[rod.ctr_id][2] is initial
    opt.flat_prediction([1., 0., 0., 1.2])
    assert opt._measured_kernels[rod.ctr_id][2].nnz == 4


def test_sample_order_and_invalid_options():
    """Sample count is independent of the convolution memory budget."""
    rod = _rod()
    opt = CTRopt.CTROptimizer(FitCrystal(), CTRplotutil.CTRCollection([rod]))
    opt.set_resolution(_resolutions(), "sample", quadrature_order=3)
    opt.prepareFit()
    assert opt._pointwise_plans[0][0][2].size == 3 * rod.l.size
    expected = opt.flat_prediction()
    for name, value in [
        ("gaussian_cutoff", 0), ("gaussian_cutoff", np.inf),
        ("gaussian_cutoff", np.nan), ("cache_entries", -1),
        ("cache_entries", 1.5), ("quadrature_order", 2),
    ]:
        with pytest.raises(ValueError, match=name):
            opt.set_resolution(None, **{name: value})
    np.testing.assert_array_equal(opt.flat_prediction(), expected)


def test_default_gaussian_window_matches_dense_full_grid():
    """A narrow Gaussian should fit the budget without distorting a smooth rod."""
    rod = _rod()
    model = CTRresolution.GaussianResolution(.01)
    source = np.linspace(0., 1., 1001)
    args = rod, model, "convolve", source, 500
    (_, _, nodes), kernel = CTRresolution._pointwise_resolution_plan(*args)
    (_, _, full), reference = CTRresolution._pointwise_resolution_plan(
        *args, gaussian_cutoff=None
    )
    radius = 5 * model.delta_l_0 / np.sqrt(8 * np.log(2))
    assert kernel.nnz == np.count_nonzero(abs(rod.l[:, None] - full) <= radius)
    assert not hasattr(reference, "nnz")
    np.testing.assert_allclose(kernel @ (1 + nodes**2), reference @ (1 + full**2),
                               rtol=1e-9)


def test_named_constraints_vector_and_portable_order(tmp_path):
    opt = CTRopt.CTROptAngleCorrection(
        FitCrystal(), CTRplotutil.CTRCollection([_rod()])
    )
    opt.fit_resolution(CTRresolution.BoxResolution(0.1), [0, 0, 0], [1, 1, 1])
    opt.add_linear_constraint(
        "sum", {"resolution_delta_l_0": 1, "crystal_scale": 2}, lower=1, upper=4
    )

    def square(values):
        assert set(values) == {"crystal_scale"}
        return values["crystal_scale"] ** 2

    opt.add_constraint("square", ["crystal_scale"], square, upper=2)
    # A unique observation grid for the existing single-width fit.
    opt.CTRs[0]._select_points([0, 1])
    opt.prepareFit()
    assert opt.get_nic() == 3
    x = opt.get_parameters()
    x[0], x[-1] = 0.2, 1.3
    expected = [1 - 2.8, 2.8 - 4, 1.3**2 - 2]
    np.testing.assert_allclose(opt.fitness(x)[1:], expected)
    np.testing.assert_allclose(opt.get_inequalconstraints(), expected)
    path = str(tmp_path / "constraints.nxs")
    dicttonx({"entry": opt.constraintsToDict()}, path)
    data = nxtodict(path)["entry"]
    with pytest.raises(ValueError, match="square"):
        opt.constraintsFromDict(data)
    np.testing.assert_allclose(opt.fitness(x)[1:], expected)
    opt.constraintsFromDict(data, functions={"square": square})
    with pytest.raises(RuntimeError, match="prepareFit"):
        opt.fitness(x)
    opt.prepareFit()
    np.testing.assert_allclose(opt.fitness(x)[1:], expected)
    opt.remove_constraint("sum")
    opt.add_constraint("unknown", ["missing"], square, upper=1)
    with pytest.raises(ValueError, match="missing"):
        opt.prepareFit()
