"""Focused integration tests for live DWBA predictions in ``CTROptimizer``."""

from unittest import mock

import numpy as np
import pytest

from .. import CTRcalc, CTRopt, CTRplotutil, CTRresolution, CTRuc


def _crystal(*, fit_x=False):
    cell = CTRuc.UnitCell([3.0, 3.0, 4.0], [90.0, 90.0, 90.0])
    cell.addAtom("C", [0.17, 0.23, 0.31], 0.18, 0.37, 1.0)
    cell.addAtom("O", [0.61, 0.47, 0.72], 0.12, 0.29, 1.0)
    cell.setEnergy(10000.0)
    cell.f[0, 11] = 0.27
    cell.f[0, 12] = 0.19
    if fit_x:
        cell.addFitParameter(([0], "x"), limits=(0.05, 0.45), name="x_position")
    return CTRcalc.SXRDCrystal(cell)


def _generated_angles(
    crystal, ctr, geometry=None, h=None, k=None, l_values=None
):
    if geometry is None:
        geometry = ctr.scan_geometry
    if h is None:
        h = ctr.harr
    if k is None:
        k = ctr.karr
    if l_values is None:
        l_values = ctr.l
    fixed_angle = 0.0 if geometry.fixed == "eq" else geometry.angle
    return CTRplotutil._calculate_angles_zmode(
        h,
        k,
        l_values,
        crystal.dwba._vlieg_angles(),
        fixed_angle,
        fixed=geometry.fixed,
        hkl_transform=crystal.uc_bulk.refHKLTransform,
        mirrorx=geometry.mirrorx,
    )


def _ctr(
    crystal,
    *,
    hk=(0.0, 0.0),
    quantity="reflectivity",
    s_fraction=1.0,
    outgoing="s",
    polarization_factor=None,
    geometry=None,
    records=True,
    keep_rule=True,
    values=None,
    l_values=None,
):
    if geometry is None:
        geometry = CTRplotutil.CTRScanGeometry("eq")
    if l_values is None:
        l_values = np.array([0.12, 0.24, 0.39])
    else:
        l_values = np.asarray(l_values, dtype=np.float64)
    if values is None:
        values = np.array([0.8, 1.1, 1.4])
    reduction = CTRplotutil.MeasurementReduction(
        quantity,
        CTRplotutil.PolarizationReduction(
            s_fraction, outgoing, polarization_factor
        ),
    )
    ctr = CTRplotutil.CTR(
        hk,
        l_values,
        np.asarray(values, dtype=np.float64),
        np.array([0.1, 0.2, 0.3]),
        reduction=reduction,
        scan_geometry=geometry,
    )
    if records:
        ctr.angles = _generated_angles(crystal, ctr)
    if not keep_rule:
        ctr.scan_geometry = None
    return ctr


def _direct_intensity_and_prefactor(state, ctr, angles, observable=None):
    if observable is None:
        observable = (
            "reflectivity"
            if ctr.reduction.quantity == "reflectivity"
            else "field_intensity"
        )
    polarization = ctr.reduction.polarization
    intensity = None
    prefactor = None
    with state.batch():
        for polarization_i, polarization_f, weight in state._polarization_pairs(
            polarization.s_fraction, polarization.outgoing
        ):
            result = state.evaluate_from_vlieg(
                *(angles[name] for name in angles.dtype.names),
                polarization_i=polarization_i,
                polarization_f=polarization_f,
            )
            contribution = weight * getattr(result, observable)
            intensity = contribution if intensity is None else intensity + contribution
            if prefactor is None:
                prefactor = result.amplitude_prefactor
    return np.asarray(intensity), np.asarray(prefactor)


def test_dwba_configuration_round_trips_and_angle_optimizer_rejects_it():
    """The small public switch round-trips and excludes angle correction."""
    crystal = _crystal()
    ctrs = CTRplotutil.CTRCollection([_ctr(crystal)])
    optimizer = CTRopt.CTROptimizer(crystal, ctrs)

    assert optimizer.get_dwba() == {"enabled": False, "bulk_attenuation": 0.0}
    optimizer.set_dwba(bulk_attenuation=0.25)
    assert optimizer.get_dwba() == {"enabled": True, "bulk_attenuation": 0.25}
    with pytest.raises(TypeError, match="enabled must be boolean"):
        optimizer.set_dwba(enabled="yes")
    with pytest.raises(ValueError, match="finite nonnegative"):
        optimizer.set_dwba(bulk_attenuation=-0.1)

    angle_optimizer = CTRopt.CTROptAngleCorrection(crystal, ctrs)
    with pytest.raises(ValueError, match="not supported.*CTROptAngleCorrection"):
        angle_optimizer.set_dwba()

    with mock.patch.object(
        optimizer.xtal.dwba,
        "evaluate_from_vlieg",
        wraps=optimizer.xtal.dwba.evaluate_from_vlieg,
    ) as evaluate:
        optimizer.prepareFit()
    assert evaluate.call_args.kwargs["bulk_mode"] == "semi_infinite"
    assert evaluate.call_args.kwargs["bulk_attenuation"] == 0.25
    optimizer.set_dwba(False)
    with pytest.raises(RuntimeError, match="requires prepareFit"):
        optimizer.flat_prediction()
    angle_optimizer.useAnglecorr = True
    with pytest.raises(ValueError, match="not supported.*CTROptAngleCorrection"):
        angle_optimizer.set_dwba()


def test_mixed_f_and_r_predictions_keep_observations_in_stored_quantities():
    """F and R are predicted independently without transforming observations."""
    crystal = _crystal()
    factor = np.array([0.73, 0.81, 0.92])
    rods = CTRplotutil.CTRCollection(
        [
            _ctr(
                crystal,
                quantity="structure_factor",
                polarization_factor=factor,
                values=[-1.0, 0.0, 2.0],
            ),
            _ctr(crystal, quantity="reflectivity", values=[0.0, 0.4, 1.2]),
        ]
    )
    optimizer = CTRopt.CTROptimizer(
        crystal, rods, scale_policy={"F": "fixed", "R": "fixed"}
    )
    optimizer.set_dwba()
    stored = [(ctr.sfI.copy(), ctr.err.copy()) for ctr in optimizer.CTRs]
    optimizer.prepareFit()

    expected = []
    for ctr in optimizer.CTRs:
        intensity, prefactor = _direct_intensity_and_prefactor(
            optimizer.xtal.dwba, ctr, ctr.angles
        )
        if ctr.reduction.quantity == "reflectivity":
            expected.append(intensity)
        else:
            expected.append(
                np.sqrt(intensity / ctr.reduction.polarization.polarization_factor)
                / np.abs(prefactor)
            )
    np.testing.assert_allclose(optimizer.flat_prediction(), np.concatenate(expected))
    for ctr, (values, errors) in zip(optimizer.CTRs, stored):
        np.testing.assert_array_equal(ctr.sfI, values)
        np.testing.assert_array_equal(ctr.err, errors)
    np.testing.assert_allclose(
        optimizer.residues(),
        np.concatenate(
            [ctr.sfI - prediction for ctr, prediction in zip(optimizer.CTRs, expected)]
        ),
    )
    assert all(ctr.err is None for ctr in optimizer.calculated_CTRs)


def test_off_specular_reflectivity_prediction_is_flux_reflectivity():
    """Stored R off specular is compared with |r|^2 * sin(alpha_f)/sin(alpha_i).

    Structure-factor data on the same rod keep the field-intensity reduction,
    so only the reflectivity prediction carries the normal-flux factor.
    """
    crystal = _crystal()
    geometry = CTRplotutil.CTRScanGeometry("in", np.deg2rad(0.4))
    l_values = np.array([0.3, 0.6, 0.9])
    rods = CTRplotutil.CTRCollection(
        [
            _ctr(crystal, hk=(1.0, 0.0), geometry=geometry, l_values=l_values),
            _ctr(
                crystal,
                hk=(1.0, 0.0),
                quantity="structure_factor",
                geometry=geometry,
                l_values=l_values,
            ),
        ]
    )
    optimizer = CTRopt.CTROptimizer(
        crystal, rods, scale_policy={"F": "fixed", "R": "fixed"}
    )
    optimizer.set_dwba()
    optimizer.prepareFit()

    reflectivity_rod, structure_rod = optimizer.CTRs
    angles = reflectivity_rod.angles
    field, prefactor = _direct_intensity_and_prefactor(
        optimizer.xtal.dwba, reflectivity_rod, angles, "field_intensity"
    )
    result = optimizer.xtal.dwba.evaluate_from_vlieg(
        *(angles[name] for name in angles.dtype.names)
    )
    alpha_i, alpha_f = result.prepared.alpha_i, result.prepared.alpha_f
    assert not np.any(result.prepared.is_specular)
    assert not np.allclose(alpha_i, alpha_f)
    flux = np.sin(alpha_f) / np.sin(alpha_i)

    np.testing.assert_allclose(
        optimizer.flat_prediction(),
        np.concatenate([field * flux, np.sqrt(field) / np.abs(prefactor)]),
        rtol=1e-12,
    )


def test_global_reflectivity_scale_multiplies_live_predictions():
    """A shared analytical R scale is fitted after live DWBA prediction."""
    crystal = _crystal()
    rods = [_ctr(crystal), _ctr(crystal)]
    for rod in rods:
        intensity, _ = _direct_intensity_and_prefactor(
            crystal.dwba, rod, rod.angles
        )
        rod.sfI = 2.5 * intensity
    optimizer = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection(rods),
        scale_policy={"R": "global"},
    )
    optimizer.set_dwba()
    optimizer.prepareFit()

    np.testing.assert_allclose(optimizer.flat_prediction(), optimizer.flat_data()[0])
    np.testing.assert_allclose(optimizer.residues(), 0.0, atol=1e-20)
    assert optimizer._fitted_scale_count() == 1


def test_crystallinity_fit_scales_off_specular_amplitude_with_fixed_optics():
    """The public optimizer exposes order and reuses its optical reference."""
    crystal = _crystal()
    crystal.uc_bulk.addCrystallinityParameter(name="bulk_order")
    rod = _ctr(crystal, hk=(1., 0.), quantity="structure_factor")
    optimizer = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([rod]), scale_policy={"F": "fixed"},
    )
    optimizer.set_dwba()
    optimizer.prepareFit()
    before = optimizer.flat_prediction().copy()
    optics = optimizer.xtal.dwba.cache_info()
    optimizer.set_parameters([0.4])
    np.testing.assert_allclose(optimizer.flat_prediction(), 0.4 * before)
    assert optimizer.xtal.dwba.cache_info()["reference_misses"] == optics[
        "reference_misses"
    ]
    optimizer.set_parameters([1.])
    np.testing.assert_allclose(optimizer.flat_prediction(), before)
    assert crystal.uc_bulk.crystallinity == 1.


@pytest.mark.parametrize(
    ("s_fraction", "outgoing", "expected_calls"),
    [
        (1.0, "s", 1),
        (1.0, "unanalysed", 2),
        (0.35, "s", 2),
        (0.35, "unanalysed", 4),
    ],
)
def test_dwba_evaluates_only_requested_polarization_pairs(
    s_fraction, outgoing, expected_calls
):
    """Zero-weight incident and unrequested outgoing channels are skipped."""
    crystal = _crystal()
    rod = _ctr(
        crystal,
        s_fraction=s_fraction,
        outgoing=outgoing,
        records=False,
    )
    optimizer = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([rod]), scale_policy={"R": "fixed"}
    )
    optimizer.set_dwba()
    state = optimizer.xtal.dwba
    with mock.patch.object(
        state, "evaluate_from_vlieg", wraps=state.evaluate_from_vlieg
    ) as evaluate:
        optimizer.prepareFit()
    assert evaluate.call_count == expected_calls


def test_one_outer_batch_reuses_the_atomic_snapshot_across_rods():
    """One objective evaluation shares snapshot and packing across rods."""
    crystal = _crystal()
    rods = CTRplotutil.CTRCollection(
        [_ctr(crystal, records=False), _ctr(crystal, records=False)]
    )
    optimizer = CTRopt.CTROptimizer(
        crystal, rods, scale_policy={"R": "fixed"}
    )
    optimizer.set_dwba()
    before = optimizer.xtal.dwba.cache_info()
    optimizer.prepareFit()
    after = optimizer.xtal.dwba.cache_info()
    assert after["snapshot_builds"] - before["snapshot_builds"] == 1
    assert after["packing_builds"] - before["packing_builds"] == 1


def _terrace_fit():
    from ._finite_optical_models import _domain_stack

    crystal = _domain_stack(.04)
    rods = CTRplotutil.CTRCollection([
        _ctr(crystal, records=False),
        _ctr(crystal, quantity="structure_factor", records=False),
        _ctr(crystal, hk=(1, 0), quantity="structure_factor", records=False),
    ])
    opt = CTRopt.CTROptimizer(crystal, rods, scale_policy={"R": "scaled"})
    opt.set_dwba()
    return opt


def test_terrace_fit_shares_captures_packings_and_fields():
    """Every domain captures one average and each populated terrace once."""
    from .. import _CTRoptical_snapshot, ctr_fitting, ctr_fitting_info

    opt = _terrace_fit()
    state = opt.xtal.dwba
    state.set_field_cache_capacity(1)
    capture = _CTRoptical_snapshot._capture
    with ctr_fitting(2, dwba_field_cache_capacity=1000):
        with mock.patch.object(
            _CTRoptical_snapshot, "_capture", wraps=capture
        ) as calls:
            opt.prepareFit()
        groups = state.profile._cached.snapshot.groups
        assert len(groups) == 2
        assert calls.call_count == sum(1 + len(g.states) for g in groups)
        assert len(state.profile._terraces.packings) == len(groups)
        assert all(len(p) == 1 for p in state.profile._terraces.packings.values())
        initial = ctr_fitting_info()["dwba_fields"]
        assert initial["entries"] > 1
        p = opt.get_parameters()
        with mock.patch.object(state, "prepare_from_vlieg",
                               side_effect=AssertionError("warm scan rebuilt")):
            baseline = opt.weighted_residues(p)
        assert ctr_fitting_info()["dwba_fields"]["misses"] == initial["misses"]
        with mock.patch.object(_CTRoptical_snapshot, "_capture",
                               side_effect=AssertionError("cap rebuilt material")):
            edited = opt.weighted_residues(p + [0., 0., 0., .2])
        assert not np.allclose(baseline, edited)
        assert ctr_fitting_info()["dwba_fields"]["misses"] > initial["misses"]
        assert state.cache_info()["field_size"] == initial["entries"]
        assert state.cache_info()["prepared_size"] == 2
        with pytest.raises(ValueError):
            opt.weighted_residues(p + [.1, 0., 0., -11.])
        np.testing.assert_array_equal(opt.weighted_residues(p), baseline)
    assert state.cache_info()["field_size"] == 1
    state.clear_cache()
    assert not state.profile._terraces.flats
    assert not state.profile._terraces.packings


@pytest.mark.parametrize("dz", [0., .01])
def test_terrace_fit_rotated_inventory(dz):
    """Only equal normal projections can share flat optical inventories."""
    from .. import _CTRoptical_snapshot as snapshot, ctr_fitting

    def _rotated():
        opt = _terrace_fit()
        opt.xtal.set_component_inc_domains(
            ["film", "surface"],
            [np.eye(3, 4), np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, dz]])],
            [.65, .35], names=["a", "b"],
        )
        return opt

    opt = _rotated()
    with ctr_fitting(2), mock.patch.object(
        snapshot, "_capture", wraps=snapshot._capture
    ) as capture:
        opt.prepareFit()
        first, second = opt.xtal.dwba.profile._cached.snapshot.groups
        assert capture.call_count == 2 + len(first.states) * (1 if dz == 0 else 2)
        assert (first.states[0] is second.states[0]) == (dz == 0)
        actual = opt.weighted_residues(opt.get_parameters())
    with mock.patch.object(snapshot, "_dry_projection", return_value=None):
        separate = _rotated()
        separate.prepareFit()
        expected = separate.weighted_residues(separate.get_parameters())
    np.testing.assert_array_equal(actual, expected)


def test_terrace_fit_reuses_geometry_across_optical_updates():
    """New optics require fresh waves but preserve the measured HKL conversion."""
    from .. import ctr_fitting

    opt = _terrace_fit()
    state = opt.xtal.dwba
    with ctr_fitting(2), mock.patch.object(
        state, "_geometry_from_vlieg", wraps=state._geometry_from_vlieg
    ) as convert:
        opt.prepareFit()
        assert convert.call_count == 2
        p = opt.get_parameters()
        opt.weighted_residues(p + [0., -.1, 0., 0.])
        opt.weighted_residues(p + [0., -.1, 0., .2])
        assert convert.call_count == 2
        rod = opt.CTRs[0]
        angles = opt._dwba_central_angles(rod)
        angles["gamma"][0] += .001
        with pytest.raises(ValueError, match="central angle records"):
            opt._validate_dwba_central_coordinates(rod, angles)
        assert convert.call_count == 3
        opt.xtal.setEnergy(opt.xtal.uc_bulk._E + 10.)
        opt._validate_dwba_central_coordinates(rod, opt._dwba_central_angles(rod))
        assert convert.call_count == 4


def test_terrace_rate_reuses_unchanged_material(monkeypatch):
    """Rebuild the two averages and only newly populated flat heights."""
    from .. import CTRdwba

    opt = _terrace_fit()
    opt.prepareFit()
    state = opt.xtal.dwba
    previous = set(state.profile._terraces.flats)
    builds = []
    snapshot = CTRdwba.DWBAState._atomic_model_snapshot

    def _track(owner, **kwargs):
        if owner._batch_snapshot is None:
            builds.append(owner)
        return snapshot(owner, **kwargs)

    monkeypatch.setattr(CTRdwba.DWBAState, "_atomic_model_snapshot", _track)
    opt.weighted_residues(opt.get_parameters() + [0., 0., .8, 0.])
    current = set(state.profile._terraces.flats)
    assert current & previous and current - previous
    assert len(builds) == 2 + len(current - previous)


def test_terrace_fit_trials_agree_with_rebuilt_domains():
    """Check mixed F/R residuals through support, lattice and density changes."""
    opt = _terrace_fit()
    state = opt.xtal.dwba
    opt.prepareFit()
    p = opt.get_parameters()
    direct = state.evaluate_from_vlieg
    for step in (np.zeros(4), [0., 0., 0., .2], [0., 0., .8, 0.],
                 [.02, 0., 0., 0.], [0., -.1, 0., 0.], np.zeros(4)):
        actual = opt.weighted_residues(p + step)
        with mock.patch.object(state, "evaluate_from_vlieg",
                               side_effect=lambda *a, **kw: direct(
                                   *a, cache_domains=False, **kw)):
            expected = opt.weighted_residues(p + step)
        np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=1e-10)


def test_terrace_batch_exception_and_in_place_edit():
    """A failed scope drops all children. A later live edit must be visible."""
    opt = _terrace_fit()
    state = opt.xtal.dwba
    rod = opt.CTRs[0]
    angles = _generated_angles(opt.xtal, rod)
    args = tuple(angles[name] for name in angles.dtype.names)
    with pytest.raises(RuntimeError, match="abort"), state.batch(), state.batch():
        original = state.evaluate_from_vlieg(*args).reflectivity
        children = [child for child, _, _ in state._batch_domains.values()]
        raise RuntimeError("abort")
    assert len(children) == 2 and not state._batch_domains
    assert all(not c._batch_depth and c._batch_snapshot is None for c in children)
    opt.xtal.uc_bulk.basis[0, 6] *= .8
    with state.batch():
        edited = state.evaluate_from_vlieg(*args).reflectivity
    expected = state.evaluate_from_vlieg(*args, cache_domains=False).reflectivity
    assert np.any(original != edited)
    np.testing.assert_allclose(edited, expected, rtol=2e-10, atol=1e-18)


def test_measured_grid_resolution_convolves_field_intensity_before_reduction():
    """Measured-grid convolution operates directly on field intensity."""
    crystal = _crystal()
    rod = _ctr(crystal, records=True, keep_rule=False)
    optimizer = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([rod]), scale_policy={"R": "fixed"}
    )
    resolution = CTRresolution.GaussianResolution(0.18)
    optimizer.set_dwba()
    optimizer.set_resolution(resolution, calculation="convolve")
    optimizer.prepareFit()

    fitted_rod = optimizer.CTRs[0]
    intensity, _ = _direct_intensity_and_prefactor(
        optimizer.xtal.dwba, fitted_rod, fitted_rod.angles
    )
    expected = CTRresolution.fast_convolve_intensity(
        fitted_rod.harr,
        fitted_rod.karr,
        fitted_rod.l,
        intensity,
        resolution,
        fitted_rod.angles,
    )
    np.testing.assert_allclose(optimizer.flat_prediction(), expected)


def test_sampling_generates_displaced_geometry_and_broadens_intensity():
    """Sampling evaluates displaced-L geometry through the CTR scan rule."""
    crystal = _crystal()
    geometry = CTRplotutil.CTRScanGeometry("in", angle=0.04)
    rod = _ctr(
        crystal,
        hk=(0.2, 0.0),
        geometry=geometry,
        records=False,
        l_values=[0.6, 0.8, 1.0],
    )
    optimizer = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([rod]), scale_policy={"R": "fixed"}
    )
    resolution = CTRresolution.BoxResolution(0.03)
    optimizer.set_dwba()
    optimizer.set_resolution(resolution, calculation="sample")
    optimizer.prepareFit()

    fitted_rod = optimizer.CTRs[0]

    def intensity(h, k, l):  # noqa: E741
        angles = _generated_angles(
            optimizer.xtal, fitted_rod, h=h, k=k, l_values=l
        )
        values, _ = _direct_intensity_and_prefactor(
            optimizer.xtal.dwba, fitted_rod, angles
        )
        return values

    central = _generated_angles(optimizer.xtal, fitted_rod)
    expected = CTRresolution.sample_intensity(
        fitted_rod.harr,
        fitted_rod.karr,
        fitted_rod.l,
        intensity,
        resolution,
        central,
    )
    np.testing.assert_allclose(optimizer.flat_prediction(), expected, rtol=2e-13)


def test_sampling_geometry_accepts_periodic_records_and_rejects_other_branch():
    """Central validation tolerates 2-pi rotations but rejects mirror branches."""
    crystal = _crystal()
    geometry = CTRplotutil.CTRScanGeometry("in", angle=0.04)
    periodic = _ctr(
        crystal,
        hk=(0.2, 0.0),
        geometry=geometry,
        l_values=[0.6, 0.8, 1.0],
    )
    periodic.angles["omega"] += 2.0 * np.pi
    accepted = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([periodic]),
        scale_policy={"R": "fixed"},
    )
    accepted.set_dwba()
    accepted.set_resolution(
        CTRresolution.GaussianResolution(0.01), calculation="sample"
    )
    accepted.prepareFit()

    wrong_branch = _ctr(
        crystal,
        hk=(0.2, 0.0),
        geometry=geometry,
        l_values=[0.6, 0.8, 1.0],
    )
    wrong_branch.scan_geometry = CTRplotutil.CTRScanGeometry(
        "in", angle=0.04, mirrorx=True
    )
    rejected = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([wrong_branch]),
        scale_policy={"R": "fixed"},
    )
    rejected.set_dwba()
    rejected.set_resolution(
        CTRresolution.GaussianResolution(0.01), calculation="sample"
    )
    with pytest.raises(ValueError, match="central measured geometry|branch"):
        rejected.prepareFit()


def test_central_angle_records_must_reconstruct_the_measured_hkl():
    """Valid Vlieg records for another coordinate cannot enter the fit."""
    crystal = _crystal()
    rod = _ctr(
        crystal,
        hk=(0.2, 0.0),
        geometry=CTRplotutil.CTRScanGeometry("in", angle=0.04),
        l_values=[0.6, 0.8, 1.0],
    )
    rod.angles["omega"] += 0.02
    optimizer = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([rod]),
        scale_policy={"R": "fixed"},
    )
    optimizer.set_dwba()

    with pytest.raises(ValueError, match="do not reproduce every measured H, K"):
        optimizer.prepareFit()


def test_dwba_preparation_rejects_missing_metadata_and_unsupported_sampling():
    """Preparation reports missing reduction/geometry and deferred sampling."""
    crystal = _crystal()
    legacy = CTRplotutil.CTR(
        (0.0, 0.0), [0.2], [1.0], [0.1], scan_geometry=CTRplotutil.CTRScanGeometry("eq")
    )
    missing_polarization = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([legacy])
    )
    missing_polarization.set_dwba()
    with pytest.raises(ValueError, match="requires polarization-reduction"):
        missing_polarization.prepareFit()

    no_geometry = _ctr(crystal, records=False)
    no_geometry.scan_geometry = None
    missing_geometry = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([no_geometry]),
        scale_policy={"R": "fixed"},
    )
    missing_geometry.set_dwba()
    with pytest.raises(ValueError, match="central angle records or CTRScanGeometry"):
        missing_geometry.prepareFit()

    records_only = _ctr(crystal, records=True, keep_rule=False)
    sampling = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([records_only]),
        scale_policy={"R": "fixed"},
    )
    sampling.set_dwba()
    sampling.set_resolution(
        CTRresolution.GaussianResolution(0.01), calculation="sample"
    )
    with pytest.raises(ValueError, match="use calculation='convolve'"):
        sampling.prepareFit()

    fitted_sampling = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([_ctr(crystal, records=False)]),
        scale_policy={"R": "fixed"},
    )
    fitted_sampling.set_dwba()
    fitted_sampling.fit_resolution(
        CTRresolution.GaussianResolution(0.01),
        [0.0, 0.0, 0.0],
        [0.1, 0.1, 0.1],
        calculation="sample",
    )
    with pytest.raises(ValueError, match="fitted-width resolution sampling"):
        fitted_sampling.prepareFit()


@pytest.mark.parametrize(
    ("attribute", "values", "message"),
    [
        ("sfI", [1.0, np.nan, -1.0], "observations must be finite real"),
        (
            "err",
            [0.1, 0.0, 0.3],
            "uncertainties must be finite and strictly positive",
        ),
        ("err", [0.1, 0.2], "must be one-dimensional and point-aligned"),
    ],
)
def test_dwba_preparation_rejects_malformed_measurement_arrays(
    attribute, values, message
):
    """Malformed arrays fail explicitly without filtering signed values."""
    crystal = _crystal()
    rod = _ctr(crystal, values=[-1.0, 0.0, 2.0])
    setattr(rod, attribute, np.asarray(values, dtype=np.float64))
    optimizer = CTRopt.CTROptimizer(
        crystal,
        CTRplotutil.CTRCollection([rod]),
        scale_policy={"R": "fixed"},
    )
    optimizer.set_dwba()

    with pytest.raises(ValueError, match=message):
        optimizer.prepareFit()


def test_live_dwba_evaluation_is_deterministic_for_a_b_a_parameters():
    """Live parameter evaluation returns exactly to its first prediction."""
    crystal = _crystal(fit_x=True)
    rod = _ctr(
        crystal,
        hk=(0.2, 0.0),
        geometry=CTRplotutil.CTRScanGeometry("in", angle=0.04),
        records=False,
        l_values=[0.6, 0.8, 1.0],
    )
    optimizer = CTRopt.CTROptimizer(
        crystal, CTRplotutil.CTRCollection([rod]), scale_policy={"R": "fixed"}
    )

    optimizer.set_dwba()
    optimizer.prepareFit()
    first_a = optimizer.flat_prediction([0.17]).copy()
    prediction_b = optimizer.flat_prediction([0.34]).copy()
    second_a = optimizer.flat_prediction([0.17]).copy()

    assert not np.array_equal(first_a, prediction_b)
    np.testing.assert_array_equal(first_a, second_a)
