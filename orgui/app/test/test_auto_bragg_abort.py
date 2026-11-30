"""Abort the automatic Bragg workflows at their normal GUI and worker boundaries."""

from concurrent.futures import CancelledError
from functools import partial
from types import SimpleNamespace

import numpy as np
import pytest
from silx.gui import qt

from orgui.app import autoBraggSearch, autoBraggWorkflow, imagePeakFinder
from orgui.app.QReflectionSelector import AutoBraggStatusDialog
from orgui.backend.scans import SimulationScan


def test_abort_during_quiet_scan_pumps_events_without_a_candidate(monkeypatch):
    """A queued button click interrupts even a trace with no emitted peaks."""
    app = qt.QApplication.instance() or qt.QApplication([])
    dialog = AutoBraggStatusDialog()
    scan = SimulationScan((8, 8), 0., 20., 50)
    scan.images[:] = 1.
    gui = SimpleNamespace(
        fscan=scan, background_image=None, numberthreads=1,
        get_detector_mask=lambda: np.zeros((8, 8), dtype=bool),
        excludedImagesDialog=SimpleNamespace(getData=lambda: []),
        ubcalc=SimpleNamespace(
            crystal=SimpleNamespace(setEnergy=lambda _: None),
            ubCal=SimpleNamespace(getEnergy=lambda: 20.),
        ),
    )
    gui.autoFindBraggReference = partial(
        autoBraggWorkflow.auto_find_bragg_reference, gui, max_q=1.
    )
    gui.autoAddCalculatedBraggReflections = lambda *a, **kw: pytest.fail("started add")
    dialog.refl_selector = SimpleNamespace(orparent=gui)
    monkeypatch.setattr(
        "orgui.app.QReflectionSelector.qutils.warning_detailed_message",
        lambda *args: pytest.fail("Abort displayed a failure dialog."),
    )
    read = scan.get_raw_img
    reads = []

    def read_image(index):
        """Queue a user abort between two quiet frames."""
        reads.append(index)
        if index == 3:
            qt.QTimer.singleShot(0, dialog.abortBtn.click)
        return read(index)

    scan.get_raw_img = read_image
    dialog._onSeedUB()
    assert reads == [0, 1, 2, 3]
    assert dialog.stats["rejected"] == dialog.stats["candidates"] == 0
    assert "Search aborted" in dialog.summaryLabel.text()
    assert dialog.seedUBBtn.isEnabled() and not dialog.abortBtn.isEnabled()
    app.processEvents()
    dialog.close()


@pytest.mark.parametrize("seed_first", [True, False])
def test_abort_calculated_pass_keeps_committed_results_and_can_restart(seed_first):
    """Standalone and post-seed addition share the abort lifecycle."""
    app = qt.QApplication.instance() or qt.QApplication([])
    dialog = AutoBraggStatusDialog()
    accepted = []
    seed = SimpleNamespace(hkl=[1, 0, 0], peak=SimpleNamespace(imageno=0, xy=[2, 2]))

    def add(_count, check_cancelled, **kwargs):
        """Abort after one accepted reflection in the first calculated pass."""
        accepted.append(1)
        if len(accepted) == 1:
            qt.QTimer.singleShot(0, dialog.abortBtn.click)
        check_cancelled()
        return 1

    dialog.refl_selector = SimpleNamespace(orparent=SimpleNamespace(
        autoFindBraggReference=lambda **kw: seed,
        autoAddCalculatedBraggReflections=add,
    ))
    if seed_first:
        dialog._onSeedUB()
    else:
        dialog._onAddCalculated()
    assert accepted == [1]
    assert "Search aborted" in dialog.logText.toPlainText()
    assert dialog.stats["rejected"] == 0
    dialog._onAddCalculated()
    assert accepted == [1, 1]
    assert "Added 1 calculated" in dialog.logText.toPlainText()
    app.processEvents()
    dialog.close()


def test_abort_confirmation_restores_trial_orientation(monkeypatch):
    """An abort inside refinement must escape candidate rejection and restore U."""
    previous_u = np.eye(3)
    trial_u = np.diag([-1., -1., 1.])
    ub = SimpleNamespace(U=previous_u)
    ub.getU = lambda: ub.U
    ub.setU = lambda U: setattr(ub, "U", U)
    gui = SimpleNamespace(
        ubcalc=SimpleNamespace(ubCal=ub, crystal=None),
        fscan=[], background_image=None, numberthreads=1,
        searchPixelCoordHKL=lambda hkl: {
            "selectable_1": True, "imageno_1": 0, "xy_1": [5., 5.],
        },
    )
    monkeypatch.setattr(autoBraggSearch, "allowed_bragg_with_intensity",
                        lambda *_: ([[2, 0, 0]], [1.], [1.]))
    monkeypatch.setattr(autoBraggSearch, "estimate_rocking_intensity", lambda _: None)
    refining = False

    def check_cancelled():
        """Deliver the abort from inside a local refinement."""
        if refining:
            np.testing.assert_array_equal(ub.U, trial_u)
            raise CancelledError()

    def refine(*args, check_cancelled, **kwargs):
        """Model cancellation while reading a confirmation window."""
        nonlocal refining
        refining = True
        check_cancelled()

    monkeypatch.setattr(autoBraggSearch, "refine_peak_3d", refine)
    workflow = autoBraggWorkflow.AutoBraggWorkflow(gui, check_cancelled)
    workflow._automaticReflectionIntensity = lambda _: 1.
    seed = SimpleNamespace(U=trial_u, hkl=[1, 0, 0],
                           peak=SimpleNamespace(evidence=SimpleNamespace(scan_p=1e-10)))
    with pytest.raises(CancelledError):
        workflow._confirmAutomaticBraggSeed(seed, max_q=3.)
    np.testing.assert_array_equal(ub.U, previous_u)


def test_abort_during_second_calculated_candidate_preserves_first(monkeypatch):
    """An abort at mismatch validation commits neither a second row nor a new U."""
    refs = []
    updates = []
    candidates = [
        SimpleNamespace(hkl=[h, 0, 0], xy=np.array([2., 2.]), imageno=h)
        for h in (1, 2)
    ]
    gui = SimpleNamespace(
        fscan=range(3), background_image=None, numberthreads=1,
        get_detector_mask=lambda: np.zeros((4, 4), dtype=bool),
        excludedImagesDialog=SimpleNamespace(getData=lambda: []),
        reflectionSel=SimpleNamespace(
            getBraggCandidates=lambda **kw: candidates,
            addReflection=lambda event, index, hkl: refs.append(index),
        ),
        ubcalc=SimpleNamespace(getReflectionMismatch=lambda *_: {
            "angle_mismatch": [0.], "norm_mismatch": [0.],
        }),
    )
    aborted = False

    def status(event, **kwargs):
        """Request a stop while the second candidate is under validation."""
        nonlocal aborted
        if event == "additional_mismatch" and refs:
            aborted = True

    def check_cancelled():
        """Deliver the pending abort before another reference is committed."""
        if aborted:
            raise CancelledError()

    workflow = autoBraggWorkflow.AutoBraggWorkflow(gui, check_cancelled)
    workflow._automaticPeakAngles = lambda peak: np.zeros(6)
    workflow._recalculateAutomaticUFromReflections = lambda: updates.append(refs.copy())
    def refine(_scan, candidate, **kwargs):
        """Supply a significant peak so the test reaches the commit checkpoint."""
        return autoBraggSearch.RefinedPeak(
            candidate, candidate.xy, candidate.imageno, 0., 100.,
            evidence=autoBraggSearch.RockingEvidence(100, 0, 100., 1e-30, 1e-20),
        )

    monkeypatch.setattr(autoBraggSearch, "refine_peak_3d", refine)
    with pytest.raises(CancelledError):
        workflow.autoAddCalculatedBraggReflections(
            2, status_callback=status, intensity_ratio_check=False,
        )
    assert refs == [1]
    assert updates == [[1]]


@pytest.mark.parametrize("operation", ["stream", "refine"])
def test_abort_stops_threaded_image_reads(operation):
    """Do not drain the rest of a large scan or rocking window after abort."""
    scan = SimulationScan((4, 4), 0., 50., 100)
    read = scan.get_raw_img
    reads = []

    def read_image(index):
        """Record detector reads made by the worker pool."""
        reads.append(index)
        return read(index)

    def check_cancelled():
        """Stop once the initial detector frames have been read."""
        if len(reads) >= 3:
            raise CancelledError()

    scan.get_raw_img = read_image
    with pytest.raises(CancelledError):
        if operation == "stream":
            list(autoBraggSearch.iter_sharp_peak_candidates(
                scan, max_workers=2, prefetch=10, check_cancelled=check_cancelled
            ))
        else:
            imagePeakFinder.calc_image_range(
                scan, [0., 50.], max_workers=2, check_cancelled=check_cancelled
            )
    assert 3 <= len(reads) <= 12
