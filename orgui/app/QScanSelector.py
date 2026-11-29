# /*##########################################################################
#
# Copyright (c) 2020-2025 Timo Fuchs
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
__copyright__ = "Copyright 2020-2025 Timo Fuchs"
__license__ = "MIT License"
__version__ = "1.3.0"
__maintainer__ = "Timo Fuchs"
__email__ = "tfuchs@cornell.edu"

import logging
import os
from scipy.optimize import root_scalar
import numpy as np
from dateutil import parser as dateparser

from silx.gui import qt

from silx.gui import icons
from silx.gui.plot.AlphaSlider import NamedImageAlphaSlider
# from silx.gui.widgets import HorizontalSliderWithBrowser

import silx.gui.hdf5
from silx.gui.data import DataViewerFrame
import h5py
import traceback

from .. import resources
from ..backend import backends, scans
from . import qutils
from . import integration_corrections
from .config_data import CorrectionState
from ._option_keys import LegacyKeyDict, canonical_options
from .QReflectionSelector import QReflectionAnglesDialog
from .QHKLDialog import HKLDialog

from contextlib import contextmanager

logger = logging.getLogger(__name__)


@contextmanager
def blockSignals(qobjects):
    try:
        for obj in qobjects:
            obj.blockSignals(True)
        yield
        for obj in qobjects:
            obj.blockSignals(False)
    except TypeError:
        qobjects.blockSignals(True)
        yield
        qobjects.blockSignals(False)


class QScanSelector(qt.QMainWindow):
    sigScanChanged = qt.pyqtSignal(object)
    sigImagePathChanged = qt.pyqtSignal(object)
    sigImageNoChanged = qt.pyqtSignal(object)
    sigROIChanged = qt.pyqtSignal()
    sigROIintegrate = qt.pyqtSignal()
    sigSearchHKL = qt.pyqtSignal(list)
    sigRefreshH5 = qt.pyqtSignal()

    def __init__(self, parentmainwindow, parent=None):
        qt.QMainWindow.__init__(self, parent=None)
        self.parentmainwindow = parentmainwindow
        self._peak_window_enabled = False
        self._peak_half_width_deg = 5.0

        self.mainwidget = qt.QWidget()
        self.mainLayout = qt.QVBoxLayout()
        maintab = qutils.compactTabWidget()

        self.openFileAction = qt.QAction(
            icons.getQIcon("document-open"), "Open file", self
        )
        self.openFileAction.triggered.connect(self._onOpenFile)

        self.refreshFileAction = qt.QAction(
            icons.getQIcon("view-refresh"), "Refresh file", self
        )
        self.refreshFileAction.triggered.connect(self._onRefreshFile)

        self.closeFileAction = qt.QAction(icons.getQIcon("close"), "Close file", self)
        self.closeFileAction.triggered.connect(self._onCloseFile)

        self.loadBackendAction = qt.QAction("Load backend file", self)
        self.loadBackendAction.triggered.connect(self._onLoadBackend)

        self.hdfTreeView = silx.gui.hdf5.Hdf5TreeView(self)
        self.hdfTreeView.setSortingEnabled(True)
        self.hdfTreeView.addContextMenuCallback(self.nexus_treeview_callback)
        self.hdf5model = qutils.RobustHdf5TreeModel(self.hdfTreeView, ownFiles=True)
        self.hdfTreeView.setModel(self.hdf5model)
        self.hdfTreeView.setExpandsOnDoubleClick(False)
        self.hdf5model.setFileMoveEnabled(True)

        # self.hdf5model.sigH5pyObjectLoaded.connect(self.__h5FileLoaded)
        self.hdf5model.sigH5pyObjectRemoved.connect(self.__h5FileRemoved)
        self.hdf5model.sigH5pyObjectSynchronized.connect(self.__h5FileSynchonized)

        self.__treeModelSorted = silx.gui.hdf5.NexusSortFilterProxyModel(
            self.hdfTreeView
        )
        self.__treeModelSorted.setSourceModel(self.hdf5model)
        self.__treeModelSorted.sort(0, qt.Qt.AscendingOrder)
        self.__treeModelSorted.setSortCaseSensitivity(qt.Qt.CaseInsensitive)

        self.hdfTreeView.setModel(self.__treeModelSorted)

        self.hdfTreeView.doubleClicked.connect(self._onNEXUSDoubleClicked)

        self.dataviewer = DataViewerFrame.DataViewerFrame()
        self.dataviewerDialog = qt.QDialog(self)
        dvlayout = qt.QVBoxLayout()
        dvlayout.addWidget(self.dataviewer)
        self.dataviewerDialog.setLayout(dvlayout)
        self.dataviewerDialog.setModal(False)

        maintab.addTab(self.hdfTreeView, "NEXUS")

        pathSelector = qt.QSplitter(self)
        pathSelector.setOrientation(qt.Qt.Horizontal)
        qt.QLabel("File path:", pathSelector)

        self.pathedit = qt.QLineEdit(pathSelector)

        openButton = qt.QPushButton(pathSelector)
        openButton.setIcon(icons.getQIcon("document-open"))
        openButton.setSizePolicy(
            qt.QSizePolicy(qt.QSizePolicy.Fixed, qt.QSizePolicy.Minimum)
        )
        openButton.setToolTip("Choose the NEXUS/SPEC/log file")
        openButton.clicked.connect(self._onSelectFilePath)

        scannoSelector = qt.QSplitter(self)
        scannoSelector.setOrientation(qt.Qt.Horizontal)
        qt.QLabel("Scan #:", scannoSelector)

        self.scannoBox = qutils.CompactSpinBox(scannoSelector)
        self.scannoBox.setRange(1, 2147483647)
        self.scannoBox.setValue(1)

        openScanButton = qt.QPushButton(scannoSelector)
        openScanButton.setIcon(icons.getQIcon("selected"))
        openScanButton.setSizePolicy(
            qt.QSizePolicy(qt.QSizePolicy.Fixed, qt.QSizePolicy.Minimum)
        )
        openScanButton.setToolTip("Open scan")
        openScanButton.clicked.connect(self._onLoadScan)

        btidsplit = qt.QSplitter(self)
        qt.QLabel("Backend:", btidsplit)
        self.btid = qt.QComboBox(btidsplit)
        [self.btid.addItem(bt) for bt in backends.fscans]
        # do not reserve the width of the longest backend name: the combo box
        # may shrink to a few characters and elide, the full name stays
        # available in the popup and in the tool tip
        self.btid.setSizeAdjustPolicy(
            qt.QComboBox.AdjustToMinimumContentsLengthWithIcon
        )
        self.btid.setMinimumContentsLength(8)
        self.btid.currentTextChanged.connect(self.btid.setToolTip)
        self.btid.setToolTip(self.btid.currentText())
        # keep the manual selection in sync with the beamtime autodetect
        # fallback, so both paths default to the same backend
        self.btid.setCurrentText(backends.default_beamtime)

        self._selectBackendBtn = qt.QPushButton("...", btidsplit)
        width = self._selectBackendBtn.fontMetrics().boundingRect("  ...  ").width() + 7
        height = self._selectBackendBtn.fontMetrics().boundingRect("  M  ").height() + 7
        self._selectBackendBtn.setMaximumWidth(width)
        self._selectBackendBtn.setMaximumHeight(height)
        self._selectBackendBtn.clicked.connect(self.loadBackendAction.trigger)

        self.bt_autodetect_enable = qt.QCheckBox("auto detect", btidsplit)
        self.bt_autodetect_enable.toggled.connect(lambda s: self.btid.setEnabled(not s))
        self.bt_autodetect_enable.setChecked(True)

        self.slider = qt.QSlider()
        self.slider.setOrientation(qt.Qt.Horizontal)
        self.slider.setMinimum(0)
        self.slider.setMaximum(0)

        self.mainLayout.addWidget(maintab)
        self.mainLayout.addWidget(pathSelector)
        self.mainLayout.addWidget(scannoSelector)
        self.mainLayout.addWidget(btidsplit)
        # self.mainLayout.addWidget(self.slider)

        self.mainwidget.setLayout(self.mainLayout)
        self.setCentralWidget(self.mainwidget)

        self.toolbar = qt.QToolBar("Image selector", self)

        # righticon = qt.QIcon(qt.QPixmap(icons.rotate_right))
        # lefticon = qt.QIcon(qt.QPixmap(icons.rotate_left))
        # increaseImageNo = qt.QAction(righticon,"next image")
        # decreaseImageNo = qt.QAction(lefticon,"previous image")

        imglabel = qt.QLabel("No:")
        self.noSelector = qutils.CompactSpinBox()
        self.noSelector.setRange(0, 0)

        self.axislabel = qt.QLabel("axis:")
        self.axisSelector = qutils.CompactDoubleSpinBox()
        self.axisSelector.setRange(-1000, 1000)
        self.axisSelector.setReadOnly(True)
        self.axisSelector.setSuffix(" °")

        self.showMaxAct = qt.QAction(
            resources.getQicon("max_image2"), "plot maximum of the scan"
        )
        self.showMaxAct.setCheckable(True)

        self.showSumAct = qt.QAction(
            resources.getQicon("sum_image2"), "plot sum of the scan"
        )
        self.showSumAct.setCheckable(True)

        self.excludeImageAct = qt.QAction(
            resources.getQicon("disable-image"), "exclude image from max/sum image"
        )
        self.excludeImageAct.setCheckable(True)

        self.alphaslider = NamedImageAlphaSlider(
            self,
            self.parentmainwindow.centralPlot,
            self.parentmainwindow.currentAddImageLabel,
        )
        self.alphaslider.setOrientation(qt.Qt.Horizontal)
        self.alphaslider.setEnabled(True)

        self.alpha_menu = qt.QMenu()

        self.alphasliderwidget = qt.QWidgetAction(self.alpha_menu)
        self.alphasliderwidget.setDefaultWidget(self.alphaslider)

        self.alpha_menu.addAction(self.alphasliderwidget)

        # self.alpha_btn = qt.QToolButton(resources.getQicon("sum_image.png"),"slider")
        self.alpha_btn = qt.QToolButton()
        self.alpha_btn.setIcon(resources.getQicon("alpha"))
        self.alpha_btn.setToolTip("Transparency of max / sum image")
        self.alpha_btn.setPopupMode(qt.QToolButton.InstantPopup)
        self.alpha_btn.setMenu(self.alpha_menu)

        self.alpha_btn_act = qt.QWidgetAction(self)
        self.alpha_btn_act.setDefaultWidget(self.alpha_btn)

        self.roiTrackingAct = qt.QAction(
            resources.getQicon("roi-tracking"),
            "ROI tracking",
            self,
        )
        self.roiTrackingAct.setCheckable(True)
        self.roiTrackingAct.setToolTip("Center the detector view on a ROI")

        self.roiTrackingIntersectGrp = qt.QActionGroup(self)
        self.roiTrackingIntersectGrp.setExclusive(True)
        self.roiTrackingAutoAct = self.roiTrackingIntersectGrp.addAction(
            "auto",
        )
        self.roiTrackingS1Act = self.roiTrackingIntersectGrp.addAction(
            resources.getQicon("intersect_s1"),
            "track intersect 1",
        )
        self.roiTrackingS2Act = self.roiTrackingIntersectGrp.addAction(
            resources.getQicon("intersect_s2"),
            "track intersect 2",
        )
        self.roiTrackingAutoAct.setCheckable(True)
        self.roiTrackingS1Act.setCheckable(True)
        self.roiTrackingS2Act.setCheckable(True)
        self.roiTrackingAutoAct.setChecked(True)
        self.roiTrackingAutoAct.toggled.connect(
            lambda checked: checked and self._update_roi_tracking_label()
        )
        self.roiTrackingS1Act.toggled.connect(
            lambda checked: checked and self._update_roi_tracking_label()
        )
        self.roiTrackingS2Act.toggled.connect(
            lambda checked: checked and self._update_roi_tracking_label()
        )

        self.roiTrackingMenu = qt.QMenu()
        self.roiTrackingMenu.addAction(self.roiTrackingAutoAct)
        self.roiTrackingMenu.addAction(self.roiTrackingS1Act)
        self.roiTrackingMenu.addAction(self.roiTrackingS2Act)

        self.roiTrackingBtn = qt.QToolButton()
        self.roiTrackingBtn.setDefaultAction(self.roiTrackingAct)
        self.roiTrackingBtn.setPopupMode(qt.QToolButton.MenuButtonPopup)
        self.roiTrackingBtn.setMenu(self.roiTrackingMenu)

        self.roiTrackingLabel = qt.QLabel("SX")
        self.roiTrackingLabel.setMinimumWidth(
            self.roiTrackingLabel.fontMetrics().horizontalAdvance("S2") + 8
        )
        self._set_roi_tracking_label(None)

        self.roiTrackingBtnAct = qt.QWidgetAction(self)
        self.roiTrackingBtnAct.setDefaultWidget(self.roiTrackingBtn)

        self.toolbar.addAction(self.showMaxAct)
        self.toolbar.addAction(self.showSumAct)
        self.toolbar.addAction(self.alpha_btn_act)
        self.toolbar.addSeparator()

        self.toolbar.addAction(self.excludeImageAct)

        self.toolbar.addSeparator()

        self.toolbar.addWidget(imglabel)
        self.toolbar.addWidget(self.noSelector)
        self.toolbar.addWidget(self.axislabel)
        self.toolbar.addWidget(self.axisSelector)
        self.toolbar.addAction(self.roiTrackingBtnAct)
        self.toolbar.addWidget(self.roiTrackingLabel)

        self.toolbar.addWidget(self.slider)
        decreaseImageNo = self.toolbar.addAction(
            icons.getQIcon("previous"), "previous image"
        )
        increaseImageNo = self.toolbar.addAction(icons.getQIcon("next"), "next image")

        increaseImageNo.setShortcut(qt.QKeySequence(qt.Qt.Key_Plus))
        decreaseImageNo.setShortcut(qt.QKeySequence(qt.Qt.Key_Minus))

        increaseImageNo.triggered.connect(self._onIncreaseImageNo)
        decreaseImageNo.triggered.connect(self._onDecreaseImageNo)

        self.slider.valueChanged.connect(self._onSliderChanged)
        self.noSelector.valueChanged.connect(self.slider.setValue)
        self.slider.valueChanged.connect(self.noSelector.setValue)

        # self.addToolBar(qt.Qt.BottomToolBarArea,self.toolbar)
        self.axis = None

        self.selectedScan = None

        ## ROI

        self.roiIntegrateTab = qt.QWidget()
        self.roiIntegrateTabLayout = qt.QVBoxLayout()

        roiGroup = qt.QGroupBox("ROI definition (px)")
        roiGroupLayout = qt.QGridLayout()

        self.hsize = qutils.CompactDoubleSpinBox()
        self.vsize = qutils.CompactDoubleSpinBox()
        self.left = qutils.CompactDoubleSpinBox()
        self.right = qutils.CompactDoubleSpinBox()
        self.top = qutils.CompactDoubleSpinBox()
        self.bottom = qutils.CompactDoubleSpinBox()

        self.hsize.setRange(1, 20000)
        self.hsize.setDecimals(1)
        self.hsize.setValue(6.0)

        self.vsize.setRange(1, 20000)
        self.vsize.setDecimals(1)
        self.vsize.setValue(6.0)

        self.left.setRange(0, 20000)
        self.left.setDecimals(1)
        self.left.setValue(6.0)

        self.right.setRange(0, 20000)
        self.right.setDecimals(1)
        self.right.setValue(6.0)

        self.top.setRange(0, 20000)
        self.top.setDecimals(1)
        self.top.setValue(0.0)

        self.bottom.setRange(0, 20000)
        self.bottom.setDecimals(1)
        self.bottom.setValue(0.0)

        roiGroupLayout.addWidget(qt.QLabel("center (h, v):"), 0, 0)
        roiGroupLayout.addWidget(self.hsize, 0, 1)
        roiGroupLayout.addWidget(self.vsize, 0, 2)

        roiGroupLayout.addWidget(qt.QLabel("bg (left, right):"), 1, 0)
        roiGroupLayout.addWidget(self.left, 1, 1)
        roiGroupLayout.addWidget(self.right, 1, 2)

        roiGroupLayout.addWidget(qt.QLabel("bg (top, bottom):"), 2, 0)
        roiGroupLayout.addWidget(self.top, 2, 1)
        roiGroupLayout.addWidget(self.bottom, 2, 2)

        self.roioptions = ROIAdvancedOptions()
        self.roioptionsDiag = ROIAdvancedOptionsDialog(self.roioptions)

        # roiGroupLayout.addWidget(qt.QLabel('Advanced:'),3,1,1,2)
        self.roioptionsBtn = qt.QPushButton("Advanced")
        roiGroupLayout.addWidget(self.roioptionsBtn, 3, 2)

        self.roioptionsBtn.clicked.connect(self.roioptionsDiag.show)

        self.hsize.valueChanged.connect(lambda: self.sigROIChanged.emit())
        self.vsize.valueChanged.connect(lambda: self.sigROIChanged.emit())
        self.left.valueChanged.connect(lambda: self.sigROIChanged.emit())
        self.right.valueChanged.connect(lambda: self.sigROIChanged.emit())
        self.top.valueChanged.connect(lambda: self.sigROIChanged.emit())
        self.bottom.valueChanged.connect(lambda: self.sigROIChanged.emit())
        self.roioptions.sigROIOptionsChanged.connect(lambda: self.sigROIChanged.emit())

        roiGroup.setLayout(roiGroupLayout)

        # hkl scan

        self.H_0 = [qutils.CompactDoubleSpinBox() for i in range(3)]
        [h.setRange(-20000, 20000) for h in self.H_0]
        [h.setDecimals(4) for h in self.H_0]
        self.H_0[0].setValue(1.0)
        self.H_0[1].setValue(0.0)
        self.H_0[2].setValue(0.0)
        [h.valueChanged.connect(lambda: self.sigROIChanged.emit()) for h in self.H_0]

        self.H_1 = [qutils.CompactDoubleSpinBox() for i in range(3)]
        [h.setRange(-20000, 20000) for h in self.H_1]
        [h.setDecimals(4) for h in self.H_1]
        self.H_1[0].setValue(0.0)
        self.H_1[1].setValue(0.0)
        self.H_1[2].setValue(1.0)
        [h.valueChanged.connect(lambda: self.sigROIChanged.emit()) for h in self.H_1]

        directionGroup = qt.QGroupBox("Direction H₁ (hkl)")
        directionGroupLayout = qt.QHBoxLayout()
        [directionGroupLayout.addWidget(h) for h in self.H_1]
        directionGroup.setLayout(directionGroupLayout)

        locationGroup = qt.QGroupBox("Location vector H₀ (hkl)")
        locationGroupLayout = qt.QHBoxLayout()
        [locationGroupLayout.addWidget(h) for h in self.H_0]
        locationGroup.setLayout(locationGroupLayout)

        hklscanwidget = qt.QWidget()
        hklscanwidgetlayout = qt.QVBoxLayout()

        hklscanwidgetlayout.addWidget(
            qutils.wrappingLabel("Integrate along:\nH(s) = H₁ 🞄 s + H₀")
        )
        hklscanwidgetlayout.addWidget(directionGroup)
        hklscanwidgetlayout.addWidget(locationGroup)

        hklscanwidget.setLayout(hklscanwidgetlayout)
        # static roi scan

        self.xy_static = [qutils.CompactDoubleSpinBox() for i in range(2)]

        [h.setRange(-20000, 20000) for h in self.xy_static]
        [h.setDecimals(3) for h in self.xy_static]
        self.xy_static[0].setValue(10.0)
        self.xy_static[1].setValue(10.0)
        [
            h.valueChanged.connect(lambda: self.sigROIChanged.emit())
            for h in self.xy_static
        ]

        self.hkl_static = [qutils.CompactDoubleSpinBox() for i in range(3)]
        [h.setRange(-20000, 20000) for h in self.hkl_static]
        [h.setDecimals(3) for h in self.hkl_static]
        [h.setValue(0.0) for h in self.hkl_static]

        setroi_btn = qt.QToolButton()
        self.select_roi_action = qt.QAction(
            icons.getQIcon("crosshair"), "Select roi location by double clicking", self
        )
        self.select_roi_action.setCheckable(True)

        # setroi_btn.setIcon()
        # setroi_btn.setToolTip("Select roi location by double clicking")
        setroi_btn.setDefaultAction(self.select_roi_action)

        static_loc_Group = qt.QGroupBox("Static ROI location")
        static_loc_GroupMainVLayout = qt.QVBoxLayout()

        static_pix_xy_box = qt.QGroupBox("Pixel coordinates")
        static_loc_GroupLayout = qt.QHBoxLayout()
        static_loc_GroupLayout.addWidget(setroi_btn)
        for spinbox, lbl in zip(self.xy_static, ["x:", "y:"]):
            static_loc_GroupLayout.addWidget(qt.QLabel(lbl))
            static_loc_GroupLayout.addWidget(spinbox)
        static_pix_xy_box.setLayout(static_loc_GroupLayout)

        static_hkl_box = qt.QGroupBox("hkl coordinates")
        static_loc_HKLLayout = qt.QHBoxLayout()
        for spinbox, lbl in zip(self.hkl_static, ["H:", "K:", "L:"]):
            static_loc_HKLLayout.addWidget(qt.QLabel(lbl))
            static_loc_HKLLayout.addWidget(spinbox)
        calc_HKL_roi_btn = qt.QToolButton()
        self.roi_fromHKL_action = qt.QAction(
            resources.getQicon("search"),
            "Set ROI position to calculated position of reflection",
            self,
        )
        self.roi_fromHKL_action.triggered.connect(self.search_hkl_static_loc)
        calc_HKL_roi_btn.setDefaultAction(self.roi_fromHKL_action)
        static_loc_HKLLayout.addWidget(calc_HKL_roi_btn)
        static_hkl_box.setLayout(static_loc_HKLLayout)

        static_loc_GroupMainVLayout.addWidget(static_pix_xy_box)
        static_loc_GroupMainVLayout.addWidget(static_hkl_box)

        static_loc_Group.setLayout(static_loc_GroupMainVLayout)

        # rocking scan

        rocking_integration_group = qt.QGroupBox("Rocking scan integration")

        self._selectH_0_btn = qt.QPushButton("sel H_0")
        # width = self._selectH_0_btn.fontMetrics().boundingRect("  ...  ").width() + 7
        height = self._selectH_0_btn.fontMetrics().boundingRect("  M  ").height() + 7
        # self._selectH_0_btn.setMaximumWidth(width)
        self._selectH_0_btn.setMaximumHeight(height)

        self._selectH_1_btn = qt.QPushButton("sel H_1")
        # width = self._selectH_1_btn.fontMetrics().boundingRect("  ...  ").width() + 7
        height = self._selectH_1_btn.fontMetrics().boundingRect("  M  ").height() + 7
        # self._selectH_1_btn.setMaximumWidth(width)
        self._selectH_1_btn.setMaximumHeight(height)

        self._H_0_label = qutils.wrappingLabel("")
        self._H_1_label = qutils.wrappingLabel("")

        ro_panel_layout = qt.QGridLayout()
        ro_panel_layout.addWidget(
            qutils.wrappingLabel("Rocking points along H(s) = H₁ 🞄 s + H₀"), 0, 0, 1, -1
        )

        ro_panel_layout.addWidget(
            qutils.labelWithToolTip("H_0:", "Start H_0 of the rocking scan"), 1, 0
        )
        ro_panel_layout.addWidget(self._H_0_label, 1, 1, 1, 2)
        ro_panel_layout.addWidget(self._selectH_0_btn, 1, 3)

        ro_panel_layout.addWidget(
            qutils.labelWithToolTip("H_1:", "Direction H_1 of the rocking scan"), 2, 0
        )
        ro_panel_layout.addWidget(self._H_1_label, 2, 1, 1, 2)
        ro_panel_layout.addWidget(self._selectH_1_btn, 2, 3)

        self._H_max_label = qt.QLabel("")
        self.roscanMaxS = qutils.CompactDoubleSpinBox()
        self.roscanMaxS.setRange(-20000, 20000)
        self.roscanMaxS.setDecimals(3)
        self.roscanMaxS.setValue(6.0)
        self.roscanMaxS.valueChanged.connect(self.onRoSChanged)
        self.roscanDeltaS = qutils.CompactDoubleSpinBox()
        self.roscanDeltaS.setRange(0.00000001, 20000)
        self.roscanDeltaS.setDecimals(5)
        self.roscanDeltaS.setValue(0.1)
        self.roscanDeltaS.setSingleStep(0.01)
        self.roscanDeltaS.valueChanged.connect(self.onRoSChanged)

        maxSlayout = qt.QHBoxLayout()
        maxSlayout.addWidget(qt.QLabel("Max S:"))
        maxSlayout.addWidget(self.roscanMaxS)
        # ro_panel_layout.addWidget(qt.QLabel("Max S:"),4,0)
        # ro_panel_layout.addWidget(self.roscanMaxS, 4, 1)
        # ro_panel_layout.addLayout(maxSlayout,4,0, 1, 2)

        # delSlayout = qt.QHBoxLayout()
        maxSlayout.addWidget(qt.QLabel("ΔS:"))
        maxSlayout.addWidget(self.roscanDeltaS)
        ro_panel_layout.addLayout(maxSlayout, 4, 0, 1, -1)
        # ro_panel_layout.addWidget(qt.QLabel("ΔS:"),4,2)
        # ro_panel_layout.addWidget(self.roscanDeltaS,4,3)

        self.intersectgrp = qt.QActionGroup(self)
        self.intersectgrp.setExclusive(True)
        self.intersS1Act = self.intersectgrp.addAction(
            resources.getQicon("intersect_s1"), "use Ewald intersect s1"
        )
        self.intersS2Act = self.intersectgrp.addAction(
            resources.getQicon("intersect_s2"), "use Ewald intersect s2"
        )
        self.intersS1Act.setCheckable(True)
        self.intersS2Act.setCheckable(True)

        self.intersect_menu = qt.QMenu()
        self.intersect_menu.addAction(self.intersS1Act)
        self.intersect_menu.addAction(self.intersS2Act)

        self.intersect_btn = qt.QToolButton()
        self.intersect_btn.setIcon(resources.getQicon("alpha"))
        self.intersect_btn.setToolTip("Set the intersect point with Ewald sphere")
        self.intersect_btn.setPopupMode(qt.QToolButton.InstantPopup)
        self.intersect_btn.setMenu(self.intersect_menu)

        self.intersect_label = qt.QLabel("")
        self.intersS1Act.triggered.connect(self._onIntersectChanged)
        self.intersS2Act.triggered.connect(self._onIntersectChanged)
        self.intersS1Act.trigger()

        calc_HKL_roi_btn2 = qt.QToolButton()
        self.roi_fromHKL_action2 = qt.QAction(
            resources.getQicon("search"),
            "Search and select correct intersect poisition",
            self,
        )
        self.roi_fromHKL_action2.triggered.connect(self.search_intersect_pos)
        calc_HKL_roi_btn2.setDefaultAction(self.roi_fromHKL_action2)

        ro_panel_layout.addWidget(qt.QLabel("Intersect:"), 3, 0)
        # ro_panel_layout.addWidget(qt.QLabel("Max S:"),3,0)
        ro_panel_layout.addWidget(self.intersect_label, 3, 1)
        ro_panel_layout.addWidget(self.intersect_btn, 3, 2)
        ro_panel_layout.addWidget(calc_HKL_roi_btn2, 3, 3)

        self.autoSize_label = qt.QLabel("")
        self.autoROIHsize = qt.QCheckBox("auto h")
        self.autoROIVsize = qt.QCheckBox("auto v")

        self.autoROIVsize.toggled.connect(lambda: self.sigROIChanged.emit())
        self.autoROIHsize.toggled.connect(lambda: self.sigROIChanged.emit())

        ro_panel_layout.addWidget(
            qutils.labelWithToolTip("ROI (h, v):", "ROI size, horizontal x vertical"),
            5,
            0,
        )
        ro_panel_layout.addWidget(self.autoSize_label, 5, 1)
        ro_panel_layout.addWidget(self.autoROIHsize, 5, 2)
        ro_panel_layout.addWidget(self.autoROIVsize, 5, 3)

        rocking_integration_group.setLayout(ro_panel_layout)

        self.ro_H_0_dialog = HKLDialog(
            "Select H_0: the rocking integration start HKL value", "Start HKL", self
        )
        self.ro_H_0 = self.ro_H_0_dialog.hkl_editors
        self.ro_H_0_dialog.sigHKLchanged.connect(self._on_ro_H_0_changed)
        self._selectH_0_btn.clicked.connect(self.ro_H_0_dialog.exec)
        self.ro_H_0_dialog.set_hkl([1.0, 0.0, 0.0])

        self.ro_H_1_dialog = HKLDialog(
            "Select H_1: the rocking integration direction", "Direction HKL", self
        )
        self.ro_H_1 = self.ro_H_1_dialog.hkl_editors
        self.ro_H_1_dialog.sigHKLchanged.connect(self._on_ro_H_1_changed)
        self._selectH_1_btn.clicked.connect(self.ro_H_1_dialog.exec)
        self.ro_H_1_dialog.set_hkl([0.0, 0.0, 1.0])

        # Bragg reflection integration

        rocking_Bragg_integration_group = qt.QGroupBox("Bragg rocking integration")

        ro_br_panel_layout = qt.QGridLayout()
        ro_br_panel_layout.addWidget(
            qutils.wrappingLabel("Create rocking scans at Bragg reflections"),
            0,
            0,
            1,
            -1,
        )

        ro_br_panel_layout.addWidget(
            qutils.wrappingLabel("Strain (relative to set lattice, in %)"), 1, 0, 1, -1
        )

        self.strain_Bragg = [qutils.CompactDoubleSpinBox() for i in range(3)]
        [h.setRange(-20000, 20000) for h in self.strain_Bragg]
        [h.setDecimals(3) for h in self.strain_Bragg]
        [h.setValue(0.0) for h in self.strain_Bragg]

        [
            h.valueChanged.connect(lambda: self.sigROIChanged.emit())
            for h in self.strain_Bragg
        ]

        bragg_strain_xyzlayout = qt.QHBoxLayout()
        for spinbox, lbl in zip(self.strain_Bragg, ["x:", "y:", "z:"]):
            bragg_strain_xyzlayout.addWidget(qt.QLabel(lbl))
            bragg_strain_xyzlayout.addWidget(spinbox)

        ro_br_panel_layout.addLayout(bragg_strain_xyzlayout, 2, 0, 1, -1)

        self.bragg_multiple_enable = qt.QCheckBox("Multiples of:")
        self.bragg_multiple_enable.setToolTip(
            "Integrate at multiples of the given hkl steps"
        )

        ro_br_panel_layout.addWidget(self.bragg_multiple_enable, 3, 0, 1, -1)

        self.bragg_multiple = [qutils.CompactDoubleSpinBox() for i in range(3)]
        [h.setRange(0.00, 20000) for h in self.bragg_multiple]
        [h.setDecimals(3) for h in self.bragg_multiple]
        [h.setValue(1.0) for h in self.bragg_multiple]
        [h.setSingleStep(0.1) for h in self.bragg_multiple]

        [
            h.valueChanged.connect(lambda: self.sigROIChanged.emit())
            for h in self.bragg_multiple
        ]

        bragg_multiple_layout = qt.QHBoxLayout()
        for spinbox, lbl in zip(self.bragg_multiple, ["Δh:", "Δk:", "Δl:"]):
            bragg_multiple_layout.addWidget(qt.QLabel(lbl))
            bragg_multiple_layout.addWidget(spinbox)
            self.bragg_multiple_enable.toggled.connect(spinbox.setEnabled)
            spinbox.setEnabled(False)
        self.bragg_multiple_enable.clicked.connect(lambda: self.sigROIChanged.emit())

        ro_br_panel_layout.addLayout(bragg_multiple_layout, 4, 0, 1, -1)

        rocking_Bragg_integration_group.setLayout(ro_br_panel_layout)

        #  roi scan tab

        self.scanstab = qutils.compactTabWidget()
        self.scanstab.addTab(hklscanwidget, "hklscan")
        self.scanstab.addTab(static_loc_Group, "fixed")
        self.scanstab.addTab(rocking_integration_group, "rocking hklscan")
        self.scanstab.addTab(rocking_Bragg_integration_group, "rocking Bragg")

        self.scanstab.currentChanged.connect(lambda: self.sigROIChanged.emit())

        # options group

        optionsGroup = qt.QGroupBox("Integration options")
        optionsGroupLayout = qt.QVBoxLayout()

        # The switches themselves live in the corrections dialog; they stay
        # attributes of this widget so that get_integration_options() and the
        # integration code keep reading them from the same place.
        self.useMaskBox = qt.QCheckBox("Use pixel mask")
        self.useSolidAngleBox = qt.QCheckBox(
            "Solid-angle normalization (intensity output only)"
        )
        self.usePolarizationBox = qt.QCheckBox("Polarization correction")
        self.useLorentzBox = qt.QCheckBox("Calculate CTR structure factor")
        self.useFootprintBox = qt.QCheckBox("Correct beam/sample overlap")
        self.useNormalizationBox = qt.QCheckBox(
            "Normalize intensity frame by frame"
        )

        # Parent this top-level dialog to the stable application window, not
        # to this widget inside a dock.  Dock tab/visibility changes can
        # recreate the selector's native window while a non-modal child
        # dialog is hidden, leaving a stale, blank dialog on the next show.
        self.correctionsDialog = IntegrationOptionsDialog(
            self, parent=self.parentmainwindow
        )
        self.correctionsBtn = qt.QPushButton("Corrections and normalization ...")
        self.correctionsBtn.setToolTip(
            "Open the correction settings. The dialog stays open while you "
            "work, so corrections can be changed between integrations."
        )
        # GUI-only: user-triggered non-modal dialog.
        self.correctionsBtn.clicked.connect(self._showCorrectionsDialog)
        optionsGroupLayout.addWidget(self.correctionsBtn)

        self.correctionsStatus = qt.QLabel()
        self.correctionsStatus.setTextFormat(qt.Qt.RichText)
        self.correctionsStatus.setWordWrap(True)
        optionsGroupLayout.addWidget(self.correctionsStatus)

        for box in (
            self.useMaskBox,
            self.useSolidAngleBox,
            self.usePolarizationBox,
            self.useLorentzBox,
            self.useFootprintBox,
            self.useNormalizationBox,
        ):
            box.toggled.connect(self._updateCorrectionsStatus)
        self._updateCorrectionsStatus()

        optionsGroup.setLayout(optionsGroupLayout)

        self.roiIntegrateTabLayout.addWidget(roiGroup)
        self.roiIntegrateTabLayout.addWidget(self.scanstab)
        self.roiIntegrateTabLayout.addWidget(optionsGroup)

        self.integrateROIBtn = qt.QPushButton("ROI integrate scan")
        self.integrationLinesBtn = qt.QPushButton("Integration lines…")
        self.integrationLinesBtn.setToolTip(
            "Integrate multiple reciprocal-space lines in stationary "
            "or rocking hklscan. Editing the list updates both modes."
        )
        self.integrationLinesBtn.clicked.connect(self._edit_integration_lines)
        self.integrationLinesBtn.setEnabled(self.scanstab.currentIndex() in (0, 2))
        self.scanstab.currentChanged.connect(
            lambda index: self.integrationLinesBtn.setEnabled(index in (0, 2))
        )
        self.roiIntegrateTabLayout.addWidget(self.integrationLinesBtn)
        self.integrateROIBtn.clicked.connect(lambda: self.sigROIintegrate.emit())
        self.roiIntegrateTabLayout.addWidget(self.integrateROIBtn)

        # self.showROICheckBox = qt.QCheckBox("Show ROI")
        # self.roiIntegrateTabLayout.addWidget(self.showROICheckBox)

        self.roiIntegrateTab.setLayout(self.roiIntegrateTabLayout)

        maintab.addTab(self.roiIntegrateTab, "ROI integration")

    def get_integration_lines(self, mode):
        """Return ordered line definitions for stationary or rocking hklscan.

        An empty list selects the existing single line controls. Vectors use
        r.l.u.; fixed-pixel and Bragg modes do not consume these definitions.
        """
        import copy

        return copy.deepcopy(getattr(self, "_integration_lines", {}).get(mode, []))

    def set_integration_lines(self, mode, lines, *, shared=True):
        """Set validated id/H_0/H_1 definitions in r.l.u.

        :param str mode: ``stationary`` or ``rocking``.
        :param lines: Ordered line definitions; an empty list clears the lines.
        :param bool shared: Update both modes by default. Set to ``False`` to
            explicitly configure only the named mode.
        """
        import copy

        from .scan_integration import normalize_lines

        if mode not in ("stationary", "rocking"):
            raise ValueError("Line mode must be stationary or rocking")
        definitions = normalize_lines(lines)
        if not hasattr(self, "_integration_lines"):
            self._integration_lines = {}
        for target in (("stationary", "rocking") if shared else (mode,)):
            self._integration_lines[target] = copy.deepcopy(definitions)
        self.sigROIChanged.emit()

    def _restore_integration_lines(self, lines):
        """Share a lone saved list while preserving two explicit saved lists."""
        import copy

        from .scan_integration import normalize_lines

        # Restore together: an empty legacy rocking list must not erase the
        # stationary definitions, and listeners must see both updated modes.
        restored = {
            mode: normalize_lines(lines.get(mode, []))
            for mode in ("stationary", "rocking")
        }
        for mode, other in (("stationary", "rocking"), ("rocking", "stationary")):
            if not restored[mode]:
                restored[mode] = copy.deepcopy(restored[other])
        self._integration_lines = restored
        self.sigROIChanged.emit()

    # GUI-only: edits the selected workflow's ordered reciprocal-space lines.
    def _edit_integration_lines(self):
        mode = {0: "stationary", 2: "rocking"}.get(self.scanstab.currentIndex())
        if mode is None:
            return
        dialog = qt.QDialog(self)
        dialog.setWindowTitle("Integration lines (r.l.u.)")
        layout = qt.QVBoxLayout(dialog)
        layout.addWidget(
            qt.QLabel(
                "Edits apply to stationary and rocking scans.\n"
                "Empty table uses the existing single line controls."
            )
        )
        table = qt.QTableWidget(0, 7, dialog)
        table.setHorizontalHeaderLabels(
            ["ID", "H0 h", "H0 k", "H0 l", "H1 h", "H1 k", "H1 l"]
        )
        layout.addWidget(table)

        def add(line):
            row = table.rowCount()
            table.insertRow(row)
            for column, value in enumerate([line["id"], *line["H_0"], *line["H_1"]]):
                table.setItem(row, column, qt.QTableWidgetItem(str(value)))

        for line in self.get_integration_lines(mode):
            add(line)
        controls = qt.QHBoxLayout()
        add_button = qt.QPushButton("Add current line")
        remove_button = qt.QPushButton("Remove selected")

        def add_current():
            if mode == "stationary":
                h0 = [v.value() for v in self.H_0]
                h1 = [v.value() for v in self.H_1]
            else:
                h0 = self.ro_H_0_dialog.get_hkl()
                h1 = self.ro_H_1_dialog.get_hkl()
            add({"id": f"line_{table.rowCount() + 1}", "H_0": h0, "H_1": h1})

        add_button.clicked.connect(add_current)
        remove_button.clicked.connect(lambda: table.removeRow(table.currentRow()))
        controls.addWidget(add_button)
        controls.addWidget(remove_button)
        layout.addLayout(controls)
        buttons = qt.QDialogButtonBox(
            qt.QDialogButtonBox.Ok | qt.QDialogButtonBox.Cancel
        )
        layout.addWidget(buttons)
        buttons.rejected.connect(dialog.reject)

        def accept():
            try:
                lines = []
                for row in range(table.rowCount()):
                    values = [table.item(row, col).text() for col in range(7)]
                    lines.append(
                        {
                            "id": values[0],
                            "H_0": list(map(float, values[1:4])),
                            "H_1": list(map(float, values[4:7])),
                        }
                    )
                self.set_integration_lines(mode, lines)
            except (ValueError, AttributeError) as error:
                qt.QMessageBox.warning(dialog, "Invalid integration line", str(error))
                return
            dialog.accept()

        buttons.accepted.connect(accept)
        dialog.resize(700, 350)
        dialog.exec()

    def onRoSChanged(self):
        """validate that delta S is not too small for the detector resolution.

        Clip to lowest deltaS if deltaS is too small. Currently it is the median.

        """
        if self.scanstab.currentIndex() == 2:
            if self.intersS1Act.isChecked():
                intersect = 1
            elif self.intersS2Act.isChecked():
                intersect = 2
            else:
                intersect = 1  # default

            xy_key = f"xy_{intersect}"
            mask_key = f"mask_{intersect}"

            try:
                refl_dict = self.parentmainwindow.get_rocking_coordinates()
            except Exception:
                logger.warning(
                    "Cannot verify deltaS range",
                    exc_info=True,
                    extra={
                        "title": "Cannot verify deltaS range",
                        "description": "Cannot verify deltaS range",
                        "show_dialog": False,
                        "dialog_level": logging.WARNING,
                        "parent": self,
                    },
                )
                self.sigROIChanged.emit()
                return

            xy = refl_dict[xy_key][refl_dict[mask_key]]

            pixeldiff = np.linalg.norm(np.diff(xy, axis=0), axis=1)

            # if np.any(pixeldiff < 1.):
            if np.median(pixeldiff) < 1.0:
                try:
                    with blockSignals(self.roscanDeltaS):

                        def fun(x):
                            try:
                                refl_dict = (
                                    self.parentmainwindow.get_rocking_coordinates(
                                        step_width=x
                                    )
                                )
                            except Exception:
                                logger.exception("foo")
                                return np.inf
                            xy = refl_dict[xy_key][refl_dict[mask_key]]
                            pixeldiff = np.linalg.norm(np.diff(xy, axis=0), axis=1)
                            medi = np.median(pixeldiff)
                            if np.isnan(medi):
                                medi = np.inf
                            # return np.amin(pixeldiff) - 1.0000001 # no pixel overlap, fails if CTR points are very close together  # noqa: E501
                            return (
                                medi - 1.0000001
                            )  # add a little bit to enforce no pixel overlap

                        sol = root_scalar(fun, bracket=[self.roscanDeltaS.value(), 5.0])
                        self.roscanDeltaS.setValue(sol.root)
                except Exception:
                    logger.warning(
                        "Cannot verify deltaS range",
                        exc_info=True,
                        extra={
                            "title": "Cannot verify deltaS range",
                            "description": "Cannot verify deltaS range",
                            "show_dialog": False,
                            "dialog_level": logging.WARNING,
                            "parent": self,
                        },
                    )
        else:
            logger.warning(
                "Cannot verify deltaS range",
                extra={
                    "title": "Cannot verify deltaS range",
                    "description": "Cannot verify deltaS range",
                    "show_dialog": False,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

        self.sigROIChanged.emit()

    #: Integration switch name -> the checkbox holding it.
    @property
    def _switch_boxes(self):
        return {
            "mask": self.useMaskBox,
            "solid_angle": self.useSolidAngleBox,
            "polarization": self.usePolarizationBox,
            "lorentz": self.useLorentzBox,
            "footprint": self.useFootprintBox,
            "normalization": self.useNormalizationBox,
        }

    #: Region control name -> the spin box or check box holding it.
    @property
    def _region_controls(self):
        return {
            "hsize": self.hsize,
            "vsize": self.vsize,
            "left": self.left,
            "right": self.right,
            "top": self.top,
            "bottom": self.bottom,
            "auto_hsize": self.autoROIHsize,
            "auto_vsize": self.autoROIVsize,
        }

    #: Rocking-scan sampling control name -> the spin box holding it.
    @property
    def _rocking_controls(self):
        return {"delta_s": self.roscanDeltaS, "max_s": self.roscanMaxS}

    def peak_window_half_width_deg(self):
        """Return the inclusive half-width in motor degrees, or None for all frames."""
        return self._peak_half_width_deg if self._peak_window_enabled else None

    def edit_rocking_window(self):
        """Edit the angular window shared by rocking HKL and Bragg extractions."""
        # GUI-only: opened from the Config menu.
        dialog = qt.QDialog(self.parentmainwindow)
        dialog.setWindowTitle("Rocking integration window")
        layout = qt.QFormLayout(dialog)
        layout.addRow(qt.QLabel("Applies to rocking HKL and Bragg extractions."))
        enabled = qt.QCheckBox("Limit to &predicted peak")
        enabled.setObjectName("angle_window_toggle")
        enabled.setToolTip(
            "Toggle between the full scan and each ROI's predicted peak window."
        )
        enabled.setChecked(self._peak_window_enabled)
        layout.addRow(enabled)
        width = qt.QLineEdit(str(self._peak_half_width_deg))
        width.setAccessibleName("Peak window half-width in degrees")
        width.setToolTip(
            "Include frames within this angular distance of each ROI's predicted "
            "peak. Both boundaries are included. Zero selects exact matches."
        )
        validator = qt.QDoubleValidator(width)
        validator.setBottom(0.0)
        locale = qt.QLocale.c()
        locale.setNumberOptions(qt.QLocale.RejectGroupSeparator)
        validator.setLocale(locale)
        width.setValidator(validator)
        layout.addRow("Half-&width (°)", width)
        buttons = qt.QDialogButtonBox(
            qt.QDialogButtonBox.Ok | qt.QDialogButtonBox.Cancel
        )
        layout.addRow(buttons)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)

        def update_ok():
            buttons.button(qt.QDialogButtonBox.Ok).setEnabled(
                not enabled.isChecked() or width.hasAcceptableInput()
            )

        width.setEnabled(enabled.isChecked())
        enabled.toggled.connect(width.setEnabled)
        enabled.toggled.connect(update_ok)
        width.textChanged.connect(update_ok)
        update_ok()
        if dialog.exec() == qt.QDialog.Accepted:
            if width.hasAcceptableInput():
                self._peak_half_width_deg = self._validated_peak_width(width.text())
            self._peak_window_enabled = enabled.isChecked()
        dialog.deleteLater()

    @staticmethod
    def _validated_peak_width(value):
        width = float(value)
        if not np.isfinite(width) or width < 0.0:
            raise ValueError("Peak window half-width must be finite and nonnegative")
        return width

    def set_integration_options(self, ddict):
        """Restore integration options from a mapping.

        A key this version does not know is ignored rather than rejected,
        which is what lets an older orGUI read a newer configuration. Legacy
        key spellings are accepted with a deprecation warning; see
        :mod:`orgui.app._option_keys`.

        :param dict ddict: Any subset of the keys
            :meth:`get_integration_options` returns.
        """
        ddict = canonical_options(ddict)
        boxes = self._switch_boxes
        for key, value in ddict.items():
            if key in boxes:
                boxes[key].setChecked(bool(value))
            elif key == "polarization_mode":
                index = self.polarizationMode.findData(value)
                if index < 0:
                    raise ValueError(f"Unknown polarization mode: {value!r}")
                self.polarizationMode.setCurrentIndex(index)
            elif key == "advanced":
                self.roioptions.set_parameters(value)
            elif key == "region":
                self._set_region_options(value)
            elif key == "rocking_scan":
                self._set_rocking_options(value)
            elif key == "lines":
                self._restore_integration_lines(value)

    def _set_region_options(self, ddict):
        """Restore the region sizes and the automatic-sizing switches."""
        controls = self._region_controls
        ddict = canonical_options(ddict)
        for key, value in ddict.items():
            control = controls.get(key)
            if control is None:
                continue
            with blockSignals(control):
                if key.startswith("auto_"):
                    control.setChecked(bool(value))
                else:
                    control.setValue(float(value))
        self.sigROIChanged.emit()

    def _set_rocking_options(self, ddict):
        """Restore the rocking-scan sampling.

        Signals are blocked deliberately: assigning ``delta_s`` normally runs
        :meth:`onRoSChanged`, which clips it to the detector resolution and
        writes the clipped value back. The stored value is already the
        clipped one, and re-clipping it against whatever scan happens to be
        loaded would not restore what was saved.
        """
        controls = self._rocking_controls
        ddict = canonical_options(ddict)
        if "peak_window_half_width_deg" in ddict:
            width = ddict["peak_window_half_width_deg"]
            if width is not None:
                self._peak_half_width_deg = self._validated_peak_width(width)
            self._peak_window_enabled = width is not None
        for key, value in ddict.items():
            control = controls.get(key)
            if control is not None:
                with blockSignals(control):
                    control.setValue(float(value))

    def get_integration_options(self):
        """Every integration option, under its current key spelling.

        :returns: The switches as flat booleans, plus ``advanced`` (the
            region-of-interest options dialog), ``region`` (sizes and
            automatic sizing) and ``rocking_scan`` (the ``s`` sampling and optional
            ``peak_window_half_width_deg`` in measured motor degrees).
            ``lines`` holds ordered stationary and rocking line collections
            with vectors in r.l.u.; an empty collection uses the existing controls.
            ``polarization_mode`` is ``"pixel"`` (default) or ``"center"``
            (one approximate factor at the signal ROI center).
            Reading a legacy key off the result still works, with a
            deprecation warning.
        :rtype: LegacyKeyDict
        """
        ddict = LegacyKeyDict(
            (name, box.isChecked()) for name, box in self._switch_boxes.items()
        )
        ddict["advanced"] = self.roioptions.get_parameters()
        ddict["polarization_mode"] = self.polarizationMode.currentData()
        ddict["region"] = LegacyKeyDict(
            (name, control.isChecked() if name.startswith("auto_")
             else control.value())
            for name, control in self._region_controls.items()
        )
        ddict["rocking_scan"] = LegacyKeyDict(
            (name, control.value())
            for name, control in self._rocking_controls.items()
        )
        width = self.peak_window_half_width_deg()
        if width is not None:
            ddict["rocking_scan"]["peak_window_half_width_deg"] = width
        ddict["lines"] = {
            mode: self.get_integration_lines(mode)
            for mode in ("stationary", "rocking")
        }
        return ddict

    #: Enabled corrections, as ``(checkbox attribute, abbreviation, color,
    #: tooltip)``. The abbreviations are what the status line under the
    #: corrections button shows.
    CORRECTION_BADGES = (
        ("useMaskBox", "MASK", "#b58900", "Pixel mask applied"),
        (
            "useSolidAngleBox",
            "SOLA",
            "#268bd2",
            "Solid angle correction (intensity only; divided back out of F2_hkl)",
        ),
        ("usePolarizationBox", "POL", "#6c71c4", "Polarization correction"),
        (
            "useLorentzBox",
            "CTR",
            "#2aa198",
            "Calculate CTR structure factor; rocking scans also include rod "
            "interception and angular acceptance",
        ),
        (
            "useFootprintBox",
            "FOOT",
            "#859900",
            "Beam/sample overlap from stored vertical and horizontal inputs",
        ),
        (
            "useNormalizationBox",
            "NORM",
            "#d33682",
            "Framewise incident-fluence normalization",
        ),
    )

    def _updateCorrectionsStatus(self):
        """Refresh the coloured summary of the enabled corrections."""
        enabled = [
            (abbreviation, color, tooltip)
            for name, abbreviation, color, tooltip in self.CORRECTION_BADGES
            if getattr(self, name).isChecked()
        ]
        if not enabled:
            self.correctionsStatus.setText(
                "<i>no corrections applied &#8212; raw ROI counts</i>"
            )
            self.correctionsStatus.setToolTip(
                "Integrated intensities are stored as summed detector counts."
            )
            return
        badges = " ".join(
            f'<b><span style="color:{color};">{abbreviation}</span></b>'
            for abbreviation, color, _ in enabled
        )
        self.correctionsStatus.setText(badges)
        self.correctionsStatus.setToolTip(
            "\n".join(f"{abbrev}: {tip}" for abbrev, _, tip in enabled)
        )

    # GUI-only: user-triggered non-modal dialog.
    def _showCorrectionsDialog(self):
        """Show the corrections dialog without blocking the main window.

        .. note::
           GUI-only. The dialog is non-modal so that corrections can be
           changed while the scan and ROIs stay visible.
        """
        self.correctionsDialog.refresh()
        self.correctionsDialog.show()
        self.correctionsDialog.raise_()
        self.correctionsDialog.activateWindow()

    def _on_ro_H_0_changed(self, hkl):
        label = "H: {} K: {} L: {}".format(*tuple(hkl))
        self._H_0_label.setText(label)
        self.sigROIChanged.emit()

    def _on_ro_H_1_changed(self, hkl):
        label = "H: {} K: {} L: {}".format(*tuple(hkl))
        self._H_1_label.setText(label)
        self.sigROIChanged.emit()

    def __h5FileLoaded(self, loadedH5, filename):
        return

    def __h5FileRemoved(self, removedH5):
        try:
            removedH5.close()
        except Exception:
            pass  # some supported files are not open

    def __h5FileSynchonized(self, removedH5, loadedH5):
        try:
            removedH5.close()
        except Exception:
            pass  # some supported files are not open

    def set_xy_static_loc(self, x, y):
        [h.blockSignals(True) for h in self.xy_static]
        self.xy_static[0].setValue(x)
        self.xy_static[1].setValue(y)
        [h.blockSignals(False) for h in self.xy_static]
        self.sigROIChanged.emit()

    def search_hkl_static_loc(self):
        if self.scanstab.currentIndex() == 2:
            hkl = [h.value() for h in self.hkl_static1]
            self.sigSearchHKL.emit(hkl)
        else:
            hkl = [h.value() for h in self.hkl_static]
            self.sigSearchHKL.emit(hkl)

    def _set_roi_tracking_label(self, intersect):
        if intersect == 1:
            text = "S1"
            color = "#d62728"
        elif intersect == 2:
            text = "S2"
            color = "#1f77b4"
        else:
            text = "SX"
            color = "#555555"
        self.roiTrackingLabel.setText(text)
        self.roiTrackingLabel.setStyleSheet(
            f"font-weight: bold; font-size: 16px; color: {color};"
        )

    def _update_roi_tracking_label(self):
        if self.roiTrackingS1Act.isChecked():
            self._set_roi_tracking_label(1)
        elif self.roiTrackingS2Act.isChecked():
            self._set_roi_tracking_label(2)
        else:
            self._set_roi_tracking_label(None)

    def set_resolved_roi_tracking_intersect(self, intersect):
        """Display the intersect selected by auto ROI tracking."""
        self._set_roi_tracking_label(intersect)

    def _onIntersectChanged(self, checked):
        self.intersect_btn.setIcon(self.intersectgrp.checkedAction().icon())
        if self.intersS1Act.isChecked():
            self.intersect_label.setText("s_1")
        elif self.intersS2Act.isChecked():
            self.intersect_label.setText("s_2")
        else:
            self.intersect_label.setText("error")
        self.sigROIChanged.emit()

    def search_intersect_pos(self):
        hkl = [h.value() for h in self.ro_H_0]
        try:
            refldict = self.parentmainwindow.searchPixelCoordHKL(hkl)
        except Exception as e:
            qutils.warning_detailed_message(
                self,
                "Cannot calculate location of reflection",
                f"Cannot calculate position of reflection:\n{e}",
                traceback.format_exc(),
            )
            return
        refl_dialog = QReflectionAnglesDialog(
            refldict, "Select reflection with desired intersect", self
        )
        if qt.QDialog.Accepted == refl_dialog.exec():
            for i, (cb, act) in enumerate(
                zip(refl_dialog.checkboxes, [self.intersS1Act, self.intersS2Act]), 1
            ):
                if cb.isChecked():
                    act.trigger()
                    return

    def view_data_callback(self, obj):
        self.dataviewer.setData(obj)
        self.dataviewerDialog.open()

    def _onLoadScan(self):
        if self.bt_autodetect_enable.isChecked():
            logger.error(
                "Cannot auto detect backend.",
                extra={
                    "title": "Cannot auto detect backend",
                    "description": "Cannot auto detect beamtime id and corresponding backend in minimal mode.\nPlease first deselect the beamtime auto detection and then chose the correct beamtime or default backend.",  # noqa: E501
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )
            return

        # initialize dict to return scan information
        ddict = dict()
        ddict["event"] = "loadScan"

        # must contain scan filepath
        ddict["file"] = self.pathedit.text()

        # additional information
        ddict["scanno"] = self.scannoBox.value()
        ddict["name"] = (
            os.path.splitext(os.path.basename(self.pathedit.text()))[0]
            + "."
            + str(self.scannoBox.value())
        )
        ddict["beamtime"] = self.btid.currentText()

        # fill dict with information from active h5 node - if it matches loaded scan
        nodes = list(self.hdfTreeView.selectedH5Nodes())
        if not nodes == []:
            obj = nodes[0]

            if (
                obj.local_filename == self.pathedit.text()
                and obj.basename[0] == self.scannoBox.value()
            ):
                ddict["node"] = obj

                # beamtime auto detect
                dt = dateparser.parse(obj.h5py_target["start_time"][()])
                btid = backends.getBeamtimeId(dt)
                ddict["beamtime"] = btid

                # set detected beamtime in GUI
                if btid in [self.btid.itemText(i) for i in range(self.btid.count())]:
                    self.btid.setCurrentIndex(self.btid.findText(btid))

                # update name to match scheme from _onNEXUSDoubleClicked function
                ddict2 = backends.fscans[btid].parse_h5_node(obj)
                ddict["name"] = ddict2["name"]
            else:
                logger.warning(
                    "active node does not match selected file.",
                    extra={
                        "title": "active node does not match selected file.",
                        "show_dialog": False,
                        "dialog_level": logging.WARNING,
                        "parent": self,
                    },
                )
                # print('active node does not match selected file')
        logger.info(f"Load scan with info {ddict}")
        self.sigScanChanged.emit(ddict)

    def _onLoadBackend(self):
        fileTypeDict = {"Python backend files (*.py)": ".py", "All files (*)": ""}
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"
        filename, filetype = qt.QFileDialog.getOpenFileName(
            self,
            "Open Backend file",
            self.parentmainwindow.filedialogdir,
            fileTypeFilter[:-2],
        )
        if filename == "":
            return
        self.parentmainwindow.filedialogdir = os.path.splitext(filename)[0]

        try:
            self.loadBackendFile(filename)
        except Exception:
            logger.exception(
                "Cannot load backend.",
                extra={
                    "title": "Cannot load backend",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )
            # qutils.warning_detailed_message(self, "Cannot load backend", "Cannot load backend", traceback.format_exc())  # noqa: E501

    def loadBackendFile(self, filename):
        name, scancls = scans.load_scan_backend_file(filename)
        self.btid.addItem(name)
        backends.fscans[name] = scancls
        self.btid.setCurrentText(name)
        self.bt_autodetect_enable.setChecked(False)

    def _onOpenFile(self):
        fileTypeDict = {
            "NEXUS files (*.h5 *.hdf5)": ".h5",
            "SPEC files (*.spec *.spc)": ".spec",
            "All files (*)": "",
        }
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"
        filename, filetype = qt.QFileDialog.getOpenFileName(
            self,
            "Open NEXUS file",
            self.parentmainwindow.filedialogdir,
            fileTypeFilter[:-2],
        )
        if filename == "":
            return
        self.parentmainwindow.filedialogdir = os.path.splitext(filename)[0]
        try:
            self.hdf5model.appendFile(filename)
        except Exception:
            msgbox = qt.QMessageBox(
                qt.QMessageBox.Critical,
                "Cannot open file",
                f"Cannot open file {filename}.",
                qt.QMessageBox.Ok,
                self,
            )
            msgbox.setDetailedText(traceback.format_exc())
            msgbox.exec()

    def _onSelectFilePath(self):
        fileTypeDict = {
            "NEXUS files (*.h5 *.hdf5)": ".h5",
            "SPEC files (*.spec *.spc)": ".spec",
            "log files (*.log)": ".log",
            "All files (*)": "",
        }
        fileTypeFilter = ""
        for f in fileTypeDict:
            fileTypeFilter += f + ";;"
        filename, filetype = qt.QFileDialog.getOpenFileName(
            self,
            "Open NEXUS file",
            self.parentmainwindow.filedialogdir,
            fileTypeFilter[:-2],
        )
        if filename == "":
            return
        self.parentmainwindow.filedialogdir = os.path.splitext(filename)[0]
        self.pathedit.setText(filename)

    def _onCloseFile(self):
        objects = list(self.hdfTreeView.selectedH5Nodes())
        if len(objects) > 0:
            obj = objects[0]
            try:
                self.hdf5model.removeH5pyObject(obj.file)
            except Exception as e:
                # reading a file on a disconnected drive raises in h5py, which
                # must not terminate orGUI, see issue #23.
                logger.error(
                    "Cannot close the data file properly.",
                    exc_info=True,
                    extra={
                        "title": "Cannot close file",
                        "description": f"Cannot close the data file properly:\n{e}\n"
                        "The file might be corrupted. If it is still listed, "
                        "use 'refresh file' to rebuild the file list.",
                        "show_dialog": True,
                        "dialog_level": logging.WARNING,
                        "parent": self,
                    },
                )

    def nexus_treeview_callback(self, event):
        objects = list(event.source().selectedH5Nodes())
        if len(objects) > 0:
            obj = objects[0]  # for single selection
            menu = event.menu()
            action = qt.QAction("Refresh", menu)
            action.triggered.connect(lambda: self._synchronizeH5pyObject(obj))
            # menu.addAction(action)
            # if obj.ntype is h5py.Dataset:
            action = qt.QAction("display data", menu)
            action.triggered.connect(lambda: self.view_data_callback(obj))
            menu.addAction(action)
            if obj.ntype is h5py.File:
                action = qt.QAction("remove", menu)
                action.triggered.connect(lambda: self._onCloseFile())
                menu.addAction(action)

    def _onRefreshFileOld(self):
        objects = list(self.hdfTreeView.selectedH5Nodes())
        if len(objects) > 0:
            obj = objects[0]
            self._synchronizeH5pyObject(obj)

    def _synchronizeH5pyObject(self, obj):
        """Reload a data file in the tree view and report errors."""
        try:
            self.hdf5model.synchronizeH5pyObject(obj)
        except Exception as e:
            logger.error(
                "Cannot refresh the data file.",
                exc_info=True,
                extra={
                    "title": "Cannot refresh file",
                    "description": f"Cannot refresh the data file:\n{e}",
                    "show_dialog": True,
                    "dialog_level": logging.WARNING,
                    "parent": self,
                },
            )

    def __getRelativePath(self, model, rootIndex, index):
        """Returns a relative path from an index to his rootIndex.

        If the path is empty the index is also the rootIndex.
        """
        path = ""
        while index.isValid():
            if index == rootIndex:
                return path
            name = model.data(index)
            if path == "":
                path = name
            else:
                path = name + "/" + path
            index = index.parent()

        # index is not a children of rootIndex
        raise ValueError("index is not a children of the rootIndex")

    def _onRefreshFile(self):
        # The refresh is driven by orGUI, which has to drop the fscan object
        # (to avoid broken links) and possibly scan_image and
        # currentAddImageLabel (to avoid a crash) before the tree is rebuilt.
        self.sigRefreshH5.emit()

    def _onDoRefresh(self):
        qt.QApplication.setOverrideCursor(qt.Qt.WaitCursor)
        try:
            self._refreshFileTreeView()
        except Exception as e:
            # rebuilding the tree view reads all open files, which fails if
            # one of them became unavailable.
            logger.error(
                "Cannot refresh the file tree view.",
                exc_info=True,
                extra={
                    "title": "Cannot refresh file",
                    "description": f"Cannot refresh the file tree view:\n{e}",
                    "show_dialog": True,
                    "parent": self,
                },
            )
        finally:
            qt.QApplication.restoreOverrideCursor()

    def _refreshFileTreeView(self):
        selection = self.hdfTreeView.selectionModel()
        indexes = selection.selectedIndexes()
        if indexes == []:
            qt.QMessageBox.warning(
                self, "No file selected", "Cannot refresh file: No file selected."
            )
            return

        model = self.hdfTreeView.model()
        selectedItems = []
        h5files = []
        while len(indexes) > 0:
            index = indexes.pop(0)
            if index.column() != 0:
                continue
            rootIndex = index
            # Reach the root of the tree
            while rootIndex.parent().isValid():
                rootIndex = rootIndex.parent()
            rootRow = rootIndex.row()
            relativePath = self.__getRelativePath(model, rootIndex, index)
            selectedItems.append((rootRow, relativePath))

            h5 = model.data(
                rootIndex, role=silx.gui.hdf5.Hdf5TreeModel.H5PY_OBJECT_ROLE
            )

            item = model.data(
                rootIndex, role=silx.gui.hdf5.Hdf5TreeModel.H5PY_ITEM_ROLE
            )

            h5files.append((h5, item._openedPath))

        model = self.hdfTreeView.findHdf5TreeModel()
        model.clear()
        """
        import gc
        gc.collect() # to collect all not anymore used/bound objects
        for obj in gc.get_objects():   # Browse through ALL objects
            if isinstance(obj, Hdf5TreeModel):
                try:
                    obj.close()
                except Exception:
                    pass # Was already closed

            elif isinstance(obj, silx.gui.hdf5.Hdf5TreeView):
                try:
                    obj.close()
                except Exception:
                    pass # Was already closed
        """

        # why create a new tree view? silx view handles resync differently...
        self.createTreeView()

        maintab = self.mainwidget.findChildren(qt.QTabWidget)[0]
        maintab.removeTab(0)
        maintab.insertTab(0, self.hdfTreeView, "NEXUS")
        maintab.setCurrentIndex(0)

        modelnew = self.hdfTreeView.findHdf5TreeModel()
        for h5, filename in h5files:
            try:
                modelnew.insertFile(filename, 0)
            except Exception as e:
                logger.error(
                    "Cannot reload the data file %s.",
                    filename,
                    exc_info=True,
                    extra={
                        "title": "Cannot reload file",
                        "description": f"Cannot reload the data file {filename}:\n{e}",
                        "show_dialog": True,
                        "dialog_level": logging.WARNING,
                        "parent": self,
                    },
                )

        # self.hdfTreeView.expandToDepth(0) # this call here can cause the nodes to have broken links!!!  # noqa: E501
        # self.__expandNodesFromPaths(self.hdfTreeView, index, paths)
        # self.hdf5model.appendFile(filename)

    def createTreeView(self):
        self.hdfTreeView = silx.gui.hdf5.Hdf5TreeView(self)
        self.hdfTreeView.setSortingEnabled(True)
        self.hdfTreeView.addContextMenuCallback(self.nexus_treeview_callback)
        self.hdf5model = qutils.RobustHdf5TreeModel(self.hdfTreeView, ownFiles=True)
        self.hdfTreeView.setModel(self.hdf5model)
        self.hdfTreeView.setExpandsOnDoubleClick(False)
        self.hdf5model.setFileMoveEnabled(True)

        # self.hdf5model.sigH5pyObjectLoaded.connect(self.__h5FileLoaded)
        self.hdf5model.sigH5pyObjectRemoved.connect(self.__h5FileRemoved)
        self.hdf5model.sigH5pyObjectSynchronized.connect(self.__h5FileSynchonized)

        self.__treeModelSorted = silx.gui.hdf5.NexusSortFilterProxyModel(
            self.hdfTreeView
        )
        self.__treeModelSorted.setSourceModel(self.hdf5model)
        self.__treeModelSorted.sort(0, qt.Qt.AscendingOrder)
        self.__treeModelSorted.setSortCaseSensitivity(qt.Qt.CaseInsensitive)

        self.hdfTreeView.setModel(self.__treeModelSorted)

        self.hdfTreeView.doubleClicked.connect(self._onNEXUSDoubleClicked)

    def getScanToolbar(self):
        return self.toolbar

    def showToolBar(self):
        self.addToolBar(qt.Qt.BottomToolBarArea, self.toolbar)

    def _onSliderChanged(self, imageno):
        if self.axis is None or not 0 <= imageno < len(self.axis):
            return
        self.axisSelector.setValue(self.axis[imageno])
        self.sigImageNoChanged.emit(imageno)

    def _onNoSelectorChanged(self):
        self.slider.setValue(self.noSelector.value())
        self.sigImageNoChanged.emit(self.noSelector.value())

    def _onDecreaseImageNo(self):
        self.slider.setValue(self.slider.value() - 1)

    def _onIncreaseImageNo(self):
        self.slider.setValue(self.slider.value() + 1)

    def setRange(self, minimum, maximum):
        self.slider.setRange(minimum, maximum)
        self.noSelector.setRange(minimum, maximum)

    def setAxis(self, axis, label="th"):
        """Reset the image controls to the first frame of the supplied scan axis."""
        self.axislabel.setText(label)
        self.axis = np.asarray(axis)
        # The caller plots frame zero. Qt can emit valueChanged synchronously
        # when a shorter range clamps the previous scan's selected frame.
        with qt.QSignalBlocker(self.slider), qt.QSignalBlocker(self.noSelector):
            self.setRange(0, max(0, self.axis.size - 1))
            self.slider.setValue(0)
            self.noSelector.setValue(0)
        if self.axis.size:
            self.axisSelector.setValue(self.axis[0])
        else:
            self.axisSelector.clear()

    """
    def _onSourceSelected(self,ddict):
        event = ddict['event']
        if (event == 'SourceSelected' or event == 'NewSourceSelected' or event == 'SourceReloaded'):
            dataname = ddict['sourcelist'][0]

            datatype = QDataSource.getSourceType(dataname)
            datapath,_ = os.path.split(dataname)
            if datatype == NexusDataSource.SOURCE_TYPE:
                #shutil.copy(dataname,datapath + '/temp.h5')
                #ds = QDataSource.QDataSource(datapath + '/temp.h5',datatype)
                if event == 'SourceReloaded':
                    pass
                else:
                    self.hdf5model.appendFile(dataname)
            elif datatype == SpecFileDataSource.SOURCE_TYPE:
                try:
                    ds = QDataSource.QDataSource(dataname,datatype)
                    #self.specfileWidget.setDataSource(ds)
                except Exception:
                    warnings.warn("didn't find good datasource in %s , try to read as P212 CrudeScan" % dataname)
                    self.sigScanChanged.emit([{'SourceName' : dataname}])
                    self.selectedScan = None
                    return
            else:
                warnings.warn("not implemented data source: %s" % dataname)
            self.selectedScan = None
            self.sigScanChanged.emit([])

    """  # noqa: E501

    def _onNEXUSDoubleClicked(self, index):  # ToDo add try except with popup message!
        nodes = list(self.hdfTreeView.selectedH5Nodes())
        if len(nodes) > 0:
            obj = nodes[0]
            if "NX_class" in obj.attrs:
                try:
                    nxcls = obj.attrs["NX_class"].decode("utf-8")
                except AttributeError:
                    nxcls = obj.attrs["NX_class"]

                if nxcls == "NXentry":
                    if self.bt_autodetect_enable.isChecked():
                        try:
                            dt = dateparser.parse(obj.h5py_target["start_time"][()])
                        except Exception:
                            msgbox = qt.QMessageBox(
                                qt.QMessageBox.Critical,
                                "Cannot open scan",
                                "Cannot parse start time of the scan. Please manually select the beamtime id",  # noqa: E501
                                qt.QMessageBox.Ok,
                                self,
                            )
                            msgbox.setDetailedText(traceback.format_exc())
                            msgbox.exec()
                            return

                        try:
                            btid = backends.getBeamtimeId(dt)
                            self.btid.setCurrentText(btid)
                        except Exception as e:
                            msgbox = qt.QMessageBox(
                                qt.QMessageBox.Critical,
                                "Cannot open scan",
                                f"Cannot find matching beamtime id to the date {dt}:\n{str(e)}",  # noqa: E501
                                qt.QMessageBox.Ok,
                                self,
                            )
                            msgbox.setDetailedText(traceback.format_exc())
                            msgbox.exec()
                            return
                    else:
                        btid = self.btid.currentText()
                    try:
                        ddict = backends.fscans[btid].parse_h5_node(obj)
                    except Exception as e:
                        msgbox = qt.QMessageBox(
                            qt.QMessageBox.Critical,
                            "Cannot open scan",
                            f"Cannot parse scan number: {str(e)}",
                            qt.QMessageBox.Ok,
                            self,
                        )
                        msgbox.setDetailedText(traceback.format_exc())
                        msgbox.exec()
                        return
                    ddict["event"] = "itemDoubleClicked"
                    ddict["file"] = obj.local_filename
                    ddict["node"] = obj
                    ddict["beamtime"] = btid
                    self.pathedit.setText(obj.local_filename)
                    self.scannoBox.setValue(ddict["scanno"])
                    self.sigScanChanged.emit(ddict)

    def _onAcceptImagePath(self):
        # print(self.pathedit.text())
        self.sigImagePathChanged.emit(self.pathedit.text())


class ROIAdvancedOptions(qt.QWidget):
    sigROIOptionsChanged = qt.pyqtSignal()

    def __init__(self, parent=None):
        qt.QWidget.__init__(self, parent=None)

        mainLayout = qt.QVBoxLayout()

        self._updating_parameters = False

        self.offsetGroup = qt.QGroupBox("Automatic position offset:")
        offsetLayout = qt.QGridLayout()
        self.offsetGroup.setCheckable(True)
        self.offsetGroup.setChecked(False)

        self._offsetx = qutils.CompactDoubleSpinBox()
        self._offsety = qutils.CompactDoubleSpinBox()

        self._offsetx.setRange(-20000, 20000)
        self._offsetx.setDecimals(1)
        self._offsetx.setSuffix(" px")
        self._offsetx.setValue(0.0)

        self._offsety.setRange(-20000, 20000)
        self._offsety.setDecimals(1)
        self._offsety.setSuffix(" px")
        self._offsety.setValue(0.0)

        offsetLayout.addWidget(qt.QLabel("roi loc offset (x, y):"), 0, 0, 1, -1)
        offsetLayout.addWidget(self._offsetx, 1, 1)
        offsetLayout.addWidget(self._offsety, 1, 2)

        self._offsetx.valueChanged.connect(self._onAnyValueChanged)
        self._offsety.valueChanged.connect(self._onAnyValueChanged)

        self.offsetGroup.setLayout(offsetLayout)

        self.sizeGroup = qt.QGroupBox("Dynamic ROI size:")
        self.sizeGroup.setCheckable(True)
        self.sizeGroup.setChecked(False)

        self.sizeGroup.toggled.connect(self._onAnyValueChanged)

        sizeLayout = qt.QGridLayout()
        sizeLayout.addWidget(qt.QLabel("Project sample size"), 0, 0, 1, -1)

        self._sizeXsample = qutils.CompactDoubleSpinBox()
        self._sizeXsample.setRange(1, 100000)
        self._sizeXsample.setDecimals(1)
        self._sizeXsample.setSuffix(" µm")
        self._sizeXsample.setValue(1000.0)
        self._sizeXsample.setSingleStep(10.0)
        self._sizeXsample.valueChanged.connect(self._onAnyValueChanged)

        self._sizeYsample = qutils.CompactDoubleSpinBox()
        self._sizeYsample.setRange(1, 100000)
        self._sizeYsample.setDecimals(1)
        self._sizeYsample.setSuffix(" µm")
        self._sizeYsample.setValue(10000.0)
        self._sizeYsample.setSingleStep(10.0)
        self._sizeYsample.valueChanged.connect(self._onAnyValueChanged)

        self._sizeZsample = qutils.CompactDoubleSpinBox()
        self._sizeZsample.setRange(1, 100000)
        self._sizeZsample.setDecimals(1)
        self._sizeZsample.setSuffix(" µm")
        self._sizeZsample.setValue(500.0)
        self._sizeZsample.setSingleStep(10.0)
        self._sizeZsample.valueChanged.connect(self._onAnyValueChanged)

        sizeLayout.addWidget(qt.QLabel("X: "), 1, 0)
        sizeLayout.addWidget(self._sizeXsample, 1, 1)

        sizeLayout.addWidget(qt.QLabel("Y: (along beam)"), 2, 0)
        sizeLayout.addWidget(self._sizeYsample, 2, 1)

        sizeLayout.addWidget(qt.QLabel("Z: "), 3, 0)
        sizeLayout.addWidget(self._sizeZsample, 3, 1)

        self.sizeGroup.setLayout(sizeLayout)

        self.inclinationBox = qt.QCheckBox("Correct detector beam inclination")
        self.inclinationBox.setChecked(False)

        self.inclinationBox.toggled.connect(self._onAnyValueChanged)

        self.factorGroup = qt.QGroupBox("Apply dynamic ROI size:")

        factorLayout = qt.QGridLayout()

        self._sizeFactor = qutils.CompactDoubleSpinBox()
        self._sizeFactor.setRange(-10000.0, 100000.0)
        self._sizeFactor.setDecimals(3)
        self._sizeFactor.setSuffix(" %")
        self._sizeFactor.setValue(100.0)
        self._sizeFactor.setSingleStep(10.0)
        self._sizeFactor.valueChanged.connect(self._onAnyValueChanged)

        factorLayout.addWidget(qt.QLabel("Factor:"), 0, 0)
        factorLayout.addWidget(self._sizeFactor, 0, 1)

        self.factorGroup.setLayout(factorLayout)

        self.backgroundFitGroup = qt.QGroupBox("Fitted local background:")
        self.backgroundFitGroup.setCheckable(True)
        self.backgroundFitGroup.setChecked(False)

        backgroundFitLayout = qt.QGridLayout()
        self._backgroundFitOrder = qutils.CompactSpinBox()
        self._backgroundFitOrder.setRange(0, 4)
        self._backgroundFitOrder.setValue(1)
        self._backgroundFitOrder.setToolTip(
            "Polynomial order for the local background fit: "
            "0=constant, 1=plane, 2=quadratic, 3=cubic, 4=quartic. "
            "The fit includes all terms up to the selected total degree."
        )
        backgroundFitLayout.addWidget(qt.QLabel("Polynomial order:"), 0, 0)
        backgroundFitLayout.addWidget(self._backgroundFitOrder, 0, 1)
        self.backgroundFitGroup.setLayout(backgroundFitLayout)

        self.backgroundFitGroup.toggled.connect(self._onAnyValueChanged)
        self._backgroundFitOrder.valueChanged.connect(self._onAnyValueChanged)

        mainLayout.addWidget(self.sizeGroup)
        mainLayout.addWidget(self.inclinationBox)
        mainLayout.addWidget(self.factorGroup)
        mainLayout.addWidget(self.backgroundFitGroup)

        mainLayout.addWidget(self.offsetGroup)
        self.setLayout(mainLayout)

    def hasOffsets(self):
        return self.offsetGroup.isChecked()

    def hasProjectSampleSize(self):
        return self.sizeGroup.isChecked()

    def hasDetectorInclination(self):
        return self.inclinationBox.isChecked()

    def hasROIsizeCorrection(self):
        return self.hasDetectorInclination() or self.hasProjectSampleSize()

    def hasFittedBackground(self):
        """Return whether local polynomial background fitting is enabled."""
        return self.backgroundFitGroup.isChecked()

    def get_background_fit_order(self):
        """Return the local background polynomial order."""
        return self._backgroundFitOrder.value()

    def get_offsets(self):
        if self.offsetGroup.isChecked():
            return self._offsetx.value(), self._offsety.value()
        else:
            return 0.0, 0.0

    def get_apply_factor(self):
        return self._sizeFactor.value() / 100.0

    def set_apply_factor(self, factor):
        with blockSignals(self._sizeFactor):
            self._sizeFactor.setValue(factor * 100.0)
        self._onAnyValueChanged()

    def set_offsets(self, offsetx, offsety):
        with blockSignals([self._offsetx, self._offsety]):
            self._offsetx.setValue(offsetx)
            self._offsety.setValue(offsety)
        self._onAnyValueChanged()

    def get_parameters(self):
        """Advanced region-of-interest options, under current key spellings.

        Sample sizes are in **meter** and offsets in **pixels**, which is the
        unit the consumers of this dictionary expect; the widgets show
        micrometer. Reading a legacy key off the result still works, with a
        deprecation warning.

        :rtype: LegacyKeyDict
        """
        sizes = self.get_sample_size()
        return LegacyKeyDict({
            "detector_inclination": self.hasDetectorInclination(),
            "project_sample_size": self.hasProjectSampleSize(),
            "offset_x": self._offsetx.value(),
            "offset_y": self._offsety.value(),
            "sample_size_x": sizes[0],
            "sample_size_y": sizes[1],
            "sample_size_z": sizes[2],
            "factor": self.get_apply_factor(),
            "fitted_background": self.hasFittedBackground(),
            "fitted_background_order": self.get_background_fit_order(),
        })

    def set_parameters(self, ddict):
        """Restore the advanced options from a mapping.

        Legacy key spellings are accepted with a deprecation warning; see
        :mod:`orgui.app._option_keys`. Sample sizes are in meter, offsets in
        pixels.

        :param dict ddict: As returned by :meth:`get_parameters`.
        """
        ddict = canonical_options(ddict)
        self._updating_parameters = True
        try:
            self.inclinationBox.setChecked(ddict["detector_inclination"])
            self.sizeGroup.setChecked(ddict["project_sample_size"])
            self.set_sample_size(
                ddict["sample_size_x"],
                ddict["sample_size_y"],
                ddict["sample_size_z"],
            )
            self.set_offsets(ddict["offset_x"], ddict["offset_y"])
            self.set_apply_factor(ddict["factor"])
            self.backgroundFitGroup.setChecked(
                ddict.get("fitted_background", False)
            )
            self._backgroundFitOrder.setValue(
                ddict.get("fitted_background_order", 1)
            )
        finally:
            self._updating_parameters = False
        self._onAnyValueChanged()

    def get_sample_size(self):
        return (
            self._sizeXsample.value() * 1e-6,
            self._sizeYsample.value() * 1e-6,
            self._sizeZsample.value() * 1e-6,
        )

    def set_sample_size(self, sizeX, sizeY, sizeZ):
        with blockSignals([self._sizeXsample, self._sizeYsample, self._sizeZsample]):
            self._sizeXsample.setValue(sizeX * 1e6)
            self._sizeYsample.setValue(sizeY * 1e6)
            self._sizeZsample.setValue(sizeZ * 1e6)
        self._onAnyValueChanged()

    def _onAnyValueChanged(self):
        if not self._updating_parameters:
            self.sigROIOptionsChanged.emit()


class ROIAdvancedOptionsDialog(qt.QDialog):
    sigHide = qt.pyqtSignal()

    def __init__(self, roioptions, parent=None):
        qt.QDialog.__init__(self, parent=None)
        self.roioptions = roioptions
        layout = qt.QVBoxLayout()
        layout.addWidget(roioptions)

        self.savedParams = None

        buttons = qt.QDialogButtonBox(
            qt.QDialogButtonBox.Ok
            | qt.QDialogButtonBox.Cancel
            | qt.QDialogButtonBox.Reset,
            qt.Qt.Horizontal,
        )
        layout.addWidget(buttons)

        okbtn = buttons.button(qt.QDialogButtonBox.Ok)
        cancelbtn = buttons.button(qt.QDialogButtonBox.Cancel)
        resetbtn = buttons.button(qt.QDialogButtonBox.Reset)

        okbtn.clicked.connect(self.hide)
        cancelbtn.clicked.connect(self.onCancel)
        resetbtn.clicked.connect(self.resetParameters)

        self.setLayout(layout)

    def showEvent(self, event):
        if event.spontaneous():
            super().showEvent(event)
        else:
            self.savedParams = self.roioptions.get_parameters()
            super().showEvent(event)

    def hideEvent(self, event):
        self.sigHide.emit()
        super().hideEvent(event)

    def resetParameters(self):
        if self.savedParams is not None:
            self.roioptions.set_parameters(self.savedParams)
        # self.machineparams._onAnyValueChanged()

    def onCancel(self):
        self.resetParameters()
        self.hide()


class IntegrationOptionsDialog(qt.QDialog):
    """Non-modal settings of every integration correction.

    The correction switches themselves belong to
    :class:`QScanSelector`; this dialog only arranges them, so the
    integration code and :meth:`QScanSelector.get_integration_options` keep
    reading one set of widgets. The dialog is deliberately non-modal: an
    integration is often repeated with a correction switched on or off, and
    the scan and its ROIs stay visible meanwhile.

    Detector masks are configured with the mask tool of the image view and
    the reconstruction settings have their own dialog; both are reachable
    from here through their buttons, rather than being duplicated.

    :param QScanSelector selector: Owner of the correction switches.
    :param parent: Qt parent widget.
    """

    def __init__(self, selector, parent=None):
        qt.QDialog.__init__(self, parent)
        self.setWindowTitle("Integration corrections and normalization")
        # This dialog is reused for the lifetime of the application.  Keep
        # all close paths hide-only so its controls cannot be destroyed while
        # QScanSelector still holds and reads them.
        self.setAttribute(qt.Qt.WA_DeleteOnClose, False)
        self._selector = selector
        # Shared with the rocking-scan integration; see
        # RockingPeakIntegrator.useSharedFootprintOptions.
        self.footprintOptions = None
        self._standaloneCorrectionState = CorrectionState(
            total_flux_calibrated=False
        )

        layout = qt.QVBoxLayout(self)

        detector = qt.QGroupBox("Detector signal")
        detectorLayout = qt.QVBoxLayout()
        detectorLayout.addWidget(selector.useMaskBox)
        self.maskToolBtn = qt.QPushButton("Open mask tool ...")
        self.maskToolBtn.setToolTip(
            "Masks are drawn with the mask tool of the image view. This "
            "switch only decides whether the mask is applied."
        )
        self.maskToolBtn.clicked.connect(self._openMaskTool)
        detectorLayout.addWidget(self.maskToolBtn)
        selector.useSolidAngleBox.setToolTip(
            "Divide each pixel by the solid angle it subtends, giving an "
            "intensity proportional to the differential cross section. This "
            "is what a broad or diffuse feature needs.\n\n"
            "It does not affect structure factors. A rod is integrated by "
            "summing a region, which already gives the complete angular "
            "integral with every pixel weighted by its own solid angle, so "
            "the correction is measured over the region and divided back out "
            "when F2_hkl is formed. Leaving it in would double-count the "
            "detector obliquity: 0.7 % for a detector at 1 m and 7 % at "
            "0.3 m, varying across the detector.\n\n"
            "The reciprocal-space reconstruction has its own switch, and does "
            "need this correction."
        )
        detectorLayout.addWidget(selector.useSolidAngleBox)
        detectorLayout.addWidget(selector.usePolarizationBox)
        selector.polarizationMode = qt.QComboBox()
        selector.polarizationMode.addItem("Per-pixel polarization (default)", "pixel")
        selector.polarizationMode.addItem(
            "ROI center polarization (approximate)", "center"
        )
        selector.polarizationMode.setToolTip(
            "ROI integration only: evaluate one polarization factor at the ROI "
            "center using each frame's detector arm angles. Faster, but ignores "
            "variation across the signal and background ROIs. The approximation "
            "can be less accurate for large ROIs or near a polarization minimum."
        )
        selector.polarizationMode.setEnabled(selector.usePolarizationBox.isChecked())
        selector.usePolarizationBox.toggled.connect(selector.polarizationMode.setEnabled)
        detectorLayout.addWidget(selector.polarizationMode)
        selector.useSolidAngleBox.setText(
            "Solid-angle normalization (intensity output only)"
        )
        detector.setLayout(detectorLayout)
        layout.addWidget(detector)

        incident = qt.QGroupBox("Incident beam")
        incidentLayout = qt.QVBoxLayout()
        incidentLayout.addWidget(selector.useNormalizationBox)
        selector.useNormalizationBox.setText("Normalize intensity frame by frame")
        selector.useNormalizationBox.setToolTip(
            "Apply the selected exposure/primary-monitor convention to each "
            "frame in integration and reciprocal-space reconstruction."
        )

        scaleRow = qt.QHBoxLayout()
        scaleRow.addWidget(qt.QLabel("Flux convention:"))
        self.scaleModeCombo = qt.QComboBox()
        self.scaleModeCombo.addItem("Total flux — relative scale", "relative")
        self.scaleModeCombo.addItem("Total flux — calibrated", "calibrated")
        self.scaleModeCombo.setPlaceholderText("Choose a total-flux convention")
        self.scaleModeCombo.setToolTip(
            "Choose relative or calibrated total incident flux. Imported "
            "deprecated settings are preserved until you explicitly choose "
            "a total-flux convention."
        )
        scaleRow.addWidget(self.scaleModeCombo, 1)
        incidentLayout.addLayout(scaleRow)

        fluxRow = qt.QHBoxLayout()
        fluxRow.addWidget(qt.QLabel("Total incident beam flux:"))
        self.totalFluxEdit = qt.QLineEdit()
        self.totalFluxEdit.setPlaceholderText("Not calibrated")
        fluxValidator = qt.QDoubleValidator(0.0, 1e300, 12, self)
        fluxValidator.setNotation(qt.QDoubleValidator.ScientificNotation)
        self.totalFluxEdit.setValidator(fluxValidator)
        self.totalFluxEdit.setToolTip(
            "Full beam at the sample position before clipping, after upstream "
            "attenuation, in photons/s. Required only for calibrated scale."
        )
        fluxRow.addWidget(self.totalFluxEdit, 1)
        fluxRow.addWidget(qt.QLabel("photons/s"))
        incidentLayout.addLayout(fluxRow)

        monitorRow = qt.QGridLayout()
        monitorRow.addWidget(qt.QLabel("Primary monitor:"), 0, 0)
        self.primaryMonitorCombo = qt.QComboBox()
        self.primaryMonitorCombo.setMinimumContentsLength(12)
        monitorRow.addWidget(self.primaryMonitorCombo, 0, 1)
        monitorRow.addWidget(qt.QLabel("Monitor records:"), 1, 0)
        self.monitorKindCombo = qt.QComboBox()
        self.monitorKindCombo.addItem("Rate (counts/s)", "rate")
        self.monitorKindCombo.addItem("Integrated (counts)", "integrated")
        rate_tooltip = (
            "Rate (counts/s): will calculate total incident fluence by "
            "multiplying with exposure time"
        )
        integrated_tooltip = (
            "Integrated (counts): Will use this counter directly as total "
            "incident fluence"
        )
        self.monitorKindCombo.setItemData(0, rate_tooltip, qt.Qt.ToolTipRole)
        self.monitorKindCombo.setItemData(1, integrated_tooltip, qt.Qt.ToolTipRole)
        self.monitorKindCombo.setToolTip(
            rate_tooltip + "\n\n" + integrated_tooltip
        )
        monitorRow.addWidget(self.monitorKindCombo, 1, 1)
        monitorRow.addWidget(qt.QLabel("Counter unit:"), 2, 0)
        self.monitorUnitEdit = qt.QLineEdit()
        self.monitorUnitEdit.setPlaceholderText("Not reported")
        monitorRow.addWidget(self.monitorUnitEdit, 2, 1)
        monitorRow.addWidget(qt.QLabel("Reference reading:"), 3, 0)
        self.referenceMonitorEdit = qt.QLineEdit()
        self.referenceMonitorEdit.setValidator(fluxValidator)
        self.referenceMonitorEdit.setToolTip(
            "The reference reading is the monitor value recorded when the "
            "beam flux was calibrated."
        )
        monitorRow.addWidget(self.referenceMonitorEdit, 3, 1)
        self.referenceExposureLabel = qt.QLabel("Reference exposure:")
        monitorRow.addWidget(self.referenceExposureLabel, 4, 0)
        self.referenceExposureEdit = qt.QLineEdit()
        self.referenceExposureEdit.setValidator(fluxValidator)
        self.referenceExposureEdit.setPlaceholderText("seconds")
        self.referenceExposureEdit.setToolTip(
            "Exposure time used to acquire the integrated reference reading, "
            "in seconds. Calibrated frame fluence is total incident flux × "
            "reference exposure × frame reading / reference reading. "
            "The frame exposure is already included in its reading."
        )
        monitorRow.addWidget(self.referenceExposureEdit, 4, 1)
        incidentLayout.addLayout(monitorRow)

        self.normalizationFormula = qt.QLabel()
        self.normalizationFormula.setWordWrap(True)
        incidentLayout.addWidget(self.normalizationFormula)

        incidentLayout.addWidget(selector.useFootprintBox)
        selector.useFootprintBox.setText("Correct beam/sample overlap")
        selector.useFootprintBox.setToolTip(
            "Apply the vertical profile and explicitly stated horizontal "
            "interception once per frame."
        )
        self.footprintBtn = qt.QPushButton(
            "Beam and sample corrections ..."
        )
        self.footprintBtn.clicked.connect(self._openFootprintOptions)
        incidentLayout.addWidget(self.footprintBtn)

        legacy = qt.QFrame()
        self.legacyNormalization = legacy
        legacy.setFrameShape(qt.QFrame.StyledPanel)
        legacyLayout = qt.QVBoxLayout()
        legacyHeading = qt.QLabel("<b>Legacy normalization</b>")
        legacyLayout.addWidget(legacyHeading)
        self.normalizeExposureBox = qt.QCheckBox("Normalize by exposure time")
        self.normalizeExposureBox.setChecked(True)
        self.normalizeExposureBox.toggled.connect(self._onNormalizationChanged)
        legacyLayout.addWidget(self.normalizeExposureBox)
        legacyMonitorRow = qt.QHBoxLayout()
        legacyMonitorRow.addWidget(qt.QLabel("Monitor product:"))
        self.monitorEdit = qt.QLineEdit()
        self.monitorEdit.setPlaceholderText("Optional counters, comma-separated")
        self.monitorEdit.setToolTip(
            "Preserved multi-counter convention for imported configurations. "
            "It is not reinterpreted as the new primary monitor."
        )
        self.monitorEdit.editingFinished.connect(self._onNormalizationChanged)
        legacyMonitorRow.addWidget(self.monitorEdit)
        legacyLayout.addLayout(legacyMonitorRow)
        self.monitorInfo = qt.QLabel("")
        self.monitorInfo.setWordWrap(True)
        legacyLayout.addWidget(self.monitorInfo)
        legacy.setLayout(legacyLayout)
        incidentLayout.addWidget(legacy)
        # Deprecated compatibility widgets: preserve loaded values only.
        # TODO: Remove after legacy configuration support is retired.
        legacy.hide()
        legacy.setEnabled(False)
        incident.setLayout(incidentLayout)
        layout.addWidget(incident)

        ctr = qt.QGroupBox("CTR result")
        ctrLayout = qt.QVBoxLayout()
        selector.useLorentzBox.setText("Calculate CTR structure factor")
        ctrLayout.addWidget(selector.useLorentzBox)
        selector.useLorentzBox.setToolTip(
            "Divide out the Lorentz factor and store the structure factor "
            "F2_hkl. Rocking scans also divide out rod interception; "
            "stationary scans do not. The z-axis Lorentz factor is "
            "1/sin(gamma) for a stationary scan, "
            "1/(sin(delta) cos(alpha) cos(gamma)) for a rocking scan and "
            "1/sin(2 alpha) for a reflectivity rocking scan."
        )
        self.measurementModeInfo = qt.QLabel()
        self.measurementModeInfo.setWordWrap(True)
        ctrLayout.addWidget(self.measurementModeInfo)
        self.scaleStatus = qt.QLabel()
        self.scaleStatus.setWordWrap(True)
        ctrLayout.addWidget(self.scaleStatus)
        ctr.setLayout(ctrLayout)
        layout.addWidget(ctr)

        self.reconstructionBtn = qt.QPushButton("Reciprocal-space reconstruction ...")
        self.reconstructionBtn.setToolTip(
            "The reconstruction uses these normalization settings and has "
            "its own dialog for grids and execution."
        )
        self.reconstructionBtn.clicked.connect(self._openReconstructionSettings)
        layout.addWidget(self.reconstructionBtn)

        buttons = qt.QDialogButtonBox(qt.QDialogButtonBox.Close)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

        for signal in (
            self.scaleModeCombo.currentIndexChanged,
            self.totalFluxEdit.editingFinished,
            self.primaryMonitorCombo.currentIndexChanged,
            self.monitorKindCombo.currentIndexChanged,
            self.monitorUnitEdit.editingFinished,
            self.referenceMonitorEdit.editingFinished,
            self.referenceExposureEdit.editingFinished,
            selector.useNormalizationBox.toggled,
            selector.useFootprintBox.toggled,
            selector.useLorentzBox.toggled,
        ):
            signal.connect(self._onTotalFluxChanged)
        if hasattr(selector, "scanstab"):
            selector.scanstab.currentChanged.connect(self._updateCtrStatus)
        self.refresh()

    def reject(self):
        """Hide this persistent non-modal dialog.

        The correction checkboxes are also the live controls read by
        :class:`QScanSelector`, so rejecting this dialog must not destroy its
        widget tree.
        """
        self.hide()

    def closeEvent(self, event):
        """Hide the persistent dialog when its window is closed."""
        self.hide()
        event.accept()

    def _mainWindow(self):
        """Return the orGUI main window, or ``None`` outside the app."""
        return getattr(self._selector, "parentmainwindow", None)

    def _correctionState(self):
        """Return the live total-flux state, creating a new-session default."""
        main = self._mainWindow()
        if main is None:
            return self._standaloneCorrectionState
        state = getattr(main, "ctr_correction_state", None)
        if state is None:
            state = CorrectionState(total_flux_calibrated=False)
            main.ctr_correction_state = state
        return state

    @staticmethod
    def _optionalFloat(editor):
        """Parse an optional scientific-notation line editor."""
        text = editor.text().strip()
        if not text:
            return None
        try:
            return float(text)
        except ValueError:
            # A connected widget can briefly contain an intermediate value
            # such as ``1e`` while another control emits. Treat that as an
            # incomplete required input until editing is finished.
            return None

    @staticmethod
    def _setOptionalFloat(editor, value):
        """Show an optional float compactly in scientific notation."""
        editor.setText("" if value is None else f"{float(value):.8g}")

    def refresh(self):
        """Reload the settings shared with other parts of the application."""
        state = self._correctionState()
        with blockSignals([self.normalizeExposureBox, self.monitorEdit]):
            self.normalizeExposureBox.setChecked(state.normalize_exposure)
            self.monitorEdit.setText(", ".join(state.monitor_corrections))
        self._updateMonitorInfo()
        available = self._availableMonitorNames()
        selected = state.primary_monitor
        if selected and selected not in available:
            available.append(selected)
        widgets = [
            self.scaleModeCombo,
            self.primaryMonitorCombo,
            self.monitorKindCombo,
            self.monitorUnitEdit,
            self.totalFluxEdit,
            self.referenceMonitorEdit,
            self.referenceExposureEdit,
        ]
        with blockSignals(widgets):
            self.primaryMonitorCombo.clear()
            self.primaryMonitorCombo.addItem("No primary monitor", "")
            for name in sorted(available):
                self.primaryMonitorCombo.addItem(name, name)
            self.primaryMonitorCombo.setCurrentIndex(
                max(self.primaryMonitorCombo.findData(selected or ""), 0)
            )
            kind = state.primary_monitor_kind or "rate"
            self.monitorKindCombo.setCurrentIndex(
                max(self.monitorKindCombo.findData(kind), 0)
            )
            self.monitorUnitEdit.setText(state.primary_monitor_unit or "")
            self._setOptionalFloat(self.totalFluxEdit, state.total_incident_flux)
            self._setOptionalFloat(
                self.referenceMonitorEdit, state.monitor_reference_reading
            )
            self._setOptionalFloat(
                self.referenceExposureEdit,
                state.monitor_reference_exposure_s,
            )
            explicit = any(
                getattr(state, name) is not None
                for name in (
                    "total_incident_flux",
                    "total_flux_calibrated",
                    "primary_monitor",
                    "primary_monitor_kind",
                    "horizontal_interception",
                    "horizontal_intercepted_fraction",
                )
            )
            if not explicit:
                mode = "legacy"
            elif state.total_flux_calibrated:
                mode = "calibrated"
            else:
                mode = "relative"
            self.scaleModeCombo.setCurrentIndex(
                self.scaleModeCombo.findData(mode)
            )
        self._syncFootprintState()
        self._updateCtrStatus()

    def _availableMonitorNames(self):
        """Return usable monitor names from the currently loaded scan."""
        main = self._mainWindow()
        scan = getattr(main, "fscan", None) if main is not None else None
        if scan is None:
            return []
        return integration_corrections.monitor_counter_candidates(scan)

    def _updateMonitorInfo(self):
        """Show which counters of the loaded scan could be used as monitors."""
        main = self._mainWindow()
        scan = getattr(main, "fscan", None) if main is not None else None
        if scan is None:
            self.monitorInfo.setText("<i>No scan loaded.</i>")
            return
        available = self._availableMonitorNames()
        if available:
            self.monitorInfo.setText(
                "<i>Available in this scan: " + ", ".join(available) + "</i>"
            )
        else:
            self.monitorInfo.setText("<i>This scan provides no usable counters.</i>")

    def _onNormalizationChanged(self):
        """Ignore edits to deprecated, hidden compatibility widgets."""
        # TODO: Remove with the legacy widgets and configuration support.

    def _fluxMode(self):
        """Resolve the mode, preserving imported compatibility settings."""
        return self.scaleModeCombo.currentData() or "legacy"

    def _onTotalFluxChanged(self, *args):
        """Write total-flux widgets to the typed correction state."""
        state = self._correctionState()
        mode = self._fluxMode()
        if mode == "legacy":
            # No selection means an imported deprecated configuration, not
            # a GUI-selectable mode. Never reinterpret it on widget refresh.
            return
        else:
            state.total_flux_calibrated = mode == "calibrated"
            state.total_incident_flux = (
                self._optionalFloat(self.totalFluxEdit)
                if mode == "calibrated"
                else None
            )
            monitor = self.primaryMonitorCombo.currentData() or None
            state.primary_monitor = monitor
            state.primary_monitor_kind = (
                self.monitorKindCombo.currentData() if monitor else None
            )
            state.primary_monitor_unit = (
                self.monitorUnitEdit.text().strip() or None
                if monitor
                else None
            )
            state.monitor_reference_reading = (
                self._optionalFloat(self.referenceMonitorEdit)
                if monitor and mode == "calibrated"
                else None
            )
            state.monitor_reference_exposure_s = (
                self._optionalFloat(self.referenceExposureEdit)
                if monitor
                and mode == "calibrated"
                and state.primary_monitor_kind == "integrated"
                else None
            )
            if self.footprintOptions is not None:
                state.horizontal_interception = (
                    self.footprintOptions.horizontalInterceptionMode()
                )
                state.horizontal_intercepted_fraction = (
                    self.footprintOptions.horizontalInterceptedFraction()
                )
        self._syncFootprintState()
        self._updateCtrStatus()

    def _syncFootprintState(self):
        """Keep the shared overlap dialog on the active scale convention."""
        if self.footprintOptions is None:
            return
        state = self._correctionState()
        total_flux = self._fluxMode() != "legacy"
        self.footprintOptions.setTotalFluxMode(total_flux)
        if total_flux:
            self.footprintOptions.setHorizontalInterception(
                state.horizontal_interception,
                state.horizontal_intercepted_fraction,
            )

    def _onFootprintChanged(self):
        """Copy horizontal-overlap edits into the typed correction state."""
        if self.footprintOptions is None:
            return
        state = self._correctionState()
        state.sample_interception = self.footprintOptions.sampleInterceptionSettings()
        if self._fluxMode() != "legacy":
            state.horizontal_interception = (
                self.footprintOptions.horizontalInterceptionMode()
            )
            state.horizontal_intercepted_fraction = (
                self.footprintOptions.horizontalInterceptedFraction()
            )
        self._updateCtrStatus()

    def _updateCtrStatus(self, *args):
        """Show the next extraction's mode, formula, and scale completeness."""
        state = self._correctionState()
        mode = self._fluxMode()
        monitor = self.primaryMonitorCombo.currentData() or None
        kind = self.monitorKindCombo.currentData() if monitor else None
        if mode == "legacy":
            formula = (
                "Legacy convention: exposure × every listed monitor; beam "
                "density and numerical active area remain separate."
            )
        elif monitor is None:
            formula = (
                "Q = Φtot × exposure" if mode == "calibrated" else "Q ∝ exposure"
            )
        elif kind == "rate":
            formula = (
                "Q = Φref × exposure × M/Mref"
                if mode == "calibrated"
                else "Q ∝ exposure × monitor rate"
            )
        else:
            formula = (
                "Q = Φref × Tref × U/Uref (no second frame exposure)"
                if mode == "calibrated"
                else "Q ∝ integrated monitor (frame exposure already included)"
            )
        unit = self.monitorUnitEdit.text().strip()
        if monitor and unit:
            formula += f"; {monitor} [{unit}]"
        self.normalizationFormula.setText(f"<i>{formula}</i>")

        rocking = False
        scanstab = getattr(self._selector, "scanstab", None)
        if scanstab is not None:
            rocking = scanstab.currentIndex() in (2, 3)
        self.measurementModeInfo.setText(
            "Measurement mode: rocking scan — calculated after rocking-curve "
            "integration; angular acceptance is applied there."
            if rocking
            else "Measurement mode: stationary — calculated during ROI integration."
        )

        missing = []
        if not self._selector.useNormalizationBox.isChecked():
            missing.append("frame normalization Q")
        if not self._selector.useFootprintBox.isChecked():
            missing.append("illumination H")
        if mode == "calibrated":
            flux = self._optionalFloat(self.totalFluxEdit)
            if flux is None or flux <= 0:
                missing.append("positive total flux")
            if monitor and self._optionalFloat(self.referenceMonitorEdit) is None:
                missing.append("reference monitor reading")
            elif (
                monitor
                and self._optionalFloat(self.referenceMonitorEdit) is not None
                and self._optionalFloat(self.referenceMonitorEdit) <= 0
            ):
                missing.append("positive reference monitor reading")
            if (
                monitor
                and kind == "integrated"
                and (
                    self._optionalFloat(self.referenceExposureEdit) is None
                    or self._optionalFloat(self.referenceExposureEdit) <= 0
                )
            ):
                missing.append("positive reference exposure")
        if (mode != "legacy" and state.horizontal_interception is None
                and not state.sample_interception.get("enabled", False)):
            missing.append("horizontal interception")

        calibrated = mode == "calibrated" and not missing
        if mode == "legacy":
            status = (
                "Deprecated normalization preserved for compatibility. "
                "Choose a total-flux convention to update these settings."
            )
        elif missing:
            scale = "Calibrated scale" if mode == "calibrated" else "Relative scale"
            status = f"{scale} pending — missing " + ", ".join(missing)
        elif calibrated:
            status = (
                "Calibrated F² scale; detector efficiency and external "
                "transmission are currently explicit unity assumptions. "
                "Right-click a calibrated structure-factor result in ROI "
                "integrated data and choose Plot absolute reflectivity."
            )
        else:
            status = "Relative F² scale (arbitrary units)"
        self.scaleStatus.setText(f"<b>Next extraction:</b> {status}")

        total_flux = mode != "legacy"
        self.totalFluxEdit.setEnabled(mode == "calibrated")
        self.primaryMonitorCombo.setEnabled(total_flux)
        self.monitorKindCombo.setEnabled(total_flux and monitor is not None)
        self.monitorUnitEdit.setEnabled(total_flux and monitor is not None)
        reference = mode == "calibrated" and monitor is not None
        self.referenceMonitorEdit.setEnabled(reference)
        integrated_reference = reference and kind == "integrated"
        self.referenceExposureLabel.setEnabled(integrated_reference)
        self.referenceExposureEdit.setEnabled(integrated_reference)

    def footprintOptions_shared(self):
        """Return the beam-profile dialog, creating it on first use.

        The same instance is handed to the rocking-scan integrator, so both
        integration modes correct against one incident beam.

        :rtype: orgui.app.peak1Dintegr.IntegrationCorrectionsDialog
        """
        if self.footprintOptions is None:
            from .peak1Dintegr import IntegrationCorrectionsDialog

            self.footprintOptions = IntegrationCorrectionsDialog(self)
            self.footprintOptions.settingsChanged.connect(
                self._onFootprintChanged
            )
            self._syncFootprintState()
        return self.footprintOptions

    # GUI-only: user-triggered dialog.
    def _openFootprintOptions(self):
        """Open the shared beam-profile settings."""
        self.footprintOptions_shared()
        self.footprintOptions.show()
        self.footprintOptions.raise_()
        self.footprintOptions.activateWindow()

    # GUI-only: user-triggered dialog.
    def _openMaskTool(self):
        """Bring up the mask tool of the image view."""
        plot = getattr(self._mainWindow(), "centralPlot", None)
        getter = getattr(plot, "getMaskToolsDockWidget", None)
        if getter is None:
            logger.warning(
                "The mask tool is part of the image view and is not reachable here."
            )
            return
        tool = getter()
        tool.setVisible(True)
        tool.raise_()

    # GUI-only: user-triggered dialog.
    def _openReconstructionSettings(self):
        """Bring up the reciprocal-space reconstruction dialog."""
        main = self._mainWindow()
        show = getattr(main, "_onShowReconstruction", None)
        if show is None:
            logger.warning("The reciprocal-space reconstruction dialog is unavailable.")
            return
        show()
