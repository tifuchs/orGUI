"""Regression coverage for native artifacts left in a development checkout."""

import runpy
from pathlib import Path


def test_source_install_excludes_old_binaries_but_keeps_package_data(tmp_path):
    """Every ABI/platform artifact is excluded, without excluding source/data."""
    helper = runpy.run_path(str(Path(__file__).with_name(
        "source_install_excludes.py")))
    artifacts = [
        "app/_roi_sum_cpp.cp314-win_amd64.pyd",
        "app/_roi_sum_cpp.cp313-win_amd64.pyd",
        "datautils/xrayutils/_CTRcalc_cpp.cpython-314-aarch64-linux-gnu.so",
        "datautils/xrayutils/libsupport.so.1",
        "app/old.dll", "app/old.dylib", "app/old.lib", "app/old.exp",
        "app/old.obj", "app/old.o", "app/old.a", "app/old.pdb",
        "app/__pycache__/scan_integration.cpython-314.pyc",
        "datautils/xrayutils/__pycache__/kernel.py314.1.nbc",
    ]
    resources = [
        "app/scan_integration.py", "app/cpp/roi_sum_cpp.cpp",
        "app/cpp/roi_repair_covariance.h", "resources/icons/logo.png",
        "datautils/xrayutils/unitcells/reference.xtal",
    ]
    for name in artifacts + resources:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"fixture")
    excluded = helper["source_install_excludes"](tmp_path)
    assert set(excluded) == set(artifacts) | {
        "_build_config.py.in", "_build_config.py",
    }
    assert excluded == sorted(excluded)
