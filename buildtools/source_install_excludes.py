"""Exclude local build artifacts from Meson's recursive source installation."""

from pathlib import Path
import sys


def source_install_excludes(package_dir):
    """Return package-relative artifacts that must not be copied as resources.

    Native modules and their libraries are installed by Meson build targets.
    Copying in-tree binaries afterwards can replace those freshly built files
    with an older ABI, or package binaries for a different Python/platform.
    """
    root = Path(package_dir)
    excluded = {"_build_config.py.in", "_build_config.py"}
    suffixes = {
        ".pyd", ".so", ".dll", ".dylib", ".lib", ".a", ".exp",
        ".obj", ".o", ".pdb", ".pyc", ".pyo",
    }
    for path in root.rglob("*"):
        if path.is_file() and (
            "__pycache__" in path.relative_to(root).parts
            or path.suffix.lower() in suffixes or ".so." in path.name.lower()
        ):
            excluded.add(path.relative_to(root).as_posix())
    return sorted(excluded)


if __name__ == "__main__":
    print("\n".join(source_install_excludes(sys.argv[1])))
