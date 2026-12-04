"""Select the bindings project for a standalone Meson source archive."""

import os
from pathlib import Path
from shutil import copyfile


if __name__ == "__main__":
    source = Path(os.environ["MESON_SOURCE_ROOT"]) / "pyproject-pyeonclient.toml"
    archive = Path(os.environ["MESON_DIST_ROOT"])
    copyfile(source, archive / "pyproject.toml")
    copyfile(source, archive / "pyproject-pyeonclient.toml")
