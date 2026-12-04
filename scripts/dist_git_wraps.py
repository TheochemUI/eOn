"""Include Meson Git wrap overlays and patches in the distributed sources."""

import os
import subprocess
from configparser import ConfigParser
from pathlib import Path
from shutil import copytree


def apply_wraps(subprojects: Path) -> None:
    packagefiles = subprojects / "packagefiles"
    for path in sorted(subprojects.glob("*.wrap")):
        config = ConfigParser(interpolation=None)
        config.read(path, encoding="utf-8")
        if "wrap-git" not in config:
            continue
        wrap = config["wrap-git"]
        project = subprojects / wrap.get("directory", path.stem)
        if not project.is_dir():
            continue
        if overlay := wrap.get("patch_directory"):
            copytree(packagefiles / overlay, project, dirs_exist_ok=True)
        for patch in wrap.get("diff_files", "").split(","):
            if patch.strip():
                # A dist directory can sit inside the parent Git checkout.
                subprocess.run(
                    ["git", "apply", str(packagefiles / patch.strip())],
                    cwd=project,
                    env={**os.environ, "GIT_CEILING_DIRECTORIES": str(subprojects)},
                    check=True,
                )


if __name__ == "__main__":
    apply_wraps(Path(os.environ["MESON_DIST_ROOT"]).resolve() / "subprojects")
