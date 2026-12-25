#!/usr/bin/env python3
"""Build the eOn Rust ABI library and a C order stamp for Meson.

The linker variable is set only when Meson passes one. MSVC must not: rustc
drives link.exe, and pointing CARGO_TARGET_*_LINKER at cl fails the build
script (LNK2001 memcpy, mainCRTStartup, __CxxFrameHandler3).

--neighbours DIR also builds linkcell and minimage as shared libraries and
copies them to DIR. librgpot loads both at run time from its own directory.
They come from the same lock file and target directory, so cargo reuses the
crates the archive was built from.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path


NEIGHBOUR_CRATES = ("linkcell", "minimage")


def shared_library_name(crate: str) -> str:
    if sys.platform == "win32":
        return f"{crate}.dll"
    if sys.platform == "darwin":
        return f"lib{crate}.dylib"
    return f"lib{crate}.so"


def main(argv: list[str]) -> int:
    neighbours = None
    if len(argv) > 2 and argv[-2] == "--neighbours":
        neighbours = Path(argv[-1])
        argv = argv[:-2]
    if len(argv) not in (9, 10):
        print(
            "usage: cargo_staticlib.py CARGO MANIFEST TARGET PROFILE "
            "OUT_LIB OUT_STAMP LINKER_KEY LINKER [OUT_DLL] "
            "[--neighbours DIR]",
            file=sys.stderr,
        )
        return 2
    cargo, manifest, target, profile, out_lib, out_stamp, linker_key, linker = argv[1:9]
    out_dll = argv[9] if len(argv) == 10 else None
    manifest_path = Path(manifest)
    common = ["--manifest-path", str(manifest_path), "--target-dir", target]
    if (manifest_path.parent / "Cargo.lock").is_file():
        common.append("--locked")
    if profile == "release":
        common.append("--release")
    cmd = [
        cargo,
        "rustc",
        "--lib",
        "--crate-type",
        "cdylib" if out_dll else "staticlib",
        *common,
    ]
    rustc_args = ["-C", "link-dead-code"]
    if sys.platform != "win32":
        rustc_args.extend(["-C", "relocation-model=pic"])
    cmd.extend(["--", *rustc_args])
    env = os.environ.copy()
    # linkcell compiles its k-nearest loop with OpenMP by default, and the
    # archive then needs libgomp or libomp at every final link. eOn does not
    # call that loop, and the cutoff pairs run on rayon.
    env["LINKCELL_OPENMP"] = "0"
    # Meson drops empty command arguments, so an unset linker is "-".
    if linker not in ("", "-") and linker_key not in ("", "-"):
        env[linker_key] = linker
    subprocess.check_call(cmd, cwd=manifest_path.parent, env=env)
    built = Path(target) / profile
    artifact = "eon_rust_abi.lib" if sys.platform == "win32" else "libeon_rust_abi.a"
    if out_dll:
        artifact = "eon_rust_abi.dll.lib"
        shutil.copy2(built / "eon_rust_abi.dll", out_dll)
    shutil.copy2(built / artifact, out_lib)
    if neighbours is not None:
        packages = [arg for crate in NEIGHBOUR_CRATES for arg in ("-p", crate)]
        subprocess.check_call(
            [cargo, "build", "--lib", *packages, *common],
            cwd=manifest_path.parent,
            env=env,
        )
        for crate in NEIGHBOUR_CRATES:
            name = shared_library_name(crate)
            shutil.copy2(built / name, neighbours / name)
    Path(out_stamp).write_text("typedef int eon_rust_abi_order;\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
