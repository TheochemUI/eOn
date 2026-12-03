#!/usr/bin/env python3
"""Build the pinned rginstanton C ABI as one shared library.

The client already links one Rust staticlib (eon-rust-abi). A second
staticlib would define the Rust allocator twice, so release builds that
ship eonclient link this cdylib instead and install it beside libeonclib.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path


def main(argv: list[str]) -> int:
    if len(argv) != 10:
        print(
            "usage: build_cdylib.py CARGO MANIFEST TARGET PROFILE "
            "OUT_RUNTIME OUT_EXTRA OUT_STAMP LINKER_KEY LINKER",
            file=sys.stderr,
        )
        return 2
    (
        cargo,
        manifest,
        target,
        profile,
        out_runtime,
        out_extra,
        out_stamp,
        linker_key,
        linker,
    ) = argv[1:10]
    manifest_path = Path(manifest)
    runtime_path = Path(out_runtime)
    cmd = [
        cargo,
        "rustc",
        "--lib",
        "--crate-type",
        "cdylib",
        "--features",
        "capi",
        "--locked",
        "--manifest-path",
        str(manifest_path),
        "--target-dir",
        target,
    ]
    if profile == "release":
        cmd.append("--release")
    link_args = ["-C", "relocation-model=pic"]
    name = runtime_path.name
    if name.endswith(".so"):
        link_args.extend(["-C", f"link-arg=-Wl,-soname,{name}"])
    elif name.endswith(".dylib"):
        link_args.extend(["-C", f"link-arg=-Wl,-install_name,@rpath/{name}"])
    cmd.extend(["--", *link_args])
    env = os.environ.copy()
    # An empty RUSTFLAGS hides a host cargo config that points rustc at a
    # linker the Meson compiler cannot use. A value set by the caller stays.
    env.setdefault("RUSTFLAGS", "")
    if linker not in ("", "-") and linker_key not in ("", "-"):
        env[linker_key] = linker
    subprocess.check_call(cmd, cwd=manifest_path.parent, env=env)
    built = Path(target) / profile
    artifact = built / name
    if not artifact.is_file():
        print(f"rginstanton cdylib missing: {artifact}", file=sys.stderr)
        return 1
    runtime_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(artifact, runtime_path)
    if out_extra not in ("", "-"):
        extra_name = Path(out_extra).name
        extra_src = built / extra_name
        if not extra_src.is_file():
            print(f"rginstanton link file missing: {extra_src}", file=sys.stderr)
            return 1
        Path(out_extra).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(extra_src, out_extra)
    Path(out_stamp).write_text("typedef int rginstanton_cdylib_order;\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
