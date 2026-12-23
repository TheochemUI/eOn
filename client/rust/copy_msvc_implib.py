#!/usr/bin/env python3
"""Copy the MSVC import library, and the DLL, rustc leaves for a cdylib.

A wrap publishes one file of its Rust library: readcon_db.dll, or the static
rgsafemath.lib. link.exe takes neither. A DLL is no link input (LNK1181 /
LNK1107), and a second static Rust library defines the standard library twice
(LNK2005). The import library is NAME.dll.lib in the cargo target directory,
with NAME.dll beside it.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path


def main(argv: list[str]) -> int:
    if len(argv) not in (3, 4, 5):
        print(
            "usage: copy_msvc_implib.py LIBRARY OUT_IMPLIB [OUT_STAMP [OUT_DLL]]",
            file=sys.stderr,
        )
        return 2
    library = Path(argv[1]).resolve()
    out = Path(argv[2])
    root = library.parent
    name = library.stem.lower()
    cands = [p for p in root.rglob("*.dll.lib") if p.name.lower() == f"{name}.dll.lib"]
    if not cands:
        print(f"no {name}.dll.lib under {root}", file=sys.stderr)
        for p in sorted(root.rglob("*")):
            if p.suffix.lower() in {".lib", ".dll", ".a"} or p.name.endswith(".dll.lib"):
                print(f"  {p}", file=sys.stderr)
        return 1
    cands.sort(key=lambda p: (0 if "cargo-target" in p.parts else 1, len(p.parts)))
    implib = cands[0]
    shutil.copy2(implib, out)
    # A python -c stamp in meson is rewritten by cmd.exe on Windows, so the
    # C file starts with a stray slash and cl reports C2059.
    if len(argv) > 3:
        Path(argv[3]).write_text(f"typedef int {name}_order;\n")
    if len(argv) > 4:
        shutil.copy2(implib.with_suffix(""), argv[4])
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
