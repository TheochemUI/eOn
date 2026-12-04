#!/usr/bin/env bash
# Clean installed-client checks for eon-akmc manylinux wheels.
# Mirrors release.yml sdist LI-NEB / license checks and asserts dist-info
# runtime redistribution notices plus eonclient --features.
set -euo pipefail
PROJECT="${1:?project root}"

eonclient --features

python - <<'PY'
import importlib.metadata as m
from pathlib import Path

version = m.version("eon-akmc")
print("eon-akmc", version)
dist = m.distribution("eon-akmc")
base = Path(dist.locate_file(f"eon_akmc-{version}.dist-info/METADATA")).parent
licenses = base / "licenses"
required = [
    licenses / "eOn" / "COPYING",
    licenses / "eOn" / "LICENSE",
    licenses / "capnproto-1.0.2" / "LICENSE",
    licenses / "gcc-runtime" / "COPYING.RUNTIME",
    licenses / "gcc-runtime" / "COPYING3",
]
missing = [str(p) for p in required if not p.is_file()]
assert not missing, missing
print("dist-info runtime licenses OK")
PY

# rginstanton data-scheme notices (unchanged sdist expectation)
python - "${PROJECT}" <<'PY'
import sys
import tarfile
from pathlib import Path

project = Path(sys.argv[1])
# Prefer an sdist in dist/ when present; otherwise only check installed share tree.
installed = Path(sys.prefix, "share/licenses/eon/rginstanton")
assert installed.is_dir(), installed
print("rginstanton share", sorted(p.name for p in installed.iterdir()))
sdists = sorted((project / "dist").glob("*.tar.gz")) if (project / "dist").is_dir() else []
if sdists:
    with tarfile.open(sdists[0]) as archive:
        files = [f for f in archive if f.isfile() and "/subprojects/rginstanton-" in f.name]
        notices = [f for f in files if "/LICENSES/" in f.name or f.name.endswith("/LICENSE")]
        assert notices
        for entry in notices:
            assert (installed / Path(entry.name).name).read_bytes() == archive.extractfile(entry).read()
    print("rginstanton license parity vs sdist OK")
PY

case_dir=$(mktemp -d)
cp "${PROJECT}/examples/lineb-morse/seed.con" "${case_dir}/"
sed 's/^beads = 0$/beads = 8/' "${PROJECT}/examples/lineb-morse/config.ini" > "${case_dir}/config.ini"
cd "${case_dir}"
env -u LD_LIBRARY_PATH eonclient
python - <<'PY'
import math
import readcon

result = readcon.read_con("lineb.con")[0].metadata
counts = result["evaluation_counts"]["surface_calls"]
assert math.isfinite(result["lineb"]["log_rate_over_reactant"])
assert counts["rate"] > 0
assert counts["total"] == sum(v for phase, v in counts.items() if phase != "total")
assert len(readcon.read_con("lineb-orbit.con")) == 8
print("PASS eight-bead Morse")
PY
