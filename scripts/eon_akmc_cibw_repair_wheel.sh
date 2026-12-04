#!/usr/bin/env bash
# cibuildwheel CIBW_REPAIR_WHEEL_COMMAND_LINUX entrypoint.
#
# Explicit quoted parameters avoid YAML/Nickel multiline breakage where a
# continued python argv after a newline becomes a new shell command.
#
# Usage (cibuildwheel placeholders):
#   bash {project}/scripts/eon_akmc_cibw_repair_wheel.sh "{wheel}" "{dest_dir}" "{project}"
set -euo pipefail

WHEEL="${1:?unrepaired wheel path}"
DEST_DIR="${2:?auditwheel dest_dir}"
PROJECT="${3:?project root}"

export LD_LIBRARY_PATH="/usr/local/lib64:/usr/local/lib:${LD_LIBRARY_PATH:-}"

CAPNP_LICENSE="${CAPNP_LICENSE_FILE:-}"
if [[ -z "${CAPNP_LICENSE}" || ! -f "${CAPNP_LICENSE}" ]]; then
  if [[ -f /tmp/capnp-LICENSE ]]; then
    CAPNP_LICENSE=/tmp/capnp-LICENSE
  elif [[ -f /tmp/capnp-src/LICENSE ]]; then
    CAPNP_LICENSE=/tmp/capnp-src/LICENSE
  else
    curl -fsSL https://raw.githubusercontent.com/capnproto/capnproto/v1.0.2/LICENSE \
      -o /tmp/capnp-LICENSE
    CAPNP_LICENSE=/tmp/capnp-LICENSE
  fi
fi
export CAPNP_LICENSE_FILE="${CAPNP_LICENSE}"

python3 -m pip install -q "packaging>=24"

auditwheel repair -w "${DEST_DIR}" "${WHEEL}"

RAW="$(ls "${DEST_DIR}"/eon_akmc-*-manylinux*.whl | head -1)"
test -n "${RAW}"
test -f "${RAW}"

RPATH_WHL="${DEST_DIR}/rpath.whl"
LICENSED_WHL="${DEST_DIR}/licensed.whl"

python3 "${PROJECT}/scripts/eon_akmc_repair_wheel_rpath.py" "${RAW}" -o "${RPATH_WHL}"

python3 "${PROJECT}/scripts/eon_akmc_embed_runtime_licenses.py" \
  "${RPATH_WHL}" \
  -o "${LICENSED_WHL}" \
  --project-root "${PROJECT}" \
  --capnp-license "${CAPNP_LICENSE}"

mv "${LICENSED_WHL}" "${RAW}"
rm -f "${RPATH_WHL}"

python3 "${PROJECT}/scripts/eon_akmc_validate_wheel_metadata.py" "${RAW}"
auditwheel show "${RAW}"
