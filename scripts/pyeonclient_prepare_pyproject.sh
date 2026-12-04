#!/usr/bin/env bash
# Swap root pyproject.toml for the pyeonclient distribution identity.
# Usage: scripts/pyeonclient_prepare_pyproject.sh [base|metatomic|restore]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
if [[ "${1:-}" == "restore" ]]; then
  if [[ -f pyproject-pyeonclient.toml.bak-version ]]; then
    mv -f pyproject-pyeonclient.toml.bak-version pyproject-pyeonclient.toml
  fi
  if [[ -f pyproject.eon-akmc.toml.bak ]]; then
    mv -f pyproject.eon-akmc.toml.bak pyproject.toml
    echo "restored eon-akmc pyproject.toml"
  fi
  exit 0
fi
if [[ ! -f pyproject-pyeonclient.toml ]]; then
  echo "missing pyproject-pyeonclient.toml" >&2
  exit 1
fi
if [[ ! -f pyproject.eon-akmc.toml.bak ]]; then
  cp -a pyproject.toml pyproject.eon-akmc.toml.bak
fi
case "${1:-base}" in
  metatomic)
    if [[ ! -f pyproject-pyeonclient.toml.bak-version ]]; then
      cp -a pyproject-pyeonclient.toml pyproject-pyeonclient.toml.bak-version
    fi
    python3 - <<'PYVERSION'
from pathlib import Path
import re
import tomllib

source = Path("pyproject-pyeonclient.toml.bak-version").read_text()
version = tomllib.loads(source)["project"]["version"]
pattern = rf'^version = "{re.escape(version)}"$'
updated, count = re.subn(pattern, f'version = "{version}+metatomic"', source, flags=re.M)
if count != 1 or "+" in version:
    raise SystemExit(f"expected one unqualified project version, found {version!r}")
Path("pyproject-pyeonclient.toml").write_text(updated)
PYVERSION
    ;;
  base)
    if [[ -f pyproject-pyeonclient.toml.bak-version ]]; then
      mv -f pyproject-pyeonclient.toml.bak-version pyproject-pyeonclient.toml
    fi
    ;;
  *) echo "unknown pyeonclient variant: $1" >&2; exit 2 ;;
esac
cp -a pyproject-pyeonclient.toml pyproject.toml
echo "active pyproject: pyeonclient ($(python3 -c 'import tomllib; print(tomllib.load(open("pyproject.toml","rb"))["project"]["name"], tomllib.load(open("pyproject.toml","rb"))["project"]["version"])'))"
