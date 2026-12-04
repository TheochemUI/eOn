# Tag-triggered release: gate → tarball → GitHub Release → manylinux wheel → PyPI.
# Source of truth; regenerate: pixi r -e cigen gen-gha   OR   ./ci/gha/gen.sh
# See docs/source/devdocs/release.md and ci/gha/README.md.
# Mirrors rgpot staged release.yml; eOn uses scripts/release_assert.py (not potctl).
#
# Wheel repair/embed/validate scripts ship on the same commit as this workflow.
# Releases are tag-push only: a workflow_dispatch checkout of an older tag would
# not contain those scripts, so manual re-dispatch of published tags is omitted.
let S = import "./lib/steps.ncl" in
let P = S.pins in
let Pypi = import "./pypi.ncl" in

let job_gate = {
  "runs-on" = P.ubuntu,
  outputs = {
    is_prerelease = "${{ steps.prerelease.outputs.is_prerelease }}",
    version = "${{ steps.meta.outputs.version }}",
    tag = "${{ steps.meta.outputs.tag }}",
  },
  steps = [
    S.checkout_full,
    S.run_script
      "Tag / version meta"
      m%"
      TAG="${GITHUB_REF#refs/tags/}"
      VERSION="${TAG#v}"
      echo "tag=${TAG}" >> "$GITHUB_OUTPUT"
      echo "version=${VERSION}" >> "$GITHUB_OUTPUT"
      echo "Release gate for ${TAG} (${VERSION})"
    "%
    & { id = "meta" },
    S.run_script
      "Assert lockstep + CHANGELOG section"
      m%"
      VERSION="${{ steps.meta.outputs.version }}"
      python3 scripts/release_assert.py "$VERSION" --require-changelog
      NOTES="${RUNNER_TEMP}/release_notes.md"
      if [[ -f "docs/source/releases/v${VERSION}/release-notes.md" ]]; then
        cp "docs/source/releases/v${VERSION}/release-notes.md" "$NOTES"
      else
        python3 scripts/release_assert.py "$VERSION" --notes "$NOTES"
      fi
      echo "--- release notes (head) ---"
      head -40 "$NOTES" || true
    "%,
    {
      name = "Upload release notes",
      uses = P.upload_artifact,
      with = {
        name = "release-notes-${{ github.sha }}",
        path = "${{ runner.temp }}/release_notes.md",
        "retention-days" = 5,
      },
    },
    S.run_script
      "Detect pre-release (RC) tag"
      m%"
      VERSION="${{ steps.meta.outputs.version }}"
      if [[ "$VERSION" == *-* ]]; then
        echo "is_prerelease=true" >> "$GITHUB_OUTPUT"
        echo "Pre-release: will skip PyPI (stable index only)."
      else
        echo "is_prerelease=false" >> "$GITHUB_OUTPUT"
      fi
    "%
    & { id = "prerelease" },
  ],
}
in

let job_tarball = {
  needs = ["gate"],
  "runs-on" = P.ubuntu,
  steps = [
    S.checkout_full,
    S.run_script
      "Build source tarball (git archive, not GitHub auto-archive)"
      m%"
      TAG="${{ needs.gate.outputs.tag }}"
      VERSION="${{ needs.gate.outputs.version }}"
      OUT="eon-v${VERSION}.tar.xz"
      git archive --format=tar "$TAG" | xz -9 > "$OUT"
      ls -la "$OUT"
      sha256sum "$OUT" | tee tarball.sha256
    "%,
    {
      name = "Upload tarball artifact",
      uses = P.upload_artifact,
      with = {
        name = "eon-tarball-${{ needs.gate.outputs.version }}",
        path = m%"
eon-v${{ needs.gate.outputs.version }}.tar.xz
tarball.sha256
"%,
        "retention-days" = 30,
      },
    },
  ],
}
in

let job_gh_release = {
  needs = ["gate", "tarball"],
  "runs-on" = P.ubuntu,
  permissions = {
    contents = "write",
  },
  steps = [
    S.checkout_default,
    {
      name = "Download release notes",
      uses = P.download_artifact,
      with = {
        name = "release-notes-${{ github.sha }}",
        path = "${{ runner.temp }}/release-notes",
      },
    },
    {
      name = "Download tarball",
      uses = P.download_artifact,
      with = {
        name = "eon-tarball-${{ needs.gate.outputs.version }}",
        path = "${{ runner.temp }}/tarball",
      },
    },
    {
      name = "Create or update GitHub Release",
      env = {
        GH_TOKEN = "${{ github.token }}",
        TAG = "${{ needs.gate.outputs.tag }}",
        VERSION = "${{ needs.gate.outputs.version }}",
        IS_PRE = "${{ needs.gate.outputs.is_prerelease }}",
      },
      run = m%"
        set -euo pipefail
        ASSET="${RUNNER_TEMP}/tarball/eon-v${VERSION}.tar.xz"
        NOTES="${RUNNER_TEMP}/release-notes/release_notes.md"
        PRE_FLAG=()
        if [[ "$IS_PRE" == "true" ]]; then
          PRE_FLAG=(--prerelease)
        fi
        if gh release view "$TAG" --repo "${{ github.repository }}" >/dev/null 2>&1; then
          echo "Release $TAG exists; ensuring notes/asset..."
          gh release edit "$TAG" --repo "${{ github.repository }}" --notes-file "$NOTES" "${PRE_FLAG[@]}" || true
          gh release upload "$TAG" "$ASSET" --repo "${{ github.repository }}" --clobber
        else
          gh release create "$TAG" "$ASSET" \
            --repo "${{ github.repository }}" \
            --title "$TAG" \
            --notes-file "$NOTES" \
            "${PRE_FLAG[@]}"
        fi
      "%,
    },
  ],
}
in

# Portable cp312 manylinux_2_28 wheel + runtime redistribution notices.
# Scripts invoked here are on the tagged commit that triggered this workflow.
let job_manylinux_wheel = {
  needs = ["gate"],
  "runs-on" = P.ubuntu,
  steps = [
    S.checkout_full,
    S.setup_python_nocache,
    S.run_script
      "Install host helpers"
      m%"
      set -euo pipefail
      python3 -m pip install --upgrade pip build cibuildwheel==3.2.1 auditwheel \
        'packaging>=24' twine
      sudo apt-get update
      sudo apt-get install -y --no-install-recommends \
        patchelf libeigen3-dev gfortran ninja-build cmake pkg-config zlib1g-dev build-essential
      bash scripts/pyeonclient_manylinux_deps.sh
      echo "/usr/local/lib" | sudo tee /etc/ld.so.conf.d/usr-local.conf
      echo "/usr/local/lib64" | sudo tee -a /etc/ld.so.conf.d/usr-local.conf
      sudo ldconfig
      echo "LD_LIBRARY_PATH=/usr/local/lib64:/usr/local/lib:${LD_LIBRARY_PATH:-}" >> "$GITHUB_ENV"
      echo "PKG_CONFIG_PATH=/usr/local/lib64/pkgconfig:/usr/local/lib/pkgconfig:${PKG_CONFIG_PATH:-}" >> "$GITHUB_ENV"
      echo "CMAKE_PREFIX_PATH=/usr/local" >> "$GITHUB_ENV"
    "%,
    # Cap'n Proto LICENSE for embed (host + container); avoid committing stamps.
    S.run_script
      "Fetch Cap'n Proto LICENSE for wheel notices"
      m%"
      set -euo pipefail
      if [[ -f /tmp/capnp-src/LICENSE ]]; then
        cp -a /tmp/capnp-src/LICENSE "${RUNNER_TEMP}/capnp-LICENSE"
      else
        curl -fsSL \
          https://raw.githubusercontent.com/capnproto/capnproto/v1.0.2/LICENSE \
          -o "${RUNNER_TEMP}/capnp-LICENSE"
      fi
      echo "CAPNP_LICENSE_FILE=${RUNNER_TEMP}/capnp-LICENSE" >> "$GITHUB_ENV"
    "%,
    S.run_script
      "Build sdist (meson-python; with_rginstanton via pyproject)"
      m%"
      set -o pipefail
      python3 scripts/release_assert.py "${{ needs.gate.outputs.version }}" --require-changelog
      python3 -m build --sdist 2>&1 | tee "${RUNNER_TEMP}/wheel-sdist-build.log"
      ls -la dist/
      test -n "$(find dist -name '*.tar.gz' -print -quit)"
      sha256sum dist/*.tar.gz | tee "${RUNNER_TEMP}/sdist.sha256"
    "%,
    {
      name = "Build + repair manylinux wheel",
      env = {
        CIBW_BUILD = "cp312-manylinux_x86_64",
        CIBW_SKIP = "pp* *-musllinux*",
        CIBW_ARCHS = "native",
        CIBW_MANYLINUX_X86_64_IMAGE = "manylinux_2_28",
        CIBW_ENVIRONMENT_LINUX = "PATH=/root/.cargo/bin:$PATH CARGO_HOME=/root/.cargo LD_LIBRARY_PATH=/usr/local/lib64:/usr/local/lib:$LD_LIBRARY_PATH PKG_CONFIG_PATH=/usr/local/lib64/pkgconfig:/usr/local/lib/pkgconfig:$PKG_CONFIG_PATH CMAKE_PREFIX_PATH=/usr/share/eigen3:/usr/local CAPNP_LICENSE_FILE=/tmp/capnp-LICENSE",
        CIBW_BEFORE_ALL_LINUX = m%"
set -euo pipefail
yum install -y eigen3-devel gcc-gfortran cmake zlib-devel
yum install -y epel-release || true
yum install -y patchelf
/opt/python/cp312-cp312/bin/python -m pip install -q 'packaging>=24'
bash {project}/scripts/pyeonclient_manylinux_deps.sh
if [[ -f /tmp/capnp-src/LICENSE ]]; then
  cp -a /tmp/capnp-src/LICENSE /tmp/capnp-LICENSE
else
  curl -fsSL https://raw.githubusercontent.com/capnproto/capnproto/v1.0.2/LICENSE \
    -o /tmp/capnp-LICENSE
fi
"%,
        # Repeated setup-args= keys: cibuildwheel turns each into a separate
        # ``-Csetup-args=...``. A single setup-args= with spaces is mis-split into
        # ``-C-Dwith_rginstanton=...`` and meson-python rejects those options.
        CIBW_CONFIG_SETTINGS = "setup-args=-Dwith_tests=false setup-args=-Dwith_rginstanton=true setup-args=-Dwrap_mode=forcefallback setup-args=-Dlicense_subdir=share/licenses",
        # Ordinary shell script + quoted wheel/dest_dir. cibuildwheel 3.2 repair
        # substitutes {wheel}/{dest_dir} only; Linux containers mount the project
        # at /project (same as CIBW_BEFORE_ALL / test layout).
        CIBW_REPAIR_WHEEL_COMMAND_LINUX = "bash /project/scripts/eon_akmc_cibw_repair_wheel.sh \"{wheel}\" \"{dest_dir}\" /project",
        CIBW_TEST_REQUIRES = "readcon",
        CIBW_TEST_COMMAND = "bash {project}/scripts/eon_akmc_cibw_test.sh {project}",
      },
      run = m%"
        set -euo pipefail
        # Exact meson-python sdist bytes fed to cibuildwheel (no '.' project fallback).
        mapfile -t SDISTS < <(compgen -G 'dist/*.tar.gz')
        test "${#SDISTS[@]}" -eq 1
        python3 -m cibuildwheel --output-dir wheelhouse "${SDISTS[0]}"
        ls -la wheelhouse/
        python3 -m auditwheel show wheelhouse/*.whl
        python3 scripts/eon_akmc_validate_wheel_metadata.py wheelhouse/*.whl
        python3 -m twine check --strict wheelhouse/*.whl
        # Flat upload dir: the same sdist + wheel + SHA256SUMS (publish these bytes).
        STAGE="${RUNNER_TEMP}/manylinux-artifact"
        mkdir -p "${STAGE}"
        cp -a "${SDISTS[0]}" "${STAGE}/"
        cp -a wheelhouse/eon_akmc-*-manylinux*.whl "${STAGE}/"
        (
          cd "${STAGE}"
          sha256sum ./*.tar.gz eon_akmc-*-manylinux*.whl | tee SHA256SUMS
          sha256sum -c SHA256SUMS
        )
      "%,
    },
    {
      name = "Upload manylinux wheel",
      uses = P.upload_artifact,
      with = {
        name = "eon-akmc-manylinux-${{ needs.gate.outputs.version }}",
        path = "${{ runner.temp }}/manylinux-artifact",
        "if-no-files-found" = "error",
        "retention-days" = 30,
      },
    },
  ],
}
in

let job_pypi = {
  needs = ["gate", "tarball", "gh-release", "manylinux-wheel"],
  "if" = "needs.gate.outputs.is_prerelease != 'true'",
  "runs-on" = P.ubuntu,
  environment = {
    name = Pypi.gha_environment,
    url = Pypi.pypi_project_url,
  },
  permissions = {
    contents = "read",
    "id-token" = "write",
  },
  steps = [
    S.checkout_full,
    S.setup_python_nocache,
    S.run_script "Install install-time build deps" "python3 -m pip install --upgrade pip",
    S.run_script
      "Install sdist build deps"
      m%"
      set -euo pipefail
      sudo apt-get update
      sudo apt-get install -y --no-install-recommends libeigen3-dev gfortran ninja-build cmake pkg-config zlib1g-dev build-essential
      bash scripts/pyeonclient_manylinux_deps.sh
      echo "/usr/local/lib" | sudo tee /etc/ld.so.conf.d/usr-local.conf
      echo "/usr/local/lib64" | sudo tee -a /etc/ld.so.conf.d/usr-local.conf
      sudo ldconfig
      echo "LD_LIBRARY_PATH=/usr/local/lib64:/usr/local/lib:${LD_LIBRARY_PATH:-}" >> "$GITHUB_ENV"
      echo "PKG_CONFIG_PATH=/usr/local/lib64/pkgconfig:/usr/local/lib/pkgconfig:${PKG_CONFIG_PATH:-}" >> "$GITHUB_ENV"
      echo "CMAKE_PREFIX_PATH=/usr/local" >> "$GITHUB_ENV"
      pkg-config --modversion quill
    "%,
    # Package-gate assertion only — do not rebuild the sdist; publish the bytes
    # transferred from manylinux-wheel (same archive cibuildwheel consumed).
    S.run_script
      "Assert lockstep + CHANGELOG (package gate)"
      m%"
      python3 scripts/release_assert.py "${{ needs.gate.outputs.version }}" --require-changelog
    "%,
    {
      name = "Download manylinux artifact (sdist + wheel)",
      uses = P.download_artifact,
      with = {
        name = "eon-akmc-manylinux-${{ needs.gate.outputs.version }}",
        path = "${{ runner.temp }}/manylinux-wheel",
      },
    },
    S.run_script
      "Verify artifact checksums and stage sdist+wheel for publish"
      m%"
      set -euo pipefail
      ART="${RUNNER_TEMP}/manylinux-wheel"
      ls -la "${ART}"
      test -f "${ART}/SHA256SUMS"
      (
        cd "${ART}"
        sha256sum -c SHA256SUMS
      )
      mapfile -t SDISTS < <(find "${ART}" -maxdepth 1 -type f -name '*.tar.gz' | sort)
      mapfile -t WHEELS < <(find "${ART}" -maxdepth 1 -type f -name 'eon_akmc-*-manylinux*.whl' | sort)
      test "${#SDISTS[@]}" -eq 1
      test "${#WHEELS[@]}" -ge 1
      mkdir -p dist
      cp -a "${SDISTS[0]}" "${WHEELS[@]}" dist/
      ls -la dist/
      python3 - <<'PY'
      from pathlib import Path
      sdists = list(Path("dist").glob("*.tar.gz"))
      wheels = list(Path("dist").glob("eon_akmc-*-manylinux*.whl"))
      assert len(sdists) == 1, sdists
      assert wheels, "missing manylinux wheel"
      for wheel in wheels:
          assert "manylinux_2_28_x86_64" in wheel.name, wheel.name
      print("staged", sdists[0].name, *(w.name for w in wheels))
      PY
    "%,
    S.run_script
      "Run the installed LI-NEB example from the transferred sdist"
      m%"
      set -eu
      venv="$RUNNER_TEMP/eon-release-install"
      python3 -m venv "$venv"
      mapfile -t SDISTS < <(compgen -G 'dist/*.tar.gz')
      test "${#SDISTS[@]}" -eq 1
      "$venv/bin/python" -m pip install "${SDISTS[0]}" readcon
      "$venv/bin/python" - "${SDISTS[0]}" <<'LICENSES'
      import sys
      import tarfile
      from pathlib import Path

      installed = Path(sys.prefix, "share/licenses/eon/rginstanton")
      with tarfile.open(sys.argv[1]) as archive:
          files = [f for f in archive if f.isfile() and "/subprojects/rginstanton-" in f.name]
          notices = [f for f in files if "/LICENSES/" in f.name or f.name.endswith("/LICENSE")]
          assert notices
          for entry in notices:
              assert (installed / Path(entry.name).name).read_bytes() == archive.extractfile(entry).read()
      LICENSES
      case_dir=$(mktemp -d)
      cp examples/lineb-morse/seed.con "$case_dir/"
      sed 's/^beads = 0$/beads = 8/' examples/lineb-morse/config.ini > "$case_dir/config.ini"
      cd "$case_dir"
      env -u LD_LIBRARY_PATH "$venv/bin/eonclient"
      "$venv/bin/python" - <<'PYTHON'
      import math
      import readcon

      result = readcon.read_con("lineb.con")[0].metadata
      counts = result["evaluation_counts"]["surface_calls"]
      assert math.isfinite(result["lineb"]["log_rate_over_reactant"])
      assert counts["rate"] > 0
      assert counts["total"] == sum(v for phase, v in counts.items() if phase != "total")
      assert len(readcon.read_con("lineb-orbit.con")) == 8
      PYTHON
    "%,
    # Registered eon-akmc publisher: repository secret PYPI_API_TOKEN (and OIDC
    # id-token remains available for Trusted Publishing when configured).
    # Publishes the transferred sdist+wheel bytes (same as cibuildwheel input/output).
    S.pypi_publish_step "${{ secrets.PYPI_API_TOKEN }}",
  ],
}
in

let job_pypi_skip_rc = {
  needs = ["gate", "tarball", "gh-release", "manylinux-wheel"],
  "if" = "needs.gate.outputs.is_prerelease == 'true'",
  "runs-on" = P.ubuntu,
  steps = [
    S.run_script
      "Skip PyPI for RC"
      m%"
      echo "Skipped PyPI for pre-release ${{ needs.gate.outputs.tag }}."
      echo "GitHub Release created as prerelease with tarball asset."
      echo "manylinux wheel artifact retained for testing."
    "%,
  ],
}
in

{
  name = "Release",
  on = { push = { tags = ["v*"] } },
  permissions = {
    contents = "read",
  },
  concurrency = {
    group = "release-${{ github.ref }}",
    "cancel-in-progress" = false,
  },
  jobs = {
    gate = job_gate,
    tarball = job_tarball,
    "gh-release" = job_gh_release,
    "manylinux-wheel" = job_manylinux_wheel,
    pypi = job_pypi,
    "pypi-skip-rc" = job_pypi_skip_rc,
  },
}
