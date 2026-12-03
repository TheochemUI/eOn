# Tag-triggered release: gate → tarball → GitHub Release → PyPI (stable only).
# Source of truth; regenerate: pixi r -e cigen gen-gha   OR   ./ci/gha/gen.sh
# See docs/source/devdocs/release.md and ci/gha/README.md.
# Mirrors rgpot staged release.yml; eOn uses scripts/release_assert.py (not potctl).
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
    S.run_script "Tag / version meta" m%"
      TAG="${GITHUB_REF#refs/tags/}"
      VERSION="${TAG#v}"
      echo "tag=${TAG}" >> "$GITHUB_OUTPUT"
      echo "version=${VERSION}" >> "$GITHUB_OUTPUT"
      echo "Release gate for ${TAG} (${VERSION})"
    "%
    & { id = "meta" },
    S.run_script "Assert lockstep + CHANGELOG section" m%"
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
    S.run_script "Detect pre-release (RC) tag" m%"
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
    S.run_script "Build source tarball (git archive, not GitHub auto-archive)" m%"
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

let job_pypi = {
  needs = ["gate", "tarball", "gh-release"],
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
    S.run_script "Install build frontend" "python3 -m pip install --upgrade pip build",
    S.run_script "Install sdist build deps" m%"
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
    # pyproject.toml setup args enable -Dwith_rginstanton=true. meson setup
    # builds subprojects/rginstanton.wrap (the pinned cdylib) while packing
    # the sdist. This job still publishes only that sdist.
    S.run_script "Build sdist (meson-python)" m%"
      set -o pipefail
      python3 scripts/release_assert.py "${{ needs.gate.outputs.version }}" --require-changelog
      python3 -m build --sdist 2>&1 | tee "${RUNNER_TEMP}/pypi-build.log"
      ls -la dist/
      test -n "$(find dist -name '*.tar.gz' -print -quit)"
    "%,
    S.run_script "Run the installed LI-NEB example from the sdist" m%"
      set -eu
      venv="$RUNNER_TEMP/eon-release-install"
      python3 -m venv "$venv"
      "$venv/bin/python" -m pip install dist/*.tar.gz readcon
      sdist=(dist/*.tar.gz)
      "$venv/bin/python" - "${sdist[0]}" <<'LICENSES'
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
    S.pypi_publish_step "${{ secrets.PYPI_API_TOKEN }}",
  ],
}
in

let job_pypi_skip_rc = {
  needs = ["gate", "tarball", "gh-release"],
  "if" = "needs.gate.outputs.is_prerelease == 'true'",
  "runs-on" = P.ubuntu,
  steps = [
    S.run_script "Skip PyPI for RC" m%"
      echo "Skipped PyPI for pre-release ${{ needs.gate.outputs.tag }}."
      echo "GitHub Release created as prerelease with tarball asset."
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
    pypi = job_pypi,
    "pypi-skip-rc" = job_pypi_skip_rc,
  },
}
