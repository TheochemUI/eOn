"""The GP dimer checkout stays untracked, and eOn does not carry its wrap."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def _git(*args):
    return subprocess.run(
        ["git", "-C", str(ROOT), *args], capture_output=True, text=True
    )


def test_gpr_optim_wrap_is_not_in_the_tree():
    assert not (ROOT / "subprojects" / "gpr_optim.wrap").exists()
    tracked = _git(
        "ls-files",
        "--",
        "subprojects/gpr_optim.wrap",
        "subprojects/rgmin.wrap",
        "subprojects/anneal.wrap",
        "subprojects/core-math.wrap",
        "subprojects/rgdesc.wrap",
        "subprojects/rgsaddle.wrap",
        "subprojects/gpr_optim",
    )
    assert tracked.returncode == 0
    assert tracked.stdout.strip() == ""
    for path in (
        "subprojects/gpr_optim.wrap",
        "subprojects/rgmin.wrap",
        "subprojects/anneal.wrap",
        "subprojects/core-math.wrap",
        "subprojects/rgdesc.wrap",
        "subprojects/rgsaddle.wrap",
        "subprojects/gpr_optim/meson.build",
    ):
        ignored = _git("check-ignore", "-q", path)
        assert ignored.returncode == 0, path
    workflow = (ROOT / ".github" / "workflows" / "ci_build_gprd.yml").read_text()
    assert "gpr_optim.wrap" not in workflow.replace(
        "test ! -e subprojects/gpr_optim.wrap", ""
    )


def test_install_page_names_the_revision_the_workflow_builds():
    workflow = (ROOT / ".github" / "workflows" / "ci_build_gprd.yml").read_text()
    pin = re.search(r"^  GPR_OPTIM_REV: ([0-9a-f]{40})$", workflow, re.M)
    assert pin is not None
    install = (ROOT / "docs" / "source" / "install" / "index.md").read_text()
    assert f"git -C subprojects/gpr_optim checkout {pin.group(1)}" in install


def test_gp_dimer_workflow_does_not_use_a_private_key():
    workflow = (ROOT / ".github" / "workflows" / "ci_build_gprd.yml").read_text()
    assert "SUBMODULE_PRIVATE" not in workflow
    assert "ssh-private-key" not in workflow
    assert "AtomicGPDimer" in workflow


def test_a_skipped_gp_dimer_step_fails_the_workflow():
    workflow = yaml.safe_load(
        (ROOT / ".github" / "workflows" / "ci_build_gprd.yml").read_text()
    )
    steps = workflow["jobs"]["gprd-integration"]["steps"]
    last = steps[-1]
    assert last["if"] == "${{ !cancelled() }}"
    outcomes = {
        "BUILD": "${{ steps.build.outcome }}",
        "DIMER": "${{ steps.dimer.outcome }}",
    }
    assert last["env"] == outcomes
    assert {step["id"] for step in steps if "id" in step} == {"build", "dimer"}
    for build, dimer, code in (
        ("success", "success", 0),
        ("skipped", "skipped", 1),
        ("success", "skipped", 1),
        ("success", "failure", 1),
    ):
        env = {"PATH": os.environ["PATH"], "BUILD": build, "DIMER": dimer}
        ran = subprocess.run(["bash", "-e", "-c", last["run"]], env=env)
        assert ran.returncode == code, (build, dimer)


@pytest.mark.parametrize(
    ("cases", "code"),
    [
        ('<testcase name="a"/>', 0),
        ('<testcase name="a"/><testcase name="b"><skipped message="m"/></testcase>', 1),
        ("", 1),
    ],
)
def test_a_skipped_gp_dimer_test_fails_the_workflow(tmp_path, cases, code):
    report = tmp_path / "report.xml"
    report.write_text(f"<testsuites><testsuite>{cases}</testsuite></testsuites>")
    script = ROOT / "scripts" / "check_no_skipped_tests.py"
    assert subprocess.run([sys.executable, str(script), str(report)]).returncode == code
