"""Install page and CPMD tutorial cover flags, engine package, and full runs."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INSTALL = ROOT / "docs" / "source" / "install" / "index.md"
RGPOT = ROOT / "docs" / "source" / "user_guide" / "rgpot_pot.md"
WORKFLOW = ROOT / ".github" / "workflows" / "ci_opencpmd_point.yml"
H2_GEOM = ROOT / "examples" / "opencpmd-h2" / "h2.con"


def test_install_page_names_mpi_flags_engine_package_and_cpmd_link():
    install = INSTALL.read_text(encoding="utf-8")
    rgpot = RGPOT.read_text(encoding="utf-8")

    assert "-Dwith_rgpot_mpi=enabled" in install
    assert "-Drgpot:with_mpi=enabled" in install
    assert "OmniPotentRPC/cpmdc" in install
    assert "OpenCPMD/CPMD" in install
    assert "-Dwith_cpmd=true" in install
    assert "libcpmdc.so" in install
    assert "CPMDC_LIBRARY" in install
    assert "CPMDC_PSEUDO_DIR" in install
    assert "<rgpot-cpmd>" in install
    assert "(rgpot-cpmd)=" in rgpot


def test_cpmd_tutorial_has_three_jobs_rank_derivation_params_and_recorded_energy():
    rgpot = RGPOT.read_text(encoding="utf-8")
    cpmd = rgpot.split("(rgpot-cpmd)=\n## CPMD", 1)[1]

    for expected in (
        "capnp encode schema/Potentials.capnp CPMDParams",
        "cluster.params.bin",
        "job = point",
        "job = minimization",
        "job = nudged_elastic_band",
        "images = 7",
        "ranks_per_image = 4",
        "Seven groups of 4 ranks need 28 ranks.",
        "mpirun -np 28 eonclient",
        "examples/opencpmd-h2/h2.con",
        "-31.795980465",
        "0.748890",
    ):
        assert expected in cpmd

    assert H2_GEOM.is_file()
    workflow = WORKFLOW.read_text(encoding="utf-8")
    assert 'ENERGY_EV: "-31.795980465"' in workflow
    assert 'BOND_REF_ANG: "0.748890"' in workflow
