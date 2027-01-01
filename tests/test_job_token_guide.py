"""The guide's job spellings, basin-hopping factor, and communicator path."""

import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HEADER = ROOT / "include" / "eon" / "BaseStructures.h"
INDEX = ROOT / "docs" / "source" / "user_guide" / "index.md"
BASIN_MD = ROOT / "docs" / "source" / "user_guide" / "basin_hopping.md"
COMM = ROOT / "docs" / "source" / "user_guide" / "communicator.md"
PYPROJECT = ROOT / "pyproject.toml"


def job_type_spellings(header: str) -> set[str]:
    """Ini spellings magic_enum accepts for JobType, case folded."""
    start = header.index("enum class JobType")
    body = header[start : header.index("};", start)]
    names = re.findall(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*(?:=|,)", body, re.M)
    return {name.lower() for name in names if name != "Unknown"}


def test_guide_job_tokens_match_the_client_enum():
    names = job_type_spellings(HEADER.read_text(encoding="utf-8"))
    guide = INDEX.read_text(encoding="utf-8")
    assert "safe_hyperdynamics" in names
    assert "hyperdynamics" not in names
    assert "finite_difference" in names
    assert "finite_differences" not in names
    assert "dynamics" in names
    assert "molecular_dynamics" not in names
    assert "safe_hyperdynamics" in guide
    assert "finite_differences" in guide
    assert "finite_difference.md" in guide
    assert "molecular_dynamics" in guide
    assert "(use `dynamics`)" in guide
    assert "hyperdynamics" in guide


def test_guide_acceptance_factor_is_the_metropolis_probability():
    """Evaluate the factor that the guide prints.

    The client's own function is held to the same rule in
    client/unit_tests/JobIntegrationTest.cpp.
    """
    section = BASIN_MD.read_text(encoding="utf-8").split("\n## Acceptance\n", 1)[1]
    section = " ".join(section.split("\n## ", 1)[0].split())
    factor = re.search(r"accepted with probability `([^`]+)`", section)
    assert factor is not None

    def probability(de, temperature):
        names = {"exp": math.exp, "kB": 8.617333e-5}
        names |= {"de": de, "temperature": temperature}
        return eval(factor[1], {"__builtins__": {}}, names)

    # 0.1 eV is 3.8682 kB T at 300 K.
    assert math.isclose(probability(0.1, 300.0), 0.020896, rel_tol=1e-3)
    assert math.isclose(
        probability(0.2, 300.0), probability(0.1, 300.0) ** 2, rel_tol=1e-12
    )
    assert math.isclose(
        probability(0.2, 600.0), probability(0.1, 300.0), rel_tol=1e-12
    )
    assert "not positive rejects the uphill hop" in section
    assert "`quenching_steps` reject an uphill hop" in section


def test_communicator_script_path_is_the_sge_directory():
    page = COMM.read_text(encoding="utf-8")
    assert 'script_path = "/home/user/eon/tools/clusters/sge"' in page
    assert "sge6.2" not in page
    assert (ROOT / "tools" / "clusters" / "sge").is_dir()
    assert 'eon-server = "eon.server:main"' in PYPROJECT.read_text(encoding="utf-8")
    assert "eon-server" in page
