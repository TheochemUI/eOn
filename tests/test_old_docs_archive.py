"""Legacy TeX manuals under docs/old_docs/ carry archival redirect banners."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OLD_DOCS = ROOT / "docs" / "old_docs"
INSTALL_DOC = ROOT / "docs" / "source" / "install" / "index.md"


def test_old_docs_readme_and_tex_redirect_to_current_install_docs():
    assert INSTALL_DOC.is_file()

    readme = (OLD_DOCS / "README.md").read_text(encoding="utf-8")
    assert "Archived" in readme
    assert "https://eondocs.org/install/" in readme
    assert "docs/source/install/index.md" in readme

    for filename in ("eon.tex", "eonInstall.tex"):
        tex = (OLD_DOCS / filename).read_text(encoding="utf-8")
        assert "Archived documentation" in tex
        assert "https://eondocs.org/install/" in tex
        assert "docs/source/install/index.md" in tex
