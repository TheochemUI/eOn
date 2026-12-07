"""Verify every runtime Python module under eon/ is listed in eon/meson.build."""
from __future__ import annotations

import ast
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
EON_DIR = REPO_ROOT / "eon"
MESON_FILE = EON_DIR / "meson.build"

# Non-runtime files under eon/ that are intentionally excluded from installation.
_EXCLUDED_PREFIXES = ("tests/",)
_EXCLUDED_FILES = {"mcamc/test.py", "version.py"}


def _meson_install_sources() -> set[str]:
    text = MESON_FILE.read_text(encoding="utf-8")
    match = re.search(
        r"py\.install_sources\(\s*\[(?P<body>.*?)\]",
        text,
        flags=re.DOTALL,
    )
    assert match is not None, "Could not locate py.install_sources([...]) in eon/meson.build"
    body = match.group("body")
    # Strip meson comments before extracting string literals
    cleaned = "\n".join(line.split("#", 1)[0] for line in body.splitlines())
    return set(re.findall(r"['\"]([^'\"]+)['\"]", cleaned))


def _runtime_eon_python_files() -> set[str]:
    found: set[str] = set()
    for path in sorted(EON_DIR.rglob("*.py")):
        rel = path.relative_to(EON_DIR).as_posix()
        if any(rel.startswith(prefix) for prefix in _EXCLUDED_PREFIXES):
            continue
        if rel in _EXCLUDED_FILES:
            continue
        found.add(rel)
    return found


def test_all_runtime_eon_modules_listed_in_meson_build():
    installed = _meson_install_sources()
    runtime_files = _runtime_eon_python_files()
    missing = sorted(runtime_files - installed)
    assert not missing, (
        "Runtime Python files under eon/ missing from eon/meson.build py.install_sources: "
        + ", ".join(missing)
    )


def test_all_installed_sources_in_meson_build_exist():
    installed = _meson_install_sources()
    missing_on_disk = sorted(
        rel for rel in installed if rel != "version.py" and not (EON_DIR / rel).is_file()
    )
    assert not missing_on_disk, (
        "Files listed in eon/meson.build py.install_sources do not exist on disk: "
        + ", ".join(missing_on_disk)
    )


def test_all_internal_eon_imports_resolve_to_installed_sources():
    installed = _meson_install_sources() | {"version.py"}
    installed_modules: set[str] = set()
    for rel in installed:
        if not rel.endswith(".py"):
            continue
        if rel == "__init__.py":
            installed_modules.add("eon")
        elif rel.endswith("/__init__.py"):
            pkg = rel[: -len("/__init__.py")].replace("/", ".")
            installed_modules.add(f"eon.{pkg}")
        else:
            mod = rel[: -len(".py")].replace("/", ".")
            installed_modules.add(f"eon.{mod}")

    unresolved: list[str] = []
    for rel in sorted(_runtime_eon_python_files()):
        path = EON_DIR / rel
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        pkg_parts = ["eon"] + list(Path(rel).parent.parts)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    if alias.name == "eon" or alias.name.startswith("eon."):
                        if alias.name not in installed_modules:
                            unresolved.append(f"{rel}:{node.lineno} imports {alias.name}")
            elif isinstance(node, ast.ImportFrom):
                if node.level > 0:
                    base_parts = pkg_parts[: len(pkg_parts) - (node.level - 1)]
                    target = ".".join(base_parts + ([node.module] if node.module else []))
                elif node.module and (node.module == "eon" or node.module.startswith("eon.")):
                    target = node.module
                else:
                    continue
                if target not in installed_modules:
                    unresolved.append(f"{rel}:{node.lineno} imports from {target}")
                else:
                    # Also check `from eon import <submodule>` where <submodule>.py exists in eon/
                    for alias in node.names:
                        if alias.name == "*":
                            continue
                        candidate = f"{target}.{alias.name}"
                        candidate_rel = candidate[len("eon.") :].replace(".", "/")
                        if (
                            (EON_DIR / f"{candidate_rel}.py").is_file()
                            or (EON_DIR / candidate_rel / "__init__.py").is_file()
                        ) and candidate not in installed_modules:
                            unresolved.append(
                                f"{rel}:{node.lineno} imports submodule {candidate}"
                            )
    assert not unresolved, (
        "Internal eon imports missing from eon/meson.build py.install_sources:\n"
        + "\n".join(unresolved)
    )
