"""Tests that guard the architecture rules in docs/ARCHITECTURE.md."""

from __future__ import annotations

import ast
import re
from pathlib import Path

import polysacc

PACKAGE = Path(polysacc.__file__).parent
SOURCES = sorted(PACKAGE.rglob("*.py"))

# Which subpackages each subpackage may import from.
ALLOWED = {
    "core": set(),
    "defs": {"core"},
    "build": {"core", "defs"},
    "chem": {"core", "defs"},
    "ff": {"core", "defs"},
    "export": {"core", "defs"},
    "io": {"core"},
    "validate": {"core", "defs"},
    "recipe": {"core", "defs", "build", "chem", "ff", "export", "io", "validate"},
    # the command line parses arguments and calls the recipe package, nothing else
    "cli": {"recipe", "gui", "draw"},
    # the graphical interface holds widgets and calls the recipe package
    "gui": {"recipe", "draw"},
    # the drawing of figures: pages, the 3D painter and the image files
    "draw": {"core", "recipe"},
}


def imported_subpackages(path: Path) -> set[str]:
    found = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        names = []
        if isinstance(node, ast.ImportFrom) and node.module:
            names = [node.module]
        elif isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        for name in names:
            parts = name.split(".")
            if parts[0] == "polysacc" and len(parts) > 1:
                found.add(parts[1])
    return found


def test_layering():
    for path in SOURCES:
        relative = path.relative_to(PACKAGE)
        if len(relative.parts) < 2:
            continue
        package = relative.parts[0]
        allowed = ALLOWED[package] | {package}
        extra = imported_subpackages(path) - allowed
        assert not extra, f"{relative} must not import from {sorted(extra)}"


def test_no_polysaccharide_specific_names_in_code():
    """Residues, linkages and crystals live in data files, never in code."""
    forbidden = re.compile(
        r"cellulose|glucose|glucan|bDGlcp|\bb14\b|\bBGC\b|\bBGLC\b|chitin|xylan", re.IGNORECASE
    )
    for path in SOURCES:
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
            assert not forbidden.search(line), (
                f"{path.relative_to(PACKAGE)}:{number}: {line.strip()}"
            )
