"""Every command printed in the documentation is one the command line takes.

The recipes of the tutorials are run by other tests; the commands printed in
the pages are not, and a wrong option in one of them stopped a release once.
Here each line that starts with ``polysacc`` is given to the argument parser:
this finds an option or a command that does not exist, not a wrong value.
"""

from __future__ import annotations

import re
import shlex
from pathlib import Path

import pytest

from polysacc.cli.main import _parser

ROOT = Path(__file__).resolve().parents[1]
PAGES = sorted(
    [
        ROOT / "README.md",
        ROOT / "packaging" / "README.md",
        ROOT / "docs" / "manual" / "polysacc_manual.tex",
        *(ROOT / "docs").glob("*.md"),
        *(ROOT / "docs" / "tutorials").glob("*.md"),
        *(ROOT / "website").glob("*.md"),
    ]
)
# a line with one of these is a pattern for the reader, not a command to type
PLACEHOLDERS = ("<", ">", "[", "]", "|", "...", "`", "\\", "{")


def commands(page: Path) -> list[str]:
    text = re.sub(r"\\\r?\n\s*", " ", page.read_text(encoding="utf-8"))
    found = []
    for line in text.splitlines():
        line = line.strip().lstrip("$> ").strip()
        if not line.startswith("polysacc "):
            continue
        line = re.split(r"\s+#(\s|$)", line)[0]
        if any(mark in line for mark in PLACEHOLDERS):
            continue
        found.append(line)
    return found


def test_the_pages_print_commands() -> None:
    assert sum(len(commands(page)) for page in PAGES) > 100


@pytest.mark.parametrize("page", PAGES, ids=lambda page: page.name)
def test_every_printed_command_is_one_the_program_takes(
    page: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rejected = []
    for line in commands(page):
        words = shlex.split(line)[1:]
        for place in range(len(words) - 1):
            # as in main(): a direction such as -z is a value of --along
            if words[place] == "--along" and words[place + 1].lstrip("-") in tuple("xyzabc"):
                words[place : place + 2] = [f"--along={words[place + 1]}", ""]
        try:
            _parser().parse_args([word for word in words if word != ""])
        except SystemExit as stop:
            if stop.code not in (0, None):
                rejected.append(f"{line}\n    {capsys.readouterr().err.strip().splitlines()[-1]}")
    assert not rejected, "\n".join(rejected)
