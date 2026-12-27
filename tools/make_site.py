"""Put the pages of the website together.

The website is built by MkDocs (``mkdocs.yml``) from ``build/site_src``, which
this script writes: the pages of ``website/`` as they are, and from ``docs/``
the tutorials with their recipes and pictures, the reference documents, the
pictures of the manual and the manual itself. Links in the copied documents to
files that are not part of the website are turned into links to the
repository.

    python tools/make_site.py
    python -m mkdocs build --strict
"""

from __future__ import annotations

import posixpath
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "build" / "site_src"
REPOSITORY = "https://github.com/kuroonai/PolySacc-Studio"
REFERENCE = (
    "CLI.md",
    "GUI.md",
    "BUILDER.md",
    "POLYMERS.md",
    "COMPOSER.md",
    "FIGURES.md",
    "FORCEFIELDS.md",
    "EXPORT.md",
)
LINK = re.compile(r"(\]\()([^)\s]+)(\))")


def pages() -> dict[str, str]:
    """Path in the repository -> path in the website, for every copied file."""
    found = {f"docs/{name}": f"reference/{name}" for name in REFERENCE}
    found["docs/COMPOSER.md"] = "composer.md"
    found["docs/tutorials/README.md"] = "tutorials/index.md"
    found["docs/manual/polysacc_manual.pdf"] = "manual/polysacc_manual.pdf"
    found["packaging/icon.png"] = "img/icon.png"
    tutorials = ROOT / "docs" / "tutorials"
    for path in sorted(tutorials.rglob("*")):
        relative = path.relative_to(tutorials).as_posix()
        if path.is_file() and relative != "README.md" and not relative.startswith("recipes/out/"):
            found[f"docs/tutorials/{relative}"] = f"tutorials/{relative}"
    for path in sorted((ROOT / "docs" / "manual" / "figures").glob("*.png")):
        found[f"docs/manual/figures/{path.name}"] = f"img/{path.name}"
    return found


def relink(text: str, source: str, target: str, found: dict[str, str]) -> str:
    """``text`` of the repository file ``source``, with its relative links
    as they have to be at ``target`` in the website."""

    def change(match: re.Match[str]) -> str:
        link, _, anchor = match.group(2).partition("#")
        if not link or re.match(r"[a-z]+:", link) or link.startswith("<"):
            return match.group(0)
        there = posixpath.normpath(posixpath.join(posixpath.dirname(source), link))
        if there in found:
            new = posixpath.relpath(found[there], posixpath.dirname(target) or ".")
        elif there == "docs/tutorials/recipes":
            new = f"{REPOSITORY}/tree/main/{there}"
        else:
            kind = "tree" if (ROOT / there).is_dir() else "blob"
            new = f"{REPOSITORY}/{kind}/main/{there}"
        return match.group(1) + new + ("#" + anchor if anchor else "") + match.group(3)

    return LINK.sub(change, text)


def main() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    shutil.copytree(
        ROOT / "website", OUT, ignore=shutil.ignore_patterns("requirements.txt", "overrides")
    )
    found = pages()
    for source, target in found.items():
        destination = OUT / target
        destination.parent.mkdir(parents=True, exist_ok=True)
        if source.endswith(".md"):
            text = (ROOT / source).read_text(encoding="utf-8")
            destination.write_text(
                relink(text, source, target, found), encoding="utf-8", newline="\n"
            )
        else:
            shutil.copyfile(ROOT / source, destination)
    print(f"{len(found)} files from docs/ and the pages of website/ written to {OUT}")


if __name__ == "__main__":
    main()
