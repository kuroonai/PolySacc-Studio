"""Lines of our source that also occur in a reference code, by project."""

import re
from collections import defaultdict
from pathlib import Path

ours_root = [Path("src"), Path("tools")]
ref_root = Path("reference/code")
EXT = {
    ".py",
    ".m",
    ".sh",
    ".c",
    ".h",
    ".tcl",
    ".f",
    ".F90",
    ".f90",
    ".ipynb",
    ".pl",
    ".awk",
    ".cpp",
    ".json",
    ".yaml",
    ".yml",
    ".txt",
    ".inp",
    ".str",
    ".rtf",
    ".prm",
}


def norm(line):
    return re.sub(r"\s+", " ", line.strip())


def trivial(line):
    return (
        len(line) < 30
        or line.startswith(
            (
                "import ",
                "from ",
                "#",
                '"""',
                "'''",
                "return ",
                "raise ",
                "except ",
                "@",
                "def __",
                "if __name__",
            )
        )
        or line in {"from __future__ import annotations"}
    )


ref = defaultdict(set)
nfiles = defaultdict(int)
for f in ref_root.rglob("*"):
    if f.is_file() and f.suffix in EXT and f.stat().st_size < 5_000_000:
        project = f.relative_to(ref_root).parts[0]
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        nfiles[project] += 1
        for line in text.splitlines():
            line = norm(line)
            if not trivial(line):
                ref[line].add(project)
print("reference files read:", dict(nfiles))
hits = defaultdict(list)
total = 0
for root in ours_root:
    for f in root.rglob("*"):
        if f.is_file() and f.suffix in {".py", ".yaml", ".yml"}:
            for n, line in enumerate(
                f.read_text(encoding="utf-8", errors="replace").splitlines(), 1
            ):
                line = norm(line)
                if trivial(line):
                    continue
                total += 1
                for project in ref.get(line, ()):
                    hits[project].append((str(f), n, line))
print("our non-trivial lines:", total)
for project, rows in hits.items():
    print(f"\n== {project}: {len(rows)} identical lines")
    seen = set()
    for f, n, line in rows:
        if line not in seen:
            seen.add(line)
            print(f"  {f}:{n}: {line[:110]}")
        if len(seen) > 25:
            print("  ...")
            break
