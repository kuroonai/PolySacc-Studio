"""XYZ reader and writer (extended XYZ ``Lattice`` in the comment line)."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from polysacc.core.system import Box, System
from polysacc.io._common import Rows, write_text

_LATTICE = re.compile(r'Lattice="([^"]+)"')


def format_xyz(system: System) -> str:
    comment = "PolySacc Studio"
    if system.box is not None:
        numbers = " ".join(f"{v:.6f}" for v in system.box.matrix.ravel())
        pbc = " ".join("T" if p else "F" for p in system.box.periodic)
        comment = f'Lattice="{numbers}" pbc="{pbc}" Properties=species:S:1:pos:R:3'
    lines = [str(system.n_atoms), comment]
    for element, (x, y, z) in zip(system.elements, system.xyz):
        lines.append(f"{element!s:<2} {x:14.6f} {y:14.6f} {z:14.6f}")
    return "\n".join(lines) + "\n"


def write_xyz(system: System, path: Path | str) -> None:
    write_text(path, format_xyz(system))


def read_xyz(path: Path | str) -> System:
    """Read one frame. Atoms go into a single residue named UNK."""
    with Path(path).open(encoding="utf-8") as handle:
        count = int(handle.readline())
        comment = handle.readline()
        rows = Rows()
        for index in range(count):
            fields = handle.readline().split()
            if len(fields) < 4:
                raise ValueError(f"{path}: atom line {index + 1} is incomplete")
            element = fields[0].capitalize()
            xyz = (float(fields[1]), float(fields[2]), float(fields[3]))
            rows.add("A", "A", "A", "UNK", 1, f"{element}{index + 1}", element, xyz)
    box: Box | None = None
    match = _LATTICE.search(comment)
    if match:
        matrix = np.array([float(v) for v in match.group(1).split()]).reshape(3, 3)
        flags = re.search(r'pbc="([TF ]+)"', comment)
        periodic = tuple(f == "T" for f in flags.group(1).split()) if flags else (True,) * 3
        box = Box(matrix, (periodic[0], periodic[1], periodic[2]))
    return rows.build(box, str(path))
