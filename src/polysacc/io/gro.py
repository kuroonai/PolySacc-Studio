"""GROMACS GRO reader and writer. GRO uses nanometres; a System uses angstrom."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from polysacc.core.system import Box, System
from polysacc.io._common import Rows, guess_element, write_text


def format_gro(system: System) -> str:
    lines = ["PolySacc Studio", f"{system.n_atoms:5d}"]
    nm = system.xyz / 10.0
    for i in range(system.n_atoms):
        res = int(system.resindex[i])
        x, y, z = nm[i]
        lines.append(
            f"{(res + 1) % 100000:5d}{system.res_names[res]!s:<5.5}{system.names[i]!s:>5.5}"
            f"{(i + 1) % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    if system.box is None:
        lines.append(f"{0.0:10.5f}{0.0:10.5f}{0.0:10.5f}")
    else:
        m = system.box.matrix / 10.0
        order = [m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 0], m[1, 2], m[2, 0], m[2, 1]]
        lines.append("".join(f"{v:10.5f}" for v in order))
    return "\n".join(lines) + "\n"


def write_gro(system: System, path: Path | str) -> None:
    write_text(path, format_gro(system))


def read_gro(path: Path | str) -> System:
    """Read one frame. GRO has no chains or elements; elements are guessed."""
    with Path(path).open(encoding="utf-8") as handle:
        handle.readline()
        count = int(handle.readline())
        raw = [handle.readline() for _ in range(count)]
        box_line = handle.readline().split()
    parsed = [
        (
            int(line[0:5]),
            line[5:10].strip(),
            line[10:15].strip(),
            (float(line[20:28]) * 10.0, float(line[28:36]) * 10.0, float(line[36:44]) * 10.0),
        )
        for line in raw
    ]
    sizes: dict[tuple[int, int], int] = {}
    block, previous = 0, None
    keys = []
    for resnr, resname, _, _ in parsed:
        if (resnr, resname) != previous:
            block += 1
            previous = (resnr, resname)
        keys.append((block, resnr))
        sizes[(block, resnr)] = sizes.get((block, resnr), 0) + 1
    rows = Rows()
    for key, (resnr, resname, name, xyz) in zip(keys, parsed):
        element = guess_element(name, single_atom_residue=sizes[key] == 1)
        rows.add("A", key, "A", resname, resnr, name, element, xyz)
    box: Box | None = None
    values = [float(v) for v in box_line]
    if len(values) >= 3 and any(values[:3]):
        values += [0.0] * (9 - len(values))
        matrix = (
            np.array(
                [
                    [values[0], values[3], values[4]],
                    [values[5], values[1], values[6]],
                    [values[7], values[8], values[2]],
                ]
            )
            * 10.0
        )
        box = Box(matrix)
    return rows.build(box, str(path))
