"""Place the solvent with the program Packmol, as an option.

Packmol (Martinez, Andrade, Birgin and Martinez, J. Comput. Chem. 2009, 30,
2157-2164, doi:10.1002/jcc.21224; MIT license) packs molecules into regions
of space so that no two atoms of different molecules are closer than a
tolerance. Here it is given the structure as a fixed molecule, the periodic
box, and the number of solvent molecules that the requested density needs;
it returns where the molecules go. The input file that is written can be
read, changed and run again by hand.

Packmol is not needed: without it the built-in lattice is used. It is a
separate program that the user installs; nothing of it is part of this
package.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from polysacc.build import Packing
from polysacc.recipe.model import RecipeError
from polysacc.recipe.settings import TOOLS, Settings, find_tool, load_settings

# Smallest distance, in angstrom, between atoms of different molecules: the
# value the Packmol documentation gives as usual for systems at room
# temperature and pressure ("tolerance 2.0"). It shapes the starting
# configuration only and is not a force-field parameter.
TOLERANCE = 2.0
INPUT, STRUCTURE, SOLVENT, PACKED, LOG = (
    "packmol.inp",
    "structure.xyz",
    "solvent.xyz",
    "packed.xyz",
    "packmol.log",
)
TAIL_LINES = 15


def _xyz(elements: tuple[str, ...] | list[str], xyz: NDArray[np.float64], title: str) -> str:
    lines = [str(len(elements)), title]
    lines += [f"{e:<2s} {x:14.6f} {y:14.6f} {z:14.6f}" for e, (x, y, z) in zip(elements, xyz)]
    return "\n".join(lines) + "\n"


def box_lengths(request: Packing) -> tuple[float, float, float]:
    """The lengths of the box, which must have right angles for Packmol here."""
    assert request.system.box is not None
    matrix = np.asarray(request.system.box.matrix, dtype=float)
    if np.any(np.abs(matrix - np.diag(np.diag(matrix))) > 1e-6):
        raise RecipeError(
            "solvate: Packmol is used here for boxes with right angles only, and this box "
            "is oblique; use the built-in lattice (packer: lattice)"
        )
    return float(matrix[0, 0]), float(matrix[1, 1]), float(matrix[2, 2])


def format_input(request: Packing) -> str:
    """The Packmol input for a request: the structure fixed where it is, the
    solvent in the periodic box or in the ranges of z it is limited to."""
    x, y, z = box_lengths(request)
    lines = [
        "# Packmol input written by PolySacc Studio. Run it with:  packmol < " + INPUT,
        f"tolerance {TOLERANCE:.1f}",
        "filetype xyz",
        f"output {PACKED}",
        f"seed {request.seed + 1}",  # Packmol takes 0 and below as special values
        f"pbc 0. 0. 0. {x:.4f} {y:.4f} {z:.4f}",
        "",
    ]
    if request.system.n_atoms:
        lines += [
            "# the structure, kept where it is",
            f"structure {STRUCTURE}",
            "  number 1",
            "  fixed 0. 0. 0. 0. 0. 0.",
            "end structure",
            "",
        ]
    zones = request.zones or ((0.0, z),)
    for (low, high), number in zip(zones, request.per_zone):
        if not number:
            continue
        lines += [f"structure {SOLVENT}", f"  number {number}"]
        if request.zones is not None:
            lines.append(f"  inside box 0. 0. {low:.4f} {x:.4f} {y:.4f} {high:.4f}")
        lines += ["end structure", ""]
    return "\n".join(lines)


def read_packed(path: Path, request: Packing, fixed: NDArray[np.float64]) -> NDArray[np.float64]:
    """The coordinates of the solvent molecules in Packmol's output."""
    rows = path.read_text(encoding="utf-8", errors="replace").splitlines()
    count = int(rows[0])
    xyz = np.array([[float(v) for v in row.split()[1:4]] for row in rows[2 : 2 + count]])
    per_molecule = len(request.names)
    n_fixed = len(fixed)
    if count != n_fixed + sum(request.per_zone) * per_molecule:
        raise RecipeError(
            f"solvate: {path.name} of Packmol has {count} atoms, not the "
            f"{n_fixed + sum(request.per_zone) * per_molecule} that were asked for"
        )
    if n_fixed:
        if np.allclose(xyz[:n_fixed], fixed, atol=1e-2):
            xyz = xyz[n_fixed:]
        elif np.allclose(xyz[-n_fixed:], fixed, atol=1e-2):
            xyz = xyz[:-n_fixed]
        else:
            raise RecipeError(
                f"solvate: the structure was not found unchanged in {path.name} of Packmol"
            )
    molecules: NDArray[np.float64] = xyz.reshape(-1, per_molecule, 3)
    return molecules


def pack(
    request: Packing,
    directory: Path | str,
    *,
    settings: Settings | None = None,
    command: str | None = None,
    timeout: float | None = None,
) -> NDArray[np.float64]:
    """Run Packmol in ``directory`` and return the coordinates of the solvent.

    The input, the two structure files, the output and what Packmol printed
    are left in ``directory``. ``command`` starts the program; without it
    the settings are asked, then the search path.
    """
    from polysacc.recipe.engines import _environment, split_command

    if command is None:
        settings = settings if settings is not None else load_settings()
        command = settings.tools.get("packmol") or find_tool("packmol")
    if command is None:
        raise RecipeError(
            f"solvate: packer packmol is asked for, but no program is set for it and none of "
            f"{', '.join(TOOLS['packmol'])} is on the search path: name it with  polysacc "
            "config --tool packmol COMMAND  or in the settings of the window, or use the "
            "built-in lattice (packer: lattice)"
        )
    text = format_input(request)
    system = request.system
    assert system.box is not None
    # Packmol wants the atoms of a fixed molecule inside the periodic cell
    lengths = np.array(box_lengths(request))
    fixed = np.mod(np.asarray(system.xyz, dtype=float), lengths)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)

    def write(name: str, content: str) -> None:
        (directory / name).write_text(content, encoding="utf-8", newline="\n")

    write(INPUT, text)
    write(STRUCTURE, _xyz([str(e) for e in system.elements], fixed, "structure, fixed"))
    write(SOLVENT, _xyz(request.elements, request.template, request.resname))
    (directory / PACKED).unlink(missing_ok=True)
    words = split_command(command)
    try:
        with (directory / INPUT).open(encoding="utf-8") as source:
            done = subprocess.run(
                words,
                cwd=directory,
                stdin=source,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                env=_environment(words[0]),
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=timeout,
                check=False,
            )
    except OSError as error:
        raise RecipeError(f"solvate: {words[0]} could not be started: {error}") from error
    except subprocess.TimeoutExpired as error:
        raise RecipeError(f"solvate: Packmol did not finish in {timeout:.0f} s") from error
    write(LOG, done.stdout)
    packed = directory / PACKED
    if done.returncode != 0 or not packed.is_file():
        tail = "\n".join("  " + line for line in done.stdout.splitlines()[-TAIL_LINES:])
        raise RecipeError(
            f"solvate: Packmol ended with status {done.returncode} and did not pack the "
            f"molecules (see {directory / LOG}). A lower density, more space, or the "
            f"built-in lattice (packer: lattice) may help. It printed last:\n{tail}"
        )
    return read_packed(packed, request, fixed)
