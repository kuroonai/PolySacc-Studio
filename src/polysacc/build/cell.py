"""Put a structure in a simulation cell of chosen size, at a chosen height.

The lengths of the box can be set in the directions in which the structure
is not periodic, and the structure can be placed at the bottom, the middle
or the top of the box along z. This follows the way a packing program is
told where things go: a fixed structure, and a box around it (Martinez et
al., J. Comput. Chem. 2009, 30, 2157-2164, doi:10.1002/jcc.21224).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Literal

import numpy as np

from polysacc.core.system import Box, System

Position = Literal["center", "bottom", "top"]
AXES = "xyz"


def place_in_cell(
    system: System,
    *,
    lengths: tuple[float | None, float | None, float | None] = (None, None, None),
    position: Position = "center",
    gap: float = 0.0,
    padding: float = 10.0,
) -> System:
    """Return the structure in a box of the given lengths.

    Parameters
    ----------
    lengths
        Length of the box along x, y and z, in angstrom; ``None`` keeps the
        length the box has. A length can be given only for a direction in
        which the structure is not periodic and in which the box is upright
        (its vector along that axis, the other vectors at right angles to it).
    position
        Where the structure is along z: in the middle, or with its lowest
        atoms ``gap`` above the bottom of the box, or its highest atoms
        ``gap`` below the top. Along x and y it is put in the middle of every
        length that is given.
    gap
        See ``position``; in angstrom.
    padding
        For a structure without a box: the space on each side in the
        directions for which no length is given.

    The box keeps its periodic directions; the others stay marked as not
    periodic until solvent is added. ``provenance["cell"]`` records the
    lengths, the position and the height of the structure in the box.
    """
    if gap < 0.0:
        raise ValueError("the gap must not be negative")
    if not system.n_atoms:
        raise ValueError("an empty structure cannot be placed in a cell")
    xyz = np.array(system.xyz, dtype=float)
    if system.box is None:
        low, high = xyz.min(axis=0), xyz.max(axis=0)
        matrix = np.diag(high - low + 2.0 * padding)
        xyz = xyz - low + padding
        periodic: tuple[bool, bool, bool] = (False, False, False)
    else:
        matrix = np.array(system.box.matrix, dtype=float)
        periodic = system.box.periodic

    def upright(axis: int) -> bool:
        others = [i for i in range(3) if i != axis]
        return bool(
            np.all(np.abs(matrix[axis, others]) < 1e-9)
            and np.all(np.abs(matrix[others, axis]) < 1e-9)
        )

    for axis in range(3):
        length = lengths[axis]
        moved = axis == 2 and position != "center"
        if length is None and not moved:
            continue
        name = AXES[axis]
        if periodic[axis]:
            raise ValueError(
                f"the structure is periodic along {name}: the length of the box in that "
                "direction is set by the structure and cannot be chosen, nor the place of "
                "the structure along it"
            )
        if not upright(axis):
            raise ValueError(
                f"the box is not upright along {name}; its length in that direction cannot "
                "be chosen. Build the crystal with a face upwards ('up', or a slab), which "
                "gives a box with its third vector along z"
            )
        low_, high_ = float(xyz[:, axis].min()), float(xyz[:, axis].max())
        extent = high_ - low_
        if length is None:
            length = float(matrix[axis, axis])
        needed = extent + (gap if moved else 0.0)
        if length < needed - 1e-9:
            raise ValueError(
                f"a box of {length:.2f} A along {name} is too short: the structure takes "
                f"{needed:.2f} A there" + (f", with its gap of {gap:.2f} A" if moved else "")
            )
        matrix[axis, axis] = length
        if not moved:
            start = 0.5 * (length - extent)
        elif position == "bottom":
            start = gap
        else:
            start = length - gap - extent
        xyz[:, axis] += start - low_
    placed = replace(system, xyz=xyz, box=Box(matrix, periodic))
    placed.provenance = {
        **system.provenance,
        "cell": {
            "lengths": [float(matrix[i, i]) if upright(i) else None for i in range(3)],
            "position": position,
            "gap": gap,
            "structure_z": [float(xyz[:, 2].min()), float(xyz[:, 2].max())],
        },
    }
    return placed
