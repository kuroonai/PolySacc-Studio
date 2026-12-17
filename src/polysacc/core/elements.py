"""Standard atomic weights.

Source: IUPAC Commission on Isotopic Abundances and Atomic Weights,
abridged standard atomic weights 2021 (Prohaska et al., Pure Appl. Chem. 2022,
94, 573; doi:10.1515/pac-2019-0603). Values in g/mol.
"""

from __future__ import annotations

ATOMIC_WEIGHTS: dict[str, float] = {
    "H": 1.008,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "F": 18.998,
    "Na": 22.990,
    "Mg": 24.305,
    "P": 30.974,
    "S": 32.06,
    "Cl": 35.45,
    "K": 39.098,
    "Ca": 40.078,
}

ATOMIC_NUMBERS: dict[str, int] = {
    "H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "Na": 11, "Mg": 12, "P": 15, "S": 16, "Cl": 17,
    "K": 19, "Ca": 20,
}  # fmt: skip

AVOGADRO = 6.02214076e23  # 1/mol, exact (SI 2019)


def atomic_weight(element: str) -> float:
    """Return the standard atomic weight of ``element`` in g/mol."""
    try:
        return ATOMIC_WEIGHTS[element]
    except KeyError:
        raise KeyError(
            f"no atomic weight for element {element!r}; add it to "
            "polysacc.core.elements with its source"
        ) from None


# Van der Waals radii in angstrom, used for solvent-exposure tests only.
# Source: Bondi, J. Phys. Chem. 1964, 68, 441 (doi:10.1021/j100785a001);
# Ca from Mantina et al., J. Phys. Chem. A 2009, 113, 5806
# (doi:10.1021/jp8111556), which extends Bondi's set.
VDW_RADII: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "F": 1.47,
    "Na": 2.27,
    "Mg": 1.73,
    "P": 1.80,
    "S": 1.80,
    "Cl": 1.75,
    "K": 2.75,
    "Ca": 2.31,
}


def vdw_radius(element: str) -> float:
    """Return the van der Waals radius of ``element`` in angstrom."""
    try:
        return VDW_RADII[element]
    except KeyError:
        raise KeyError(
            f"no van der Waals radius for element {element!r}; add it to "
            "polysacc.core.elements with its source"
        ) from None
