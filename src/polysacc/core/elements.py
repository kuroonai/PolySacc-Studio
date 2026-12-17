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
