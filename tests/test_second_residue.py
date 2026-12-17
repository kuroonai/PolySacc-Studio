"""Phase 2 exit test: a new residue is added by writing definition files only."""

from __future__ import annotations

from importlib import resources
from pathlib import Path

import numpy as np
import pytest
import yaml

from polysacc.build import build_chain
from polysacc.defs import Registry
from polysacc.validate import check_residues

DATA = Path(str(resources.files("polysacc") / "data"))


@pytest.fixture
def extended_registry(tmp_path) -> Registry:
    """The shipped definitions plus a synthetic pentose-like residue and a linkage.

    The geometry is derived from the shipped hexose template by deleting the
    exocyclic group; it is a test fixture, not a structure to simulate.
    """
    base = yaml.safe_load((DATA / "residues" / "bDGlcp.yaml").read_text(encoding="utf-8"))
    dropped = {"C6", "H61", "H62", "O6", "HO6"}
    coords = base["template"]["coordinates"]
    c5, c6 = np.array(coords["C5"]), np.array(coords["C6"])
    h52 = c5 + (c6 - c5) / np.linalg.norm(c6 - c5) * 1.09
    residue = {
        "kind": "residue",
        "id": "testPentose",
        "name": "synthetic pentopyranose-like test residue",
        "resname": "TPX",
        "source": {"citation": "synthetic test fixture, not for simulation"},
        "atoms": [a for a in base["atoms"] if a[0] not in dropped] + [["H52", "H"]],
        "bonds": [b for b in base["bonds"] if not dropped & set(b)] + [["C5", "H52"]],
        "ring": base["ring"],
        "sites": {k: v for k, v in base["sites"].items() if k != "O6"},
        "hydroxyl_geometry": base["hydroxyl_geometry"],
        "template": {
            "source": {"citation": "synthetic test fixture"},
            "coordinates": {
                **{n: x for n, x in coords.items() if n not in dropped},
                "H52": [float(v) for v in h52],
            },
        },
    }
    linkage = yaml.safe_load((DATA / "linkages" / "b14.yaml").read_text(encoding="utf-8"))
    linkage.update(id="testLink", name="synthetic (1->3) test linkage")
    linkage["acceptor"] = {"site": "O3"}
    linkage["geometry"].update(psi_ref="C2", phi=-80.0, psi=120.0)
    extra = tmp_path / "user_definitions"
    extra.mkdir()
    (extra / "testPentose.yaml").write_text(yaml.safe_dump(residue), encoding="utf-8")
    (extra / "testLink.yaml").write_text(yaml.safe_dump(linkage), encoding="utf-8")
    registry = Registry.default()
    registry.add_directory(extra)
    return registry


def test_new_residue_builds_without_code_changes(extended_registry):
    chain = build_chain(["testPentose"] * 4, "b14", extended_registry)
    assert chain.formula() == {"C": 20, "H": 34, "O": 17}
    assert set(chain.res_names) == {"TPX"}
    assert check_residues(chain, extended_registry) == []
    assert chain.bond_lengths().max() < 1.6


def test_mixed_sequence_and_new_linkage(extended_registry):
    chain = build_chain(
        ["bDGlcp", "testPentose", "bDGlcp", "testPentose"],
        ["b14", "testLink", "b14"],
        extended_registry,
    )
    assert chain.res_names.tolist() == ["BGC", "TPX", "BGC", "TPX"]
    assert check_residues(chain, extended_registry) == []
    crossing = [
        (str(chain.names[i]), str(chain.names[j]))
        for i, j in chain.bonds.tolist()
        if chain.resindex[i] != chain.resindex[j]
    ]
    assert crossing == [("C1", "O4"), ("C1", "O3"), ("C1", "O4")]
    assert chain.bond_lengths().max() < 1.6
