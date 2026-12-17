from __future__ import annotations

import numpy as np
import pytest

from polysacc.build import build_chain
from polysacc.core.geometry import angle, dihedral
from polysacc.validate import check_residues, closest_contact

RES = "bDGlcp"
LINK = "b14"


def atom(system, residue, name):
    hit = np.nonzero((system.resindex == residue) & (system.names == name))[0]
    assert len(hit) == 1
    return system.xyz[hit[0]]


@pytest.mark.parametrize("dp", [1, 2, 5, 12])
def test_composition(registry, dp):
    chain = build_chain([RES] * dp, LINK, registry)
    assert chain.formula() == {"C": 6 * dp, "H": 10 * dp + 2, "O": 5 * dp + 1}
    assert chain.n_residues == dp and chain.n_chains == 1
    assert check_residues(chain, registry) == []


def test_linkage_geometry_is_reproduced(registry):
    chain = build_chain([RES] * 4, LINK, registry)
    geo = registry.linkage(LINK).geometry
    for i in range(3):
        c1, o5 = atom(chain, i, "C1"), atom(chain, i, "O5")
        o4, c4, c5 = (atom(chain, i + 1, n) for n in ("O4", "C4", "C5"))
        assert angle(c1, o4, c4) == pytest.approx(geo.angle, abs=1e-4)
        assert dihedral(o5, c1, o4, c4) == pytest.approx(geo.phi, abs=1e-4)
        assert dihedral(c1, o4, c4, c5) == pytest.approx(geo.psi, abs=1e-4)


def test_chain_repeat_matches_published_fibre_repeat(registry):
    # Two residues span one c repeat of cellulose I-beta (10.380 A, doi:10.1021/ja0257319).
    published_c = registry.crystal("cellulose_Ibeta").cell.c
    chain = build_chain([RES] * 10, LINK, registry)
    o4 = chain.xyz[chain.names == "O4"]
    repeats = np.linalg.norm(o4[2:] - o4[:-2], axis=1)
    assert np.allclose(repeats, published_c, atol=0.02)


def test_bonds_and_contacts_are_sane(registry):
    chain = build_chain([RES] * 6, LINK, registry)
    lengths = chain.bond_lengths()
    assert lengths.min() > 0.9 and lengths.max() < 1.6
    contact = closest_contact(chain)
    assert contact is None or contact.distance > 1.6
    glycosidic = [(i, j) for i, j in chain.bonds.tolist() if chain.resindex[i] != chain.resindex[j]]
    assert len(glycosidic) == 5


def test_ends_keep_their_hydroxyls(registry):
    chain = build_chain([RES] * 3, LINK, registry)
    first = set(chain.names[chain.resindex == 0])
    last = set(chain.names[chain.resindex == 2])
    assert "HO4" in first and "O1" not in first
    assert {"O1", "HO1"} <= last and "HO4" not in last


def test_build_is_deterministic(registry):
    one = build_chain([RES] * 7, LINK, registry)
    two = build_chain([RES] * 7, LINK, registry)
    assert np.array_equal(one.xyz, two.xyz)
    assert np.array_equal(one.names, two.names)
    assert np.array_equal(one.bonds, two.bonds)


def test_bad_input(registry):
    with pytest.raises(ValueError, match="empty"):
        build_chain([], LINK, registry)
    with pytest.raises(ValueError, match="linkages"):
        build_chain([RES] * 3, [LINK], registry)
    with pytest.raises(ValueError, match="unknown residue"):
        build_chain(["nope"], LINK, registry)
