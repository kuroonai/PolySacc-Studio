"""The crystals of chitin: the published cells and densities, and the same
code paths as the other crystals."""

import numpy as np
import pytest

from polysacc.build import Face, Faces, Supercell, build_crystal
from polysacc.core.geometry import dihedral
from polysacc.validate import check_residues, closest_contact

CRYSTALS = ["chitin_alpha", "chitin_alpha_O6B", "chitin_beta"]
BULK = Supercell(3, 2, (True, True))


@pytest.mark.parametrize("crystal", CRYSTALS)
def test_the_crystal_has_the_published_cell_and_density(registry, crystal):
    cdef = registry.crystal(crystal)
    system = build_crystal(crystal, BULK, repeats=2, periodic_chain=True, registry=registry)
    reference = cdef.reference_values
    assert system.box.volume / 12 == pytest.approx(reference["cell_volume"].value, abs=0.5)
    assert system.density() == pytest.approx(reference["density"].value, abs=0.001)
    # whole residues of N-acetylglucosamine, C8H13NO5
    n = system.n_residues
    assert system.formula() == {"C": 8 * n, "H": 13 * n, "N": n, "O": 5 * n}
    assert check_residues(system, registry) == []
    assert closest_contact(system).distance > 1.5
    # every hydrogen is from the deposited model; none is modelled
    assert system.provenance["modelled_hydroxyl_hydrogens"] == {
        "hydrogen-bond pattern": 0, "steric": 0
    }  # fmt: skip


def test_the_cells_are_those_of_the_articles(registry):
    """Sikorski et al. 2009 (300 K): a = 4.750, b = 18.89, c = 10.333 A, P212121.
    Nishiyama et al. 2011: a = 4.820, b = 9.247, c = 10.390 A, gamma = 97.21 in the
    text; the deposited cell, used here, differs from it by less than 0.1 percent."""
    alpha = registry.crystal("chitin_alpha").cell
    assert (alpha.a, alpha.b, alpha.c) == (4.750, 18.890, 10.333)
    assert (alpha.alpha, alpha.beta, alpha.gamma) == (90.0, 90.0, 90.0)
    assert len(registry.crystal("chitin_alpha").symmetry) == 4
    beta = registry.crystal("chitin_beta").cell
    for value, printed in ((beta.a, 4.820), (beta.b, 9.247), (beta.c, 10.390), (beta.gamma, 97.21)):
        assert value == pytest.approx(printed, rel=1e-3)
    assert len(registry.crystal("chitin_beta").symmetry) == 2


def _directions(system):
    signs = []
    for chain in range(system.n_chains):
        residues = np.nonzero(system.res_chain == chain)[0]
        first = system.xyz[(system.resindex == residues[0]) & (system.names == "C1")][0]
        last = system.xyz[(system.resindex == residues[-1]) & (system.names == "C1")][0]
        signs.append(float(np.sign(last[2] - first[2])))
    return signs


def test_alpha_chitin_is_antiparallel_and_beta_chitin_parallel(registry):
    alpha = build_crystal("chitin_alpha", Supercell(2, 2), dp=6, registry=registry)
    assert alpha.n_chains == 8 and sorted(_directions(alpha)) == [-1.0] * 4 + [1.0] * 4
    beta = build_crystal("chitin_beta", Supercell(2, 2), dp=6, registry=registry)
    assert beta.n_chains == 4 and len(set(_directions(beta))) == 1


def _omega(system):
    """O5-C5-C6-O6 of every residue, in degrees."""
    out = []
    for residue in range(system.n_residues):
        here = system.resindex == residue
        o5, c5, c6, o6 = (
            system.xyz[here & (system.names == n)][0] for n in ("O5", "C5", "C6", "O6")
        )
        out.append(float(dihedral(o5, c5, c6, o6)))
    return np.array(out)


def test_the_two_positions_of_o6_of_alpha_chitin(registry):
    """Sikorski et al. 2009, Table 4 (300 K): O5-C5-C6-O6 is -45 degrees for
    O6A and 76 degrees for O6B, 71 in the position the authors modified."""
    major = build_crystal("chitin_alpha", BULK, repeats=1, periodic_chain=True, registry=registry)
    minor = build_crystal(
        "chitin_alpha_O6B", BULK, repeats=1, periodic_chain=True, registry=registry
    )
    assert _omega(major) == pytest.approx(-45.0, abs=1.0)
    assert _omega(minor) == pytest.approx(71.0, abs=1.0)
    # the two definitions differ in the hydroxymethyl group only
    same = ~np.isin(major.names, ["C6", "O6", "H61", "H62", "HO6"])
    assert np.array_equal(major.xyz[same], minor.xyz[same])


@pytest.mark.parametrize("crystal", CRYSTALS)
def test_chitin_is_cut_and_functionalized_like_any_crystal(registry, crystal):
    from polysacc.chem import Counterions, Scope, Step, Target, functionalize

    section = Faces((Face((1, 0, 0), 4), Face((0, 1, 0), 3)))
    system = build_crystal(crystal, section, dp=8, registry=registry)
    assert check_residues(system, registry) == []
    assert closest_contact(system).distance > 1.5
    step = Step("sulfate", Target(ds=0.1), Scope(positions=("O6",), location="surface"))
    modified, report = functionalize(
        system, [step], seed=1, registry=registry, counterions=Counterions()
    )
    assert report.degree_of_substitution == pytest.approx(0.1, abs=0.5 / system.n_residues)
    assert report.net_charge == 0 and check_residues(modified, registry) == []
