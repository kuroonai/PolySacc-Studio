"""Filling a box with solvent."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polysacc.build import Supercell, build_chain, build_crystal, solvate
from polysacc.build.solvate import WATER_DENSITY
from polysacc.core.elements import AVOGADRO
from polysacc.core.neighbors import image_vectors

RES, LINK = "bDGlcp", "b14"


def test_water_definition_has_the_tip3p_geometry(registry):
    water = registry.residue("water")
    xyz = {name: np.array(v) for name, v in water.template.coordinates.items()}
    for hydrogen in ("H1", "H2"):
        assert np.linalg.norm(xyz[hydrogen] - xyz["O"]) == pytest.approx(0.9572, abs=1e-5)
    cos = (xyz["H1"] - xyz["O"]) @ (xyz["H2"] - xyz["O"]) / 0.9572**2
    assert np.degrees(np.arccos(cos)) == pytest.approx(104.52, abs=1e-3)
    assert water.source.doi == "10.1063/1.445869" and water.charge == 0


def test_chain_gets_a_box_and_water_at_the_requested_density(registry):
    chain = build_chain([RES] * 4, LINK, registry)
    wet = solvate(chain, padding=10.0, seed=1, registry=registry)
    assert chain.box is None and wet.box is not None and wet.box.periodic == (True, True, True)
    extent = chain.xyz.max(axis=0) - chain.xyz.min(axis=0)
    assert np.allclose(np.diag(wet.box.matrix), extent + 20.0)
    # the chain is moved into the box, not changed
    moved = wet.xyz[: chain.n_atoms]
    assert np.allclose(moved - moved[0], chain.xyz - chain.xyz[0])
    assert moved.min() == pytest.approx(10.0)
    waters = wet.provenance["solvent"]["molecules"]
    assert wet.n_atoms == chain.n_atoms + 3 * waters and wet.n_chains == chain.n_chains + 1
    assert wet.n_bonds == chain.n_bonds + 2 * waters
    assert set(wet.res_defs[chain.n_residues :].tolist()) == {"water"}
    # far from the chain the lattice has the density asked for; overall a little
    # less, because molecules near the chain are left out
    per_volume = WATER_DENSITY * 1e-24 * AVOGADRO / 18.015
    assert 0.80 * per_volume < waters / wet.box.volume < per_volume * 1.02
    # every water keeps the geometry of its definition
    oxygen = wet.xyz[chain.n_atoms :: 3]
    assert np.allclose(np.linalg.norm(wet.xyz[chain.n_atoms + 1 :: 3] - oxygen, axis=1), 0.9572)


def test_no_water_closer_than_the_clearance_including_periodic_images(registry):
    crystal = build_crystal("cellulose_Ibeta", Supercell(2, 2), repeats=2, periodic_chain=True,
                            padding=8.0, registry=registry)  # fmt: skip
    assert crystal.box is not None and crystal.box.periodic == (False, False, True)
    wet = solvate(crystal, clearance=2.6, seed=2, registry=registry)
    assert np.allclose(wet.box.matrix, crystal.box.matrix)
    assert wet.box.periodic == (True, True, True)
    assert wet.provenance["solvent"]["molecules"] > 50
    solute, water = wet.xyz[: crystal.n_atoms], wet.xyz[crystal.n_atoms :]
    images = np.vstack([solute + v for v in image_vectors(wet.box.matrix, (True, True, True))])
    distance, _ = cKDTree(images).query(water)
    assert distance.min() >= 2.6
    # the bonds across the box are kept
    assert np.array_equal(wet.bond_image[: crystal.n_bonds], crystal.bond_image)


def test_same_seed_same_water(registry):
    chain = build_chain([RES] * 2, LINK, registry)
    first = solvate(chain, padding=6.0, seed=7, registry=registry)
    second = solvate(chain, padding=6.0, seed=7, registry=registry)
    other = solvate(chain, padding=6.0, seed=8, registry=registry)
    assert np.array_equal(first.xyz, second.xyz)
    assert first.xyz.shape != other.xyz.shape or not np.array_equal(first.xyz, other.xyz)
    assert first.provenance["solvent"]["seed"] == 7


@pytest.mark.parametrize(
    ("solvent", "length", "angle"),
    [
        ("water", 0.9572, 104.52),
        ("water_spc", 1.0, 109.47),
        ("water_spce", 1.0, 109.47),
        ("water_tip3p_pme_b", 0.9572, 104.52),
        ("water_tip3p_pme_f", 0.9572, 104.52),
    ],
)
def test_every_water_definition_has_the_geometry_of_its_model(registry, solvent, length, angle):
    water = registry.residue(solvent)
    xyz = {name: np.array(v) for name, v in water.template.coordinates.items()}
    first, second = xyz["H1"] - xyz["O"], xyz["H2"] - xyz["O"]
    assert np.linalg.norm(first) == pytest.approx(length, abs=1e-5)
    assert np.linalg.norm(second) == pytest.approx(length, abs=1e-5)
    cosine = first @ second / length**2
    assert np.degrees(np.arccos(cosine)) == pytest.approx(angle, abs=1e-3)
    wet = solvate(build_chain([RES] * 2, LINK, registry), solvent=solvent, registry=registry)
    assert set(wet.res_defs[2:].tolist()) == {solvent}
