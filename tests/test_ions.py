"""Salt and neutralizing ions in the solvent."""

from __future__ import annotations

import numpy as np
import pytest

from polysacc.build import IonError, add_ions, build_glycan, solvate
from polysacc.build.ions import neutralizing
from polysacc.core.elements import AVOGADRO


@pytest.fixture(scope="module")
def wet(registry):
    chain = build_glycan("DGlcpb1-4DGlcpb1-4DGlcpb1-OH", registry)
    return solvate(chain, padding=14.0, seed=1, registry=registry)


def count(system, definition):
    return int((system.res_defs == definition).sum())


def test_the_fewest_ions_that_cancel_a_charge():
    assert neutralizing(-6, 1, -1) == (6, 0)
    assert neutralizing(4, 1, -1) == (0, 4)
    assert neutralizing(0, 1, -1) == (0, 0)
    assert neutralizing(-3, 2, -1) == (2, 1)
    assert neutralizing(-4, 2, -1) == (2, 0)
    with pytest.raises(IonError, match="cannot be brought to zero"):
        neutralizing(-3, 2, -2)


def test_neutralizing_ions_replace_solvent(wet, registry):
    water = count(wet, "water")
    done = add_ions(wet, registry, charge=-6, neutralize=True, seed=5)
    assert count(done, "sodium") == 6 and count(done, "chloride") == 0
    assert count(done, "water") == water - 6
    assert done.provenance["solvent"]["molecules"] == water - 6
    assert done.provenance["ions"]["cations"] == 6
    done.validate()
    again = add_ions(wet, registry, charge=-6, neutralize=True, seed=5)
    assert np.array_equal(done.xyz, again.xyz)
    other = add_ions(wet, registry, charge=-6, neutralize=True, seed=6)
    assert not np.array_equal(done.xyz[-6:], other.xyz[-6:])
    # each ion sits where the oxygen of a water molecule was
    oxygens = wet.xyz[wet.names == "OW"] if "OW" in wet.names else wet.xyz[wet.elements == "O"]
    for position in done.xyz[done.res_defs[done.resindex] == "sodium"]:
        assert np.abs(oxygens - position).sum(axis=1).min() < 1e-9


def test_salt_by_concentration_and_count(wet, registry):
    volume = wet.provenance["solvent"]["free_volume"]
    units = round(0.5 * AVOGADRO * volume * 1e-27)
    assert units >= 2
    salted = add_ions(wet, registry, concentration=0.5, charge=-1, neutralize=True)
    assert count(salted, "sodium") == units + 1 and count(salted, "chloride") == units
    record = salted.provenance["ions"]
    assert record["salt_units"] == units and record["neutralizing"] == [1, 0]
    assert record["concentration"] == pytest.approx(units / (AVOGADRO * volume * 1e-27))
    calcium = add_ions(wet, registry, cation="calcium", count=2)
    assert count(calcium, "calcium") == 2 and count(calcium, "chloride") == 4
    # ions keep their distance from the chain and from each other
    ions = salted.xyz[np.isin(salted.res_defs, ["sodium", "chloride"])[salted.resindex]]
    chain = salted.xyz[salted.res_defs[salted.resindex] == "bDGlcp"]
    if not len(chain):
        chain = salted.xyz[
            ~np.isin(salted.res_defs, ["sodium", "chloride", "water"])[salted.resindex]
        ]
    assert len(chain)
    box = np.diag(salted.box.matrix)
    delta = ions[:, None, :] - chain[None, :, :]
    delta -= box * np.round(delta / box)
    assert np.sqrt((delta**2).sum(axis=2)).min() >= 4.0
    delta = ions[:, None, :] - ions[None, :, :]
    delta -= box * np.round(delta / box)
    apart = np.sqrt((delta**2).sum(axis=2))
    assert apart[~np.eye(len(ions), dtype=bool)].min() >= 4.0


def test_ions_that_cannot_be_added(wet, registry):
    dry = build_glycan("DGlcpb1-4DGlcpb1-OH", registry)
    with pytest.raises(IonError, match="needs solvent"):
        add_ions(dry, registry, count=1)
    with pytest.raises(IonError, match="not both"):
        add_ions(wet, registry, count=1, concentration=0.1)
    with pytest.raises(IonError, match="chloride is not a single-atom cation"):
        add_ions(wet, registry, cation="chloride", count=1)
    molecules = wet.provenance["solvent"]["molecules"]
    with pytest.raises(
        IonError, match=f"only \\d+ solvent molecules can be replaced: of {molecules}"
    ):
        add_ions(wet, registry, count=molecules)
    same = add_ions(wet, registry)
    assert same.n_atoms == wet.n_atoms and same.provenance["ions"]["cations"] == 0
