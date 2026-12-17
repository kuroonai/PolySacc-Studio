from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from polysacc.build import Supercell, build_chain, build_crystal
from polysacc.core import SystemBuilder
from polysacc.io import (
    format_pdb,
    read_gro,
    read_mmcif,
    read_pdb,
    read_xyz,
    write_gro,
    write_mmcif,
    write_pdb,
    write_xyz,
)

GOLDEN = Path(__file__).parent / "golden"


@pytest.fixture(scope="module")
def crystal(registry):
    return build_crystal(
        "cellulose_Ialpha",
        Supercell(2, 2, (True, True)),
        repeats=2,
        periodic_chain=True,
        registry=registry,
    )


@pytest.fixture(scope="module")
def chain(registry):
    return build_chain(["bDGlcp"] * 3, "b14", registry)


@pytest.mark.parametrize(
    ("writer", "reader", "suffix", "tolerance"),
    [
        (write_pdb, read_pdb, "pdb", 6e-4),
        (write_gro, read_gro, "gro", 6e-3),
        (write_xyz, read_xyz, "xyz", 1e-6),
        (write_mmcif, read_mmcif, "cif", 6e-5),
    ],
)
def test_round_trip(tmp_path, crystal, writer, reader, suffix, tolerance):
    path = tmp_path / f"out.{suffix}"
    writer(crystal, path)
    back = reader(path)
    assert back.n_atoms == crystal.n_atoms
    assert np.abs(back.xyz - crystal.xyz).max() < tolerance
    assert back.elements.tolist() == crystal.elements.tolist()
    assert back.box is not None
    assert np.allclose(back.box.parameters, crystal.box.parameters, atol=0.01)
    if suffix != "xyz":
        assert back.names.tolist() == crystal.names.tolist()
        assert back.n_residues == crystal.n_residues
    assert b"\r" not in path.read_bytes()


def test_pdb_keeps_chains_and_bonds(tmp_path, chain, crystal):
    path = tmp_path / "chain.pdb"
    write_pdb(chain, path)
    back = read_pdb(path)
    assert back.box is None
    assert sorted(map(tuple, back.bonds.tolist())) == sorted(
        tuple(sorted(b)) for b in chain.bonds.tolist()
    )
    write_pdb(crystal, path)
    back = read_pdb(path)
    assert back.n_chains == crystal.n_chains
    # bonds across the box cannot be expressed as CONECT records
    assert back.n_bonds == crystal.n_bonds - crystal.n_chains


def test_mmcif_keeps_chains(tmp_path, crystal):
    path = tmp_path / "out.cif"
    write_mmcif(crystal, path)
    assert read_mmcif(path).n_chains == crystal.n_chains


def test_pdb_columns(chain):
    lines = format_pdb(chain).splitlines()
    atoms = [line for line in lines if line.startswith("ATOM")]
    assert len(atoms) == chain.n_atoms
    first = atoms[0]
    assert len(first) == 78
    assert first[12:16] == " C1 " and first[17:21] == "BGC " and first[21] == "A"
    assert first[76:78] == " C"
    assert lines[-1] == "END"
    assert not any(line.startswith("CRYST1") for line in lines)


def test_pdb_refuses_more_atoms_than_the_format_holds():
    builder = SystemBuilder()
    chain = builder.add_chain("A")
    for n in range(100_000):
        res = builder.add_residue("ion", "ION", chain, n + 1)
        builder.add_atom(
            "NA", "Na", (float(n % 100), float(n // 100 % 100), float(n // 10000)), res
        )
    system = builder.build()
    with pytest.raises(ValueError, match="mmCIF"):
        format_pdb(system)


def test_gro_guesses_single_atom_ions(tmp_path):
    builder = SystemBuilder()
    chain = builder.add_chain("A")
    res = builder.add_residue("ion", "NA", chain, 1)
    builder.add_atom("NA", "Na", (1.0, 2.0, 3.0), res)
    path = tmp_path / "ion.gro"
    write_gro(builder.build(), path)
    assert read_gro(path).elements.tolist() == ["Na"]


def test_golden_pdb(chain):
    """Byte-for-byte regression of a small chain. Regenerate only on purpose."""
    expected = (GOLDEN / "chain_dp3.pdb").read_bytes()
    assert format_pdb(chain).encode("utf-8") == expected
