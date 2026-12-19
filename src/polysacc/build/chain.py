"""Build a single chain from a residue sequence and a list of linkages."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray

from polysacc.build.hydroxyl import Environment
from polysacc.core.geometry import angle, kabsch, place_atom
from polysacc.core.system import Box, System, SystemBuilder
from polysacc.defs.loader import Registry, check_linkage_fits
from polysacc.defs.models import HydroxylGeometry, LinkageDef, ResidueDef

Array = NDArray[np.float64]

COORDINATE_DECIMALS = 6


def _template(residue: ResidueDef) -> dict[str, Array]:
    return {n: np.array(x, dtype=float) for n, x in residue.template.coordinates.items()}


def _place_acceptor(
    donor: ResidueDef,
    donor_xyz: dict[str, Array],
    acceptor: ResidueDef,
    linkage: LinkageDef,
) -> dict[str, Array]:
    """Coordinates of the acceptor residue, placed after the donor."""
    geo = linkage.geometry
    donor_site = donor.sites[linkage.donor.leaving_site]
    site = acceptor.sites[linkage.acceptor.site]
    ref = _template(acceptor)
    o_ref, c_ref, psi_ref = ref[site.oxygen], ref[site.carbon], ref[geo.psi_ref]

    oxygen = donor_xyz[donor_site.oxygen]  # the acceptor oxygen takes this place
    carbon = place_atom(
        donor_xyz[geo.phi_ref],
        donor_xyz[linkage.donor.atom],
        oxygen,
        float(np.linalg.norm(c_ref - o_ref)),
        geo.angle,
        geo.phi,
    )
    third = place_atom(
        donor_xyz[linkage.donor.atom],
        oxygen,
        carbon,
        float(np.linalg.norm(psi_ref - c_ref)),
        angle(o_ref, c_ref, psi_ref),
        geo.psi,
    )
    rot, trans = kabsch(np.array([o_ref, c_ref, psi_ref]), np.array([oxygen, carbon, third]))
    placed = {name: rot @ xyz + trans for name, xyz in ref.items()}
    placed[site.oxygen] = oxygen  # exactly the donor's leaving oxygen, not a refit of it
    return placed


def build_chain(
    sequence: Sequence[str],
    linkages: Sequence[str] | str,
    registry: Registry | None = None,
    chain_id: str = "A",
) -> System:
    """Build one finite chain.

    ``sequence`` lists residue ids from the non-reducing end to the reducing
    end. Residue ``i`` donates its anomeric carbon to residue ``i + 1``.
    ``linkages`` is one linkage id for the whole chain, or one per junction.
    Both chain ends keep their hydroxyl groups.
    """
    registry = registry or Registry.default()
    if not sequence:
        raise ValueError("the residue sequence is empty")
    n = len(sequence)
    link_ids = [linkages] * (n - 1) if isinstance(linkages, str) else list(linkages)
    if len(link_ids) != n - 1:
        raise ValueError(f"{n} residues need {n - 1} linkages, got {len(link_ids)}")
    residues = [registry.residue(r) for r in sequence]
    links = [registry.linkage(link) for link in link_ids]
    for i, link in enumerate(links):
        check_linkage_fits(link, residues[i], residues[i + 1])

    coords: list[dict[str, Array]] = [_template(residues[0])]
    for i, link in enumerate(links):
        coords.append(_place_acceptor(residues[i], coords[i], residues[i + 1], link))

    # atoms removed by the linkages
    removed: list[set[str]] = [set() for _ in range(n)]
    for i, link in enumerate(links):
        leaving = residues[i].sites[link.donor.leaving_site]
        removed[i].update((leaving.oxygen, leaving.hydrogen))
        removed[i + 1].add(residues[i + 1].sites[link.acceptor.site].hydrogen)

    return assemble(
        residues=residues,
        coords=coords,
        removed=removed,
        chain_of=[0] * n,
        chain_ids=[chain_id],
        chain_periodic=[False],
        links=[(i, i + 1, links[i], (0, 0, 0)) for i in range(n - 1)],
        acceptor_names=None,
        lattice=None,
        periodic=(False, False, False),
        box=None,
        provenance={
            "builder": "build_chain",
            "sequence": list(sequence),
            "linkages": link_ids,
            "sources": _sources(residues, links),
        },
    )


def _sources(residues: Sequence[ResidueDef], links: Sequence[LinkageDef]) -> list[str]:
    seen: list[str] = []
    for source in [r.source for r in residues] + [link.source for link in links]:
        ref = source.doi or source.url or source.citation or ""
        if ref and ref not in seen:
            seen.append(ref)
    return seen


def assemble(
    *,
    residues: Sequence[ResidueDef],
    coords: Sequence[dict[str, Array]],
    removed: Sequence[set[str]],
    chain_of: Sequence[int],
    chain_ids: Sequence[str],
    chain_periodic: Sequence[bool],
    links: Sequence[tuple[int, int, LinkageDef, tuple[int, int, int]]],
    acceptor_names: Sequence[dict[str, str]] | None,
    lattice: Array | None,
    periodic: tuple[bool, bool, bool],
    box: Box | None,
    provenance: dict[str, object],
    placement: tuple[Array, Sequence[Array]] | None = None,
) -> System:
    """Turn placed residues into a System.

    ``placement`` is a rotation matrix and one shift per residue. With it the
    structure is finished where it was built, with ``lattice`` as its
    periodic vectors, and every atom is then moved as ``x @ rotation.T +
    shift``; ``box`` and the images of ``links`` describe the moved structure.

    Shared by the chain and crystal builders. Adds hydroxyl hydrogens that
    have no coordinates, writes atoms in definition order, and creates the
    intra-residue and glycosidic bonds. ``links`` holds (donor residue,
    acceptor residue, linkage, periodic image of the acceptor).
    ``acceptor_names`` gives, for each residue, the published hydrogen-bond
    pattern of its hydroxyl groups (site -> acceptor atom name).
    """
    # known atoms, for the neighbour search
    flat_xyz: list[Array] = []
    flat_name: list[str] = []
    flat_res: list[int] = []
    slot: list[dict[str, int]] = []
    for r, (residue, xyz, gone) in enumerate(zip(residues, coords, removed)):
        table: dict[str, int] = {}
        for name in residue.atom_names:
            if name in xyz and name not in gone:
                table[name] = len(flat_xyz)
                flat_xyz.append(xyz[name])
                flat_name.append(name)
                flat_res.append(r)
        slot.append(table)
    env = Environment(
        np.array(flat_xyz),
        np.array(flat_name, dtype=np.str_),
        np.array(flat_res, dtype=np.int64),
        lattice,
        periodic,
    )

    placed: list[dict[str, Array]] = [{} for _ in residues]
    modelled = {"hydrogen-bond pattern": 0, "steric": 0}
    directed: list[tuple[int, str, int, int, Array]] = []
    undirected: list[tuple[int, str, int, int]] = []
    for r, (residue, gone) in enumerate(zip(residues, removed)):
        for label, site in residue.sites.items():
            if site.hydrogen in gone or site.hydrogen in slot[r]:
                continue
            if site.oxygen not in slot[r] or site.carbon not in slot[r]:
                raise ValueError(
                    f"residue {residue.id}: site {label} has no coordinates for "
                    f"{site.carbon}/{site.oxygen}"
                )
            carbon, oxygen = slot[r][site.carbon], slot[r][site.oxygen]
            wanted = acceptor_names[r].get(label) if acceptor_names else None
            target = env.acceptor(oxygen, wanted) if wanted else None
            if target is not None:
                directed.append((r, site.hydrogen, carbon, oxygen, target))
            else:
                undirected.append((r, site.hydrogen, carbon, oxygen))

    # hydrogens that follow the published pattern first, then the rest, each
    # of which avoids everything placed before it
    def geometry_of(r: int) -> HydroxylGeometry:
        geometry = residues[r].hydroxyl_geometry
        if geometry is None:  # excluded by the definition schema when sites exist
            raise ValueError(f"residue {residues[r].id} has no hydroxyl geometry")
        return geometry

    for r, hydrogen, carbon, oxygen, target in directed:
        geometry = geometry_of(r)
        position = env.place(carbon, oxygen, geometry.bond_length, geometry.angle, target)
        placed[r][hydrogen] = position
        env.register(position)
    for r, hydrogen, carbon, oxygen in undirected:
        geometry = geometry_of(r)
        position = env.place(carbon, oxygen, geometry.bond_length, geometry.angle, None)
        placed[r][hydrogen] = position
        env.register(position)
    modelled["hydrogen-bond pattern"] = len(directed)
    modelled["steric"] = len(undirected)

    builder = SystemBuilder()
    for cid, per in zip(chain_ids, chain_periodic):
        builder.add_chain(cid, per)
    atom_index: list[dict[str, int]] = []
    seq_in_chain: dict[int, int] = {}
    for r, (residue, xyz, gone) in enumerate(zip(residues, coords, removed)):
        chain = chain_of[r]
        seq_in_chain[chain] = seq_in_chain.get(chain, 0) + 1
        res = builder.add_residue(residue.id, residue.resname, chain, seq_in_chain[chain])
        table = {}
        elements = residue.element_of
        for name in residue.atom_names:
            if name in gone:
                continue
            if name in slot[r]:
                position = xyz[name]
            elif name in placed[r]:
                position = placed[r][name]
            else:
                raise ValueError(f"residue {residue.id}: no coordinates for atom {name}")
            if placement is not None:
                position = position @ placement[0].T + placement[1][r]
            # Rounding far below any file precision removes last-bit differences
            # between platforms, so that written files are identical everywhere.
            table[name] = builder.add_atom(
                name, elements[name], np.round(position, COORDINATE_DECIMALS), res
            )
        for a, b in residue.bonds:
            if a in table and b in table:
                builder.add_bond(table[a], table[b])
        atom_index.append(table)
    for donor, acceptor, link, image in links:
        bridge = residues[acceptor].sites[link.acceptor.site].oxygen
        builder.add_bond(
            atom_index[donor][link.donor.atom], atom_index[acceptor][bridge], image, link.id
        )

    full = dict(provenance)
    full["modelled_hydroxyl_hydrogens"] = modelled
    return builder.build(box=box, provenance=full)
