"""Putting several structures into one box: pinned and packed bodies."""

from __future__ import annotations

import numpy as np
import pytest

from polysacc.build import build_crystal, build_glycan, slab
from polysacc.build.place import (
    Named,
    Packed,
    Pinned,
    PlacementError,
    free_slice,
    place,
    slice_zones,
)
from polysacc.core import Box
from polysacc.defs import Registry

REGISTRY = Registry.default()
SHORT = "DGlcpb1-4DGlcpb1-4DGlcpb1-OH"


@pytest.fixture(scope="module")
def chain():
    return build_glycan(SHORT, REGISTRY)


@pytest.fixture(scope="module")
def sheet():
    return build_crystal(
        "cellulose_Ibeta",
        slab((1, 1, 0), 3, 2),
        repeats=2,
        periodic_chain=True,
        up=(1, 1, 0),
        registry=REGISTRY,
    )


def smallest_distance(first, second, matrix):
    """Brute force, over the periodic images of the second set."""
    best = np.inf
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                moved = second + np.array([i, j, k], dtype=float) @ matrix
                delta = first[:, None, :] - moved[None, :, :]
                best = min(best, float(np.sqrt((delta**2).sum(axis=2)).min()))
    return best


def test_copies_keep_the_tolerance_and_the_seed_decides(chain):
    packed = [Packed("chains", (chain,) * 6)]
    one = place(packed, lengths=(30.0, 30.0, 30.0), seed=3)
    again = place(packed, lengths=(30.0, 30.0, 30.0), seed=3)
    other = place(packed, lengths=(30.0, 30.0, 30.0), seed=4)
    assert len(one.systems) == 6 and one.labels == ("chains",) * 6
    assert one.box.periodic == (True, True, True)
    for a, b in zip(one.systems, again.systems):
        assert np.array_equal(a.xyz, b.xyz)
    assert not np.allclose(one.systems[0].xyz, other.systems[0].xyz)
    matrix = one.box.matrix
    found = min(
        smallest_distance(one.systems[i].xyz, one.systems[j].xyz, matrix)
        for i in range(6)
        for j in range(i)
    )
    assert found >= 2.0
    assert one.record["smallest_distance"] == pytest.approx(found)
    # a copy is the body turned and moved, not changed
    assert np.allclose(
        np.linalg.norm(one.systems[2].xyz[0] - one.systems[2].xyz[-1]),
        np.linalg.norm(chain.xyz[0] - chain.xyz[-1]),
    )


def test_pinned_bodies_are_where_they_are_asked(chain):
    marked = int(np.argmax(chain.xyz[:, 2]))
    plain = place([Pinned("a", chain, (10.0, 12.0, 14.0))], lengths=(40.0, 40.0, 40.0)).systems[0]
    centre = (plain.xyz.min(axis=0) + plain.xyz.max(axis=0)) / 2.0
    assert np.allclose(centre, (10.0, 12.0, 14.0))
    over = place(
        [Pinned("a", chain, (10.0, 12.0, 14.0), (180.0, 0.0, 0.0))], lengths=(40.0, 40.0, 40.0)
    ).systems[0]
    assert int(np.argmin(over.xyz[:, 2])) == marked
    assert np.allclose(over.xyz[:, 0], plain.xyz[:, 0])
    middle = place([Pinned("a", chain)], lengths=(40.0, 30.0, 50.0)).systems[0]
    assert np.allclose((middle.xyz.min(axis=0) + middle.xyz.max(axis=0)) / 2.0, (20.0, 15.0, 25.0))


def test_two_sheets_and_chains_between_them(sheet, chain):
    thickness = float(np.ptp(sheet.xyz[:, 2]))
    low, high = 10.0, 10.0 + thickness + 25.0
    parts = [
        Pinned("lower", sheet, (None, None, low)),
        Pinned("upper", sheet, (None, None, high), (180.0, 0.0, 0.0)),
        Packed("chains", (chain,) * 3, Named("between", ("lower", "upper"))),
        Packed("outside", (chain,) * 2, Named("between", ("upper", "lower"))),
    ]
    result = place(parts, lengths=(None, None, high + thickness / 2 + 30.0), seed=1)
    assert np.allclose(result.box.matrix[:2], sheet.box.matrix[:2])
    assert result.labels == ("lower", "upper", "chains", "chains", "chains", "outside", "outside")
    gap = (low + thickness / 2, high - thickness / 2)
    assert free_slice("between", ("lower", "upper"), result.pinned, result.box) == pytest.approx(
        gap
    )
    for system in result.systems[2:5]:
        assert system.xyz[:, 2].min() >= gap[0] and system.xyz[:, 2].max() <= gap[1]
    top = result.box.matrix[2, 2]
    for system in result.systems[5:]:
        z = system.xyz[:, 2]
        assert z.min() >= gap[1] and z.max() <= gap[0] + top
    wrap = free_slice("above", ("upper",), result.pinned, result.box)
    assert wrap == pytest.approx((gap[1] + thickness, low - thickness / 2))
    assert slice_zones(wrap, result.box) == ((wrap[0], top), (0.0, wrap[1]))
    assert free_slice("below", ("upper",), result.pinned, result.box) == pytest.approx(gap)
    matrix = result.box.matrix
    for i in range(len(result.systems)):
        for j in range(i):
            if {i, j} == {0, 1}:
                continue  # 1008 atoms each: checked by the placer; too slow here
            a, b = result.systems[i].xyz, result.systems[j].xyz
            assert smallest_distance(b, a, matrix) >= 2.0


def test_what_is_refused(sheet, chain):
    box = (40.0, 40.0, 40.0)
    with pytest.raises(PlacementError, match=r"b and a overlap.*0\.00 A"):
        place([Pinned("a", chain, (20, 20, 20)), Pinned("b", chain, (20, 20, 20))], lengths=box)
    with pytest.raises(PlacementError, match=r"chains: copy .* found no place.*placed"):
        place([Packed("chains", (chain,) * 40)], lengths=(12.0, 12.0, 24.0), attempts=20)
    with pytest.raises(PlacementError, match="a reaches outside the box along x"):
        place([Pinned("a", chain, (1.0, 20.0, 20.0))], lengths=box)
    with pytest.raises(PlacementError, match="cannot be turned"):
        place([Pinned("a", sheet, rotation=(0.0, 0.0, 90.0))], lengths=(None, None, 60.0))
    with pytest.raises(PlacementError, match="has to be pinned"):
        place([Packed("a", (sheet,))], lengths=box)
    with pytest.raises(PlacementError, match="fixed by a"):
        place([Pinned("a", sheet)], lengths=(30.0, None, 60.0))
    with pytest.raises(PlacementError, match="needs a length along z"):
        place([Pinned("a", sheet)])
    with pytest.raises(PlacementError, match="different names"):
        place([Pinned("a", chain), Pinned("a", chain)], lengths=box)
    with pytest.raises(PlacementError, match="'c', which is not a pinned component"):
        place([Pinned("a", chain), Packed("b", (chain,), Named("above", ("c",)))], lengths=box)
    wider = build_crystal(
        "cellulose_Ibeta", slab((1, 1, 0), 4, 2), repeats=2, periodic_chain=True,
        up=(1, 1, 0), registry=REGISTRY,
    )  # fmt: skip
    with pytest.raises(PlacementError, match="a and b are both periodic along y"):
        place(
            [Pinned("a", sheet, (None, None, 15.0)), Pinned("b", wider, (None, None, 45.0))],
            lengths=(None, None, 60.0),
        )


def test_a_molecule_longer_than_the_box_does_not_meet_itself():
    long = build_glycan("DGlcpb1-4" * 11 + "DGlcpb1-OH", REGISTRY)
    length = float(np.ptp(long.xyz, axis=0).max())
    assert length > 50.0
    # the box is shorter than the chain in every direction: it fits along a diagonal or not at all
    with pytest.raises(PlacementError, match="found no place"):
        place([Packed("long", (long,))], lengths=(14.0, 14.0, 14.0), attempts=50)
    edge = 40.0
    result = place([Packed("long", (long,) * 2)], lengths=(edge, edge, edge), seed=2)
    box = Box(np.diag([edge] * 3))
    for system in result.systems:
        images = [
            np.array([i, j, k], dtype=float) @ box.matrix
            for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)
        ]  # fmt: skip
        for vector in images:
            delta = system.xyz[:, None, :] - (system.xyz + vector)[None, :, :]
            assert float(np.sqrt((delta**2).sum(axis=2)).min()) >= 2.0
