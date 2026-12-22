"""Glucosamine (CGenFF atom types) and L-arabinofuranose (a five-membered ring)."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

from polysacc.build import build_glycan, find_linkage
from polysacc.build.glycan import SequenceError, _ring_sense
from polysacc.chem import Counterions, add_end_group, functionalize
from polysacc.core.geometry import angle
from polysacc.defs.orientation import site_orientation
from polysacc.ff import IncompleteTopologyError, assign, forcefield_directory, load_forcefield

REPO = Path(__file__).resolve().parents[1]
REAL = {
    "charmm36": REPO / "reference/forcefields/charmm36/toppar",
    "glycam06": REPO / "reference/forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14",
}


def _forcefield(key, registry):
    if not (forcefield_directory(key) or REAL[key].is_dir()):
        pytest.skip("the force-field files are not here")
    return load_forcefield(key, REAL[key], registry=registry)


def _xyz(residue):
    return {n: np.array(v, dtype=float) for n, v in residue.template.coordinates.items()}


def _handed(xyz, centre, arms):
    return float(np.sign(np.linalg.det(np.array([xyz[a] - xyz[centre] for a in arms]))))


# ---------------------------------------------------------------- glucosamine
def test_glucosamine_templates(registry):
    glucose = _xyz(registry.residue("bDGlcp"))
    for key, hydrogens, charge in (
        ("bDGlcpN", ("HN1", "HN2", "HN3"), 1),
        ("aDGlcpN", ("HN1", "HN2", "HN3"), 1),
        ("bDGlcpN0", ("HN1", "HN2"), 0),
    ):
        residue = registry.residue(key)
        xyz = _xyz(residue)
        assert residue.charge == charge and "O2" not in residue.sites
        assert set(residue.sites) == {"O1", "O3", "O4", "O6"}
        if charge:
            assert residue.charged_atoms == ["N", *hydrogens]
        # the nitrogen stands where O2 of glucose stands
        ring = ("C1", "C3")
        assert _handed(xyz, "C2", ("N", *ring)) == _handed(glucose, "C2", ("O2", *ring))
        # the hydrogens of the nitrogen are apart, at ordinary lengths and angles
        for hydrogen in hydrogens:
            assert 0.95 < np.linalg.norm(xyz[hydrogen] - xyz["N"]) < 1.06
            assert 104.0 < angle(xyz["C2"], xyz["N"], xyz[hydrogen]) < 114.0
        for n, first in enumerate(hydrogens):
            for second in hydrogens[n + 1 :]:
                assert 104.0 < angle(xyz[first], xyz["N"], xyz[second]) < 114.0
        assert "glycam06" not in residue.forcefields
    assert site_orientation(registry.residue("aDGlcpN"), "O1") == "axial"


def test_chitosan_has_a_complete_topology_and_counterions(registry):
    forcefield = _forcefield("charmm36", registry)
    assert "par_all36_cgenff.prm" in [entry.name for entry in forcefield.files]
    sequence = "{DGlcpNb1-4}3DGlcpN0b1-4DGlcpNAcb1-4DGlcpNb1-OH"
    chitosan = build_glycan(sequence, registry)
    _, topology = assign(chitosan, forcefield, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(4.0, abs=1e-6)
    names = chitosan.names[chitosan.resindex == 0].tolist()
    types = dict(zip(names, topology.types[: len(names)], strict=True))
    assert types["N"] == "NG3P3" and types["HN2"] == "HGP2"
    neutral = build_glycan("DGlcpN0b1-OH", registry)
    _, topology = assign(neutral, forcefield, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-6)
    assert "NG321" in set(topology.types)
    # an anion for each ammonium group
    with_ions, report = functionalize(
        chitosan, [], seed=0, registry=registry, counterions=Counterions("chloride")
    )
    assert int(np.sum(with_ions.res_defs == "chloride")) == 4
    assert report.net_charge == 0
    # GLYCAM06j-1 has no glucosamine unit: refused, not approximated
    with pytest.raises(IncompleteTopologyError, match="no entry for force field glycam06"):
        assign(chitosan, _forcefield("glycam06", registry), registry=registry)


# ----------------------------------------------------------- arabinofuranose
def test_arabinofuranose_templates(registry):
    alpha, beta = registry.residue("aLAraf"), registry.residue("bLAraf")
    for residue in (alpha, beta):
        assert residue.ring == ["C1", "C2", "C3", "C4", "O4"]
        assert set(residue.sites) == {"O1", "O2", "O3", "O5"}
        xyz = _xyz(residue)
        for a, b in residue.bonds:
            assert 0.9 < np.linalg.norm(xyz[a] - xyz[b]) < 1.6, (residue.id, a, b)
        assert _ring_sense(residue) == -1.0  # an L sugar
        assert site_orientation(residue, "O5") == "exocyclic"
        assert site_orientation(residue, "O2") == "ring"
    # the two anomers differ at C1 and nowhere else
    one, other = _xyz(alpha), _xyz(beta)
    centres = {
        "C1": ("O4", "C2", "O1"),
        "C2": ("C1", "C3", "O2"),
        "C3": ("C2", "C4", "O3"),
        "C4": ("C3", "O4", "C5"),
    }
    differ = {c for c, arms in centres.items() if _handed(one, c, arms) != _handed(other, c, arms)}
    assert differ == {"C1"}
    # alpha: O1 on the other side of the ring than C5, as in every alpha-furanose
    assert site_orientation(alpha, "O1") == "trans" and site_orientation(beta, "O1") == "cis"
    # arabinose: O2 and O3 on opposite sides of the ring, O3 and C5 on opposite sides
    points = np.array([one[name] for name in alpha.ring])
    normal = np.linalg.svd(points - points.mean(axis=0))[2][2]
    side = {
        name: float(np.sign((one[name] - one[carbon]) @ normal))
        for name, carbon in (("O2", "C2"), ("O3", "C3"), ("C5", "C4"))
    }
    assert side["O2"] != side["O3"] and side["O3"] != side["C5"]
    assert alpha.forcefields["glycam06"].residue == "aD"
    assert beta.forcefields["glycam06"].residue == "aU"


def test_linkages_from_a_furanose(registry):
    arabinose, xylose = registry.residue("aLAraf"), registry.residue("bDXylp")
    assert find_linkage(registry, arabinose, xylose, "O3").id == "f13_tr_eq"
    assert find_linkage(registry, arabinose, xylose, "O2").id == "f12_tr_eq"
    assert find_linkage(registry, arabinose, arabinose, "O5").id == "f15_tr_ex"
    assert registry.linkage("f13_tr_eq").forcefields["charmm36"].patch == "FP13AB"
    assert registry.linkage("f15_tr_ex").geometry.phi_ref == "O4"
    # no definition for a ring carbon of a furanose as the acceptor
    with pytest.raises(SequenceError, match=r"to O3 of aLAraf \(ring\)"):
        find_linkage(registry, arabinose, arabinose, "O3")
    with pytest.raises(SequenceError, match="0 linkage definitions"):
        build_glycan("DXylpb1-5LArafa1-OH", registry)


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_arabinoxylan_and_arabinan_topologies(registry, forcefield_id):
    forcefield = _forcefield(forcefield_id, registry)
    arabinoxylan = build_glycan(
        "{DXylpb1-4}2[LArafa1-3]DXylpb1-4[LArafa1-2][LArafa1-3]DXylpb1-4DXylpb1-OH", registry
    )
    assert arabinoxylan.provenance["closest_contact"] > 2.0
    _, topology = assign(arabinoxylan, forcefield, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-6)
    arabinan = build_glycan("{LArafa1-5}5LArafa1-OH", registry)
    system, topology = assign(arabinan, forcefield, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-6)
    names = system.names[system.resindex == 0].tolist()
    types = dict(zip(names, topology.types[: len(names)], strict=True))
    if forcefield_id == "charmm36":
        assert types["C1"] == "CC3152" and types["O4"] == "OC3C51"
    else:
        assert types["C1"] == "Cg" and types["O4"] == "Os"
    # the anomeric carbon keeps its configuration when the residue is linked
    xyz = dict(zip(names, system.xyz[system.resindex == 0], strict=True))
    template = _xyz(registry.residue("aLAraf"))
    arms = ("O4", "C2", "H1")
    assert _handed(xyz, "C1", arms) == _handed(template, "C1", arms)


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_a_modification_on_a_furanose_is_refused(registry, forcefield_id):
    """The patches and units of the modifications are those of pyranoses."""
    forcefield = _forcefield(forcefield_id, registry)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        glycoside = add_end_group(build_glycan("LArafa1-OME", registry), registry)
    with pytest.raises(IncompleteTopologyError, match="is on a 5-membered ring"):
        assign(glycoside, forcefield, registry=registry)
