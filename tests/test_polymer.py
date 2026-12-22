"""The sequence generator: backbone units, their arrangement, side chains."""

from __future__ import annotations

import itertools
import warnings
from pathlib import Path

import pytest

from polysacc.build import (
    Polymer,
    PolymerError,
    TorsionSearch,
    build_glycan,
    format_sequence,
    generate,
    parse_fragment,
    parse_sequence,
)
from polysacc.build.glycan import SequenceError
from polysacc.defs.models import BackboneUnit, BranchDef
from polysacc.ff import assign, forcefield_directory, load_forcefield
from polysacc.recipe import catalog, generate_sequence, options, parse_recipe, run

REPO = Path(__file__).resolve().parents[1]
REAL = {
    "charmm36": REPO / "reference/forcefields/charmm36/toppar",
    "glycam06": REPO / "reference/forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14",
}
GLC6 = (BackboneUnit(unit="DGlcpa1-6"),)
MAN = (BackboneUnit(unit="DManpb1-4"),)


@pytest.mark.parametrize(
    "text",
    [
        "DGlcpb1-4DGlcpb1-OH",
        "DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OME",
        "DGlcpa1-6[{DGlcpa1-4}4]DGlcpa1-4{DGlcpa1-4}3DGlcpa1-OH",
        "[DXylpa1-6]DGlcpb1-4[LFucpa1-2DGalpb1-2DXylpa1-6]DGlcpb1-4DGlcpb1-OH",
    ],
)
def test_a_sequence_written_out_reads_back_the_same(registry, text):
    units = parse_sequence(text, registry)
    written = format_sequence(units)
    assert parse_sequence(written, registry) == units
    # and what is written is stable
    assert format_sequence(parse_sequence(written, registry)) == written


def test_runs_of_one_residue_are_written_short(registry):
    units = parse_sequence("{DGlcpb1-4}9DGlcpb1-OH", registry)
    assert format_sequence(units) == "{DGlcpb1-4}9DGlcpb1-OH"


def test_a_part_of_a_sequence(registry):
    units = parse_fragment("[DXylpa1-6]DGlcpb1-4", registry)
    assert [u.residue for u in units] == ["aDXylp", "bDGlcp"]
    assert units[-1].parent is None and units[-1].site == "O4"
    with pytest.raises(SequenceError, match="ends with a residue"):
        parse_fragment("DGlcpb1-OH", registry)


def test_linear_chain_and_ending(registry):
    made = generate(Polymer(GLC6, 12, end="OME"), registry)
    assert made.sequence == "{DGlcpa1-6}11DGlcpa1-OME"
    assert made.record["residues"] == 12 and made.record["branch_points"] == 0


def test_the_same_seed_gives_the_same_sequence(registry):
    branch = BranchDef(link="DGlcpa1-3", extension="DGlcpa1-6", length=(1, 3), fraction=0.2)
    one = generate(Polymer(GLC6, 40, branches=(branch,), seed=11), registry)
    again = generate(Polymer(GLC6, 40, branches=(branch,), seed=11), registry)
    other = generate(Polymer(GLC6, 40, branches=(branch,), seed=12), registry)
    assert one.sequence == again.sequence != other.sequence
    placed = one.record["branches"][0]
    assert placed["placed"] == 8 and placed["can_carry"] == 40 and placed["fraction"] == 0.2
    assert 1 <= placed["lengths"][0] <= placed["lengths"][1] <= 3
    # the record agrees with the sequence
    units = parse_sequence(one.sequence, registry)
    assert len(units) == one.record["residues"] == 40 + placed["residues"]
    on_o3 = [u for u in units if u.site == "O3"]
    assert len(on_o3) == 8 == one.record["branch_points"]


def test_mixed_units_follow_their_shares(registry):
    units = (BackboneUnit(unit="DManpb1-4", share=1.6), BackboneUnit(unit="DGlcpb1-4"))
    made = generate(Polymer(units, 26, seed=3), registry)
    assert made.record["composition"] == {"bDGlcp": 10, "bDManp": 16}
    in_turn = generate(Polymer(units, 6, arrangement="alternating"), registry)
    assert in_turn.sequence == "DManpb1-4DGlcpb1-4DManpb1-4DGlcpb1-4DManpb1-4DGlcpb1-OH"


def test_blocks(registry):
    units = (
        BackboneUnit(unit="LGulpAa1-4", share=2, block=4),
        BackboneUnit(unit="DManpAb1-4", share=1),
    )
    made = generate(Polymer(units, 12, arrangement="blocks", block_length=2), registry)
    assert made.sequence == "{LGulpAa1-4}4{DManpAb1-4}2{LGulpAa1-4}4DManpAb1-4DManpAb1-OH"


def test_exact_positions_uniform_pattern_and_spacing(registry):
    exact = BranchDef(link="DGalpa1-6", positions=(2, 5))
    made = generate(Polymer(MAN, 6, branches=(exact,)), registry)
    assert made.sequence == ("DManpb1-4[DGalpa1-6]{DManpb1-4}3[DGalpa1-6]DManpb1-4DManpb1-OH")
    even = BranchDef(link="DGalpa1-6", fraction=0.5, pattern="uniform")
    made = generate(Polymer(MAN, 8, branches=(even,)), registry)
    carriers = [u.parent for u in parse_sequence(made.sequence, registry) if u.site == "O6"]
    assert len(carriers) == 4
    apart = BranchDef(link="DGalpa1-6", count=3, spacing=2)
    made = generate(Polymer(MAN, 12, branches=(apart,), seed=5), registry)
    units = parse_sequence(made.sequence, registry)
    backbone = [n for n, u in enumerate(units) if u.residue == "bDManp"]
    marks = sorted(backbone.index(u.parent) for u in units if u.site == "O6")
    assert len(marks) == 3 and all(b - a > 2 for a, b in itertools.pairwise(marks))
    with pytest.raises(PolymerError, match=r"only \d of 6 side chains fit"):
        generate(Polymer(MAN, 12, branches=(apart.model_copy(update={"count": 6}),)), registry)


def test_branches_on_branches(registry):
    branch = BranchDef(
        link="DGlcpa1-6", extension="DGlcpa1-4", length=10, fraction=0.2, generations=3
    )
    made = generate(Polymer((BackboneUnit(unit="DGlcpa1-4"),), 10, branches=(branch,)), registry)
    by_generation = [entry["placed"] for entry in made.record["branches"]]
    assert by_generation == [2, 4, 8]
    assert made.record["residues"] == 10 + 140
    assert made.record["degree_of_branching"] == round(14 / 150, 4)


def test_only_residues_with_the_position_free_can_carry(registry):
    # xylose has no position 6, and a position that the backbone uses is taken
    on_xylan = BranchDef(link="DGalpa1-6", count=1)
    with pytest.raises(PolymerError, match="0 residues can carry"):
        generate(Polymer((BackboneUnit(unit="DXylpb1-4"),), 5, branches=(on_xylan,)), registry)
    taken = BranchDef(link="DGalpa1-4", positions=(3,))
    with pytest.raises(PolymerError, match="position 4 is missing or taken"):
        generate(Polymer(MAN, 5, branches=(taken,)), registry)
    mixed = (BackboneUnit(unit="DManpb1-4"), BackboneUnit(unit="DGlcpb1-4"))
    only = BranchDef(link="DGalpa1-6", fraction=1.0, on=("bDManp",))
    made = generate(Polymer(mixed, 8, arrangement="alternating", branches=(only,)), registry)
    assert made.record["branches"][0]["can_carry"] == 4
    assert made.record["composition"]["aDGalp"] == 4


def test_what_cannot_be_read_is_refused(registry):
    with pytest.raises(PolymerError, match="backbone unit"):
        generate(Polymer((BackboneUnit(unit="DGlcpa1-OH"),), 3), registry)
    with pytest.raises(PolymerError, match="no residue"):
        generate(Polymer((BackboneUnit(unit="DAbcpa1-4"),), 3), registry)
    with pytest.raises(ValueError, match="exactly one of"):
        BranchDef(link="DGlcpa1-3")
    with pytest.raises(ValueError, match="needs an extension"):
        BranchDef(link="DGlcpa1-3", length=3, count=1)


def test_named_polysaccharides_build_with_complete_topologies(registry):
    """Every definition gives a sequence that builds, and a topology with
    whole charge in each force field that has its residues."""
    forcefields = {}
    for key, directory in REAL.items():
        if not (forcefield_directory(key) or directory.is_dir()):
            pytest.skip("the force-field files are not here")
        forcefields[key] = load_forcefield(key, directory, registry=registry)
    assert len(registry.polysaccharides) >= 13
    for key, definition in registry.polysaccharides.items():
        recipe = parse_recipe({"structure": {"type": "polymer", "polysaccharide": key}})
        made = generate_sequence(recipe, registry)
        search = definition.torsion_search
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            system = build_glycan(
                made.sequence,
                registry,
                search=None if search is None else TorsionSearch(search.step, search.clearance),
            )
        assert system.n_residues == made.record["residues"], key
        for name, forcefield in forcefields.items():
            if name == "glycam06" and key.startswith("alginate"):
                continue  # no GLYCAM06j-1 units for mannuronate and guluronate
            _, topology = assign(system, forcefield, registry=registry)
            assert topology.complete, (key, name)
            assert abs(topology.net_charge - round(topology.net_charge)) < 1e-6, (key, name)


def test_numbers_of_the_named_polysaccharides(registry):
    """The definitions come out at the published numbers they cite."""

    def record(key, **given):
        structure = {"type": "polymer", "polysaccharide": key, **given}
        return generate_sequence(parse_recipe({"structure": structure}), registry).record

    dextran = record("dextran")
    assert dextran["branches"][0]["fraction"] == 0.05  # 5 % alpha-1,3 branch linkages
    glycogen = record("glycogen")
    assert glycogen["residues"] == 195 and glycogen["branch_points"] == 14
    assert 0.07 <= glycogen["degree_of_branching"] <= 0.10
    amylopectin = record("amylopectin")
    assert 0.035 <= amylopectin["degree_of_branching"] <= 0.05
    guar = record("guar_galactomannan")["composition"]
    assert guar["bDManp"] == 2 * guar["aDGalp"]
    carob = record("locust_bean_galactomannan")["composition"]
    assert carob["bDManp"] == 4 * carob["aDGalp"]
    alginate = record("alginate_l_hyperborea", length=100)["composition"]
    assert alginate == {"aLGulpA": 67, "bDManpA": 33}
    konjac = record("konjac_glucomannan", length=130)["composition"]
    assert konjac == {"bDGlcp": 50, "bDManp": 80}
    assert record("glucuronoxylan")["composition"] == {"aDGlcpA": 5, "bDXylp": 50}
    assert record("pullulan", length=4)["sequence"] == (
        "DGlcpa1-4DGlcpa1-4DGlcpa1-6" * 3 + "DGlcpa1-4DGlcpa1-4DGlcpa1-OH"
    ).replace("DGlcpa1-4DGlcpa1-4", "{DGlcpa1-4}2")


def test_polymer_recipe(tmp_path, registry):
    data = {
        "name": "dextran",
        "seed": 4,
        "structure": {"type": "polymer", "polysaccharide": "dextran", "length": 30},
        "output": str(tmp_path),
    }
    recipe = parse_recipe(data)
    dry = run(recipe, dry_run=True)
    assert "polymer: dextran, sequence written with seed 4" in dry.log
    result = run(recipe)
    log = result.log
    assert "polysaccharide dextran: Cifuente" in log and "torsion search:" in log
    sequence = generate_sequence(recipe, registry).sequence
    assert f"  sequence: {sequence}" in log
    # the sequence in the log, built as a chain, is the same structure
    chain = parse_recipe(
        {
            "name": "again",
            "structure": {"type": "chain", "sequence": sequence, "torsion_search": {}},
            "output": str(tmp_path),
        }
    )
    run(chain)
    first = (tmp_path / "dextran.pdb").read_text().splitlines()
    second = (tmp_path / "again.pdb").read_text().splitlines()
    assert [line for line in first if line.startswith("ATOM")] == [
        line for line in second if line.startswith("ATOM")
    ]
    # the recipe's own values replace those of the definition
    own = parse_recipe(
        {"structure": {**data["structure"], "branches": [], "end": "OME"}, "seed": 4}
    )
    assert generate_sequence(own, registry).sequence == "{DGlcpa1-6}29DGlcpa1-OME"
    with pytest.raises(ValueError, match="no polysaccharide 'starch'"):
        generate_sequence(
            parse_recipe({"structure": {"type": "polymer", "polysaccharide": "starch"}}), registry
        )
    with pytest.raises(ValueError, match="needs a polysaccharide, or backbone and length"):
        parse_recipe({"structure": {"type": "polymer", "length": 5}})


def test_listing_and_form_options():
    listing = catalog()
    assert any(line.startswith("dextran: Dextran") for line in listing["polysaccharides"])
    offered = options()
    assert offered["residues"]["aLFucp"]["token"] == "LFucpa"
    assert "6" not in offered["residues"]["bDXylp"]["positions"]
    dextran = offered["polysaccharides"]["dextran"]
    assert dextran["values"]["branches"][0]["fraction"] == 0.05 and dextran["sources"]


def test_command_line(tmp_path, capsys):
    from polysacc.cli import main

    def cli(*arguments: object) -> int:
        return main([str(argument) for argument in arguments])

    assert cli("build", "polymer", "dextran", "--length", 30, "--seed", 10, "--sequence-only") == 0
    out = capsys.readouterr().out
    assert "{DGlcpa1-6}7[DGlcpa1-6DGlcpa1-3]" in out and "2 branch points" in out
    assert not list(tmp_path.iterdir())
    branched = tmp_path / "branched"
    assert cli("build", "polymer", "--unit", "DXylpb1-4", "--length", 24,
               "--branch", "link=LArafa1-3,fraction=0.25,pattern=uniform",
               "--branch", "link=LArafa1-2,count=2", "--seed", 11, "-p", branched) == 0  # fmt: skip
    log = (branched / "system.log").read_text()
    assert "32 residues, 24 backbone units (24 residues), 8 branch points" in log
    # counterions for residues that carry a charge themselves
    charged = tmp_path / "charged"
    assert cli("build", "polymer", "--unit", "DGlcpNb1-4:2", "--unit", "DGlcpN0b1-4:3",
               "--length", 10, "--counterion", "chloride", "-p", charged) == 0  # fmt: skip
    assert "counterions {'chloride': 4}, net charge +0" in (charged / "system.log").read_text()
    capsys.readouterr()
    assert cli("build", "polymer", "--length", 5, "-p", tmp_path / "none") == 2
    assert "needs a polysaccharide, or backbone and length" in capsys.readouterr().err
    assert cli("build", "polymer", "starch", "-p", tmp_path / "none") == 2
    assert "no polysaccharide 'starch'" in capsys.readouterr().err
