"""Sizes in angstrom, named cross-sections and bundles of crystals."""

import math

import numpy as np
import pytest

from polysacc.build import (
    build_crystal,
    chain_repeat,
    layer_spacing,
    section,
    slab_lengths,
)
from polysacc.cli import main
from polysacc.core.cell import cell_matrix, reciprocal
from polysacc.recipe import (
    RecipeError,
    bundle_points,
    explicit_recipe,
    options,
    parse_recipe,
    preview,
    written_out,
)
from test_crystal import layer_profile

IBETA = "cellulose_Ibeta"


def crystal(**keys):
    return {"type": "crystal", "crystal": IBETA, **keys}


def test_every_named_section_holds_the_chains_it_states(registry):
    found = 0
    for cdef in registry.crystals.values():
        for entry in cdef.sections:
            system = build_crystal(cdef.id, section(cdef.id, entry.id, registry), dp=2)
            assert system.n_chains == entry.chains, (cdef.id, entry.id)
            assert entry.sources
            found += 1
    assert found >= 2


def test_the_hexagonal_fibril_has_the_rows_of_the_published_figure(registry):
    system = build_crystal(IBETA, section(IBETA, "fibril_36_hexagonal", registry), dp=2)
    assert layer_profile(system, registry, IBETA, (1, 0, 0)) == [3, 4, 5, 6, 6, 5, 4, 3]


@pytest.mark.parametrize(
    ("name", "rows"),
    [
        ("fibril_18_hexagonal", [2, 3, 4, 4, 3, 2]),
        ("fibril_18_34443", [3, 4, 4, 4, 3]),
        ("fibril_24_hexagonal", [3, 4, 5, 5, 4, 3]),
    ],
)
def test_the_smaller_fibrils_have_the_sheets_their_definition_states(registry, name, rows):
    system = build_crystal(IBETA, section(IBETA, name, registry), dp=2)
    assert system.n_chains == sum(rows)
    assert layer_profile(system, registry, IBETA, (1, 0, 0)) == rows
    entry = next(e for e in registry.crystal(IBETA).sections if e.id == name)
    assert ", ".join(str(n) for n in rows[:-1]) in entry.layout
    assert entry.sheets is not None and entry.sheets.chains == rows
    source = entry.sources[0]
    if name.startswith("fibril_18"):
        # the numbers of chains are those of a published abstract, quoted in the note
        assert source.doi == "10.1038/s41598-018-32211-w"
        assert "".join(str(n) for n in rows) in source.note
    else:  # laid out in this project, and the source says so
        assert source.doi is None and "Not taken from the literature" in source.note


def test_no_named_section_is_taken_from_another_program(registry):
    for cdef in registry.crystals.values():
        for entry in cdef.sections:
            for source in entry.sources:
                text = " ".join(str(v) for v in source.model_dump().values() if v)
                assert "github.com" not in text and "Builder" not in text


def test_a_section_that_is_not_defined_is_named_with_the_known_ones(registry):
    with pytest.raises(ValueError, match="fibril_36_diamond"):
        section(IBETA, "nothing", registry)


@pytest.mark.parametrize("name", ["cellulose_Ibeta", "cellulose_Ialpha", "cellulose_II"])
def test_layer_spacing_follows_the_lattice(registry, name):
    cell = registry.crystal(name).cell
    recip = reciprocal(cell_matrix(**cell.model_dump()))
    chains_per_cell = len(registry.crystal(name).symmetry)
    for hkl in ((1, 0, 0), (0, 1, 0), (1, 1, 0), (1, -1, 0)):
        plane = 1.0 / float(np.linalg.norm(np.array(hkl, dtype=float) @ recip))
        spacing = layer_spacing(name, hkl, registry)
        # the layers of chains are the lattice planes, or halves of them where the
        # second chain of the cell lies between two planes
        # (the spacing is measured on the chains, which are not exactly on the planes)
        assert min(abs(spacing - plane / n) for n in range(1, chains_per_cell + 1)) < 1e-3


def test_chain_repeat_and_slab_lengths(registry):
    length, residues = chain_repeat(IBETA, registry)
    assert (length, residues) == (pytest.approx(10.38), 2)
    along, plane = slab_lengths(IBETA, (1, 0, 0), registry)
    assert along == pytest.approx(8.201)
    assert plane == pytest.approx(7.784 * math.sin(math.radians(96.55)), abs=1e-3)


def test_sizes_are_rounded_up_to_whole_layers_and_residues(registry):
    step = layer_spacing(IBETA, (1, 1, 0), registry)
    recipe = parse_recipe(
        {
            "structure": crystal(
                faces=[
                    {"hkl": [1, 1, 0], "thickness": 3 * step},  # exactly three layers
                    {"hkl": [1, -1, 0], "thickness": 20.0},
                ],
                length=26.0,
            )
        }
    )
    written, lines = explicit_recipe(recipe, registry)
    structure = written.structure
    assert [face.layers for face in structure.faces] == [3, 4]
    assert all(face.thickness is None for face in structure.faces)
    assert structure.dp == 6 and structure.length is None  # 5.19 A a residue
    assert len(lines) == 3 and "asked for" in lines[0]
    same = parse_recipe(
        {
            "structure": crystal(
                faces=[{"hkl": [1, 1, 0], "layers": 3}, {"hkl": [1, -1, 0], "layers": 4}], dp=6
            )
        }
    )
    assert preview(recipe).system.n_atoms == preview(same).system.n_atoms
    assert "sizes and short forms:" in preview(recipe).log
    assert "sizes and short forms:" not in preview(same).log


def test_a_length_of_infinite_chains_is_whole_cells(registry):
    recipe = parse_recipe(
        {"structure": crystal(supercell={"na": 2, "nb": 2}, length=25.0, periodic_chain=True)}
    )
    written, _ = explicit_recipe(recipe, registry)
    assert written.structure.repeats == 3
    assert preview(recipe).system.box.matrix[2][2] == pytest.approx(3 * 10.38)


def test_a_slab_sized_in_angstrom(registry):
    recipe = parse_recipe(
        {"structure": crystal(slab={"hkl": [1, 1, 0], "span": 30.0, "thickness": 20.0}, repeats=2)}
    )
    slab = explicit_recipe(recipe, registry)[0].structure.slab
    assert (slab.width, slab.layers, slab.span, slab.thickness) == (3, 4, None, None)


def test_a_named_section_in_a_recipe_is_its_faces(registry):
    recipe = parse_recipe({"structure": crystal(section="fibril_36_diamond", dp=2)})
    written = written_out(recipe)
    plain = parse_recipe({"structure": crystal(supercell={"na": 1, "nb": 1}, dp=2)})
    # a recipe without short forms is not touched, and its definitions are not read
    assert written_out(plain.model_copy(update={"definitions": ("not_there",)})).definitions
    assert written.structure.section is None
    assert [(face.hkl, face.layers) for face in written.structure.faces] == [
        ((1, 1, 0), 6),
        ((1, -1, 0), 6),
    ]
    result = preview(recipe)
    assert result.system.n_chains == 36
    assert "cross-section fibril_36_diamond" in result.log
    with pytest.raises(RecipeError, match="no cross-section named"):
        preview(parse_recipe({"structure": crystal(section="nothing", dp=2)}))


@pytest.mark.parametrize(
    ("keys", "message"),
    [
        (
            {"faces": [{"hkl": [1, 1, 0], "layers": 2, "thickness": 9.0}], "dp": 2},
            "layers, thickness",
        ),
        ({"faces": [{"hkl": [1, 1, 0]}], "dp": 2}, "layers, thickness"),
        ({"slab": {"hkl": [1, 1, 0], "width": 2}, "dp": 2}, "layers, thickness"),
        ({"section": "fibril_36_diamond", "supercell": {"na": 1, "nb": 1}, "dp": 2}, "exactly one"),
        ({"section": "fibril_36_diamond", "dp": 2, "length": 9.0}, "dp, repeats, length"),
        ({"section": "fibril_36_diamond", "dp": 2, "periodic_chain": True}, "periodic_chain"),
    ],
)
def test_recipes_that_say_too_much_or_too_little(keys, message):
    with pytest.raises(RecipeError, match=message):
        parse_recipe({"structure": crystal(**keys)})


def test_the_points_of_a_bundle():
    ring = bundle_points(parse_recipe(bundle_recipe(count=7, spacing=40.0)).components[0].bundle)
    distances = sorted(round(math.hypot(x, y), 3) for x, y, _ in ring)
    assert distances == [0.0] + [40.0] * 6
    assert not any(turned for _, _, turned in ring)
    square = bundle_points(
        parse_recipe(bundle_recipe(count=4, spacing=50.0, pattern="square", antiparallel=True))
        .components[0]
        .bundle
    )
    assert sorted((x, y) for x, y, _ in square) == [(-25, -25), (-25, 25), (25, -25), (25, 25)]
    # neighbours along a row and along a column run opposite ways
    turned = {(x, y): flag for x, y, flag in square}
    assert turned[(-25, -25)] == turned[(25, 25)] != turned[(25, -25)] == turned[(-25, 25)]
    row = bundle_points(
        parse_recipe(bundle_recipe(count=3, spacing=10.0, pattern="row", antiparallel=True))
        .components[0]
        .bundle
    )
    assert [(x, y, flag) for x, y, flag in row] == [(-10, 0, False), (0, 0, True), (10, 0, False)]


def bundle_recipe(**bundle):
    return {
        "components": [
            {
                "name": "fibril",
                "structure": crystal(
                    faces=[{"hkl": [1, 1, 0], "layers": 3}, {"hkl": [1, -1, 0], "layers": 3}],
                    repeats=1,
                    periodic_chain=True,
                ),
                "bundle": bundle,
            }
        ]
    }


def test_a_bundle_is_pinned_components(registry):
    recipe = parse_recipe(bundle_recipe(count=4, spacing=40.0, pattern="square", antiparallel=True))
    written, lines = explicit_recipe(recipe, registry)
    assert [c.name for c in written.components] == [f"fibril_{n}" for n in (1, 2, 3, 4)]
    assert all(c.bundle is None and c.place.pinned is not None for c in written.components)
    assert sum(c.place.pinned.rotation == (180.0, 0.0, 0.0) for c in written.components) == 2
    assert "2 of them turned over" in lines[-1]
    result = preview(recipe)
    assert result.system.n_chains == 4 * 9
    centres = np.array([entry["centres"][0] for entry in result.summary()["components"]])
    gaps = sorted(
        float(np.linalg.norm(a - b)) for i, a in enumerate(centres) for b in centres[i + 1 :]
    )
    assert gaps[:4] == pytest.approx([40.0] * 4, abs=1e-3)
    # the chains stay bonded to their own images, also in the crystals turned over
    single = preview(
        parse_recipe({"structure": bundle_recipe()["components"][0]["structure"]})
    ).system
    assert len(result.system.bonds) == 4 * len(single.bonds)
    assert result.system.bond_lengths().max() < 1.7


def test_crystals_of_a_bundle_that_touch_are_refused():
    with pytest.raises(ValueError, match="overlap"):
        preview(parse_recipe(bundle_recipe(count=2, spacing=5.0, pattern="row")))


def test_what_a_bundle_cannot_be_combined_with(registry):
    data = bundle_recipe(count=2, spacing=40.0)
    for change, message in (
        ({"copies": 2}, "leave out copies and place"),
        ({"place": {"pinned": {}}}, "leave out copies and place"),
    ):
        with pytest.raises(RecipeError, match=message):
            parse_recipe({"components": [{**data["components"][0], **change}]})
    chain = {"name": "c", "structure": {"type": "chain", "sequence": "DGlcpb1-4DGlcpb1-OH"}}
    with pytest.raises(RecipeError, match="made of crystals"):
        parse_recipe({"components": [{**chain, "bundle": {"count": 2, "spacing": 9.0}}]})
    clash = {**data["components"][0], "bundle": None, "name": "fibril_2"}
    with pytest.raises(RecipeError, match="same name"):
        parse_recipe({"components": [data["components"][0], clash]})
    boxed = parse_recipe({**data, "box": {"x": 200.0}})
    with pytest.raises(RecipeError, match="needs center"):
        explicit_recipe(boxed, registry)
    data["components"][0]["bundle"]["center"] = [100.0, 60.0]
    placed = preview(parse_recipe({**data, "box": {"x": 200.0, "y": 120.0}}))
    centres = np.array([e["centres"][0] for e in placed.summary()["components"]])
    assert centres[:, :2].mean(axis=0) == pytest.approx([100.0, 60.0], abs=1e-3)


def test_a_region_may_name_a_crystal_of_a_bundle():
    data = bundle_recipe(count=2, spacing=40.0, pattern="row")
    data["solvate"] = {"within": {"above": "fibril_2"}}
    assert parse_recipe(data).solvate.within.above == "fibril_2"


def test_the_options_list_the_sections_for_a_form():
    sections = options()["crystals"][IBETA]["sections"]
    assert {entry["id"] for entry in sections} == {
        "fibril_36_hexagonal",
        "fibril_36_diamond",
        "fibril_18_hexagonal",
        "fibril_18_34443",
        "fibril_24_hexagonal",
    }
    assert sections[0]["faces"][0] == [1, 0, 0, 8] and sections[0]["sheets"] is None
    by_id = {entry["id"]: entry for entry in sections}
    assert by_id["fibril_18_34443"]["sheets"] == {
        "hkl": [1, 0, 0],
        "chains": [3, 4, 4, 4, 3],
        "shift": [],
    }
    assert by_id["fibril_18_34443"]["faces"] == []


def test_sizes_sections_and_bundles_on_the_command_line(tmp_path, capsys):
    common = ["build", "crystal", IBETA, "-p", str(tmp_path), "--dry-run"]
    assert main([*common, "--face", "1", "1", "0", "30A", "--face", "1", "-1", "0", "4",
                 "--length", "40", "--periodic-chain"]) == 0  # fmt: skip
    out = capsys.readouterr().out
    assert "6 layers of 5.314 A" in out and "4 cells of 10.380 A" in out
    assert main([*common, "--slab", "1", "1", "0", "30A", "20A", "--repeats", "2"]) == 0
    assert "3 cells of 11.934 A" in capsys.readouterr().out
    assert main([*common, "--section", "fibril_36_hexagonal", "--dp", "4", "--bundle", "7",
                 "60", "--antiparallel"]) == 0  # fmt: skip
    assert "bundle crystal: 7 crystals, hexagonal" in capsys.readouterr().out
    # a size may be written in nanometres, and so may every length
    assert main([*common, "--face", "1", "1", "0", "3nm", "--face", "1", "-1", "0", "4",
                 "--length", "4nm", "--periodic-chain", "--padding", "1.2nm"]) == 0  # fmt: skip
    out = capsys.readouterr().out
    assert "6 layers of 5.314 A" in out and "4 cells of 10.380 A" in out
    assert main([*common, "--section", "fibril_18_hexagonal", "--dp", "4", "--bundle", "4",
                 "4.8nm", "--bundle-pattern", "square"]) == 0  # fmt: skip
    assert "48 A from centre to centre" in capsys.readouterr().out
    assert main([*common, "--face", "1", "1", "0", "3.5", "--dp", "4"]) != 0  # a count is whole
    capsys.readouterr()
    with pytest.raises(SystemExit):
        main([*common, "--face", "1", "1", "0", "4", "--dp", "4", "--padding", "1mm"])
    assert "not a length" in capsys.readouterr().err
    assert main([*common, "--face", "1", "1", "0", "3x", "--dp", "4"]) != 0
    assert "35A" in capsys.readouterr().err
    assert main(["list", "crystal cross-sections"]) == 0
    assert "fibril_36_hexagonal" in capsys.readouterr().out
