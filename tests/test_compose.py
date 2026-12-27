"""Recipes that describe a system of several components."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pytest

from polysacc.recipe import (
    RecipeError,
    component_recipe,
    expand,
    format_recipe,
    parse_recipe,
    preview,
    run,
)

CHARMM36 = Path(__file__).resolve().parents[1] / "reference/forcefields/charmm36/toppar"
SLAB = {
    "type": "crystal",
    "crystal": "cellulose_Ibeta",
    "slab": {"hkl": [1, 1, 0], "width": 3, "layers": 2},
    "repeats": 2,
    "periodic_chain": True,
}
SULFATE = {
    "steps": [{"modification": "sulfate", "fraction": 0.5, "positions": ["O6"],
               "faces": [[1, 1, 0]]}],
}  # fmt: skip
SHORT = {"type": "chain", "sequence": "DGlcpb1-4DGlcpb1-4DGlcpb1-OH"}
COIL = {"type": "chain", "sequence": "{DGlcpb1-4}7DGlcpb1-OH", "coil": {"spread": 40.0}}
SLABS = {
    "name": "pair",
    "seed": 3,
    "components": [
        {
            "name": "lower",
            "structure": SLAB,
            "functionalize": SULFATE,
            "place": {"pinned": {"position": [None, None, 10.0]}},
        },
        {
            "name": "upper",
            "structure": SLAB,
            "functionalize": SULFATE,
            "place": {"pinned": {"position": [None, None, 50.0], "rotation": [180, 0, 0]}},
        },
        {
            "name": "chains",
            "structure": SHORT,
            "copies": 2,
            "place": {"region": {"between": ["lower", "upper"]}},
        },
    ],
    "box": {"z": 70.0},
    "solvate": {"within": {"between": ["lower", "upper"]}},
    "ions": {"neutralize": True},
}
SOLUTION = {
    "name": "solution",
    "seed": 5,
    "components": [
        {
            "name": "coil",
            "structure": COIL,
            "functionalize": {"steps": [{"modification": "carboxylate", "fraction": 0.5}]},
            "copies": 3,
        }
    ],
    "box": {"x": 40.0, "y": 40.0, "z": 40.0},
    "solvate": {},
    "ions": {"neutralize": True, "salt": {"count": 2}},
}


def digests(directory: Path) -> dict[str, str]:
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(directory.iterdir())
        if path.suffix != ".log"
    }


def edited(data: dict, **changes) -> dict:
    return {**data, **changes}


def test_the_sketch_of_the_design_is_a_recipe():
    recipe = parse_recipe(SLABS)
    assert [c.name for c in recipe.components] == ["lower", "upper", "chains"]
    assert recipe.structure is None
    again = parse_recipe(recipe.to_dict())
    assert again == recipe
    assert "type: crystal" in format_recipe(recipe)
    single = component_recipe(recipe, 2, copy=0)
    assert single.seed == 3 and single.structure.type == "chain" and not single.components
    assert component_recipe(recipe, 2, copy=1).seed != 3
    with pytest.raises(RecipeError, match="system of components"):
        _ = recipe.one


@pytest.mark.parametrize(
    ("data", "message"),
    [
        ({"name": "x"}, "either one structure"),
        (edited(SLABS, structure=SHORT), "either one structure"),
        (edited(SLABS, cell={"z": 50.0}), "cell belongs to a recipe with one structure"),
        (edited(SLABS, functionalize=SULFATE), "functionalize belongs to a recipe with one"),
        (edited(SLABS, solvate={"region": "above"}), "use solvate.within"),
        (edited(SLABS, solvate={"within": {"above": "chains"}}), "'chains', which is not a pinned"),
        (edited(SLABS, solvate=None), "ions needs solvate"),
        (edited(SOLUTION, components=SOLUTION["components"] * 2), "same name"),
        (
            edited(SOLUTION, components=[{"name": "a", "structure": SHORT, "copies": 2,
                                          "place": {"pinned": {}}}]),
            "a pinned component is one copy",
        ),
        (
            edited(SOLUTION, components=[{"name": "a", "structure": SHORT,
                                          "place": {"pinned": {}, "region": {"z": [1, 2]}}}]),
            "pinned or placed in a region, not both",
        ),
        (
            edited(SOLUTION, components=[{"name": "a", "structure": SHORT,
                                          "place": {"region": {"z": [1, 2], "above": "b"}}}]),
            "exactly one of",
        ),
        ({"name": "x", "structure": SHORT, "box": {"z": 5.0}}, "box belongs to a system"),
        (
            {"name": "x", "structure": SHORT, "solvate": {"within": {"z": [1, 2]}}},
            "solvate.within belongs to a system",
        ),
        (edited(SOLUTION, ions={"salt": {}}), "exactly one of: concentration, count"),
    ],
)  # fmt: skip
def test_what_a_composed_recipe_may_not_say(data, message):
    with pytest.raises(RecipeError, match=message):
        parse_recipe(data)


def test_unknown_names_in_components_are_reported(tmp_path):
    data = edited(
        SOLUTION,
        components=[
            {
                "name": "a",
                "structure": {"type": "crystal", "crystal": "nothing", "dp": 2,
                              "supercell": {"na": 1, "nb": 1}},
                "functionalize": {"steps": [{"modification": "glitter", "ds": 0.1}]},
            }
        ],
        ions={"salt": {"cation": "gold", "count": 1}},
    )  # fmt: skip
    with pytest.raises(RecipeError) as caught:
        run(parse_recipe(data), tmp_path)
    for part in (
        "components.0.structure: no crystal 'nothing'",
        "components.0.functionalize.steps.0: no modification 'glitter'",
        "ions: no ion 'gold'",
    ):
        assert part in str(caught.value)


def test_slabs_that_enclose_chains_water_and_ions(tmp_path):
    recipe = parse_recipe(SLABS)
    result = run(recipe, tmp_path / "a")
    system = result.system
    assert result.formal_charge == 0 and result.warnings == []
    names = [entry["name"] for entry in result.components]
    assert names == ["lower", "upper", "chains"]
    lower, upper, chains = result.components
    assert lower["placement"] == "pinned" and chains["copies"] == 2
    assert lower["formal_charge"] == upper["formal_charge"] == -lower["substituents"] < 0
    assert chains["atoms"] == 2 * 66
    assert lower["centres"][0][2] == pytest.approx(10.0)
    assert system.box.periodic == (True, True, True)
    assert system.box.matrix[2, 2] == pytest.approx(70.0)
    # the upper slab is turned over: its sulfate groups look down, those of the lower up
    sulfur = system.xyz[system.elements == "S"][:, 2]
    assert len(sulfur) == 2 * lower["substituents"]
    assert set(np.round(sulfur, 0) > 30) == {True, False}
    assert sulfur[sulfur < 30].min() > 10.0 and sulfur[sulfur > 30].max() < 50.0
    # water and ions are in the gap only
    low = system.xyz[: lower["atoms"], 2].max()
    high = system.xyz[lower["atoms"] : 2 * lower["atoms"], 2].min()
    rest = system.xyz[2 * lower["atoms"] :, 2]
    assert rest.min() > low - 1.5 and rest.max() < high + 1.5
    assert int((system.res_defs == "sodium").sum()) == 2 * lower["substituents"]
    assert system.provenance["placement"]["smallest_distance"] >= 2.0
    for part in (
        "component lower (pinned):",
        "component chains (2 placed at random):",
        "placement: every component is a rigid body",
        "the solvent is in the region chosen",
        "to bring the charge of",
        "doi:10.1002/jcc.21224",
    ):
        assert part in result.log
    assert (
        (tmp_path / "a" / "pair_functionalization.json").read_text().startswith('{\n "components"')
    )
    run(recipe, tmp_path / "b")
    assert digests(tmp_path / "a") == digests(tmp_path / "b")
    run(parse_recipe(edited(SLABS, seed=4)), tmp_path / "c")
    assert digests(tmp_path / "a")["pair.pdb"] != digests(tmp_path / "c")["pair.pdb"]


def test_copies_of_a_random_chain_differ_unless_asked(tmp_path):
    def spans(result):
        size = result.components[0]["atoms"] // 3
        return [
            float(np.linalg.norm(np.ptp(result.system.xyz[i * size : (i + 1) * size], axis=0)))
            for i in range(3)
        ]

    dry = edited(SOLUTION, solvate=None, ions=None)
    dry["components"] = [{**dry["components"][0], "functionalize": None}]
    varied = preview(parse_recipe(dry))
    first, second, third = (
        float(np.linalg.norm(varied.system.xyz[k * 171 + 170] - varied.system.xyz[k * 171]))
        for k in range(3)
    )
    assert varied.components[0]["atoms"] == 3 * 171
    assert len({round(first, 3), round(second, 3), round(third, 3)}) == 3
    same = dict(dry)
    same["components"] = [{**dry["components"][0], "identical": True}]
    alike = preview(parse_recipe(same))
    ends = {
        round(float(np.linalg.norm(alike.system.xyz[k * 171 + 170] - alike.system.xyz[k * 171])), 3)
        for k in range(3)
    }
    assert len(ends) == 1 and round(first, 3) in ends  # the first copy is the same in both
    assert spans(varied) and varied.scene.component_names == ["coil"]
    assert set(varied.scene.component.tolist()) == {0}


def test_chains_in_salt_water(tmp_path):
    result = preview(parse_recipe(SOLUTION))
    system = result.system
    (entry,) = result.components
    assert entry["formal_charge"] == -12 and entry["substituents"] == 12
    assert int((system.res_defs == "sodium").sum()) == 14
    assert int((system.res_defs == "chloride").sum()) == 2
    assert result.formal_charge == 0
    summary = result.summary()
    assert summary["components"][0]["name"] == "coil" and summary["ions"]["cations"] == 14
    assert result.scene.component.min() == -1  # water and the ions belong to no component


def test_dry_run_sweep_and_a_crowded_box(tmp_path):
    recipe = parse_recipe(SOLUTION)
    dry = run(recipe, tmp_path, dry_run=True)
    assert "component coil (chain)" in dry.log and not list(tmp_path.iterdir())
    swept = parse_recipe(
        edited(SOLUTION, sweep=[{"vary": "components.0.copies", "values": [1, 2]}])
    )
    assert [r.components[0].copies for _, r in expand(swept)] == [1, 2]
    crowded = edited(SOLUTION, box={"x": 22.0, "y": 22.0, "z": 22.0}, placement={"attempts": 5})
    with pytest.raises(ValueError, match=r"coil: copy . of 3 found no place"):
        preview(parse_recipe(crowded))
    with pytest.raises(ValueError, match="needs a length along x"):
        preview(parse_recipe(edited(SOLUTION, box={"z": 40.0})))


# A stand-in for Packmol: it puts the molecules it is asked for on a line
# through their region and leaves the fixed ones where they are.
FAKE_PACKMOL = """
import sys
from pathlib import Path
lines = [line.strip() for line in sys.stdin.read().splitlines()]
assert lines[1] == "tolerance 2.00" and any(line.startswith("pbc 0. 0. 0. ") for line in lines)
out, blocks, block = [], [], None
for line in lines:
    if line.startswith("structure "):
        block = {"file": line.split()[1]}
    elif line == "end structure":
        blocks.append(block)
    elif block is not None and line:
        block[line.split()[0]] = line.split()[1:]
assert [b["file"] for b in blocks] == ["fixed_lower.xyz", "fixed_upper.xyz", "chains_1.xyz"]
assert "fixed" in blocks[0] and blocks[2]["number"] == ["2"]
low, high = float(blocks[2]["inside"][3]), float(blocks[2]["inside"][6])
for b in blocks:
    rows = [row.split() for row in Path(b["file"]).read_text().splitlines()[2:]]
    for n in range(int(b["number"][0])):
        shift = (0.0, 0.0, 0.0) if "fixed" in b else (8.0 + 12.0 * n, 10.0, (low + high) / 2)
        out += [f"{e} {float(x) + shift[0]} {float(y) + shift[1]} {float(z) + shift[2]}"
                for e, x, y, z in rows]
Path("components.xyz").write_text("\\n".join([str(len(out)), "packed", *out]) + "\\n")
print("Success!")
"""


def test_packmol_places_the_components_when_asked(tmp_path, monkeypatch):
    import sys

    from polysacc.cli import main
    from polysacc.recipe import packmol

    fake = tmp_path / "fake packmol.py"
    fake.write_text(FAKE_PACKMOL, encoding="utf-8")
    monkeypatch.setenv("POLYSACC_SETTINGS", str(tmp_path / "settings.yaml"))
    recipe = parse_recipe(edited(SLABS, placement={"packer": "packmol"}, solvate=None, ions=None))
    with pytest.raises(RecipeError, match="polysacc config --tool packmol"):
        monkeypatch.setattr(packmol, "find_tool", lambda tool: None)
        run(recipe, output=tmp_path / "none")
    assert main(["config", "--tool", "packmol", f'"{sys.executable}" "{fake}"']) == 0
    result = run(recipe, output=tmp_path / "out")
    folder = tmp_path / "out" / "packmol"
    assert {p.name for p in folder.iterdir()} == {
        "components.inp", "components.log", "components.xyz",
        "fixed_lower.xyz", "fixed_upper.xyz", "chains_1.xyz",
    }  # fmt: skip
    assert "placed by Packmol (doi:10.1002/jcc.21224)" in result.log
    lower, _, chains = result.components
    gap = chains["region"]
    assert chains["copies"] == 2 and [c[2] for c in chains["centres"]] == pytest.approx(
        [(gap[0] + gap[1]) / 2] * 2
    )
    assert chains["centres"][1][0] - chains["centres"][0][0] == pytest.approx(12.0)
    built = preview(parse_recipe(edited(SLABS, solvate=None, ions=None)))
    pinned = 2 * lower["atoms"]
    assert np.allclose(result.system.xyz[:pinned], built.system.xyz[:pinned])
    shown = preview(recipe)
    assert any("Packmol is run when the files are written" in note for note in shown.warnings)
    assert "packmol/" in run(recipe, output=tmp_path / "dry", dry_run=True).log
    text = packmol.format_components(
        (30.0, 40.0, 50.0), ["a.xyz"], [("b.xyz", 3, (45.0, 5.0)), ("c.xyz", 1, None)], 2.0, 0
    )
    assert "inside box 0. 0. 0. 30.0000 40.0000 50.0000" in text
    assert "outside box -30.0000 -40.0000 5.0000 60.0000 80.0000 45.0000" in text
    assert text.count("structure c.xyz\n  number 1\nend structure") == 1


def test_charmm_segments_of_components_with_the_same_chain_names(tmp_path):
    # two slabs number their chains alike; CHARMM finds a residue by segment
    # and number, so the bonds across the box of the second slab need names
    # of their own (found by the engine comparison of 2026-12-26)
    from polysacc.export.charmm import _segments, image_patches

    if not CHARMM36.is_dir():
        pytest.skip("CHARMM36 files are not available")
    lower, upper, chains = SLABS["components"]
    slab = {**SLAB, "repeats": 3}
    data = edited(
        SLABS,
        components=[{**lower, "structure": slab}, {**upper, "structure": slab}, chains],
        forcefield={"id": "charmm36", "directory": str(CHARMM36)},
    )
    result = preview(parse_recipe(data))
    system, topology = result.system, result.topology
    ids = [str(name) for name in system.chain_ids.tolist()]
    assert len(set(ids)) < len(ids)  # the chain names do repeat
    segments = np.array(_segments(system))
    chain_of_atom = system.res_chain[system.resindex]
    assert len({(s, c) for s, c in zip(segments.tolist(), chain_of_atom.tolist())}) == len(ids)
    assert len(set(segments.tolist())) == len(ids)
    # the first chain of each name keeps it, so plain structures are as before
    assert segments[0] == ids[0] and "W" in segments
    commands = image_patches(system, topology).commands
    assert len(commands) == len(set(commands)) > 0
