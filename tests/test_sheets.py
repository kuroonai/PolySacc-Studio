"""Cross-sections given sheet by sheet."""

import numpy as np
import pytest

from polysacc.build import Sheets, build_crystal
from polysacc.cli import main
from polysacc.recipe import RecipeError, parse_recipe, preview
from polysacc.validate import check_residues, closest_contact
from test_crystal import layer_profile

IBETA = "cellulose_Ibeta"


@pytest.mark.parametrize(
    ("crystal", "hkl", "rows"),
    [
        (IBETA, (1, 0, 0), (3, 4, 4, 4, 3)),
        (IBETA, (1, 0, 0), (1, 5, 2, 7)),
        (IBETA, (1, 1, 0), (2, 3, 2)),
        ("cellulose_Ialpha", (1, 1, 0), (2, 3, 2)),
        ("cellulose_II", (0, 1, 0), (4, 2, 4)),
        ("chitin_alpha", (0, 1, 0), (3, 4, 3)),
    ],
)
def test_every_sheet_holds_the_chains_asked_for(registry, crystal, hkl, rows):
    system = build_crystal(crystal, Sheets(hkl, rows), dp=2, registry=registry)
    assert system.n_chains == sum(rows)
    assert layer_profile(system, registry, crystal, hkl) == list(rows)
    assert check_residues(system, registry) == []
    assert closest_contact(system).distance > 1.5


def _sheet_means(system, registry, hkl=(1, 0, 0)):
    """The mean position along b of the chains of each sheet."""
    from polysacc.core.cell import cell_matrix, reciprocal
    from polysacc.core.geometry import unit

    cdef = registry.crystal(IBETA)
    normal = unit(np.array(hkl, dtype=float) @ reciprocal(cell_matrix(**cdef.cell.model_dump())))
    along = np.cross([0.0, 0.0, 1.0], normal)
    ring = np.isin(system.names, registry.residue("bDGlcp").ring)
    chain = system.res_chain[system.resindex]
    centers = np.array(
        [system.xyz[ring & (chain == c)].mean(axis=0) for c in range(system.n_chains)]
    )
    levels = np.round(centers @ normal / 0.5).astype(int)
    return [float((centers[levels == v] @ along).mean()) for v in np.unique(levels)]


def test_sheets_lie_about_the_middle_and_a_shift_moves_one(registry):
    rows = (2, 3, 4, 4, 3, 2)
    plain = build_crystal(IBETA, Sheets((1, 0, 0), rows), dp=2, registry=registry)
    means = np.array(_sheet_means(plain, registry))
    b = registry.crystal(IBETA).cell.b
    # no sheet is further from the middle than half the distance between two chains
    assert np.abs(means - means.mean()).max() <= b / 2 + 0.5
    moved = build_crystal(
        IBETA, Sheets((1, 0, 0), rows, (0, 0, 0, 0, 0, 2)), dp=2, registry=registry
    )
    change = np.array(_sheet_means(moved, registry)) - means
    assert change[:5] == pytest.approx(0.0, abs=1e-6)
    assert change[5] == pytest.approx(2 * b, abs=1e-6)
    # the same input gives the same crystal
    again = build_crystal(IBETA, Sheets((1, 0, 0), rows), dp=2, registry=registry)
    assert np.array_equal(again.xyz, plain.xyz)


@pytest.mark.parametrize(
    ("sheets", "message"),
    [
        (Sheets((1, 0, 0), ()), "at least one sheet"),
        (Sheets((1, 0, 0), (2, 0, 2)), "at least one chain"),
        (Sheets((1, 0, 0), (2, 3), (1,)), "one number for each sheet"),
        (Sheets((0, 0, 1), (2, 3)), "parallel to the chain axis"),
    ],
)
def test_sheets_that_cannot_be_built(registry, sheets, message):
    with pytest.raises(ValueError, match=message):
        build_crystal(IBETA, sheets, dp=2, registry=registry)


def test_sheets_in_a_recipe_and_on_the_command_line(tmp_path, capsys):
    data = {
        "kind": "recipe",
        "name": "sheets",
        "structure": {
            "type": "crystal",
            "crystal": IBETA,
            "sheets": {"hkl": [1, 0, 0], "chains": [3, 4, 4, 4, 3]},
            "dp": 4,
        },
    }
    recipe = parse_recipe(data)
    assert preview(recipe).system.n_chains == 18
    # the named cross-section is the same crystal
    named = parse_recipe(
        {**data, "structure": {"type": "crystal", "crystal": IBETA, "section": "fibril_18_34443",
                               "dp": 4}}
    )  # fmt: skip
    assert np.array_equal(preview(named).system.xyz, preview(recipe).system.xyz)
    for wrong, message in (
        ({"hkl": [1, 0, 0], "chains": []}, "chains"),
        ({"hkl": [1, 0, 0], "chains": [2, 0]}, "at least one chain"),
        ({"hkl": [1, 0, 0], "chains": [2, 3], "shift": [1]}, "one number for each sheet"),
        ({"hkl": [0, 0, 1], "chains": [2, 3]}, "parallel to the chain axis"),
    ):
        with pytest.raises(RecipeError, match=message):
            parse_recipe({**data, "structure": {**data["structure"], "sheets": wrong}})
    with pytest.raises(RecipeError, match="exactly one of"):
        parse_recipe(
            {**data, "structure": {**data["structure"], "faces": [{"hkl": [1, 0, 0], "layers": 2}]}}
        )
    common = ["build", "crystal", IBETA, "--dp", "4", "-p", str(tmp_path), "--dry-run"]
    capsys.readouterr()
    assert main([*common, "--sheets", "3", "4", "4", "4", "3"]) == 0
    assert "chains: [3, 4, 4, 4, 3]" in capsys.readouterr().out
    assert main([*common, "--sheets", "2,3,2", "--sheet-shift", "0,1,0", "--sheet-face",
                 "1", "1", "0"]) == 0  # fmt: skip
    out = capsys.readouterr().out
    assert "hkl: [1, 1, 0]" in out and "shift: [0, 1, 0]" in out
    capsys.readouterr()
    assert main([*common, "--sheets", "2", "x"]) != 0
    assert "whole numbers" in capsys.readouterr().err
