"""Lengths with a unit: written in a recipe, kept in the settings."""

import pytest

from polysacc.recipe import (
    RecipeError,
    Settings,
    from_unit,
    in_unit,
    length_text,
    parse_length,
    parse_recipe,
)

FACES = [{"hkl": [1, 1, 0], "layers": 4}, {"hkl": [1, -1, 0], "layers": 4}]


@pytest.mark.parametrize(
    ("text", "angstrom"),
    [
        ("35", 35.0),
        ("35A", 35.0),
        ("35 A", 35.0),
        ("35 angstrom", 35.0),
        ("3.5nm", 35.0),
        ("3.5 nm", 35.0),
        (" 0.25 NM ", 2.5),
        ("1e1 nm", 100.0),
        ("-2 nm", -20.0),
    ],
)
def test_a_length_is_read_with_its_unit(text, angstrom):
    assert parse_length(text) == angstrom


@pytest.mark.parametrize("text", ["", "nm", "3.5 mm", "three", "3,5 nm", "3.5 nm A"])
def test_what_is_not_a_length_is_refused(text):
    with pytest.raises(ValueError, match="not a length"):
        parse_length(text)


def test_a_number_is_angstrom_and_stays_as_it_is():
    assert parse_length(35) == 35 and parse_length(3.5) == 3.5
    assert parse_length(None) is None


def test_conversion_and_text():
    assert in_unit(35.0, "nm") == 3.5 and from_unit(3.5, "nm") == 35.0
    assert in_unit(35.0) == 35.0
    assert length_text(21.2575) == "21.26 A"
    assert length_text(21.2575, "nm") == "2.126 nm"
    assert length_text(21.2575, "nm", 1) == "2.13 nm"


def test_a_recipe_written_in_nanometres_is_the_recipe_in_angstrom():
    def recipe(thickness, length, padding, position, spacing, box):
        crystal = {
            "type": "crystal",
            "crystal": "cellulose_Ibeta",
            "faces": [
                {"hkl": [1, 1, 0], "thickness": thickness},
                {"hkl": [1, -1, 0], "layers": 4},
            ],
            "length": length,
            "padding": padding,
        }
        return parse_recipe(
            {
                "components": [
                    {"name": "a", "structure": crystal, "bundle": {"count": 2, "spacing": spacing}},
                    {
                        "name": "b",
                        "structure": {**crystal, "faces": FACES},
                        "place": {"pinned": {"position": position}},
                    },
                ],
                "box": {"z": box, "padding": padding},
            }
        )

    in_nm = recipe("3 nm", "4nm", "1.2 nm", ["2 nm", None, "0.5nm"], "4.8 nm", "6 nm")
    in_angstrom = recipe(30, 40.0, "12 A", [20, None, 5.0], 48, 60)
    assert in_nm == in_angstrom
    # the recipe holds angstrom, and a file written from it has numbers only
    assert in_nm.components[0].structure.faces[0].thickness == 30.0
    assert in_nm.to_dict() == in_angstrom.to_dict()


def test_a_wrong_unit_in_a_recipe_is_named():
    crystal = {"type": "crystal", "crystal": "cellulose_Ibeta", "faces": FACES, "dp": 4}
    with pytest.raises(RecipeError, match="not a length"):
        parse_recipe({"structure": {**crystal, "padding": "1 mm"}})
    # what is not a length takes no unit
    with pytest.raises(RecipeError):
        parse_recipe({"structure": {**crystal, "dp": "4 nm"}})


def test_the_unit_of_the_window_is_a_setting():
    assert Settings().length_unit == "angstrom"
    assert Settings().to_dict() == {}
    assert Settings.model_validate({"length_unit": "nm"}).to_dict() == {"length_unit": "nm"}
    with pytest.raises(ValueError):
        Settings.model_validate({"length_unit": "mm"})


def test_the_unit_of_the_window_is_set_from_the_command_line():
    from polysacc.cli import main
    from polysacc.recipe import load_settings

    assert main(["config", "--length-unit", "nm"]) == 0
    assert load_settings().length_unit == "nm"
    assert main(["config", "--length-unit", "angstrom"]) == 0
    assert load_settings().length_unit == "angstrom"


def test_the_window_reopens_the_last_project_when_asked(tmp_path, monkeypatch):
    """The setting and its switch on the command line; the window itself is in test_gui."""
    from polysacc.cli import main
    from polysacc.recipe import load_settings

    monkeypatch.setenv("POLYSACC_SETTINGS", str(tmp_path / "settings.yaml"))
    assert load_settings().reopen_last is True
    assert main(["config", "--reopen-last", "no"]) == 0
    assert load_settings().reopen_last is False
    assert main(["config", "--reopen-last", "yes"]) == 0
    assert load_settings().reopen_last is True
