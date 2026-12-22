from __future__ import annotations

import copy
from importlib import resources
from pathlib import Path

import pytest
import yaml

from polysacc.defs import DefinitionError, Registry, load_definition_file, parse_definition

DATA = Path(str(resources.files("polysacc") / "data"))
FILES = sorted(DATA.rglob("*.yaml"))


def test_shipped_definitions_exist():
    assert len(FILES) >= 4


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.name)
def test_every_shipped_definition_loads_and_cites_a_source(path):
    definition = load_definition_file(path)
    assert definition.id == path.stem
    sources = getattr(definition, "sources", None) or [definition.source]
    assert all(source.doi or source.url or source.citation for source in sources)


def test_default_registry_is_cross_checked(registry):
    assert set(registry.crystals) >= {"cellulose_Ibeta", "cellulose_Ialpha"}
    registry.check()


def raw(name: str) -> dict:
    return yaml.safe_load((DATA / name).read_text(encoding="utf-8"))


def test_source_is_required():
    data = raw("residues/bDGlcp.yaml")
    del data["source"]
    with pytest.raises(DefinitionError, match="source"):
        parse_definition(data)
    data = raw("residues/bDGlcp.yaml")
    data["source"] = {"note": "trust me"}
    with pytest.raises(DefinitionError, match="doi, url, citation"):
        parse_definition(data)


@pytest.mark.parametrize(
    ("mutate", "message"),
    [
        (lambda d: d["bonds"].append(["C1", "ZZ"]), "unknown atom"),
        (lambda d: d["atoms"].append(["C1", "C"]), "duplicate atom names"),
        (lambda d: d["atoms"].append(["X1", "Xx"]), "unknown element"),
        (lambda d: d["ring"].append("C9"), "ring atom"),
        (lambda d: d["template"]["coordinates"].pop("C3"), "lacks coordinates"),
        (lambda d: d["sites"]["O2"].update(oxygen="O3"), "needs a bond"),
        (lambda d: d.update(colour="blue"), "colour"),
    ],
)
def test_inconsistent_residue_is_rejected(mutate, message):
    data = copy.deepcopy(raw("residues/bDGlcp.yaml"))
    mutate(data)
    with pytest.raises(DefinitionError, match=message):
        parse_definition(data)


def test_unknown_kind_and_bad_yaml(tmp_path):
    with pytest.raises(DefinitionError, match="unknown kind"):
        parse_definition({"kind": "polymer"})
    with pytest.raises(DefinitionError, match="mapping"):
        parse_definition(["not", "a", "mapping"])
    bad = tmp_path / "bad.yaml"
    bad.write_text("kind: [unclosed", encoding="utf-8")
    with pytest.raises(DefinitionError, match="not valid YAML"):
        load_definition_file(bad)


def test_crystal_must_reference_known_definitions():
    registry = Registry()
    registry.add(parse_definition(raw("residues/bDGlcp.yaml")))
    registry.add(parse_definition(raw("crystals/cellulose_Ibeta.yaml")))
    with pytest.raises(DefinitionError, match="linkage"):
        registry.check()


def test_duplicate_ids_are_rejected():
    registry = Registry()
    registry.add(parse_definition(raw("linkages/b14.yaml")))
    with pytest.raises(DefinitionError, match="duplicate"):
        registry.add(parse_definition(raw("linkages/b14.yaml")))


def test_unknown_id_lists_what_exists(registry):
    with pytest.raises(DefinitionError, match="available"):
        registry.residue("nonexistent")


def test_hydrogen_bond_pattern_per_chain_is_checked():
    crystal = raw("crystals/cellulose_II.yaml")
    crystal["hydroxyl_orientation"]["donors_by_label"]["third chain"] = {"O2": "O6"}
    with pytest.raises(DefinitionError, match="third chain"):
        parse_definition(crystal)
    crystal = raw("crystals/cellulose_II.yaml")
    crystal["hydroxyl_orientation"]["donors_by_label"] = {}
    with pytest.raises(DefinitionError, match="donors"):
        parse_definition(crystal)
