"""Loads and cross-checks definition files."""

from __future__ import annotations

from collections.abc import Mapping
from importlib import resources
from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from polysacc.defs.models import (
    CrystalDef,
    Definition,
    ForceFieldDef,
    LinkageDef,
    ModificationDef,
    PolysaccharideDef,
    ResidueDef,
)

_MODELS: dict[
    str,
    type[ResidueDef]
    | type[LinkageDef]
    | type[CrystalDef]
    | type[ModificationDef]
    | type[ForceFieldDef]
    | type[PolysaccharideDef],
] = {
    "forcefield": ForceFieldDef,
    "residue": ResidueDef,
    "linkage": LinkageDef,
    "crystal": CrystalDef,
    "modification": ModificationDef,
    "polysaccharide": PolysaccharideDef,
}


class DefinitionError(ValueError):
    """A definition file is missing, malformed or inconsistent."""


def parse_definition(data: Any, origin: str = "<memory>") -> Definition:
    """Validate one definition given as a mapping."""
    if not isinstance(data, dict) or "kind" not in data:
        raise DefinitionError(f"{origin}: a definition must be a mapping with a 'kind' field")
    model = _MODELS.get(str(data["kind"]))
    if model is None:
        raise DefinitionError(
            f"{origin}: unknown kind {data['kind']!r}; expected one of {sorted(_MODELS)}"
        )
    try:
        return model.model_validate(data)
    except ValidationError as exc:
        raise DefinitionError(f"{origin}: {exc}") from exc


def load_definition_file(path: Path) -> Definition:
    with path.open(encoding="utf-8") as handle:
        try:
            data = yaml.safe_load(handle)
        except yaml.YAMLError as exc:
            raise DefinitionError(f"{path}: not valid YAML: {exc}") from exc
    return parse_definition(data, origin=str(path))


class Registry:
    """All definitions known to a build, addressed by kind and id."""

    def __init__(self) -> None:
        self.residues: dict[str, ResidueDef] = {}
        self.linkages: dict[str, LinkageDef] = {}
        self.crystals: dict[str, CrystalDef] = {}
        self.modifications: dict[str, ModificationDef] = {}
        self.forcefields: dict[str, ForceFieldDef] = {}
        self.polysaccharides: dict[str, PolysaccharideDef] = {}

    @classmethod
    def default(cls) -> Registry:
        """The definitions shipped with the package."""
        registry = cls()
        root = resources.files("polysacc") / "data"
        with resources.as_file(root) as path:
            registry.add_directory(path)
        return registry

    def add(self, definition: Definition, origin: str = "<memory>") -> None:
        duplicate = DefinitionError(f"{origin}: duplicate {definition.kind} id {definition.id!r}")
        if isinstance(definition, ResidueDef):
            if definition.id in self.residues:
                raise duplicate
            self.residues[definition.id] = definition
        elif isinstance(definition, LinkageDef):
            if definition.id in self.linkages:
                raise duplicate
            self.linkages[definition.id] = definition
        elif isinstance(definition, CrystalDef):
            if definition.id in self.crystals:
                raise duplicate
            self.crystals[definition.id] = definition
        elif isinstance(definition, ForceFieldDef):
            if definition.id in self.forcefields:
                raise duplicate
            self.forcefields[definition.id] = definition
        elif isinstance(definition, PolysaccharideDef):
            if definition.id in self.polysaccharides:
                raise duplicate
            self.polysaccharides[definition.id] = definition
        else:
            if definition.id in self.modifications:
                raise duplicate
            self.modifications[definition.id] = definition

    def add_directory(self, directory: Path | str) -> None:
        """Load every ``*.yaml`` file below ``directory``, in sorted order."""
        root = Path(directory)
        if not root.is_dir():
            raise DefinitionError(f"{root}: not a directory")
        for path in sorted(root.rglob("*.yaml")):
            self.add(load_definition_file(path), origin=str(path))
        self.check()

    def residue(self, key: str) -> ResidueDef:
        if key not in self.residues:
            raise self._unknown(self.residues, key, "residue")
        return self.residues[key]

    def linkage(self, key: str) -> LinkageDef:
        if key not in self.linkages:
            raise self._unknown(self.linkages, key, "linkage")
        return self.linkages[key]

    def crystal(self, key: str) -> CrystalDef:
        if key not in self.crystals:
            raise self._unknown(self.crystals, key, "crystal")
        return self.crystals[key]

    def modification(self, key: str) -> ModificationDef:
        if key not in self.modifications:
            raise self._unknown(self.modifications, key, "modification")
        return self.modifications[key]

    def forcefield(self, key: str) -> ForceFieldDef:
        if key not in self.forcefields:
            raise self._unknown(self.forcefields, key, "force field")
        return self.forcefields[key]

    def polysaccharide(self, key: str) -> PolysaccharideDef:
        if key not in self.polysaccharides:
            raise self._unknown(self.polysaccharides, key, "polysaccharide")
        return self.polysaccharides[key]

    @staticmethod
    def _unknown(table: Mapping[str, object], key: str, kind: str) -> DefinitionError:
        known = ", ".join(sorted(table)) or "none"
        return DefinitionError(f"unknown {kind} {key!r}; available: {known}")

    def check(self) -> None:
        """Cross-check references between definitions."""
        for crystal in self.crystals.values():
            if crystal.linkage not in self.linkages:
                raise DefinitionError(
                    f"crystal {crystal.id}: linkage {crystal.linkage!r} is not defined"
                )
            linkage = self.linkages[crystal.linkage]
            for entry in crystal.asymmetric_unit:
                if entry.residue not in self.residues:
                    raise DefinitionError(
                        f"crystal {crystal.id}: residue {entry.residue!r} is not defined"
                    )
                residue = self.residues[entry.residue]
                unknown = set(entry.atoms) - set(residue.atom_names)
                if unknown:
                    raise DefinitionError(
                        f"crystal {crystal.id}: atoms {sorted(unknown)} are not part of "
                        f"residue {residue.id}"
                    )
                check_linkage_fits(linkage, residue, residue)
            if crystal.hydroxyl_orientation is not None:
                for entry in crystal.asymmetric_unit:
                    residue = self.residues[entry.residue]
                    for site in crystal.hydroxyl_orientation.donors_for(entry.label):
                        if site not in residue.sites:
                            raise DefinitionError(
                                f"crystal {crystal.id}: hydroxyl_orientation names site "
                                f"{site!r}, which residue {residue.id} does not have"
                            )


def check_linkage_fits(linkage: LinkageDef, donor: ResidueDef, acceptor: ResidueDef) -> None:
    """Raise if ``linkage`` cannot join ``donor`` to ``acceptor``."""
    names = set(donor.atom_names)
    if linkage.donor.atom not in names or linkage.geometry.phi_ref not in names:
        raise DefinitionError(
            f"linkage {linkage.id}: residue {donor.id} lacks the donor atoms "
            f"{linkage.donor.atom}/{linkage.geometry.phi_ref}"
        )
    if linkage.donor.leaving_site not in donor.sites:
        raise DefinitionError(
            f"linkage {linkage.id}: residue {donor.id} has no site {linkage.donor.leaving_site!r}"
        )
    if donor.sites[linkage.donor.leaving_site].carbon != linkage.donor.atom:
        raise DefinitionError(
            f"linkage {linkage.id}: site {linkage.donor.leaving_site!r} of residue {donor.id} "
            f"is not on atom {linkage.donor.atom}"
        )
    if linkage.acceptor.site not in acceptor.sites:
        raise DefinitionError(
            f"linkage {linkage.id}: residue {acceptor.id} has no site {linkage.acceptor.site!r}"
        )
    if linkage.geometry.psi_ref not in set(acceptor.atom_names):
        raise DefinitionError(
            f"linkage {linkage.id}: residue {acceptor.id} lacks atom {linkage.geometry.psi_ref}"
        )
