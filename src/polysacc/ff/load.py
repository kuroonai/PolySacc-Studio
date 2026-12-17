"""Load a supported force field from its original files."""

from __future__ import annotations

import os
import warnings
from collections.abc import Sequence
from pathlib import Path

from polysacc.defs.loader import Registry
from polysacc.defs.models import ForceFieldDef, WaterModel
from polysacc.ff.amber import read_amber_file
from polysacc.ff.charmm import ForceFieldFileError, read_charmm_file, sha1_of
from polysacc.ff.model import ForceField

ENVIRONMENT_VARIABLE = "POLYSACC_FF_{id}"


def forcefield_directory(forcefield_id: str) -> Path | None:
    """Directory named by the environment variable ``POLYSACC_FF_<ID>``, if set."""
    value = os.environ.get(ENVIRONMENT_VARIABLE.format(id=forcefield_id.upper()))
    return Path(value) if value else None


def water_files_directory(forcefield_id: str) -> Path | None:
    """Directory named by ``POLYSACC_FF_<ID>_WATER``, if set: where the water and
    ion files are when they are not part of the release of the force field."""
    value = os.environ.get(ENVIRONMENT_VARIABLE.format(id=forcefield_id.upper()) + "_WATER")
    return Path(value) if value else None


class WaterModelWarning(UserWarning):
    """The selected water model is not the one the force field is meant for."""


def water_models(forcefield_id: str, registry: Registry | None = None) -> list[WaterModel]:
    """The water models a force-field release provides, the standard one first.

    Each entry carries its status and the note to show a user who selects it.
    """
    definition = (registry or Registry.default()).forcefield(forcefield_id)
    return sorted(definition.water_models, key=lambda model: model.status != "standard")


def _select_water(definition: ForceFieldDef, water: str | None) -> WaterModel | None:
    models = {model.id: model for model in definition.water_models}
    if water is None:
        return next((m for m in models.values() if m.status == "standard"), None)
    if water not in models:
        known = ", ".join(models) or "none; its release has no water"
        raise ForceFieldFileError(
            f"{definition.name} has no water model {water!r} (available: {known})"
        )
    model = models[water]
    if model.status == "unsupported":
        raise ForceFieldFileError(
            f"{definition.name}: water model {model.name} cannot be used. {model.note}"
        )
    if model.status == "alternative":
        standard = next(m for m in models.values() if m.status == "standard")
        warnings.warn(
            f"{definition.name} with {model.name} water: {model.note} "
            f"The model of this force field is {standard.name}.",
            WaterModelWarning,
            stacklevel=3,
        )
    return model


def load_forcefield(
    forcefield_id: str,
    directory: Path | str | None = None,
    *,
    water: str | None = None,
    water_directory: Path | str | None = None,
    registry: Registry | None = None,
    extra_files: Sequence[Path | str] = (),
    verify: bool = True,
) -> ForceField:
    """Read a force field.

    Parameters
    ----------
    forcefield_id
        Id of a force-field definition, for example ``charmm36``.
    directory
        Where the original files are. If omitted, the environment variable
        ``POLYSACC_FF_<ID>`` (for example ``POLYSACC_FF_CHARMM36``) is used.
    water
        Id of one of the water models of the release, see ``water_models``.
        If omitted, the standard model of the force field is read. A model
        that is not the standard one gives a ``WaterModelWarning``; one that
        cannot be written yet is refused. Solvate with the residue
        definition the model names (``WaterModel.solvent``).
    water_directory
        Where the files of the water model are, for a model whose files are
        not part of the release (``WaterModel.directory`` says where they
        come from); otherwise the environment variable
        ``POLYSACC_FF_<ID>_WATER`` is used. Without either, and without
        ``water``, such a force field is read with no water and no ions.
    extra_files
        Additional files in the native format of the force field, read after
        the standard ones. They add residues, patches and parameters, and
        replace standard entries with the same name. Everything read from
        them is marked user-supplied in the reports.
    verify
        Compare each standard file with the checksum of the definition and
        refuse a file that differs. Switch off only to use another release
        knowingly.
    """
    registry = registry or Registry.default()
    definition = registry.forcefield(forcefield_id)
    model = _select_water(definition, water)
    separate: Path | None = None
    if model is not None and model.directory is not None:
        chosen = water_directory or water_files_directory(definition.id)
        if chosen is not None:
            separate = Path(chosen)
        elif water is None:
            model = None  # no water files at hand: the force field alone
        else:
            variable = ENVIRONMENT_VARIABLE.format(id=definition.id.upper()) + "_WATER"
            raise ForceFieldFileError(
                f"{definition.name}: the files of water model {model.name} are not part of "
                f"its release. They come from {model.directory}; pass that directory as "
                f"water_directory, or set the environment variable {variable}"
            )
    root = Path(directory) if directory is not None else forcefield_directory(definition.id)
    if root is None:
        variable = ENVIRONMENT_VARIABLE.format(id=definition.id.upper())
        raise ForceFieldFileError(
            f"the files of {definition.name} are not part of this package. Get them from "
            f"{definition.source.url or definition.source.citation} and pass their directory, "
            f"or set the environment variable {variable}"
        )
    forcefield = ForceField(
        id=definition.id,
        family=definition.family,
        citations=[c.doi or c.citation or c.url or "" for c in definition.citations],
        water_model=model.id if model else None,
    )
    if model is not None:
        forcefield.citations.append(model.source.doi or model.source.citation or "")
    read = read_charmm_file if definition.family == "charmm" else read_amber_file
    entries = [(root, entry) for entry in definition.files]
    entries += [(separate or root, entry) for entry in (model.files if model else [])]
    for where, entry in entries:
        path = where / entry.path
        if not path.is_file():
            raise ForceFieldFileError(f"{definition.name}: file {entry.path} not found in {where}")
        if verify:
            found = sha1_of(path)
            if found != entry.sha1:
                raise ForceFieldFileError(
                    f"{definition.name}: {entry.path} is not the file of release "
                    f"{definition.release} (SHA-1 {found}, expected {entry.sha1}). "
                    "Use that release, or pass verify=False to use this file anyway"
                )
        read(forcefield, path)
    for extra in extra_files:
        read(forcefield, Path(extra), user_supplied=True)
    return forcefield
