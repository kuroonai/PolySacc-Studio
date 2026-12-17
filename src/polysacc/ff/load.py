"""Load a supported force field from its original files."""

from __future__ import annotations

import os
from collections.abc import Sequence
from pathlib import Path

from polysacc.defs.loader import Registry
from polysacc.ff.amber import read_amber_file
from polysacc.ff.charmm import ForceFieldFileError, read_charmm_file, sha1_of
from polysacc.ff.model import ForceField

ENVIRONMENT_VARIABLE = "POLYSACC_FF_{id}"


def forcefield_directory(forcefield_id: str) -> Path | None:
    """Directory named by the environment variable ``POLYSACC_FF_<ID>``, if set."""
    value = os.environ.get(ENVIRONMENT_VARIABLE.format(id=forcefield_id.upper()))
    return Path(value) if value else None


def load_forcefield(
    forcefield_id: str,
    directory: Path | str | None = None,
    *,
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
    )
    read = read_charmm_file if definition.family == "charmm" else read_amber_file
    for entry in definition.files:
        path = root / entry.path
        if not path.is_file():
            raise ForceFieldFileError(f"{definition.name}: file {entry.path} not found in {root}")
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
