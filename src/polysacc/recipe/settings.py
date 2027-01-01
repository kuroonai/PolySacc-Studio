"""Settings of this computer: where things are installed.

A recipe says what to build; the settings say where the files and programs
it needs are on this machine, so that a recipe does not have to. They hold

- the directory of each force field, and of its water and ion files;
- the command that starts each simulation program;
- the recipes opened most recently in the window.

They are kept in one YAML file in the home directory, or in the file named by
the environment variable ``POLYSACC_SETTINGS``. Nothing in them changes what a
recipe produces: a directory given in the recipe comes first, then the
environment variable ``POLYSACC_FF_<ID>``, then the settings.
"""

from __future__ import annotations

import os
import shlex
import shutil
from importlib import metadata
from pathlib import Path
from typing import Any

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError

from polysacc.recipe.model import RecipeError
from polysacc.recipe.units import LengthUnit

SETTINGS_VARIABLE = "POLYSACC_SETTINGS"
RECENT_LIMIT = 10

# The usual names of the programs of each engine, most common first.
PROGRAMS: dict[str, tuple[str, ...]] = {
    "gromacs": ("gmx", "gmx_mpi"),
    "lammps": ("lmp", "lmp_serial", "lmp_mpi"),
    "amber": ("sander", "pmemd"),
    "charmm": ("charmm",),
    "namd": ("namd3", "namd2"),
}
# Other programs that a recipe can ask for, with their usual names.
TOOLS: dict[str, tuple[str, ...]] = {"packmol": ("packmol",)}
# What the package needs, and what the window needs in addition.
REQUIRED = ("numpy", "scipy", "PyYAML", "pydantic")
OPTIONAL = ("PySide6", "vtk", "pyvista", "pyvistaqt")


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid")


class ForceFieldLocation(_Model):
    """Where the files of one force field are on this computer."""

    directory: str | None = None
    water_directory: str | None = None


class Settings(_Model):
    forcefields: dict[str, ForceFieldLocation] = Field(default_factory=dict)
    # engine -> the command that starts it, for example "gmx" or "wsl gmx"
    engines: dict[str, str] = Field(default_factory=dict)
    # other programs, such as "packmol" -> the command that starts it
    tools: dict[str, str] = Field(default_factory=dict)
    recent: list[str] = Field(default_factory=list)
    # the unit in which the window shows and takes lengths; files are in angstrom
    length_unit: LengthUnit = "angstrom"
    # whether the window opens the project worked on last when it starts
    reopen_last: bool = True

    def directory(self, forcefield_id: str) -> Path | None:
        entry = self.forcefields.get(forcefield_id)
        return Path(entry.directory) if entry and entry.directory else None

    def water_directory(self, forcefield_id: str) -> Path | None:
        entry = self.forcefields.get(forcefield_id)
        return Path(entry.water_directory) if entry and entry.water_directory else None

    def remember(self, path: Path | str) -> None:
        """Put a recipe file at the top of the recently opened ones."""
        text = str(Path(path).resolve())
        self.recent = [text, *(p for p in self.recent if p != text)][:RECENT_LIMIT]

    def to_dict(self) -> dict[str, Any]:
        return self.model_dump(mode="json", exclude_defaults=True, exclude_none=True)


def settings_path() -> Path:
    """The settings file: ``POLYSACC_SETTINGS``, or one in the home directory."""
    named = os.environ.get(SETTINGS_VARIABLE)
    return Path(named) if named else Path.home() / ".polysacc" / "settings.yaml"


def load_settings(path: Path | str | None = None) -> Settings:
    """The settings; empty ones when the file does not exist."""
    path = Path(path) if path is not None else settings_path()
    if not path.is_file():
        return Settings()
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        return Settings.model_validate(data)
    except (yaml.YAMLError, ValidationError, OSError) as error:
        raise RecipeError(f"{path}: the settings file cannot be read: {error}") from error


def save_settings(settings: Settings, path: Path | str | None = None) -> Path:
    path = Path(path) if path is not None else settings_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    text = yaml.safe_dump(settings.to_dict(), sort_keys=False, allow_unicode=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def find_program(engine: str) -> str | None:
    """The first usual program of an engine that is on the search path."""
    for name in PROGRAMS.get(engine, ()):
        if shutil.which(name):
            return name
    return None


def find_tool(tool: str) -> str | None:
    """The first usual name of another program that is on the search path."""
    for name in TOOLS.get(tool, ()):
        if shutil.which(name):
            return name
    return None


def locate(command: str) -> str | None:
    """Where the program of a command is, or None when it cannot be found.

    Only the first word is looked up, so ``wsl gmx`` is found when ``wsl``
    is; whether the program behind it starts is not tested here.
    """
    try:
        words = shlex.split(command, posix=os.name != "nt")
    except ValueError:
        return None
    if not words:
        return None
    program = words[0].strip('"')
    found = shutil.which(program)
    if found is None and Path(program).is_file():
        found = str(Path(program))
    return found


def installation(settings: Settings | None = None) -> dict[str, Any]:
    """What is installed and set up on this computer, as plain data: the
    packages with their versions, the force-field directories and whether
    they exist, the engine commands and where their programs are."""
    from polysacc.ff.load import forcefield_directory, water_files_directory
    from polysacc.recipe.run import ENGINES, options

    settings = settings if settings is not None else load_settings()
    packages: dict[str, dict[str, Any]] = {}
    for name in (*REQUIRED, *OPTIONAL):
        try:
            version: str | None = metadata.version(name)
        except metadata.PackageNotFoundError:
            version = None
        packages[name] = {"version": version, "required": name in REQUIRED}

    forcefields: dict[str, dict[str, Any]] = {}
    for key, entry in options()["forcefields"].items():
        rows: dict[str, Any] = {"name": entry["name"], "source": entry["source"]}
        for label, from_environment, from_settings in (
            ("directory", forcefield_directory(key), settings.directory(key)),
            ("water_directory", water_files_directory(key), settings.water_directory(key)),
        ):
            if label == "water_directory" and not entry["separate_water_files"]:
                continue
            chosen = from_environment or from_settings
            rows[label] = {
                "path": None if chosen is None else str(chosen),
                "from": None
                if chosen is None
                else ("environment" if from_environment else "settings"),
                "exists": bool(chosen and Path(chosen).is_dir()),
            }
        forcefields[key] = rows

    engines: dict[str, dict[str, Any]] = {}
    for key in sorted(set(ENGINES) | set(PROGRAMS)):
        command = settings.engines.get(key) or find_program(key)
        engines[key] = {
            "command": command,
            "from": None
            if command is None
            else ("settings" if key in settings.engines else "search path"),
            "found": None if command is None else locate(command),
        }
    tools: dict[str, dict[str, Any]] = {}
    for key in sorted(TOOLS):
        command = settings.tools.get(key) or find_tool(key)
        tools[key] = {
            "command": command,
            "from": None
            if command is None
            else ("settings" if key in settings.tools else "search path"),
            "found": None if command is None else locate(command),
        }
    return {
        "settings_file": str(settings_path()),
        "packages": packages,
        "forcefields": forcefields,
        "engines": engines,
        "tools": tools,
    }


def format_installation(report: dict[str, Any]) -> str:
    """The installation report as text."""
    lines = [f"settings file: {report['settings_file']}", "packages:"]
    for name, entry in report["packages"].items():
        note = entry["version"] or (
            "not installed" if entry["required"] else "not installed (needed for the window)"
        )
        lines.append(f"  {name}: {note}")
    lines.append("force fields:")
    for key, entry in report["forcefields"].items():
        lines.append(f"  {key} ({entry['name']}); files from {entry['source']}")
        for label in ("directory", "water_directory"):
            if label not in entry:
                continue
            place = entry[label]
            if place["path"] is None:
                text = "not set"
            else:
                text = f"{place['path']} (from the {place['from']})"
                if not place["exists"]:
                    text += " - this directory does not exist"
            lines.append(f"    {label.replace('_', ' ')}: {text}")
    lines.append("simulation programs:")
    for key, entry in report["engines"].items():
        if entry["command"] is None:
            text = "not set, and none of " + ", ".join(PROGRAMS.get(key, ())) + " is on the path"
        elif entry["found"] is None:
            text = f"{entry['command']} (from the {entry['from']}) - not found"
        else:
            text = f"{entry['command']} (from the {entry['from']}), found at {entry['found']}"
        lines.append(f"  {key}: {text}")
    lines.append("other programs (optional):")
    for key, entry in report.get("tools", {}).items():
        if entry["command"] is None:
            text = "not set, and none of " + ", ".join(TOOLS.get(key, ())) + " is on the path"
        elif entry["found"] is None:
            text = f"{entry['command']} (from the {entry['from']}) - not found"
        else:
            text = f"{entry['command']} (from the {entry['from']}), found at {entry['found']}"
        lines.append(f"  {key}: {text}")
    return "\n".join(lines)
