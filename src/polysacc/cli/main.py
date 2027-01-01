"""``polysacc``: build, functionalize and export from the command line.

``build``, ``functionalize`` and ``export`` each change the recipe file of a
project directory and run it again, so the directory always holds the files
of its recipe. ``run`` runs a recipe file written by hand. Nothing here does
any science: every command ends in ``polysacc.recipe.run``.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from polysacc import __version__
from polysacc.recipe import (
    ENGINES,
    FORMATS,
    GEOMETRY_FORMATS,
    PRESETS,
    ForceFieldLocation,
    Recipe,
    RecipeError,
    available,
    catalog,
    find_program,
    format_installation,
    generate_sequence,
    installation,
    load_recipe,
    load_settings,
    load_source,
    minimization_commands,
    minimize,
    open_figure,
    parse_length,
    parse_recipe,
    parse_variation,
    polymer_lines,
    run,
    save_figure,
    save_recipe,
    save_settings,
    sweep,
    with_changes,
)

RECIPE_FILE = "recipe.yaml"


def _project(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-p",
        "--project",
        type=Path,
        default=Path("."),
        metavar="DIR",
        help=f"project directory; it holds {RECIPE_FILE} and the files written (default: .)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="check the request and show the recipe and the files; write nothing",
    )
    parser.add_argument(
        "--definitions",
        action="append",
        default=None,
        metavar="DIR",
        help="directory with further definition files (may be repeated)",
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="polysacc",
        description="PolySacc Studio: build polysaccharide structures, functionalize them "
        "and write ready-to-run files for GROMACS, CHARMM, NAMD, AMBER and LAMMPS.",
        epilog="Typical use: 'polysacc build', then 'polysacc functionalize', then "
        "'polysacc export', all in one project directory; or write a recipe file and "
        "use 'polysacc run'. 'polysacc list' shows what can be named.",
    )
    parser.add_argument("--version", action="version", version=f"polysacc {__version__}")
    commands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")

    build = commands.add_parser(
        "build",
        help="start a project with a structure",
        description="Start a project: write its recipe and the structure file.",
    )
    kinds = build.add_subparsers(dest="kind", required=True, metavar="KIND")
    crystal = kinds.add_parser(
        "crystal",
        help="a crystal from unit-cell data",
        description="Build a crystal. Give the cross-section as --supercell, as one "
        "--face for each pair of faces, as --slab (a surface for adsorption, periodic "
        "along the surface and turned towards z) or as --section (a cross-section that "
        "the crystal names), and the length as --dp, --repeats or --length. A size may be "
        "given where a count is expected: write it with its unit, as in 35A or 3.5nm. "
        "Every length of the command line is in angstrom, or has its unit: 1.2nm.",
    )
    crystal.add_argument("crystal", metavar="CRYSTAL", help="crystal id; see 'polysacc list'")
    shape = crystal.add_mutually_exclusive_group(required=True)
    shape.add_argument(
        "--supercell", nargs=2, type=int, metavar=("NA", "NB"), help="block of NA x NB unit cells"
    )
    shape.add_argument(
        "--face",
        nargs=4,
        action="append",
        metavar=("H", "K", "L", "LAYERS"),
        help="a pair of opposite faces (hkl) with LAYERS chain layers between them, or as "
        "many as a thickness takes (35A or 3.5nm); repeat",
    )
    shape.add_argument(
        "--slab",
        nargs=5,
        metavar=("H", "K", "L", "WIDTH", "LAYERS"),
        help="a slab with the face (hkl) as its surface, towards +z: WIDTH cells along "
        "the surface (periodic) and LAYERS lattice planes of the face thick; either may "
        "be a size (40A or 4nm), which is rounded up",
    )
    shape.add_argument(
        "--sheets",
        nargs="+",
        metavar="N",
        help="the number of chains in each sheet, one sheet after the other, such as "
        "3 4 4 4 3; the sheets are parallel to the face of --sheet-face",
    )
    shape.add_argument(
        "--section",
        metavar="NAME",
        help="a cross-section that the definition of the crystal names, such as "
        "fibril_36_hexagonal; see 'polysacc list'",
    )
    crystal.add_argument(
        "--sheet-face",
        nargs=3,
        metavar=("H", "K", "L"),
        help="with --sheets: the face the sheets are parallel to (default 1 0 0)",
    )
    crystal.add_argument(
        "--sheet-shift",
        nargs="+",
        metavar="N",
        help="with --sheets: whole chains by which each sheet is moved along itself, "
        "one number for each sheet (write negative numbers as --sheet-shift=-1,0,1 "
        "or after the other numbers)",
    )
    crystal.add_argument(
        "--up",
        nargs=3,
        type=int,
        metavar=("H", "K", "L"),
        help="turn the crystal so that the face (hkl) looks along +z and the chains run "
        "along x (default: chains along z; a slab has its own face upwards)",
    )
    length = crystal.add_mutually_exclusive_group(required=True)
    length.add_argument("--dp", type=int, help="residues per chain (finite chains)")
    length.add_argument("--repeats", type=int, help="unit cells along the chain axis")
    length.add_argument(
        "--length",
        type=_length,
        metavar="A",
        help="length along the chains in angstrom, rounded up to whole residues (to whole "
        "cells with --periodic-chain)",
    )
    crystal.add_argument(
        "--periodic-chain",
        action="store_true",
        help="bond each chain to its own image (infinite chains); needs --repeats or --length",
    )
    crystal.add_argument("--periodic-a", action="store_true", help="periodic along a (supercell)")
    crystal.add_argument("--periodic-b", action="store_true", help="periodic along b (supercell)")
    crystal.add_argument(
        "--padding", type=_length, help="empty space on each open side of the box, angstrom"
    )
    crystal.add_argument(
        "--bundle",
        nargs=2,
        metavar=("COUNT", "SPACING"),
        help="COUNT of these crystals side by side, SPACING angstrom from centre to centre; "
        "the result is a system of components",
    )
    crystal.add_argument(
        "--bundle-pattern",
        choices=("hexagonal", "square", "row"),
        help="how the crystals of a bundle are arranged (default: hexagonal)",
    )
    crystal.add_argument(
        "--antiparallel",
        action="store_true",
        help="turn every second crystal of a bundle over, so that its chains run the other way",
    )
    chain = kinds.add_parser(
        "chain",
        help="one molecule from a sequence",
        description="Build one linear or branched molecule from a sequence in condensed "
        "notation (see docs/BUILDER.md).",
    )
    chain.add_argument("sequence", metavar="SEQUENCE", help="the sequence, in quotes")
    polymer = kinds.add_parser(
        "polymer",
        help="one molecule whose sequence is written from a description",
        description="Build a polysaccharide from the units of its backbone, their number, "
        "and its side chains. The sequence is written first (the same --seed gives the same "
        "one) and is in the log; see docs/BUILDER.md. Name a polysaccharide from 'polysacc "
        "list polysaccharides', give --unit and --length, or both: what is given replaces "
        "the value of the named polysaccharide.",
    )
    polymer.add_argument(
        "polysaccharide", nargs="?", metavar="POLYSACCHARIDE", help="a named polysaccharide"
    )
    polymer.add_argument("--length", type=int, help="number of backbone units")
    polymer.add_argument(
        "--unit",
        action="append",
        metavar="UNIT[:SHARE]",
        help="a repeating unit of the backbone, a part of a sequence such as DGlcpa1-6 or "
        "'[DXylpa1-6]DGlcpb1-4', with its share where units are mixed (default 1); repeat",
    )
    polymer.add_argument(
        "--arrangement",
        choices=("random", "blocks", "alternating"),
        help="how mixed units are placed: at random in the ratio of the shares (default), "
        "in blocks of --block-length, or in turn",
    )
    polymer.add_argument("--block-length", type=int, help="units per block (default: 4)")
    polymer.add_argument(
        "--branch",
        action="append",
        metavar="KEY=VALUE,...",
        help="a kind of side chain, as link=DGlcpa1-3 (the unit bonded to the chain, here "
        "to position 3) with one of fraction=0.05, count=4 or positions=3+9, and optionally "
        "extension=DGlcpa1-6 (the unit repeated in front of the link), length=3 or "
        "length=1-4 (units per side chain), generations=2 (side chains on side chains), "
        "spacing=2 (residues between branch points), pattern=uniform, on=aDManp+bDManp "
        "(residues that may carry it); repeat",
    )
    polymer.add_argument(
        "--end", choices=("OH", "OME"), help="the reducing end: free (default) or methyl glycoside"
    )
    polymer.add_argument(
        "--sequence-only",
        action="store_true",
        help="print the sequence and what was placed, and stop: nothing is built or written",
    )
    for sub in (chain, polymer):
        _shape(sub)
    for sub in (crystal, chain, polymer):
        sub.add_argument("--name", help="name of the files written (default: system)")
        sub.add_argument("--seed", type=int, help="random seed of the project (default: 0)")
        sub.add_argument(
            "--format",
            nargs="+",
            choices=("pdb", "gro", "cif", "xyz"),
            help="structure files to write (default: pdb)",
        )
        _project(sub)

    func = commands.add_parser(
        "functionalize",
        help="add a modification step to the project",
        description="Add one modification step to the recipe of the project and run it. "
        "Give how many sites as one of --ds, --surface-ds, --fraction, --count or --site.",
    )
    func.add_argument(
        "modification", metavar="MODIFICATION", help="modification id; see 'polysacc list'"
    )
    amount = func.add_mutually_exclusive_group(required=True)
    amount.add_argument("--ds", type=float, help="degree of substitution added by this step")
    amount.add_argument(
        "--surface-ds",
        type=float,
        help="surface degree of substitution added by this step: groups per surface "
        "residue; the step goes to the surface. With --face, the surface residues "
        "counted are those of the named faces only, not of the whole structure",
    )
    amount.add_argument("--fraction", type=float, help="share of the sites in scope, 0 to 1")
    amount.add_argument("--count", type=int, help="number of sites")
    amount.add_argument(
        "--site",
        nargs=3,
        action="append",
        metavar=("CHAIN", "RESIDUE", "POSITION"),
        help="one exact site: chain index, residue number, position (such as O6); repeat",
    )
    func.add_argument("--positions", nargs="+", metavar="POSITION", help="such as O2 O3 O6")
    func.add_argument("--location", choices=("any", "surface", "bulk"))
    func.add_argument(
        "--face",
        nargs=3,
        type=int,
        action="append",
        metavar=("H", "K", "L"),
        help="only sites on this crystal face; repeat for more faces",
    )
    func.add_argument("--chains", nargs="+", type=int, metavar="INDEX", help="chain indices")
    func.add_argument("--residues", nargs="+", type=int, metavar="NUMBER", help="residue numbers")
    func.add_argument("--end", choices=("reducing", "non_reducing"), help="only chain ends")
    func.add_argument("--pattern", choices=("random", "uniform", "blockwise"))
    func.add_argument("--block-length", type=int, help="residues per block (blockwise)")
    func.add_argument("--counterion", metavar="ION", help="neutralize charged groups with this ion")
    func.add_argument("--no-counterions", action="store_true", help="place no counterions")
    func.add_argument(
        "--min-distance", type=_length, help="smallest allowed distance to a new group, angstrom"
    )
    func.add_argument(
        "--charge-area",
        choices=["accessible", "outer"],
        help="area of the surface charge density: solvent-accessible, or the smooth outer shape",
    )
    func.add_argument(
        "--replace", action="store_true", help="drop the earlier steps instead of adding to them"
    )
    func.add_argument("--seed", type=int, help="change the random seed of the project")
    _project(func)

    export = commands.add_parser(
        "export",
        help="assign a force field and write engine files",
        description="Assign a force field to the structure of the project and write the "
        "files of each engine named, with starter input files.",
    )
    export.add_argument("engines", nargs="+", choices=sorted(ENGINES), metavar="ENGINE")
    export.add_argument("--forcefield", metavar="ID", help="force-field id; see 'polysacc list'")
    export.add_argument(
        "--ff-dir", metavar="DIR", help="directory of the force-field files (or POLYSACC_FF_<ID>)"
    )
    export.add_argument("--water", metavar="MODEL", help="water model of the force field")
    export.add_argument(
        "--water-dir", metavar="DIR", help="directory of the water and ion files, if separate"
    )
    export.add_argument(
        "--cutoff",
        type=_length,
        metavar="ANGSTROM",
        help="non-bonded cut-off of the starter inputs (default: the usual one of the "
        "force field in each engine)",
    )
    export.add_argument(
        "--solvate",
        type=_length,
        nargs="?",
        const=12.0,
        metavar="PADDING",
        help="fill a box with solvent, PADDING angstrom around the structure (default 12)",
    )
    export.add_argument("--no-solvate", action="store_true", help="remove solvent from the recipe")
    export.add_argument(
        "--solvent-density",
        type=float,
        metavar="G_PER_CM3",
        help="density of the solvent in the free volume of the box (default 0.997); "
        "it fixes the number of molecules",
    )
    export.add_argument(
        "--solvent-region",
        choices=("all", "above", "below"),
        help="where the solvent goes: everywhere in the box, or only above or below the "
        "structure along z",
    )
    export.add_argument(
        "--solvent-thickness",
        type=_length,
        metavar="ANGSTROM",
        help="depth of the layer of solvent next to the structure; the rest of the box stays empty",
    )
    export.add_argument(
        "--packer",
        choices=("lattice", "packmol"),
        help="what places the solvent molecules: the built-in lattice (default) or the "
        "program Packmol (see 'polysacc config --tool')",
    )
    export.add_argument(
        "--cell",
        type=_length,
        nargs=3,
        metavar=("X", "Y", "Z"),
        help="lengths of the box in angstrom; 0 for a length that the structure sets "
        "(always so in its periodic directions)",
    )
    export.add_argument(
        "--position",
        choices=("center", "bottom", "top"),
        help="where the structure is in the box along z (default center)",
    )
    export.add_argument(
        "--gap",
        type=_length,
        metavar="ANGSTROM",
        help="with --position bottom or top: distance of the structure from that end "
        "of the box (default 0)",
    )
    export.add_argument(
        "--allow-incomplete",
        action="store_true",
        help="write files even when parameters are missing (not for simulation)",
    )
    export.add_argument(
        "--allow-periodic-bonds",
        action="store_true",
        help="AMBER: write a topology with bonds across the box",
    )
    _project(export)

    runner = commands.add_parser(
        "run",
        help="run a recipe file end to end",
        description="Run a recipe file: build, functionalize, solvate, assign and export.",
    )
    runner.add_argument("recipe", type=Path, metavar="RECIPE", help="the recipe file (YAML)")
    runner.add_argument("-o", "--output", type=Path, metavar="DIR", help="output directory")
    runner.add_argument(
        "--dry-run", action="store_true", help="check the recipe and list the files; write nothing"
    )
    runner.add_argument(
        "--set",
        action="append",
        default=[],
        dest="variations",
        metavar="PLACE=VALUES",
        help="batch run: give a place in the recipe each of the comma-separated values, "
        "one run per value in a directory of its own, for example structure.dp=10,20,40. "
        "Places joined by commas change together; several --set make a grid",
    )

    studio = commands.add_parser(
        "studio",
        help="open the graphical interface",
        description="Open the graphical interface (needs: pip install polysacc[gui]). "
        "It reads and writes the same recipe files as 'polysacc run'.",
    )
    studio.add_argument("recipe", nargs="?", type=Path, metavar="RECIPE", help="a recipe to open")

    minimizer = commands.add_parser(
        "minimize",
        help="run the starter minimization of exported files in a simulation program",
        description="Start the simulation programs on the files of a finished run: the "
        "starter energy minimization of each engine, with the commands of docs/EXPORT.md. "
        "The programs are those of 'polysacc config'. Exit status 1 when a run fails.",
    )
    minimizer.add_argument(
        "directory", type=Path, metavar="DIR", help="the output directory of a run"
    )
    minimizer.add_argument(
        "--engine", action="append", default=None, metavar="ENGINE",
        help="gromacs, lammps, amber, charmm or namd; repeat for several "
        "(default: every engine whose files are there and whose program is set)",
    )  # fmt: skip
    minimizer.add_argument("--timeout", type=float, metavar="SECONDS", help="stop a run after this")
    minimizer.add_argument(
        "--dry-run", action="store_true", help="show the commands; start nothing"
    )

    config = commands.add_parser(
        "config",
        help="show or set where force-field files and simulation programs are",
        description="Show what is installed and set up on this computer, or store where "
        "the force-field files and the simulation programs are. A recipe that names no "
        "directory then uses these. The settings file is named in the output.",
    )
    config.add_argument(
        "--ff-dir", nargs=2, action="append", default=[], metavar=("FORCEFIELD", "DIR"),
        help="directory of the files of a force field",
    )  # fmt: skip
    config.add_argument(
        "--water-dir", nargs=2, action="append", default=[], metavar=("FORCEFIELD", "DIR"),
        help="directory of its water and ion files, where they are separate",
    )  # fmt: skip
    config.add_argument(
        "--engine", nargs=2, action="append", default=[], metavar=("ENGINE", "COMMAND"),
        help="the command that starts a simulation program, for example: gromacs gmx",
    )  # fmt: skip
    config.add_argument(
        "--tool", nargs=2, action="append", default=[], metavar=("PROGRAM", "COMMAND"),
        help="the command that starts another program, for example: packmol packmol",
    )  # fmt: skip
    config.add_argument(
        "--length-unit", choices=("angstrom", "nm"),
        help="the unit in which the window shows and takes lengths",
    )  # fmt: skip
    config.add_argument(
        "--reopen-last", choices=("yes", "no"),
        help="whether the window opens the project worked on last when it starts",
    )  # fmt: skip
    config.add_argument(
        "--find-engines", action="store_true",
        help="store the programs found on the search path",
    )  # fmt: skip

    figure = commands.add_parser(
        "figure",
        help="draw a picture of a structure: PNG, JPEG, TIFF, PDF, SVG or EPS",
        description="Draw a picture. FILE is a figure file (docs/FIGURES.md), or a recipe or "
        "a structure file (PDB, GRO, CIF, XYZ), which is drawn with the look of --preset. "
        "The options change the figure for this run. Pictures drawn in 3D need: "
        "pip install polysacc[gui].",
    )
    figure.add_argument("file", type=Path, metavar="FILE", help="figure, recipe or structure")
    figure.add_argument(
        "-o", "--output", type=Path, metavar="IMAGE",
        help="the image; its ending names the format (default: the name of FILE with the "
        "ending of the format, in the current directory)",
    )  # fmt: skip
    figure.add_argument("--preset", choices=sorted(PRESETS), help="the look of the figure")
    figure.add_argument("--format", choices=FORMATS, help="the format of the image")
    figure.add_argument("--dpi", type=float, metavar="N", help="dots per inch")
    figure.add_argument("--width", type=float, metavar="W", help="width in --unit")
    figure.add_argument("--height", type=float, metavar="H", help="height in --unit")
    figure.add_argument("--unit", choices=("mm", "cm", "in", "px"), help="unit of the size")
    figure.add_argument(
        "--along", metavar="DIRECTION",
        help="look along x, y, z, a, b, c or the opposite (-x ...)",
    )  # fmt: skip
    figure.add_argument("--transparent", action="store_true", help="no background")
    figure.add_argument(
        "--raster-model", action="store_true",
        help="PDF, SVG, EPS: the model as a picture, text and lines as vector shapes",
    )  # fmt: skip
    figure.add_argument(
        "--movie", type=Path, metavar="FILE",
        help="also write a turn of the model: .gif, .mp4, or a folder of numbered frames",
    )  # fmt: skip
    figure.add_argument(
        "--geometry", type=Path, metavar="FILE",
        help=f"also write the model for another program: {', '.join(GEOMETRY_FORMATS)}",
    )  # fmt: skip
    figure.add_argument(
        "--save-figure", type=Path, metavar="YAML",
        help="also write the figure with the options of this run as a figure file",
    )  # fmt: skip
    figure.add_argument(
        "--no-image", action="store_true",
        help="write no image (with --movie, --geometry or --save-figure)",
    )  # fmt: skip

    lister = commands.add_parser(
        "list",
        help="show the crystals, modifications, force fields and engines that can be named",
        description="Show what can be named in a command or a recipe.",
    )
    lister.add_argument("what", nargs="?", metavar="KIND", help="show only this kind")
    lister.add_argument("--definitions", action="append", default=None, metavar="DIR")
    return parser


def _shape(sub: argparse.ArgumentParser) -> None:
    """The options for the shape of a molecule built from a sequence."""
    sub.add_argument(
        "--allow-overlap", action="store_true", help="build even if atoms come too close"
    )
    sub.add_argument(
        "--counterion",
        metavar="ION",
        help="neutralize the charge of the residues with this ion (for a molecule of "
        "charged residues, such as uronates with sodium or glucosamine with chloride)",
    )
    sub.add_argument(
        "--coil",
        type=float,
        metavar="DEGREES",
        help="build a random coil: each linkage torsion (phi, psi) is that of the linkage "
        "definition changed by a random angle of at most DEGREES (above 0, at most 180); "
        "the chain avoids itself. The same --seed gives the same coil. A starting shape, "
        "not an equilibrium conformation",
    )
    sub.add_argument(
        "--coil-clearance",
        type=_length,
        metavar="A",
        help="smallest distance between heavy atoms of residues of a coil that are not "
        "linked, angstrom (default: 3.5)",
    )
    sub.add_argument(
        "--torsion-search",
        type=float,
        nargs="?",
        const=30.0,
        metavar="DEGREES",
        help="where residues come too close with the torsions of the linkage definitions, "
        "turn them about their linkages in steps of DEGREES (default: 30), the smallest turn "
        "first, until they are apart. Nothing is random. Not together with --coil",
    )
    sub.add_argument(
        "--torsion-clearance",
        type=_length,
        metavar="A",
        help="smallest distance between heavy atoms of residues that are not linked, in a "
        "torsion search, angstrom (default: 3.0)",
    )


def _set(data: dict[str, Any], key: str, value: Any) -> None:
    if value is not None:
        data[key] = value


def _unit(text: str) -> dict[str, Any]:
    unit, colon, share = text.rpartition(":")
    if not colon:
        return {"unit": text}
    try:
        return {"unit": unit, "share": float(share)}
    except ValueError:
        raise ValueError(f"--unit {text}: the share after ':' is a number") from None


def _branch(text: str) -> dict[str, Any]:
    branch: dict[str, Any] = {}
    for part in text.split(","):
        key, equals, value = part.strip().partition("=")
        if not equals or not value:
            raise ValueError(f"--branch {text}: {part!r} is not KEY=VALUE")
        try:
            if key in ("link", "extension", "pattern"):
                branch[key] = value
            elif key == "fraction":
                branch[key] = float(value)
            elif key in ("count", "generations", "spacing"):
                branch[key] = int(value)
            elif key == "length":
                low, dash, high = value.partition("-")
                branch[key] = [int(low), int(high)] if dash else int(low)
            elif key == "positions":
                branch[key] = [int(number) for number in value.split("+")]
            elif key == "on":
                branch[key] = value.split("+")
            else:
                raise ValueError(
                    f"--branch {text}: no key {key!r}; the keys are link, extension, length, "
                    "fraction, count, positions, pattern, on, spacing, generations"
                )
        except ValueError as error:
            if str(error).startswith("--branch"):
                raise
            raise ValueError(f"--branch {text}: {value!r} is not a value for {key}") from None
    return branch


def _length(text: str) -> float:
    """A length of the command line, in angstrom: a number, or a number with
    its unit (35A, 3.5nm)."""
    try:
        return float(parse_length(text))
    except ValueError as error:
        raise argparse.ArgumentTypeError(str(error)) from None


def _sized(text: str, count: str, size: str, option: str) -> dict[str, Any]:
    """A count, or a size written with its unit (35A, 3.5nm), as a recipe key."""
    try:
        return {count: int(text)}
    except ValueError:
        pass
    try:
        if not text[-1:].isalpha():  # a number without a unit is a count
            raise ValueError(text)
        return {size: float(parse_length(text))}
    except ValueError:
        raise ValueError(
            f"{option}: {text!r} is neither a whole number ({count}) nor a size written "
            "with its unit, such as 35A or 3.5nm"
        ) from None


def _hkl(values: list[str], option: str) -> list[int]:
    try:
        return [int(value) for value in values]
    except ValueError:
        raise ValueError(f"{option}: the indices h k l are whole numbers") from None


def _whole(values: list[str], option: str) -> list[int]:
    """Whole numbers given one by one or with commas between them."""
    try:
        return [int(part) for value in values for part in value.split(",") if part.strip()]
    except ValueError:
        raise ValueError(f"{option}: whole numbers are needed") from None


def _build(args: argparse.Namespace) -> Recipe:
    structure: dict[str, Any]
    if args.kind == "crystal":
        structure = {"type": "crystal", "crystal": args.crystal}
        if args.supercell is not None:
            structure["supercell"] = {
                "na": args.supercell[0],
                "nb": args.supercell[1],
                "periodic": [args.periodic_a, args.periodic_b],
            }
        elif args.slab is not None:
            structure["slab"] = {
                "hkl": _hkl(args.slab[:3], "--slab"),
                **_sized(args.slab[3], "width", "span", "--slab"),
                **_sized(args.slab[4], "layers", "thickness", "--slab"),
            }
        elif args.section is not None:
            structure["section"] = args.section
        elif args.sheets is not None:
            structure["sheets"] = {
                "hkl": _hkl(args.sheet_face or ["1", "0", "0"], "--sheet-face"),
                "chains": _whole(args.sheets, "--sheets"),
            }
            if args.sheet_shift is not None:
                structure["sheets"]["shift"] = _whole(args.sheet_shift, "--sheet-shift")
        else:
            structure["faces"] = [
                {
                    "hkl": _hkl(face[:3], "--face"),
                    **_sized(face[3], "layers", "thickness", "--face"),
                }
                for face in args.face
            ]
        _set(structure, "up", args.up)
        _set(structure, "dp", args.dp)
        _set(structure, "repeats", args.repeats)
        _set(structure, "length", args.length)
        _set(structure, "padding", args.padding)
        structure["periodic_chain"] = args.periodic_chain
    else:
        if args.kind == "polymer":
            structure = {"type": "polymer", "allow_overlap": args.allow_overlap}
            _set(structure, "polysaccharide", args.polysaccharide)
            _set(structure, "length", args.length)
            _set(structure, "arrangement", args.arrangement)
            _set(structure, "block_length", args.block_length)
            _set(structure, "end", args.end)
            if args.unit:
                structure["backbone"] = [_unit(text) for text in args.unit]
            if args.branch:
                structure["branches"] = [_branch(text) for text in args.branch]
        else:
            structure = {
                "type": "chain",
                "sequence": args.sequence,
                "allow_overlap": args.allow_overlap,
            }
        if args.coil is not None:
            structure["coil"] = {"spread": args.coil}
            _set(structure["coil"], "clearance", args.coil_clearance)
        elif args.coil_clearance is not None:
            raise ValueError("--coil-clearance needs --coil")
        if args.torsion_search is not None:
            structure["torsion_search"] = {"step": args.torsion_search}
            _set(structure["torsion_search"], "clearance", args.torsion_clearance)
        elif args.torsion_clearance is not None:
            raise ValueError("--torsion-clearance needs --torsion-search")
    data: dict[str, Any] = {"structure": structure}
    bundle = getattr(args, "bundle", None)
    if bundle is not None:
        try:
            made = {"count": int(bundle[0]), "spacing": float(parse_length(bundle[1]))}
        except ValueError:
            raise ValueError(
                "--bundle takes a whole number and a distance (angstrom, or with its unit: 4.8nm)"
            ) from None
        _set(made, "pattern", args.bundle_pattern)
        made["antiparallel"] = args.antiparallel
        data = {"components": [{"name": "crystal", "structure": structure, "bundle": made}]}
    elif args.kind == "crystal" and (args.bundle_pattern or args.antiparallel):
        raise ValueError("--bundle-pattern and --antiparallel need --bundle")
    if getattr(args, "counterion", None) is not None:
        data["functionalize"] = {"counterions": {"ion": args.counterion}}
    _set(data, "name", args.name)
    _set(data, "seed", args.seed)
    _set(data, "structure_files", args.format)
    _set(data, "definitions", args.definitions)
    return parse_recipe(data, "polysacc build")


def _existing(args: argparse.Namespace) -> dict[str, Any]:
    path = args.project / RECIPE_FILE
    if not path.is_file():
        raise RecipeError(f"{path} not found: start the project with 'polysacc build'")
    data = load_recipe(path).model_dump(mode="json")
    if args.definitions is not None:
        data["definitions"] = args.definitions
    return data


def _functionalize(args: argparse.Namespace) -> Recipe:
    data = _existing(args)
    step: dict[str, Any] = {"modification": args.modification}
    _set(step, "ds", args.ds)
    _set(step, "surface_ds", args.surface_ds)
    _set(step, "fraction", args.fraction)
    _set(step, "count", args.count)
    if args.site is not None:
        step["sites"] = [[int(chain), int(residue), site] for chain, residue, site in args.site]
    _set(step, "positions", args.positions)
    _set(step, "location", args.location)
    _set(step, "faces", args.face)
    _set(step, "chains", args.chains)
    _set(step, "residue_numbers", args.residues)
    _set(step, "end", args.end)
    _set(step, "pattern", args.pattern)
    _set(step, "block_length", args.block_length)
    section = data.get("functionalize") or {}
    section["steps"] = ([] if args.replace else list(section.get("steps", []))) + [step]
    if args.counterion is not None:
        section["counterions"] = {**(section.get("counterions") or {}), "ion": args.counterion}
    if args.no_counterions:
        section["counterions"] = None
    _set(section, "min_distance", args.min_distance)
    _set(section, "charge_area", args.charge_area)
    data["functionalize"] = section
    _set(data, "seed", args.seed)
    return parse_recipe(data, "polysacc functionalize")


def _export(args: argparse.Namespace) -> Recipe:
    data = _existing(args)
    forcefield = dict(data.get("forcefield") or {})
    if args.forcefield is not None and args.forcefield != forcefield.get("id"):
        forcefield = {"id": args.forcefield}
    if not forcefield:
        raise RecipeError("name a force field with --forcefield; see 'polysacc list forcefields'")
    for key, value in (
        ("directory", args.ff_dir),
        ("water_directory", args.water_dir),
    ):
        if value is not None:
            # kept absolute: the recipe must not depend on where it was typed
            forcefield[key] = Path(value).resolve().as_posix()
    _set(forcefield, "water", args.water)
    data["forcefield"] = forcefield
    data["export"] = [
        {
            "engine": engine,
            "cutoff": args.cutoff,
            "allow_incomplete": args.allow_incomplete,
            "allow_periodic_bonds": args.allow_periodic_bonds and engine == "amber",
        }
        for engine in args.engines
    ]
    if args.solvate is not None:
        data["solvate"] = {**(data.get("solvate") or {}), "padding": args.solvate}
    if args.solvent_density is not None:
        data["solvate"] = {**(data.get("solvate") or {}), "density": args.solvent_density}
    for key, value in (
        ("region", args.solvent_region),
        ("thickness", args.solvent_thickness),
        ("packer", args.packer),
    ):
        if value is not None:
            data["solvate"] = {**(data.get("solvate") or {}), key: value}
    if args.no_solvate:
        data["solvate"] = None
    cell = dict(data.get("cell") or {})
    for key, length in zip("xyz", args.cell or ()):
        if length < 0:
            raise RecipeError("--cell: a length cannot be negative")
        if length:
            cell[key] = length
        else:
            cell.pop(key, None)
    _set(cell, "position", args.position)
    _set(cell, "gap", args.gap)
    if cell:
        data["cell"] = cell
    return parse_recipe(data, "polysacc export")


def _report(result: Any, out: Any, err: Any) -> None:
    print(result.log, file=out, end="" if result.log.endswith("\n") else "\n")
    for note in result.warnings:
        print(f"polysacc: warning: {note}", file=err)
    if not result.dry_run:
        print(f"written to {result.directory}", file=out)


def _staged(args: argparse.Namespace, recipe: Recipe, out: Any, err: Any) -> None:
    project: Path = args.project
    path = project / RECIPE_FILE
    if getattr(args, "sequence_only", False):
        made = generate_sequence(recipe, base=project).record
        made = {"polysaccharide": getattr(recipe.structure, "polysaccharide", None), **made}
        print("\n".join(polymer_lines(made)), file=out)
        return
    if args.command == "build" and path.exists() and not args.dry_run:
        raise RecipeError(
            f"{path} exists already: use another project directory (-p), or remove the file"
        )
    result = run(recipe, project, dry_run=args.dry_run)
    if not args.dry_run:
        save_recipe(recipe, path)
    _report(result, out, err)


def _minimize(args: argparse.Namespace, out: Any) -> int:
    settings = load_settings()
    there = available(args.directory)
    engines = args.engine
    if engines is None:
        engines = [e for e in there if settings.engines.get(e) or find_program(e)]
        if not engines:
            raise RecipeError(
                f"{args.directory}: nothing to run. Files are there for: "
                f"{', '.join(there) or 'no engine'}; programs are set for: "
                f"{', '.join(settings.engines) or 'none'} (see 'polysacc config')"
            )
    failed = False
    for engine in engines:
        if args.dry_run:
            command = settings.engines.get(engine) or find_program(engine) or engine.upper()
            for words in minimization_commands(args.directory, engine, command):
                print(" ".join(words), file=out)
            continue
        result = minimize(
            args.directory, engine, settings=settings, timeout=args.timeout,
            on_output=lambda line: print(line, file=out),
        )  # fmt: skip
        print(result.summary(), file=out)
        failed = failed or not result.ok
    return 1 if failed else 0


def _figure(args: argparse.Namespace, out: Any) -> None:
    drawn, base = open_figure(args.file, args.preset)
    changes: dict[str, Any] = {}
    for place, value in (
        ("size.dpi", args.dpi),
        ("size.width", args.width),
        ("size.height", args.height),
        ("size.unit", args.unit),
        ("output.format", args.format),
        ("camera.along", args.along),
        ("output.transparent", args.transparent or None),
        ("output.raster_model", args.raster_model or None),
    ):
        if value is not None:
            part, key = place.split(".")
            changes.setdefault(part, {})[key] = value
    if args.output is not None:
        ending = args.output.suffix.lower().lstrip(".")
        named = {"jpg": "jpeg", "tif": "tiff"}.get(ending, ending)
        if named in FORMATS:  # the ending of the image names the format
            if args.format not in (None, named):
                raise RecipeError(
                    f"--format {args.format} and the ending of {args.output.name} name two "
                    "formats: give one of them"
                )
            changes.setdefault("output", {})["format"] = named
    if args.along is not None and drawn.panels:
        raise RecipeError(
            "--along: the figure has several views (panels), each with its own camera"
        )
    if args.no_image and args.movie is None and args.geometry is None:
        if args.save_figure is None:
            raise RecipeError("--no-image: nothing is left to write")
    if changes:
        drawn = with_changes(drawn, changes, "the options")
    if args.save_figure is not None:
        kept = drawn
        moved: dict[str, Any] = {}
        # the files a figure names are named from where the figure file lies
        for place, name in (("source", drawn.source), ("file", drawn.output.file)):
            if name is None:
                continue
            there = (base / name).resolve()
            try:
                named = os.path.relpath(there, args.save_figure.resolve().parent)
            except ValueError:  # another drive
                named = str(there)
            moved[place] = Path(named).as_posix()
        if moved:
            new: dict[str, Any] = {}
            if "source" in moved:
                new["source"] = moved["source"]
            if "file" in moved:
                new["output"] = {"file": moved["file"]}
            kept = with_changes(drawn, new)
        save_figure(kept, args.save_figure)
        print(f"wrote {args.save_figure}", file=out)
    wanted = not args.no_image or args.movie is not None or args.geometry is not None
    if not wanted:
        return
    scene = load_source(drawn, base)
    try:
        from polysacc.draw import draw_figure, write_geometry, write_movie
    except ImportError as error:
        raise RecipeError(
            f"drawing needs more packages ({error}): pip install polysacc[gui]"
        ) from error
    results = []
    if not args.no_image:
        target = args.output
        if target is not None and target.is_dir():  # a folder: the usual name, in it
            target = target / args.file.stem
        if target is None and drawn.output.file is not None:
            target = base / drawn.output.file
            if args.format is not None:  # the option outranks the name in the file
                target = target.with_suffix("." + args.format)
        if target is None:
            target = Path(args.file.stem)
        results.append(draw_figure(scene, drawn, target))
    if args.movie is not None:
        results.append(write_movie(scene, drawn, args.movie))
    if args.geometry is not None:
        results.append(write_geometry(scene, drawn, args.geometry))
    for result in results:
        if len(result.files) > 3:
            print(f"wrote {len(result.files)} files in {result.files[0].parent}", file=out)
        else:
            for path in result.files:
                print(f"wrote {path}", file=out)
        for note in result.notes:
            print(f"  {note}", file=out)


def _config(args: argparse.Namespace) -> str:
    """Store what was given, then say what is set up."""
    settings = load_settings()
    report = installation(settings)
    changed = False
    for key, directory in (*args.ff_dir, *args.water_dir):
        if key not in report["forcefields"]:
            known = ", ".join(report["forcefields"])
            raise RecipeError(f"there is no force field {key!r}; known: {known}")
        if not Path(directory).is_dir():
            raise RecipeError(f"{directory} is not a directory")
    for key, directory in args.ff_dir:
        data = settings.forcefields.get(key, ForceFieldLocation())
        settings.forcefields[key] = data.model_copy(
            update={"directory": str(Path(directory).resolve())}
        )
        changed = True
    for key, directory in args.water_dir:
        data = settings.forcefields.get(key, ForceFieldLocation())
        settings.forcefields[key] = data.model_copy(
            update={"water_directory": str(Path(directory).resolve())}
        )
        changed = True
    for key, command in args.engine:
        if key not in report["engines"]:
            raise RecipeError(f"there is no engine {key!r}; known: {', '.join(report['engines'])}")
        settings.engines[key] = command
        changed = True
    for key, command in args.tool:
        if key not in report["tools"]:
            raise RecipeError(f"there is no program {key!r}; known: {', '.join(report['tools'])}")
        settings.tools[key] = command
        changed = True
    if args.length_unit is not None and args.length_unit != settings.length_unit:
        settings.length_unit = args.length_unit
        changed = True
    if args.reopen_last is not None and (args.reopen_last == "yes") != settings.reopen_last:
        settings.reopen_last = args.reopen_last == "yes"
        changed = True
    if args.find_engines:
        for key in report["engines"]:
            found = find_program(key)
            if found is not None and key not in settings.engines:
                settings.engines[key] = found
                changed = True
    if changed:
        save_settings(settings)
    return format_installation(installation(settings))


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command line; returns the exit status."""
    given = list(sys.argv[1:] if argv is None else argv)
    for place in range(len(given) - 1):
        # a direction such as -z is a value, not an option: --along -z
        if given[place] == "--along" and given[place + 1].lstrip("-") in tuple("xyzabc"):
            given[place : place + 2] = [f"--along={given[place + 1]}", ""]
    args = _parser().parse_args([word for word in given if word != ""])
    out, err = sys.stdout, sys.stderr
    for stream in (out, err):
        # a program may print a character that the console cannot show (seen:
        # the date of NAMD on Windows); it is replaced, not an error
        try:
            stream.reconfigure(errors="replace")  # type: ignore[union-attr]
        except (AttributeError, ValueError):
            pass
    try:
        if args.command == "studio":
            from polysacc.gui import launch

            return launch(args.recipe)
        if args.command == "minimize":
            return _minimize(args, out)
        if args.command == "config":
            print(_config(args), file=out)
            return 0
        if args.command == "figure":
            _figure(args, out)
            return 0
        if args.command == "list":
            listing = catalog(tuple(args.definitions or ()))
            if args.what is not None and args.what not in listing:
                raise RecipeError(f"nothing to list as {args.what!r}; kinds: {', '.join(listing)}")
            for kind, entries in listing.items():
                if args.what in (None, kind):
                    print(f"{kind}:", file=out)
                    for entry in entries:
                        print(f"  {entry}", file=out)
        elif args.command == "run":
            recipe = load_recipe(args.recipe)
            base = args.recipe.parent
            if recipe.sweep or args.variations:
                extra = tuple(parse_variation(text) for text in args.variations)
                batch = sweep(recipe, base, extra=extra, dry_run=args.dry_run, output=args.output)
                _report(batch, out, err)
            else:
                _report(run(recipe, base, dry_run=args.dry_run, output=args.output), out, err)
        else:
            builders = {"build": _build, "functionalize": _functionalize, "export": _export}
            _staged(args, builders[args.command](args), out, err)
    except (ValueError, OSError, NotImplementedError, RuntimeError) as error:
        print(f"polysacc: error: {error}", file=err)
        return 2
    return 0
