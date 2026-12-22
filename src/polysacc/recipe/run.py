"""Run a recipe: build, functionalize, solvate, assign a force field, export.

This is the one entry point the command line and the graphical interface use.
Every run writes a log with the version, the inputs, the seed and the
citations of the structures and force fields used.
"""

from __future__ import annotations

import datetime
import json
import platform
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path
from typing import Any

import numpy as np

from polysacc import __version__
from polysacc.build import (
    Coil,
    EndGroupWarning,
    Face,
    Faces,
    Supercell,
    TorsionSearch,
    Unit,
    build_crystal,
    build_glycan,
    format_sequence,
    parse_sequence,
    place_in_cell,
    slab,
    solvate,
)
from polysacc.build.polymer import Generated, Polymer, generate
from polysacc.chem import (
    Counterions,
    Report,
    Scope,
    Step,
    Target,
    add_end_group,
    formal_charge,
    functionalize,
)
from polysacc.core.system import System
from polysacc.core.topology import Topology
from polysacc.defs import Registry
from polysacc.defs.models import ForceFieldDef, Source, WaterModel
from polysacc.export import (
    minimum_image_problem,
    usual_cutoff,
    write_amber,
    write_charmm,
    write_gromacs,
    write_lammps,
)
from polysacc.ff import assign, load_forcefield
from polysacc.ff.load import forcefield_directory, water_files_directory
from polysacc.io import write_gro, write_mmcif, write_pdb, write_xyz
from polysacc.recipe.model import (
    ChainSpec,
    CrystalSpec,
    ExportSpec,
    PolymerSpec,
    Recipe,
    RecipeError,
    StepSpec,
    TorsionSearchSpec,
    format_recipe,
)
from polysacc.recipe.packmol import pack
from polysacc.recipe.scene import Scene, make_scene
from polysacc.recipe.settings import load_settings

# engine -> (directory and writer name, force-field families it can take)
ENGINES: dict[str, tuple[str, tuple[str, ...]]] = {
    "gromacs": ("gromacs", ("charmm", "amber")),
    "charmm": ("charmm", ("charmm",)),
    "namd": ("charmm", ("charmm",)),
    "amber": ("amber", ("amber",)),
    "lammps": ("lammps", ("charmm", "amber")),
}
STRUCTURE_WRITERS: dict[str, Callable[[System, Path], None]] = {
    "pdb": write_pdb,
    "gro": write_gro,
    "cif": write_mmcif,
    "xyz": write_xyz,
}
DEFAULT_SOLVENT = "water"


@dataclass
class Result:
    """What a run did. ``system`` and ``topology`` are ``None`` after a dry run."""

    recipe: Recipe
    directory: Path
    dry_run: bool
    log: str
    files: dict[str, Path] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    system: System | None = None
    topology: Topology | None = None
    report: Report | None = None
    formal_charge: int | None = None
    scene: Scene | None = None

    @property
    def charge_area(self) -> str:
        """The area the recipe asks the surface charge density for."""
        spec = self.recipe.functionalize
        return "accessible" if spec is None else spec.charge_area

    @property
    def charge_density(self) -> float:
        """Surface charge density per the area chosen, in e/nm2; zero where
        the structure has no such area or nothing was modified."""
        if self.report is None:
            return 0.0
        if self.charge_area == "outer":
            return self.report.envelope_charge_e_per_nm2
        return self.report.surface_charge_e_per_nm2

    def summary(self) -> dict[str, Any]:
        """The numbers a display shows, as plain data; empty after a dry run.

        ``net_charge`` is the sum of the partial charges and is ``None`` until
        a force field is assigned; ``formal_charge`` is always known.
        """
        system, report, topology = self.system, self.report, self.topology
        if system is None:
            return {}
        return {
            "atoms": system.n_atoms,
            "residues": system.n_residues,
            "chains": system.n_chains,
            "box": None if system.box is None else [float(v) for v in system.box.parameters],
            "substituents": 0 if report is None else report.substituents,
            "degree_of_substitution": 0.0 if report is None else report.degree_of_substitution,
            "ds_by_position": {} if report is None else dict(report.ds_by_position),
            "ds_by_modification": {} if report is None else dict(report.ds_by_modification),
            "surface_residues": 0 if report is None else report.surface_residues,
            "surface_ds": 0.0 if report is None else report.surface_ds,
            "surface_ds_by_modification": {}
            if report is None
            else dict(report.surface_ds_by_modification),
            "face_surface_residues": 0 if report is None else report.face_surface_residues,
            "face_surface_ds": 0.0 if report is None else report.face_surface_ds,
            "surface_sites": {} if report is None else dict(report.surface_sites),
            "content_mmol_per_kg": {} if report is None else dict(report.content_mmol_per_kg),
            "element_wt_percent": {} if report is None else dict(report.element_wt_percent),
            "surface_area_nm2": 0.0 if report is None else report.surface_area_nm2,
            "surface_charge_e_per_nm2": 0.0 if report is None else report.surface_charge_e_per_nm2,
            "envelope_area_nm2": 0.0 if report is None else report.envelope_area_nm2,
            "envelope_charge_e_per_nm2": 0.0
            if report is None
            else report.envelope_charge_e_per_nm2,
            "charge_faces": [] if report is None else [list(f) for f in report.envelope_faces],
            "charge_area": self.charge_area,
            "charge_density_e_per_nm2": self.charge_density,
            "counterions": {} if report is None else dict(report.counterions),
            "formal_charge": self.formal_charge,
            "net_charge": None if topology is None else round(topology.net_charge, 4) + 0.0,
            "topology": None
            if topology is None
            else {
                "forcefield": topology.forcefield,
                "complete": topology.complete,
                "problems": len(topology.problems),
                "missing": len(topology.missing),
            },
            "warnings": list(self.warnings),
        }


def _resolve(base: Path, path: str) -> Path:
    given = Path(path).expanduser()
    return given if given.is_absolute() else base / given


def _registry(recipe: Recipe, base: Path) -> Registry:
    registry = Registry.default()
    for directory in recipe.definitions:
        path = _resolve(base, directory)
        if not path.is_dir():
            raise RecipeError(f"definitions: {path} is not a directory")
        registry.add_directory(path)
    return registry


def _water_model(definition: ForceFieldDef, water: str | None) -> WaterModel | None:
    for model in definition.water_models:
        if (water is None and model.status == "standard") or model.id == water:
            return model
    return None


def _solvent(recipe: Recipe, registry: Registry) -> str:
    """The solvent definition: the one named, or that of the water model."""
    assert recipe.solvate is not None
    if recipe.solvate.solvent is not None:
        return recipe.solvate.solvent
    if recipe.forcefield is not None and recipe.forcefield.id in registry.forcefields:
        definition = registry.forcefield(recipe.forcefield.id)
        model = _water_model(definition, recipe.forcefield.water)
        if model is not None and model.solvent is not None:
            return model.solvent
    return DEFAULT_SOLVENT


def _known(table: dict[str, Any], key: str, what: str, where: str) -> str | None:
    if key in table:
        return None
    return f"{where}: no {what} {key!r} (known: {', '.join(sorted(table)) or 'none'})"


def check(recipe: Recipe, registry: Registry) -> list[str]:
    """Everything wrong with a recipe that can be seen without building."""
    problems: list[str | None] = []
    structure = recipe.structure
    if isinstance(structure, CrystalSpec):
        problems.append(_known(registry.crystals, structure.crystal, "crystal", "structure"))
    elif isinstance(structure, PolymerSpec):
        try:
            generate_sequence(recipe, registry)
        except ValueError as error:
            problems.append(f"structure: {error}")
    else:
        try:
            parse_sequence(structure.sequence, registry)
        except ValueError as error:
            problems.append(f"structure.sequence: {error}")
    if recipe.functionalize is not None:
        for n, step in enumerate(recipe.functionalize.steps):
            problems.append(
                _known(
                    registry.modifications,
                    step.modification,
                    "modification",
                    f"functionalize.steps.{n}",
                )
            )
        ions = recipe.functionalize.counterions
        if ions is not None:
            problems.append(_known(registry.residues, ions.ion, "ion", "functionalize.counterions"))
    definition = None
    if recipe.forcefield is not None:
        spec = recipe.forcefield
        problems.append(_known(registry.forcefields, spec.id, "force field", "forcefield"))
        if spec.id in registry.forcefields:
            definition = registry.forcefield(spec.id)
            models = {model.id: model for model in definition.water_models}
            if spec.water is not None:
                problems.append(_known(models, spec.water, "water model", "forcefield.water"))
    if recipe.solvate is not None:
        solvent = _solvent(recipe, registry)
        problems.append(_known(registry.residues, solvent, "solvent", "solvate"))
        if definition is not None and recipe.forcefield is not None:
            model = _water_model(definition, recipe.forcefield.water)
            if model is not None and model.solvent not in (None, solvent):
                problems.append(
                    f"solvate: solvent {solvent!r} does not fit water model {model.name} of "
                    f"{definition.name}, which needs {model.solvent!r}"
                )
    directories: dict[str, str] = {}
    for n, entry in enumerate(recipe.export):
        directory, families = ENGINES[entry.engine]
        if directory in directories:
            problems.append(
                f"export.{n}: {entry.engine} and {directories[directory]} share one set of "
                "files; list one of them"
            )
        directories[directory] = entry.engine
        if definition is not None and definition.family not in families:
            problems.append(
                f"export.{n}: {entry.engine} files cannot be written for {definition.name}; "
                "do not mix force-field families"
            )
    return [p for p in problems if p is not None]


def polymer_of(structure: PolymerSpec, registry: Registry, seed: int = 0) -> Polymer:
    """The polymer a recipe describes: the values of the named polysaccharide,
    each replaced by the one the recipe gives."""
    named = None
    if structure.polysaccharide is not None:
        if structure.polysaccharide not in registry.polysaccharides:
            known = ", ".join(sorted(registry.polysaccharides)) or "none"
            raise RecipeError(
                f"no polysaccharide {structure.polysaccharide!r} is defined (known: {known})"
            )
        named = registry.polysaccharide(structure.polysaccharide)

    def value(key: str, default: Any = None) -> Any:
        given = getattr(structure, key)
        if given is not None:
            return given
        return default if named is None else getattr(named, key)

    return Polymer(
        backbone=value("backbone"),
        length=value("length"),
        arrangement=value("arrangement", "random"),
        block_length=value("block_length", 4),
        branches=value("branches", ()),
        end=structure.end,
        seed=seed,
    )


def polymer_values(recipe: Recipe, registry: Registry | None = None) -> dict[str, Any]:
    """What the polymer of a recipe comes to, as plain data: the values of
    the named polysaccharide with those of the recipe in their place. Two
    recipes with the same values give the same sequence for the same seed."""
    structure = recipe.structure
    if not isinstance(structure, PolymerSpec):
        raise RecipeError("only a structure of type polymer has these values")
    polymer = polymer_of(structure, registry or _registry(recipe, Path(".")), recipe.seed)
    return {
        "backbone": [unit.model_dump() for unit in polymer.backbone],
        "length": polymer.length,
        "arrangement": polymer.arrangement,
        "block_length": polymer.block_length,
        "branches": [branch.model_dump() for branch in polymer.branches],
    }


def generate_sequence(
    recipe: Recipe, registry: Registry | None = None, base: Path | str = "."
) -> Generated:
    """The sequence that the polymer of a recipe gives, without building it."""
    structure = recipe.structure
    if not isinstance(structure, PolymerSpec):
        raise RecipeError("only a structure of type polymer has a generated sequence")
    registry = registry or _registry(recipe, Path(base))
    return generate(polymer_of(structure, registry, recipe.seed), registry)


def _build(recipe: Recipe, registry: Registry) -> System:
    structure = recipe.structure
    if isinstance(structure, (ChainSpec, PolymerSpec)):
        generated = None
        if isinstance(structure, PolymerSpec):
            generated = generate_sequence(recipe, registry)
            sequence = generated.sequence
        else:
            sequence = structure.sequence
        coil, search = structure.coil, structure.torsion_search
        if (
            isinstance(structure, PolymerSpec)
            and structure.polysaccharide is not None
            and coil is None
            and search is None
        ):
            # the starting torsions of its linkages make this polysaccharide fold onto itself
            usual = registry.polysaccharide(structure.polysaccharide).torsion_search
            if usual is not None:
                search = TorsionSearchSpec(step=usual.step, clearance=usual.clearance)
        with warnings.catch_warnings():
            # the group a sequence ends in (-OME) is added here, right after the build
            warnings.simplefilter("ignore", EndGroupWarning)
            built = build_glycan(
                sequence,
                registry,
                allow_overlap=structure.allow_overlap,
                coil=None if coil is None else Coil(coil.spread, recipe.seed, coil.clearance),
                search=None if search is None else TorsionSearch(search.step, search.clearance),
            )
        if generated is not None and isinstance(structure, PolymerSpec):
            built.provenance["polymer"] = {
                "polysaccharide": structure.polysaccharide,
                **generated.record,
            }
        return add_end_group(built, registry)
    cross_section: Supercell | Faces
    if structure.supercell is not None:
        cell = structure.supercell
        cross_section = Supercell(cell.na, cell.nb, cell.periodic)
    elif structure.slab is not None:
        cross_section = slab(structure.slab.hkl, structure.slab.width, structure.slab.layers)
    else:
        assert structure.faces is not None
        cross_section = Faces(
            tuple(Face(face.hkl, face.layers) for face in structure.faces), structure.center
        )
    return build_crystal(
        structure.crystal,
        cross_section,
        dp=structure.dp,
        repeats=structure.repeats,
        periodic_chain=structure.periodic_chain,
        padding=structure.padding,
        up=structure.up or (structure.slab.hkl if structure.slab is not None else None),
        registry=registry,
    )


def _step(spec: StepSpec) -> Step:
    optional = {
        key: value
        for key in ("min_exposure", "face_depth", "face_inset")
        if (value := getattr(spec, key)) is not None
    }
    location = spec.location
    if spec.surface_ds is not None and not spec.faces:
        location = "surface"  # a surface degree of substitution is placed on the surface
    scope = Scope(
        positions=spec.positions,
        location=location,
        faces=spec.faces,
        chains=spec.chains,
        residue_numbers=spec.residue_numbers,
        end=spec.end,
        **optional,
    )
    target = Target(
        ds=spec.ds,
        fraction=spec.fraction,
        count=spec.count,
        sites=spec.sites,
        surface_ds=spec.surface_ds,
    )
    return Step(spec.modification, target, scope, spec.pattern, spec.block_length)


def _cite(source: Source) -> str:
    parts = [source.citation, f"doi:{source.doi}" if source.doi else None, source.url]
    return "; ".join(part for part in parts if part)


def _citations(recipe: Recipe, registry: Registry, system: System | None) -> list[str]:
    lines: list[str] = []

    def add(what: str, source: Source) -> None:
        text = f"{what}: {_cite(source)}"
        if text not in lines:
            lines.append(text)

    structure = recipe.structure
    if isinstance(structure, CrystalSpec):
        add(f"crystal {structure.crystal}", registry.crystal(structure.crystal).source)
    if isinstance(structure, PolymerSpec) and structure.polysaccharide is not None:
        for source in registry.polysaccharide(structure.polysaccharide).sources:
            add(f"polysaccharide {structure.polysaccharide}", source)
    if system is not None:
        for doi in system.provenance.get("sources", []):
            lines.append(f"structure data: {doi}")
    if recipe.functionalize is not None:
        for step in recipe.functionalize.steps:
            modification = registry.modification(step.modification)
            add(f"modification {modification.id}", modification.source)
            add(f"modification {modification.id}, geometry", modification.geometry_source)
        if recipe.functionalize.counterions is not None:
            ion = registry.residue(recipe.functionalize.counterions.ion)
            add(f"ion {ion.id}", ion.source)
    if recipe.solvate is not None:
        solvent = registry.residue(_solvent(recipe, registry))
        add(f"solvent {solvent.id}", solvent.source)
    if recipe.forcefield is not None:
        definition = registry.forcefield(recipe.forcefield.id)
        add(f"force field {definition.name} ({definition.release})", definition.source)
        for citation in definition.citations:
            add(f"force field {definition.name}", citation)
        model = _water_model(definition, recipe.forcefield.water)
        if model is not None:
            add(f"water model {model.name}", model.source)
    return lines


def _planned(recipe: Recipe) -> list[str]:
    files = [f"{recipe.name}.{extension}" for extension in recipe.structure_files]
    if recipe.functionalize is not None and recipe.functionalize.steps:
        files.append(f"{recipe.name}_functionalization.json")
    if recipe.solvate is not None and recipe.solvate.packer == "packmol":
        files.append("packmol/")
    files += [f"{ENGINES[entry.engine][0]}/" for entry in recipe.export]
    files.append(f"{recipe.name}.log")
    return files


def _header(recipe: Recipe, dry_run: bool) -> list[str]:
    return [
        f"PolySacc Studio {__version__}" + (" (dry run: nothing was written)" if dry_run else ""),
        f"date: {datetime.datetime.now().astimezone().isoformat(timespec='seconds')}",
        f"python {platform.python_version()}, numpy {np.__version__}, {platform.system()}",
        f"random seed: {recipe.seed}",
        "",
        "recipe:",
        *("  " + line for line in format_recipe(recipe).splitlines()),
        "",
    ]


def _export(
    entry: ExportSpec,
    system: System,
    topology: Topology,
    directory: Path,
    name: str,
    slab: bool = False,
) -> dict[str, Path]:
    if entry.engine == "gromacs":
        return write_gromacs(
            system,
            topology,
            directory,
            name,
            allow_incomplete=entry.allow_incomplete,
            cutoff=entry.cutoff,
            only_z=slab,
        )
    if entry.engine in ("charmm", "namd"):
        return write_charmm(
            system,
            topology,
            directory,
            name,
            allow_incomplete=entry.allow_incomplete,
            cutoff=entry.cutoff,
        )
    if entry.engine == "amber":
        return write_amber(
            system,
            topology,
            directory,
            name,
            allow_incomplete=entry.allow_incomplete,
            allow_periodic_bonds=entry.allow_periodic_bonds,
            cutoff=entry.cutoff,
        )
    return write_lammps(
        system,
        topology,
        directory,
        name,
        allow_incomplete=entry.allow_incomplete,
        cutoff=entry.cutoff,
    )


def preview(recipe: Recipe, base: Path | str = ".") -> Result:
    """Build a recipe in memory and write nothing: the read-only query behind
    a live display of atom count, net charge, degree of substitution and
    missing parameters.

    The force field is assigned when its files can be found; a topology with
    missing parameters is returned (``topology.complete`` is false) with a
    warning, and force-field files that cannot be read give a warning and no
    topology. A recipe that cannot be built raises as ``run`` does.
    """
    return _run(recipe, Path(base), _resolve(Path(base), recipe.output), dry_run=False, write=False)


def run(
    recipe: Recipe,
    base: Path | str = ".",
    *,
    dry_run: bool = False,
    output: Path | str | None = None,
) -> Result:
    """Run a recipe and return what was written.

    Relative paths in the recipe are taken from ``base`` (the directory of
    the recipe file). ``output`` replaces the output directory of the recipe.
    A dry run checks the recipe and lists the files, and writes nothing.
    Anything wrong raises :class:`RecipeError` or another ``ValueError`` with
    a message that says what to change.
    """
    if recipe.sweep:
        raise RecipeError(
            "this recipe has a sweep and stands for several runs: run it with "
            "'polysacc run', or with polysacc.recipe.sweep"
        )
    base = Path(base)
    directory = Path(output) if output is not None else _resolve(base, recipe.output)
    return _run(recipe, base, directory, dry_run=dry_run, write=True)


def _run(recipe: Recipe, base: Path, directory: Path, *, dry_run: bool, write: bool) -> Result:
    registry = _registry(recipe, base)
    problems = check(recipe, registry)
    if problems:
        raise RecipeError("the recipe cannot be run:\n" + "\n".join(f"  {p}" for p in problems))

    log = _header(recipe, dry_run)
    if dry_run:
        if isinstance(recipe.structure, PolymerSpec):
            made = generate_sequence(recipe, registry).record
            made = {"polysaccharide": recipe.structure.polysaccharide, **made}
            log += [*polymer_lines(made), ""]
        log += ["would write, in " + directory.as_posix() + ":"]
        log += [f"  {name}" for name in _planned(recipe)]
        log += ["", "citations:", *(f"  {c}" for c in _citations(recipe, registry, None)), ""]
        return Result(recipe, directory, True, "\n".join(log))

    files: dict[str, Path] = {}
    report: Report | None = None
    topology: Topology | None = None
    unread: list[str] = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        system = _build(recipe, registry)
        log += [
            f"structure: {system.n_atoms} atoms, {system.n_residues} residues, "
            f"{system.n_chains} chains",
        ]
        coiled = system.provenance.get("coil")
        if coiled:
            log += [
                f"coil: the torsions of each linkage are those of its definition, each changed "
                f"by a random angle of at most {coiled['spread']:g} degrees; residues that are "
                f"not linked are at least {coiled['clearance']:g} A apart (heavy atoms); "
                f"{coiled['tries']} placements tried",
                f"  radius of gyration {coiled['radius_of_gyration']:.2f} A, first to last "
                f"residue {coiled['end_to_end']:.2f} A",
                "  note: a coil is a starting shape drawn at random, not an equilibrium "
                "conformation; minimize and equilibrate it before use",
            ]
        generated = system.provenance.get("polymer")
        if generated:
            log += polymer_lines(generated)
        ended = system.provenance.get("end_group")
        if ended:
            log.append(
                f"reducing end: -{ended['ending']}, the group {ended['modification']} at "
                f"{ended['site']} of residue {ended['residue'] + 1} (in place of the hydroxyl "
                "hydrogen)"
            )
        searched = system.provenance.get("torsion_search")
        if searched:
            log += [
                f"torsion search: {searched['linkages_turned']} of {searched['linkages']} "
                f"linkages are turned away from the torsions of their definitions (steps of "
                f"{searched['step']:g} degrees; residues that are not linked are at least "
                f"{searched['clearance']:g} A apart, heavy atoms; {searched['tries']} "
                "placements tried)",
                *(
                    f"  {entry['donor']} on {entry['acceptor']} ({entry['linkage']}): phi "
                    f"{entry['phi']:+g}, psi {entry['psi']:+g} degrees, {entry['count']} times"
                    for entry in searched["turned"]
                ),
            ]
            if searched["linkages_turned"]:
                log.append(
                    "  note: the turned torsions give a start without contacts, not a "
                    "conformation of lowest energy; minimize and equilibrate it before use"
                )
        turned = system.provenance.get("orientation")
        if turned:
            h, k, l = turned["up"]  # noqa: E741
            height = float(np.ptp(system.xyz[:, 2]))
            log.append(
                f"orientation: crystal face ({h} {k} {l}) looks along +z, the chains run "
                f"along x; extent along z {height:.2f} A"
            )
        spec = recipe.functionalize
        if spec is not None and (spec.steps or spec.counterions is not None):
            ions = spec.counterions
            system, report = functionalize(
                system,
                [_step(step) for step in spec.steps],
                seed=recipe.seed,
                registry=registry,
                counterions=None
                if ions is None
                else Counterions(ions.ion, ions.distance, ions.clearance),
                min_distance=spec.min_distance,
            )
            log += [
                "",
                "functionalization:",
                *("  " + line for line in report.summary().splitlines()),
                "  surface charge density chosen in the recipe: per "
                + (
                    "area of the smooth outer shape"
                    if spec.charge_area == "outer"
                    else "solvent-accessible area"
                ),
            ]
        if recipe.cell is not None:
            cell = recipe.cell
            system = place_in_cell(
                system,
                lengths=(cell.x, cell.y, cell.z),
                position=cell.position,
                gap=cell.gap,
                padding=recipe.solvate.padding
                if recipe.solvate is not None
                else getattr(recipe.structure, "padding", 10.0),
            )
            low, high = system.provenance["cell"]["structure_z"]
            assert system.box is not None
            log += [
                "",
                f"cell: the structure is at the {cell.position} of the box along z, from "
                f"{low:.2f} to {high:.2f} A of {system.box.matrix[2, 2]:.2f} A",
            ]
        if recipe.solvate is not None:
            wanted = recipe.solvate
            packer = None
            if wanted.packer == "packmol":
                if write:
                    packer = partial(pack, directory=directory / "packmol")
                else:
                    unread.append(
                        "solvent: this display places the molecules on the built-in lattice; "
                        "Packmol is run when the files are written"
                    )
            system = solvate(
                system,
                solvent=_solvent(recipe, registry),
                padding=wanted.padding,
                density=wanted.density,
                clearance=wanted.clearance,
                region=wanted.region,
                thickness=wanted.thickness,
                packer=packer,
                seed=recipe.seed,
                registry=registry,
            )
            wet = system.provenance["solvent"]
            log += [
                "",
                f"solvent: {wet['molecules']} molecules of {wet['definition']}",
            ]
            if packer is not None:
                log.append(
                    "  placed by Packmol (doi:10.1002/jcc.21224); its input and output are "
                    "in packmol/"
                )
                for name in ("packmol.inp", "packmol.log"):
                    files[f"packmol:{name}"] = directory / "packmol" / name
            if wet["zones"] is not None:
                ranges = " and ".join(f"{a:.2f} to {b:.2f} A" for a, b in wet["zones"])
                where = {"all": "around", "above": "above", "below": "below"}[wet["region"]]
                log.append(
                    f"  the solvent is {where} the structure, at z from {ranges}; that space "
                    f"is {wet['space'] / 1000.0:.3f} nm3 and the volumes below are those in it"
                )
            log += [
                f"  box volume {wet['box_volume'] / 1000.0:.3f} nm3, volume of the structure "
                f"{wet['solute_volume'] / 1000.0:.3f} nm3 (solvent-excluded), free volume "
                f"{wet['free_volume'] / 1000.0:.3f} nm3",
                f"  density in the free volume: requested {wet['density']:.4f} g/cm3, "
                f"reached {wet['achieved_density']:.4f} g/cm3",
            ]
            if wet["clearance"] < recipe.solvate.clearance:
                log.append(
                    f"  to fit them, molecules were let as near as {wet['clearance']:.1f} A to "
                    f"the structure (clearance asked for: {recipe.solvate.clearance:.1f} A)"
                )
        log += ["", f"final structure: {system.n_atoms} atoms, {system.n_residues} residues"]
        if system.box is not None:
            a, b, c, alpha, beta, gamma = system.box.parameters
            log.append(
                f"box: {a:.4f} {b:.4f} {c:.4f} A, {alpha:.3f} {beta:.3f} {gamma:.3f} degrees"
            )

        charge = formal_charge(system, registry)
        if write:
            directory.mkdir(parents=True, exist_ok=True)
        for extension in recipe.structure_files if write else ():
            files[extension] = directory / f"{recipe.name}.{extension}"
            STRUCTURE_WRITERS[extension](system, files[extension])
        if report is not None and write:
            files["functionalization"] = directory / f"{recipe.name}_functionalization.json"
            files["functionalization"].write_text(
                json.dumps(report.to_dict(), indent=1) + "\n", encoding="utf-8", newline="\n"
            )

        forcefield = None
        if recipe.forcefield is not None:
            ff = recipe.forcefield
            # where the files are: the recipe, then the environment variable,
            # then the settings of this computer
            settings = load_settings()
            ff_directory = (
                _resolve(base, ff.directory)
                if ff.directory is not None
                else forcefield_directory(ff.id) or settings.directory(ff.id)
            )
            water_directory = (
                _resolve(base, ff.water_directory)
                if ff.water_directory is not None
                else water_files_directory(ff.id) or settings.water_directory(ff.id)
            )
            try:
                forcefield = load_forcefield(
                    ff.id,
                    ff_directory,
                    water=ff.water,
                    water_directory=water_directory,
                    registry=registry,
                    extra_files=[_resolve(base, path) for path in ff.extra_files],
                )
            except ValueError as error:
                if write:
                    raise
                unread.append(f"the force field was not assigned: {error}")
        if forcefield is not None:
            allow = not write or any(entry.allow_incomplete for entry in recipe.export)
            system, topology = assign(system, forcefield, registry=registry, allow_incomplete=allow)
            log += ["", "topology:", *("  " + line for line in topology.report().splitlines())]
            for entry in recipe.export if write else ():
                folder = ENGINES[entry.engine][0]
                slab = getattr(recipe.structure, "slab", None) is not None
                written = _export(entry, system, topology, directory / folder, recipe.name, slab)
                files.update({f"{folder}:{key}": path for key, path in written.items()})
                if entry.cutoff is not None:
                    log.append(f"{entry.engine}: cut-off set to {entry.cutoff} A by the recipe")
            # the minimum-image convention: every width of the box against the cut-off
            checked: dict[float, list[str]] = {}
            for entry in recipe.export:
                cutoff = entry.cutoff or usual_cutoff(topology.family, entry.engine)
                checked.setdefault(cutoff, []).append(entry.engine)
            if not recipe.export:
                checked[max(usual_cutoff(topology.family, e) for e in ENGINES)] = []
            for cutoff, engines in sorted(checked.items()):
                problem = minimum_image_problem(system, cutoff)
                if problem is not None:
                    unread.append((", ".join(engines) + ": " if engines else "") + problem)
                elif system.box is not None and any(system.box.periodic):
                    log.append(
                        f"minimum image: every periodic width of the box is at least twice "
                        f"the cut-off of {cutoff:.1f} A"
                        + (f" ({', '.join(engines)})" if engines else "")
                    )

    notes = [str(item.message) for item in caught] + unread
    if topology is not None and not topology.complete:
        notes.append(
            f"the topology is incomplete: {len(topology.problems)} problems and "
            f"{len(topology.missing)} kinds of terms without parameters (see the report)"
        )
    for n, step in enumerate(report.steps if report is not None else [], start=1):
        if step.shortfall:
            notes.append(
                f"functionalization step {n} ({step.modification}): {step.placed} of "
                f"{step.target_count} requested groups were placed; {step.candidates} sites "
                f"were in scope and {step.skipped_for_clashes} were skipped for clashes"
            )
    wet = system.provenance.get("solvent") if system is not None else None
    if wet and wet["shortfall"] > 0:
        notes.append(
            f"solvent: {wet['molecules']} of the {wet['wanted']} molecules for a density of "
            f"{wet['density']:.4f} g/cm3 were placed (reached {wet['achieved_density']:.4f}); "
            "the free space is too narrow for more without overlap. Add space around the "
            "structure, or equilibrate at constant pressure"
        )
    if topology is not None and round(topology.net_charge, 4) != 0:
        notes.append(
            f"the system has a net charge of {topology.net_charge:+.4f}; add counterions "
            "before a run with periodic electrostatics"
        )
    if write:
        files["log"] = directory / f"{recipe.name}.log"
    log += ["", "citations:", *(f"  {c}" for c in _citations(recipe, registry, system))]
    log += ["", "warnings:", *(f"  {note}" for note in notes or ["none"])]
    log += ["", "files:"]
    log += [f"  {path.relative_to(directory).as_posix()}" for path in files.values()]
    text = "\n".join(log) + "\n"
    if write:
        files["log"].write_text(text, encoding="utf-8", newline="\n")
    scene = None if write else make_scene(recipe, system, registry)
    return Result(
        recipe, directory, False, text, files, notes, system, topology, report, charge, scene
    )


def polymer_lines(made: dict[str, Any]) -> list[str]:
    """The record of a generated sequence, as lines of a log."""
    named = made.get("polysaccharide")
    lines = [
        "polymer: " + (f"{named}, " if named else "") + f"sequence written with seed "
        f"{made['seed']}: {made['residues']} residues, {made['backbone_units']} backbone "
        f"units ({made['backbone_residues']} residues), {made['branch_points']} branch points "
        f"({made['degree_of_branching']:.3f} per residue)"
    ]
    if len(made["backbone"]) > 1:
        lines.append(
            f"  backbone units ({made['arrangement']}): "
            + ", ".join(f"{entry['count']} x {entry['unit']}" for entry in made["backbone"])
        )
    for entry in made["branches"]:
        if entry["lengths"] is None:
            sizes = ""
        elif entry["lengths"][0] == entry["lengths"][1]:
            one = entry["lengths"][0]
            sizes = f", {one} unit{'' if one == 1 else 's'} long"
        else:
            sizes = f", {entry['lengths'][0]} to {entry['lengths'][1]} units long"
        lines.append(
            f"  side chain {entry['link']}"
            + (f" extended by {entry['extension']}" if entry["extension"] else "")
            + f", generation {entry['generation']}: {entry['placed']} on {entry['can_carry']} "
            f"residues that can carry it ({entry['fraction']:.3f}){sizes}"
        )
    lines.append(
        "  composition: " + ", ".join(f"{n} {key}" for key, n in made["composition"].items())
    )
    lines.append(f"  sequence: {made['sequence']}")
    return lines


def options(definitions: tuple[str, ...] = (), base: Path | str = ".") -> dict[str, Any]:
    """What a form can offer, as plain data: crystals with the positions that
    can be modified, modifications, ions, and force fields with their water
    models and the engines files can be written for."""
    registry = Registry.default()
    for directory in definitions:
        registry.add_directory(_resolve(Path(base), directory))
    crystals = {}
    for key in sorted(registry.crystals):
        crystal = registry.crystals[key]
        positions: list[str] = []
        for entry in crystal.asymmetric_unit:
            for site in registry.residue(entry.residue).sites:
                if site not in positions:
                    positions.append(site)
        crystals[key] = {
            "name": crystal.name,
            "positions": sorted(positions),
            # faces the literature describes, in the order to offer them
            "faces": [
                {"hkl": list(face.hkl), "character": face.character, "note": face.note}
                for face in crystal.faces
            ],
        }
    forcefields = {}
    for key in sorted(registry.forcefields):
        definition = registry.forcefields[key]
        forcefields[key] = {
            "name": definition.name,
            "source": definition.source.url or definition.source.citation,
            "water_models": {
                model.id: f"{model.name} ({model.status})"
                for model in definition.water_models
                if model.status != "unsupported"
            },
            "separate_water_files": any(m.directory for m in definition.water_models),
            "engines": sorted(
                e for e, (_, families) in ENGINES.items() if definition.family in families
            ),
        }
    sugars = {}
    for key, residue in sorted(registry.residues.items()):
        if "O1" not in residue.sites:
            continue  # ions and solvents
        sugars[key] = {
            "name": residue.name,
            # how the residue is written in a sequence, without its linkage
            "token": format_sequence([Unit(key)]).rsplit("1-", 1)[0],
            "positions": [site[1:] for site in residue.sites if site != "O1"],
        }
    return {
        "crystals": crystals,
        "residues": sugars,
        "polysaccharides": {
            key: {
                "name": entry.name,
                "description": entry.description,
                "note": entry.note,
                "sources": [_cite(source) for source in entry.sources],
                "torsion_search": (
                    None if entry.torsion_search is None else entry.torsion_search.model_dump()
                ),
                "values": entry.model_dump(
                    mode="json",
                    include={"backbone", "arrangement", "block_length", "length", "branches"},
                ),
            }
            for key, entry in sorted(registry.polysaccharides.items())
        },
        "modifications": {
            key: {"name": m.name, "net_charge": m.net_charge}
            for key, m in sorted(registry.modifications.items())
        },
        "ions": {
            key: {"name": r.name, "charge": r.charge}
            for key, r in sorted(registry.residues.items())
            if r.charge != 0 and len(r.atoms) == 1
        },
        "forcefields": forcefields,
        "engines": sorted(ENGINES),
        "structure_files": sorted(STRUCTURE_WRITERS),
    }


def catalog(definitions: tuple[str, ...] = (), base: Path | str = ".") -> dict[str, list[str]]:
    """What can be named in a recipe: ids with their names, by kind."""
    registry = Registry.default()
    for directory in definitions:
        registry.add_directory(_resolve(Path(base), directory))
    tables: dict[str, dict[str, Any]] = {
        "crystals": registry.crystals,
        "residues": registry.residues,
        "linkages": registry.linkages,
        "modifications": registry.modifications,
        "forcefields": registry.forcefields,
        "polysaccharides": registry.polysaccharides,
    }
    listing = {
        kind: [f"{key}: {table[key].name}" for key in sorted(table)]
        for kind, table in tables.items()
    }
    listing["water models"] = [
        f"{definition.id} {model.id}: {model.name} ({model.status})"
        for definition in registry.forcefields.values()
        for model in definition.water_models
    ]
    listing["crystal faces"] = [
        f"{crystal.id} ({face.hkl[0]} {face.hkl[1]} {face.hkl[2]}): "
        + "; ".join(part for part in (face.character, face.note) if part)
        + " ["
        + "; ".join(source.doi or source.url or "" for source in face.sources)
        + "]"
        for crystal in registry.crystals.values()
        for face in crystal.faces
    ]
    listing["engines"] = sorted(ENGINES)
    return listing
