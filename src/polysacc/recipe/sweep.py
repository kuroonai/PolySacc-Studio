"""Batch runs: one recipe run for every combination of a set of values.

A variation names one or more places in the recipe (``structure.dp``,
``functionalize.steps.0.ds``) and the values to put there; places named
together change together. Several variations are combined as a grid. Each
combination is an ordinary recipe run in a directory of its own.
"""

from __future__ import annotations

import copy
import csv
import io
import itertools
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from polysacc.recipe.model import Recipe, RecipeError, Variation, parse_recipe
from polysacc.recipe.run import Result, _resolve, run


@dataclass
class SweepResult:
    """The runs of a sweep, in order, with the label of each."""

    directory: Path
    dry_run: bool
    log: str
    labels: list[str] = field(default_factory=list)
    results: list[Result] = field(default_factory=list)
    table: Path | None = None

    @property
    def warnings(self) -> list[str]:
        return [
            f"{label}: {note}"
            for label, result in zip(self.labels, self.results, strict=False)
            for note in result.warnings
        ]


def parse_variation(text: str) -> Variation:
    """Read ``PLACE[,PLACE...]=VALUE[,VALUE...]``, the form of the command line."""
    places, separator, values = text.partition("=")
    if not separator or not places.strip() or not values.strip():
        raise RecipeError(
            f"cannot read {text!r}: write PLACE=VALUE,VALUE,... for example structure.dp=10,20"
        )
    try:
        parsed = [yaml.safe_load(value) for value in values.split(",")]
    except yaml.YAMLError as error:
        raise RecipeError(f"cannot read the values of {text!r}: {error}") from error
    try:
        return Variation(vary=tuple(p.strip() for p in places.split(",")), values=tuple(parsed))
    except ValueError as error:
        raise RecipeError(f"cannot read {text!r}: {error}") from error


def _put(data: Any, place: str, value: Any) -> None:
    parts = place.split(".")
    target = data
    for depth, part in enumerate(parts):
        here = ".".join(parts[: depth + 1])
        key: Any = part
        if isinstance(target, list):
            if not part.isdigit() or int(part) >= len(target):
                raise RecipeError(
                    f"sweep: {here} is not in the recipe ({len(target)} entries, counted from 0)"
                )
            key = int(part)
        elif not isinstance(target, dict) or part not in target:
            raise RecipeError(f"sweep: {here} is not in the recipe")
        if depth == len(parts) - 1:
            target[key] = value
        else:
            target = target[key]


def _keys(variations: tuple[Variation, ...]) -> list[str]:
    """A short name for each variation: the last word of its first place."""
    short = [
        next(part for part in reversed(v.vary[0].split(".")) if not part.isdigit())
        for v in variations
    ]
    if len(set(short)) == len(short):
        return short
    return [v.vary[0].replace(".", "-") for v in variations]


def expand(recipe: Recipe, extra: tuple[Variation, ...] = ()) -> list[tuple[str, Recipe]]:
    """Every recipe of a sweep with its label, such as ``dp-20_ds-0.1``.

    ``extra`` variations (from the command line) are added to those of the
    recipe; one that names the same places replaces it.
    """
    variations = tuple(v for v in recipe.sweep if all(v.vary != e.vary for e in extra)) + extra
    if not variations:
        raise RecipeError("nothing to sweep: the recipe has no sweep and none was given")
    seen = [place for v in variations for place in v.vary]
    if len(set(seen)) != len(seen):
        raise RecipeError("sweep: a place in the recipe is varied twice")
    keys = _keys(variations)
    base = recipe.model_dump(mode="json")
    base["sweep"] = []
    recipes: list[tuple[str, Recipe]] = []
    for combination in itertools.product(*(v.values for v in variations)):
        data = copy.deepcopy(base)
        for variation, value in zip(variations, combination, strict=True):
            for place in variation.vary:
                _put(data, place, value)
        label = "_".join(
            f"{key}-{re.sub(r'[^A-Za-z0-9.+-]', '_', str(value))}"
            for key, value in zip(keys, combination, strict=True)
        )
        if any(label == other for other, _ in recipes):
            raise RecipeError(f"sweep: two runs would both be called {label}")
        recipes.append((label, parse_recipe(data, f"sweep run {label}")))
    return recipes


def _table(recipe: Recipe, extra: tuple[Variation, ...], sweep: SweepResult) -> str:
    variations = tuple(v for v in recipe.sweep if all(v.vary != e.vary for e in extra)) + extra
    text = io.StringIO()
    writer = csv.writer(text, lineterminator="\n")
    measured = [
        "atoms",
        "residues",
        "degree_of_substitution",
        "surface_ds",
        "charge_area",
        "surface_charge_e_per_nm2",
        "net_charge",
        "warnings",
    ]
    writer.writerow(["run", *(v.vary[0] for v in variations), *measured])
    combinations = itertools.product(*(v.values for v in variations))
    for label, result, combination in zip(sweep.labels, sweep.results, combinations, strict=True):
        system, report, topology = result.system, result.report, result.topology
        assert system is not None
        charge: Any = ""
        if topology is not None:
            charge = round(topology.net_charge, 4) + 0.0
        elif report is not None:
            charge = report.net_charge
        ds: Any = "" if report is None else round(report.degree_of_substitution, 6)
        surface: Any = "" if report is None else round(report.surface_ds, 6)
        density: Any = "" if report is None else round(result.charge_density, 6)
        counts = [
            system.n_atoms, system.n_residues, ds, surface, result.charge_area, density, charge,
            len(result.warnings),
        ]  # fmt: skip
        writer.writerow([label, *combination, *counts])
    return text.getvalue()


def sweep(
    recipe: Recipe,
    base: Path | str = ".",
    *,
    extra: tuple[Variation, ...] = (),
    dry_run: bool = False,
    output: Path | str | None = None,
) -> SweepResult:
    """Run every combination of the variations of a recipe.

    Each run goes to a directory named by its label under the output
    directory, with its own log; ``NAME_sweep.csv`` there lists the runs.
    All recipes are checked before the first one is run.
    """
    base = Path(base)
    directory = Path(output) if output is not None else _resolve(base, recipe.output)
    recipes = expand(recipe, extra)
    for label, variant in recipes:
        try:
            run(variant, base, dry_run=True, output=directory / label)
        except ValueError as error:
            raise RecipeError(f"sweep run {label}: {error}") from error
    lines = [f"sweep of {len(recipes)} runs in {directory.as_posix()}:"]
    lines += [f"  {label}" for label, _ in recipes]
    result = SweepResult(directory, dry_run, "", [label for label, _ in recipes])
    if dry_run:
        result.log = "\n".join([*lines, "dry run: nothing was written", ""])
        return result
    for label, variant in recipes:
        try:
            result.results.append(run(variant, base, output=directory / label))
        except ValueError as error:
            raise RecipeError(f"sweep run {label}: {error}") from error
    result.table = directory / f"{recipe.name}_sweep.csv"
    result.table.write_text(_table(recipe, extra, result), encoding="utf-8", newline="\n")
    lines += [f"table of the runs: {result.table.name}", ""]
    result.log = "\n".join(lines)
    return result
