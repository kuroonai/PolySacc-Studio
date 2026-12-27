"""Draw the two figures of ``validation/results`` from its CSV files.

Usage: python validation/plot.py [--data DIR] [--out DIR]

    --data DIR   the folder with the CSV files (default: validation/results)
    --out DIR    where the figures are written (default: the data folder)

- ``energy_agreement``: bonded energy of each system in each engine minus the
  reference evaluated by PolySacc Studio (``single_point_energies.csv``).
- ``minimization_energy``: potential energy against the step of each engine's
  starter minimization, relative to its first step
  (``minimization_series.csv``).

Each figure is written as PNG (600 dpi) and as PDF (vector, text kept as
text). The script needs only matplotlib and the CSV files, so it can be
copied elsewhere together with them.

Style: the colours are those of Okabe and Ito (Wong, Nature Methods 8, 441,
2011), chosen to stay apart for readers with a colour-vision deficiency; each
engine also has a line style and a marker of its own, so that the figures
read in grey and in print. All text is black.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path(__file__).resolve().parent / "results"
FIELDS = {"charmm36": "CHARMM36", "glycam06": "GLYCAM06j-1"}
SYSTEMS = {
    "vacuum_functionalized_crystal": "Functionalized crystal, no box",
    "chain_in_water": "Sulfated chain in water",
    "periodic_crystal": "Crystal, infinite chains",
    "slabs_with_chains": "Two surfaces, chains, water, ions",
}
# colour, marker and line style of each engine, the same in both figures
ENGINES: dict[str, tuple[str, str, str | tuple]] = {
    "GROMACS": ("#0072B2", "o", "-"),  # blue, solid
    "LAMMPS": ("#D55E00", "s", "--"),  # vermillion, dashed
    "NAMD": ("#009E73", "^", "-."),  # bluish green, dash-dot
    "CHARMM": ("#000000", "D", ":"),  # black, dotted
    "sander": ("#CC79A7", "v", (0, (5, 1.5, 1, 1.5, 1, 1.5))),  # reddish purple, dash-dot-dot
}
# the run drawn for an engine in the figure of the minimizations, where it is
# not the starter file: GROMACS with emtol = 10 (the starter file ends at 1000
# kJ/mol/nm, after a few steps, while the energy still falls)
DRAWN = {"GROMACS": "GROMACS (emtol 10)"}
# the steps drawn: the shortest step limit among the starter files (NAMD, CHARMM)
STEPS = 1000
BLACK = "#000000"
GRID = "#d9d9d9"
plt.rcParams.update(
    {
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 8,
        "text.color": BLACK,
        "axes.edgecolor": BLACK,
        "axes.labelcolor": BLACK,
        "axes.titlesize": 8,
        "axes.linewidth": 0.6,
        "xtick.color": BLACK,
        "ytick.color": BLACK,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,  # text stays text in the PDF
        "savefig.dpi": 600,
    }
)


def read(data: Path, name: str) -> list[dict[str, str]]:
    with (data / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def save(fig: plt.Figure, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for suffix in (".png", ".pdf"):
        fig.savefig(out / (name + suffix), bbox_inches="tight")
    plt.close(fig)
    print(out / name, "(.png, .pdf)")


def legend(fig: plt.Figure, line: bool, names: dict[str, str] | None = None) -> None:
    names = names or {}
    handles = [
        plt.Line2D(
            [],
            [],
            marker=marker,
            ls=style if line else "",
            lw=1.3,
            ms=5,
            color=colour,
            markeredgecolor=BLACK,
            markeredgewidth=0.5,
            label=names.get(engine, engine),
        )
        for engine, (colour, marker, style) in ENGINES.items()
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=len(ENGINES),
        frameon=False,
        bbox_to_anchor=(0.5, 0.94),
        handlelength=3.2 if line else 1.0,
        handletextpad=0.5,
        columnspacing=1.6,
        labelcolor=BLACK,
    )


def energy_agreement(data: Path, out: Path) -> None:
    rows = [row for row in read(data, "single_point_energies.csv") if row["bonded_kcal_mol"]]
    fig, axes = plt.subplots(2, 1, figsize=(6.5, 4.4), sharex=True, gridspec_kw={"hspace": 0.32})
    for ax, (field, title), letter in zip(axes, FIELDS.items(), "ab"):
        labels = []
        for y, system in enumerate(SYSTEMS):
            found = {
                row["program"]: (float(row["bonded_kcal_mol"]), int(row["atoms"]))
                for row in rows
                if row["force_field"] == field and row["system"] == system
            }
            reference, atoms = found.pop("reference")
            labels.append(f"{SYSTEMS[system]}\n{atoms:,} atoms, {reference:,.0f} kcal/mol")
            ax.axhline(y, color=GRID, lw=0.6, zorder=0)
            for k, (engine, (value, _)) in enumerate(found.items()):
                colour, marker, _ = ENGINES[engine]
                offset = (k - (len(found) - 1) / 2) * 0.17  # side by side: equal values show
                ax.plot(
                    value - reference,
                    y + offset,
                    marker,
                    ms=5,
                    color=colour,
                    markeredgecolor=BLACK,
                    markeredgewidth=0.5,
                    zorder=3,
                )
        ax.axvline(0, color=BLACK, lw=0.6, zorder=1)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_ylim(len(labels) - 0.5, -0.5)
        ax.set_title(f"({letter}) {title}", loc="left", fontweight="bold", pad=3)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[1].set_xlabel("Bonded energy in the engine minus the reference (kcal/mol)")
    legend(fig, line=False)
    save(fig, out, "energy_agreement")


def minimization_energy(data: Path, out: Path) -> None:
    rows = read(data, "minimization_series.csv")
    fig, axes = plt.subplots(
        len(FIELDS),
        len(SYSTEMS),
        figsize=(7.2, 4.0),
        squeeze=False,
        gridspec_kw={"hspace": 0.6, "wspace": 0.62},
    )
    letters = iter("abcdefgh")
    for i, (field, field_title) in enumerate(FIELDS.items()):
        for j, (system, system_title) in enumerate(SYSTEMS.items()):
            ax = axes[i][j]
            for engine, (colour, marker, style) in ENGINES.items():
                points = [
                    (int(row["step"]), float(row["potential_kcal_mol"]))
                    for row in rows
                    if (row["force_field"], row["system"], row["engine"])
                    == (field, system, DRAWN.get(engine, engine))
                ]
                if not points:
                    continue
                ended = points[-1][0] <= STEPS
                points = [(s, e) for s, e in points if s <= STEPS]
                steps = [s for s, _ in points]
                change = [e - points[0][1] for _, e in points]
                if engine == "NAMD":
                    # NAMD prints the energy of every trial of its line search,
                    # also of those it does not keep: the lowest so far is drawn
                    change = [min(change[: k + 1]) for k in range(len(change))]
                ax.plot(steps, change, color=colour, ls=style, lw=1.3)
                if ended:  # a run that goes on beyond the steps drawn has no marker
                    ax.plot(
                        steps[-1],
                        change[-1],
                        marker,
                        ms=5,
                        color=colour,
                        markeredgecolor=BLACK,
                        markeredgewidth=0.5,
                        zorder=3,
                        clip_on=False,
                    )
            ax.set_title(
                f"({next(letters)}) {field_title}\n{system_title}", loc="left", pad=4, fontsize=7
            )
            ax.set_xlim(0, STEPS)
            ax.set_xticks(range(0, STEPS + 1, 500))
            ax.yaxis.set_major_formatter("{x:,.0f}")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if i == len(FIELDS) - 1:
                ax.set_xlabel("Minimization step")
        axes[i][0].set_ylabel("Potential energy minus\nthe first step (kcal/mol)")
    legend(fig, line=True, names=DRAWN)
    save(fig, out, "minimization_energy")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", type=Path, default=RESULTS, help="folder with the CSV files")
    parser.add_argument("--out", type=Path, default=None, help="folder for the figures")
    arguments = parser.parse_args()
    energy_agreement(arguments.data, arguments.out or arguments.data)
    minimization_energy(arguments.data, arguments.out or arguments.data)
