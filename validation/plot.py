"""Draw the two figures of ``validation/results`` from its CSV files.

Usage: python validation/plot.py

- ``energy_agreement.png``: bonded energy of each system in each engine minus
  the reference evaluated by PolySacc Studio (``single_point_energies.csv``).
- ``minimization_energy.png``: potential energy against the step of each
  engine's starter minimization, relative to its first step
  (``minimization_series.csv``).

Needs matplotlib, which is not a requirement of the package.
"""

from __future__ import annotations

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
}
# colour and marker of each engine, the same in both figures
ENGINES = {
    "GROMACS": ("#257de0", "o"),
    "LAMMPS": ("#f47230", "s"),
    "NAMD": ("#00b894", "^"),
    "CHARMM": ("#f2a600", "D"),
    "sander": ("#ee7fac", "v"),
}
# the run drawn for an engine in the figure of the minimizations, where it is
# not the starter file: GROMACS with emtol = 10 (the starter file ends at 1000
# kJ/mol/nm, after a few steps, while the energy still falls)
DRAWN = {"GROMACS": "GROMACS (emtol 10)"}
INK, MUTED = "#191919", "#666666"
plt.rcParams.update(
    {
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 8,
        "axes.edgecolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": INK,
        "axes.labelcolor": MUTED,
    }
)


def read(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def legend(fig: plt.Figure, line: bool, names: dict[str, str] | None = None) -> None:
    names = names or {}
    handles = [
        plt.Line2D(
            [], [], marker=m, ls="-" if line else "", lw=1.2, ms=5.5, color=c, label=names.get(e, e)
        )
        for e, (c, m) in ENGINES.items()
    ]
    for handle in handles:
        handle.set_markeredgecolor("white")
        handle.set_markeredgewidth(0.8)
    fig.legend(
        handles=handles,
        loc="upper right",
        ncol=len(ENGINES),
        frameon=False,
        bbox_to_anchor=(0.985, 1.0),
        handletextpad=0.2,
        columnspacing=1.0,
        labelcolor=INK,
    )


def energy_agreement() -> None:
    rows = [row for row in read("single_point_energies.csv") if row["bonded_kcal_mol"]]
    fig, axes = plt.subplots(2, 1, figsize=(6.5, 3.6), sharex=True, gridspec_kw={"hspace": 0.32})
    for ax, (field, title) in zip(axes, FIELDS.items()):
        labels = []
        for y, system in enumerate(SYSTEMS):
            found = {
                row["program"]: (float(row["bonded_kcal_mol"]), int(row["atoms"]))
                for row in rows
                if row["force_field"] == field and row["system"] == system
            }
            reference, atoms = found.pop("reference")
            labels.append(f"{SYSTEMS[system]}\n{atoms:,} atoms, {reference:,.0f} kcal/mol")
            ax.axhline(y, color="#e4e4e4", lw=0.6, zorder=0)
            for k, (engine, (value, _)) in enumerate(found.items()):
                colour, marker = ENGINES[engine]
                offset = (k - (len(found) - 1) / 2) * 0.17  # side by side: equal values show
                ax.plot(value - reference, y + offset, marker, ms=5.5, color=colour, zorder=3)
                ax.lines[-1].set_markeredgecolor("white")
                ax.lines[-1].set_markeredgewidth(0.8)
        ax.axvline(0, color=MUTED, lw=0.8, zorder=1)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_ylim(len(labels) - 0.5, -0.5)
        ax.set_title(title, loc="left", fontsize=8.5, color=INK, fontweight="bold", pad=3)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[1].set_xlabel("Bonded energy in the engine minus the reference (kcal/mol)")
    legend(fig, line=False)
    fig.savefig(RESULTS / "energy_agreement.png", dpi=300, bbox_inches="tight")


def minimization_energy() -> None:
    rows = read("minimization_series.csv")
    fig, axes = plt.subplots(
        len(FIELDS),
        len(SYSTEMS),
        figsize=(7.5, 4.4),
        squeeze=False,
        gridspec_kw={"hspace": 0.5, "wspace": 0.42},
    )
    for i, (field, field_title) in enumerate(FIELDS.items()):
        for j, (system, system_title) in enumerate(SYSTEMS.items()):
            ax = axes[i][j]
            for engine, (colour, marker) in ENGINES.items():
                points = [
                    (int(row["step"]), float(row["potential_kcal_mol"]))
                    for row in rows
                    if (row["force_field"], row["system"], row["engine"])
                    == (field, system, DRAWN.get(engine, engine))
                ]
                if points:
                    steps = [s for s, _ in points]
                    change = [e - points[0][1] for _, e in points]
                    # a dot on every value of a run that printed only a few
                    dots = "." if len(points) < 20 else ""
                    ax.plot(steps, change, color=colour, lw=1.2, marker=dots, ms=4)
                    ax.plot(steps[-1], change[-1], marker, ms=5, color=colour)
                    ax.lines[-1].set_markeredgecolor("white")
                    ax.lines[-1].set_markeredgewidth(0.8)
            ax.set_title(f"{field_title}\n{system_title}", loc="left", fontsize=8, color=INK, pad=3)
            ax.set_xlim(left=0)
            ax.tick_params(colors=MUTED, labelsize=7)
            ax.yaxis.set_major_formatter("{x:,.0f}")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if i == len(FIELDS) - 1:
                ax.set_xlabel("Minimization step")
        axes[i][0].set_ylabel("Potential energy minus\nthe first step (kcal/mol)")
    legend(fig, line=True, names=DRAWN)
    fig.savefig(RESULTS / "minimization_energy.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    energy_agreement()
    minimization_energy()
