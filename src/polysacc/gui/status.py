"""The live display: counts, charge, degree of substitution and warnings of
the structure the form describes, before anything is written."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
)

from polysacc.gui import units

ROWS = (
    ("size", "Size"),
    ("box", "Box"),
    ("ds", "Degree of substitution"),
    ("surface", "On the surface"),
    ("charge", "Charge"),
    ("topology", "Force field"),
)
WARNING_STYLE = "color: #9a5b00;"
PROBLEM_STYLE = "color: #b00020;"


def describe(summary: dict[str, Any]) -> dict[str, str]:
    """The text of each row for a summary from ``Result.summary()``."""
    text = {
        "size": f"{summary['atoms']:,} atoms, {summary['residues']:,} residues, "
        f"{summary['chains']:,} chains",
    }
    box = summary["box"]
    text["box"] = (
        "none"
        if box is None
        else " x ".join(units.text(length).split()[0] for length in box[:3])
        + f" {units.symbol()}, "
        f"angles {box[3]:.1f} {box[4]:.1f} {box[5]:.1f}"
    )
    if summary["substituents"]:
        by_position = ", ".join(f"{k} {v:.3f}" for k, v in summary["ds_by_position"].items())
        text["ds"] = (
            f"{summary['degree_of_substitution']:.4f} ({summary['substituents']} groups"
            + (f"; {by_position}" if by_position else "")
            + ")"
        )
        content = [f"{k} {v:.0f} mmol/kg" for k, v in summary["content_mmol_per_kg"].items()]
        content += [f"{k} {v:.2f} wt%" for k, v in summary["element_wt_percent"].items()]
        on_faces = ""
        if summary.get("face_surface_residues"):
            faces = " ".join("({} {} {})".format(*hkl) for hkl in summary.get("charge_faces", []))
            on_faces = (
                f" of the whole structure; {summary['face_surface_ds']:.4f} over the "
                f"{summary['face_surface_residues']:,} surface residues of the faces "
                f"{faces} with groups"
            )
        text["surface"] = (
            f"degree of substitution {summary['surface_ds']:.4f} "
            f"over {summary['surface_residues']:,} surface residues"
            + on_faces
            + ("; " + ", ".join(content) if content else "")
            + _charge_density(summary)
        )
    else:
        text["ds"] = "0 (no groups added)"
        text["surface"] = "no groups added"
    ions = ", ".join(f"{count} {ion}" for ion, count in summary["counterions"].items())
    text["charge"] = f"formal {summary['formal_charge']:+d}"
    if summary["net_charge"] is not None:
        text["charge"] += f", sum of partial charges {summary['net_charge']:+.4f}"
    if ions:
        text["charge"] += f" (with {ions})"
    added = summary.get("ions") or {}
    if added.get("cations") or added.get("anions"):
        text["charge"] += (
            f"; in the solvent {added['cations']} {added['cation']} and "
            f"{added['anions']} {added['anion']}"
        )
    components = summary.get("components") or []
    if components:
        # a system of several components: one entry for each in place of the
        # numbers of one structure
        text["surface"] = "; ".join(
            f"{c['name']}: "
            + ("pinned" if c["placement"] == "pinned" else f"{c['copies']} placed at random")
            + f", {c['atoms']:,} atoms, charge {c['formal_charge']:+d}"
            for c in components
        )
        groups = [c for c in components if c["substituents"]]
        text["ds"] = (
            "; ".join(
                f"{c['name']}: {c['substituents']} groups"
                + (
                    f" (first copy {c['degree_of_substitution']:.4f})"
                    if c["copies"] > 1
                    else f" ({c['degree_of_substitution']:.4f})"
                )
                for c in groups
            )
            or "0 (no groups added)"
        )
    topology = summary["topology"]
    if topology is None:
        text["topology"] = "not assigned"
    elif topology["complete"]:
        text["topology"] = f"{topology['forcefield']}: complete, every term has parameters"
    else:
        text["topology"] = (
            f"{topology['forcefield']}: INCOMPLETE, {topology['problems']} problems, "
            f"{topology['missing']} kinds of terms without parameters"
        )
    text["warnings"] = "\n".join(summary["warnings"]) or "none"
    return text


class StatusPanel(QGroupBox):
    """Shows the summary of the last preview and whether it is up to date."""

    refresh = Signal()

    def __init__(self) -> None:
        super().__init__("Structure as set up")
        self.summary: dict[str, Any] = {}
        units.on_change(self._unit_changed)
        self.state = QLabel("not built yet")
        self.live = QCheckBox("Update while editing")
        self.live.setChecked(True)
        self.live.setToolTip(
            "Build the structure in memory after each change. Switch off for very large "
            "structures and use Update now."
        )
        self.button = QPushButton("Update now")
        self.button.clicked.connect(self.refresh)
        top = QHBoxLayout()
        top.addWidget(self.state, 1)
        top.addWidget(self.live)
        top.addWidget(self.button)
        form = QFormLayout(self)
        form.addRow(top)
        self.values: dict[str, QLabel] = {}
        self.labels: dict[str, QLabel] = {}
        for key, label in ROWS:
            value = QLabel("-")
            value.setWordWrap(True)
            value.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            self.values[key] = value
            form.addRow(label, value)
            self.labels[key] = form.labelForField(value)  # type: ignore[assignment]
        # a text box, not a label: long warnings wrap and scroll
        self.warnings = QPlainTextEdit("none")
        self.warnings.setReadOnly(True)
        self.warnings.setFixedHeight(58)
        form.addRow("Warnings", self.warnings)

    def show_summary(self, summary: dict[str, Any]) -> None:
        self.summary = summary
        text = describe(summary)
        for key, value in self.values.items():
            value.setText(text[key])
        # a system of components has other things in two of the rows
        names = dict(ROWS)
        if summary.get("components"):
            names.update(ds="Groups added", surface="Components")
        for key, label in self.labels.items():
            label.setText(names[key])
        self.warnings.setPlainText(text["warnings"])
        topology = summary["topology"]
        incomplete = topology is not None and not topology["complete"]
        self.values["topology"].setStyleSheet(PROBLEM_STYLE if incomplete else "")
        self.warnings.setStyleSheet(WARNING_STYLE if summary["warnings"] else "")
        self.state.setStyleSheet("")
        self.state.setText("up to date")

    def _unit_changed(self) -> None:
        if self.summary:
            self.values["box"].setText(describe(self.summary)["box"])

    def show_pending(self) -> None:
        self.state.setStyleSheet("")
        self.state.setText("updating..." if self.live.isChecked() else "changed; not updated")

    def show_problem(self, message: str) -> None:
        """The form cannot be built as it stands; the numbers shown are old."""
        self.state.setStyleSheet(PROBLEM_STYLE)
        self.state.setText("cannot be built: " + " ".join(message.split()))
        self.state.setToolTip(message)
        self.state.setWordWrap(True)


def _charge_density(summary: dict[str, Any]) -> str:
    """The surface charge density for the area chosen, the other one after it."""
    values = {
        "accessible": (summary["surface_charge_e_per_nm2"], "accessible area"),
        "outer": (
            summary["envelope_charge_e_per_nm2"],
            "the faces with groups" if summary.get("charge_faces") else "outer shape",
        ),
    }
    chosen = summary["charge_area"]
    other = "outer" if chosen == "accessible" else "accessible"
    if not summary["surface_charge_e_per_nm2"]:
        return ""
    if not values[chosen][0]:
        return f"; no {values[chosen][1]} for this structure"
    text = f"; {values[chosen][0]:+.3f} e/nm2 of {values[chosen][1]}"
    if values[other][0]:
        text += f" ({values[other][0]:+.3f} e/nm2 of {values[other][1]})"
    return text
