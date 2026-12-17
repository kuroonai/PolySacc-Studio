"""Minimal mmCIF reader and writer (cell and atom_site loop).

mmCIF has no atom-count limit, so it is the format for large systems.
"""

from __future__ import annotations

import shlex
from pathlib import Path

from polysacc.core.system import Box, System
from polysacc.io._common import Rows, box_from_parameters, write_text

_COLUMNS = (
    "group_PDB", "id", "type_symbol", "label_atom_id", "label_comp_id",
    "label_asym_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z",
)  # fmt: skip


def _token(text: str) -> str:
    return f'"{text}"' if ("'" in text or " " in text or not text) else text


def format_mmcif(system: System) -> str:
    lines = ["data_polysacc", "#"]
    if system.box is not None:
        a, b, c, al, be, ga = system.box.parameters
        lines += [
            f"_cell.length_a {a:.4f}", f"_cell.length_b {b:.4f}", f"_cell.length_c {c:.4f}",
            f"_cell.angle_alpha {al:.4f}", f"_cell.angle_beta {be:.4f}",
            f"_cell.angle_gamma {ga:.4f}", "_symmetry.space_group_name_H-M 'P 1'", "#",
        ]  # fmt: skip
    lines.append("loop_")
    lines += [f"_atom_site.{column}" for column in _COLUMNS]
    for i in range(system.n_atoms):
        res = int(system.resindex[i])
        x, y, z = system.xyz[i]
        lines.append(
            f"ATOM {i + 1} {system.elements[i]} {_token(str(system.names[i]))} "
            f"{system.res_names[res]} {system.chain_ids[system.res_chain[res]]} "
            f"{int(system.res_seq[res])} {x:.4f} {y:.4f} {z:.4f}"
        )
    lines.append("#")
    return "\n".join(lines) + "\n"


def write_mmcif(system: System, path: Path | str) -> None:
    write_text(path, format_mmcif(system))


def read_mmcif(path: Path | str) -> System:
    """Read the ``_cell`` items and the ``_atom_site`` loop of an mmCIF file."""
    cell: dict[str, float] = {}
    columns: list[str] = []
    rows = Rows()
    in_header = in_atoms = False
    with Path(path).open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                in_header = in_atoms = False
                continue
            if line == "loop_":
                in_header, in_atoms, columns = True, False, []
                continue
            if line.startswith("_cell."):
                key, value = line.split(None, 1)
                cell[key[len("_cell.") :]] = float(value.split("(")[0])
                continue
            if in_header and line.startswith("_"):
                columns.append(line)
                continue
            if in_header:
                in_header = False
                in_atoms = bool(columns) and columns[0].startswith("_atom_site.")
            if not in_atoms:
                continue
            fields = shlex.split(line)
            item = {c[len("_atom_site.") :]: f for c, f in zip(columns, fields)}
            chain = item.get("label_asym_id", "A")
            seq = int(item.get("label_seq_id", "1"))
            resname = item.get("label_comp_id", "UNK")
            rows.add(
                chain,
                (chain, seq, resname),
                chain,
                resname,
                seq,
                item["label_atom_id"],
                item["type_symbol"].capitalize(),
                (float(item["Cartn_x"]), float(item["Cartn_y"]), float(item["Cartn_z"])),
            )
    box: Box | None = None
    if {"length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"} <= set(
        cell
    ):
        box = box_from_parameters(
            cell["length_a"],
            cell["length_b"],
            cell["length_c"],
            cell["angle_alpha"],
            cell["angle_beta"],
            cell["angle_gamma"],
        )
    return rows.build(box, str(path))
