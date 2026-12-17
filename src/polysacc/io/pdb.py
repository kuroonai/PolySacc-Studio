"""PDB reader and writer.

The classic PDB format holds at most 99,999 atoms; use mmCIF above that.
"""

from __future__ import annotations

from pathlib import Path

from polysacc.core.system import Box, System
from polysacc.io._common import CHAIN_CHARS, Rows, box_from_parameters, write_text, zero_image_bonds

MAX_ATOMS = 99_999


def _atom_field(name: str, element: str) -> str:
    if len(name) >= 4 or len(element) == 2:
        return f"{name:<4.4}"
    return f" {name:<3}"


def format_pdb(system: System, conect: bool = True) -> str:
    """Return the system as PDB text."""
    if system.n_atoms > MAX_ATOMS:
        raise ValueError(
            f"{system.n_atoms} atoms do not fit the PDB format (limit {MAX_ATOMS}); "
            "write mmCIF instead"
        )
    lines = ["REMARK   1 written by PolySacc Studio"]
    for source in system.provenance.get("sources", []):
        lines.append(f"REMARK   1 source: {source}")
    if system.box is not None:
        a, b, c, al, be, ga = system.box.parameters
        lines.append(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{al:7.2f}{be:7.2f}{ga:7.2f} P 1           1")
    previous_chain = -1
    for i in range(system.n_atoms):
        res = int(system.resindex[i])
        chain = int(system.res_chain[res])
        if previous_chain not in (-1, chain):
            lines.append("TER")
        previous_chain = chain
        x, y, z = system.xyz[i]
        element = str(system.elements[i])
        lines.append(
            f"ATOM  {i + 1:5d} {_atom_field(str(system.names[i]), element)} "
            f"{system.res_names[res]!s:<4.4}{CHAIN_CHARS[chain % len(CHAIN_CHARS)]}"
            f"{int(system.res_seq[res]) % 10000:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}      "
            f"{chain + 1:<4d}"[:76].ljust(76)
            + f"{element.upper():>2}"
        )
    if system.n_atoms:
        lines.append("TER")
    if conect:
        partners: dict[int, list[int]] = {}
        for i, j in zero_image_bonds(system).tolist():
            partners.setdefault(i, []).append(j)
            partners.setdefault(j, []).append(i)
        for i in sorted(partners):
            bonded = sorted(partners[i])
            for start in range(0, len(bonded), 4):
                chunk = "".join(f"{j + 1:5d}" for j in bonded[start : start + 4])
                lines.append(f"CONECT{i + 1:5d}{chunk}")
    lines.append("END")
    return "\n".join(lines) + "\n"


def write_pdb(system: System, path: Path | str, conect: bool = True) -> None:
    write_text(path, format_pdb(system, conect=conect))


def read_pdb(path: Path | str) -> System:
    """Read ATOM/HETATM, CRYST1 and CONECT records."""
    rows = Rows()
    box: Box | None = None
    serial_to_index: dict[int, int] = {}
    bonds: set[tuple[int, int]] = set()
    segment = 0
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            record = line[:6]
            if record == "CRYST1":
                values = [
                    float(line[6:15]),
                    float(line[15:24]),
                    float(line[24:33]),
                    float(line[33:40]),
                    float(line[40:47]),
                    float(line[47:54]),
                ]
                box = box_from_parameters(*values)
            elif record == "TER   " or line.startswith("TER"):
                segment += 1
            elif record in ("ATOM  ", "HETATM"):
                name = line[12:16].strip()
                resname = line[17:21].strip()
                chain_id = line[21].strip() or "A"
                resseq = int(line[22:26])
                element = line[76:78].strip().capitalize()
                if not element:
                    from polysacc.io._common import guess_element

                    element = guess_element(name)
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                index = rows.add(
                    (segment, chain_id),
                    (segment, chain_id, resseq, resname, line[26]),
                    chain_id,
                    resname,
                    resseq,
                    name,
                    element,
                    xyz,
                )
                serial_to_index[int(line[6:11])] = index
            elif record == "CONECT":
                fields = [line[k : k + 5] for k in range(6, len(line.rstrip()), 5)]
                serials = [int(f) for f in fields if f.strip()]
                for other in serials[1:]:
                    i, j = serial_to_index[serials[0]], serial_to_index[other]
                    bonds.add((min(i, j), max(i, j)))
    for i, j in sorted(bonds):
        rows.builder.add_bond(i, j)
    return rows.build(box, str(path))
