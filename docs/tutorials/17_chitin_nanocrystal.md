# Tutorial 17: a nanocrystal of alpha-chitin

A rod of alpha-chitin, the common crystal form of chitin: 20 chains of
N-acetylglucosamine, about 50 A long, dry. The cross-section is given sheet
by sheet, which works for every crystal.

![The nanocrystal of alpha-chitin: (a) down the chains, four sheets of 4, 6, 6 and 4 chains; (b) from the side.](figures/17_chitin_nanocrystal.png)

*The nanocrystal of alpha-chitin: (a) down the chains, four sheets of 4, 6, 6 and 4 chains; (b) from the side. Drawn with `polysacc figure` from [figures/17_chitin_nanocrystal.yaml](figures/17_chitin_nanocrystal.yaml).*

Recipe: [recipes/17_chitin_nanocrystal.yaml](recipes/17_chitin_nanocrystal.yaml)

```yaml
structure:
  type: crystal
  crystal: chitin_alpha
  sheets:
    hkl: [0, 1, 0]
    chains: [4, 6, 6, 4]
  length: 50
forcefield: {id: charmm36}
export:
- {engine: gromacs}
structure_files: [pdb, gro]
```

- `crystal` is one of three chitin crystals: `chitin_alpha` (two antiparallel
  chains in the cell), `chitin_alpha_O6B` (the same with the hydroxymethyl
  group in its other position, see the notes) and `chitin_beta` (one chain in
  the cell, all chains parallel). `polysacc list crystals` shows them with
  their sources.
- `sheets` gives the cross-section as the number of chains in each layer of
  chains parallel to the face `hkl`, one layer after the other. In
  alpha-chitin the chains that are hydrogen-bonded through their acetamide
  groups lie side by side along a, so the sheets are parallel to (0 1 0).
  Every sheet lies as near to the middle as the lattice allows; `shift: [0,
  1, 0, 0]` would move the second sheet by one chain.
- `length` is the length along the chains; it is rounded up to whole
  residues. A number is in angstrom; a length may also be written with its
  unit (`50 A` or `5 nm`).

Result: 5460 atoms, 200 residues, 20 chains; net charge 0; every term has
parameters.

## What is written

```text
17_chitin_nanocrystal/
  chitin_nanocrystal.pdb
  chitin_nanocrystal.gro
  chitin_nanocrystal.log
  gromacs/  chitin_nanocrystal.top chitin_nanocrystal.gro em.mdp nvt.mdp
```

From the log:

```text
sizes and short forms:
  chains: 50 A asked for; 10 residues of 5.167 A, 51.66 A

structure: 5460 atoms, 200 residues, 20 chains
final structure: 5460 atoms, 200 residues
  net charge +0.0000 (formal charge +0), molecules 20
  complete: every atom has a type and every term has parameters
citations:
  crystal chitin_alpha: Sikorski, Hori, Wada, Biomacromolecules 2009, 10, 1100-1105; doi:10.1021/bm801251e
```

## Command line

```
polysacc build crystal chitin_alpha --sheets 4 6 6 4 --sheet-face 0 1 0 \
    --length 50 --name chitin_nanocrystal --format pdb gro -p chitin
polysacc export gromacs --forcefield charmm36 -p chitin
```

## Window

Page Structure: Crystal, alpha-chitin, **Chains in each sheet**; Sheets
parallel to `(0 1 0)`, Chains in each sheet `4 6 6 4`. Length: **Residues per
chain**, and type 50 A (or 5 nm) into the size beside it, which sets 10
residues. Page 4, Force field and files: force field CHARMM36, tick GROMACS
and the structure files pdb and gro. Build > Build and export.

## Notes

- The starter minimization of GROMACS (`em.mdp`) ran on these files without
  changes. It is needed before anything else: all hydrogens of the chitin
  crystals are the calculated positions of the deposited models, with the
  short bond lengths that X-ray refinement uses (O-H 0.82 angstrom).
- In alpha-chitin the oxygen O6 was found in two positions, about 60 to 40.
  `chitin_alpha` has the more populated one in every residue and
  `chitin_alpha_O6B` the other. The article proposes that the two alternate
  between neighbouring chains; a crystal with both is not offered.
- With GLYCAM06 the chitin crystals are written for AMBER. GROMACS and LAMMPS
  files are refused for this force field, as for every structure with
  N-acetyl groups, because its 1-4 scaling is mixed.
- Functionalization, slabs, water and systems of several components work as
  for the cellulose crystals; the faces of the chitin crystals have no
  descriptions from the literature yet, so a form offers (1 0 0) and (0 1 0).
