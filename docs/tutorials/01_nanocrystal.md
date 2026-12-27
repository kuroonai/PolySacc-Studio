# Tutorial 1: a finite nanocrystal, dry

A rod of cellulose I-beta with (110) and (1-10) faces, 6 chain layers each
way (36 chains), 20 residues long. No water, no box. This is the simplest
build and the starting point of tutorial 3.

![The nanocrystal of 36 chains: (a) down the chains, the sheets side by side; (b) from the side.](figures/01_nanocrystal.png)

*The nanocrystal of 36 chains: (a) down the chains, the sheets side by side; (b) from the side. Drawn with `polysacc figure` from [figures/01_nanocrystal.yaml](figures/01_nanocrystal.yaml).*

Recipe: [recipes/01_nanocrystal.yaml](recipes/01_nanocrystal.yaml)

```yaml
structure:
  type: crystal
  crystal: cellulose_Ibeta
  faces:
  - {hkl: [1, 1, 0], layers: 6}
  - {hkl: [1, -1, 0], layers: 6}
  dp: 20
forcefield: {id: charmm36}
export:
- {engine: gromacs}
structure_files: [pdb, gro]
```

- `faces` names pairs of opposite faces and the number of chain layers
  between them. Other faces described for cellulose I-beta, such as (100)
  and (010), can be added as further entries; `polysacc list "crystal faces"`
  shows them.
- `dp` is the number of residues per chain. The chains run along z and have
  free ends, a reducing and a non-reducing one.

Result: 15228 atoms, 720 residues, 36 chains; net charge 0; every term has
parameters.

## What is written

```text
01_nanocrystal/
  nanocrystal.pdb
  nanocrystal.gro
  nanocrystal.log
  gromacs/  nanocrystal.top nanocrystal.gro em.mdp nvt.mdp
```

From the log:

```text
structure: 15228 atoms, 720 residues, 36 chains
final structure: 15228 atoms, 720 residues
  net charge +0.0000 (formal charge +0), molecules 36
  complete: every atom has a type and every term has parameters
warnings:
  none
```

## Command line

```
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 \
    --name nanocrystal --format pdb gro -p nanocrystal
polysacc export gromacs --forcefield charmm36 -p nanocrystal
```

## Window

Page Structure: Crystal, cellulose I-beta, **Bounded by crystal faces**; with
**Add faces** enter `1 1 0` with 6 layers and `1 -1 0` with 6 layers; Length:
**Residues per chain**, 20. Page 4, Force field and files: force field
CHARMM36, tick GROMACS and the structure files pdb and gro. Build > Build and
export.

## Notes

The structure has no box. The GROMACS files give it an empty box large enough
that the images are beyond the cut-off, with plain cut-off electrostatics;
this is for a first minimization only. Add water (tutorial 3) for a real run.
