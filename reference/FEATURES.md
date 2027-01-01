# Feature comparison of existing tools

Based on a static read of the code listed in `INVENTORY.md` (nothing was run).
Versions: Cellulose-Builder July 2013, CelluloseForge 1.1.0, Cellulose Modeler
0.8.0, Nanocraft 1.0.0, functionalizedCellulose commit 1bbd48b.

## Summary

| | Cellulose-Builder | CelluloseForge | Cellulose Modeler | Nanocraft | functionalizedCellulose |
|---|---|---|---|---|---|
| License | GPL-3 | GPL-3 | MIT | MIT | none |
| Language | Bash + Octave + VMD + psfgen | Python ≥3.11, numpy | Python ≥3.10, no deps | Python 3.10, pymatgen, scipy | Python 2 + Wolffia (not included) |
| Material | cellulose | cellulose | cellulose | inorganic nanocrystals | cellulose slab (ad hoc grid) |
| Allomorphs | Iα, Iβ, II, III_I | Iα, Iβ, II, III_I | Iα, Iβ, II, III_I | any CIF | none (not crystallographic) |
| Shapes | parallelepiped, 36-chain fibril, monolayer | unit cell, bulk, slab by Miller face, 36-chain fibril | any row profile; presets 18 and 36 | sphere, cube, octahedron, etc. | fixed 12×4 slab |
| Periodic covalent chains | yes | yes | no | no | no |
| Chain ends | none (no end patches) | OH caps (ROH / O1-HO1, HO4) | OH caps | n/a | n/a |
| Functionalization | none | none (explicitly out of scope) | C6 carboxylate, C6 sulfate; Iβ only | ligand placement and passivation on facets | pABA + alkane spacer on O2/O6, top layer |
| Site selection | – | – | surface or all; random or Paajanen alternating; seeded | facet family, density (absolute, %, per nm²), random or farthest-point | random fraction, unseeded |
| Counterions | – | – | no (net charge reported only) | no | no |
| Force field | CHARMM36 carb (2011 RTF, via psfgen) | CHARMM36 Feb 2026, GLYCAM06j-1 | none | none | hand-typed bond/angle constants |
| Topology output | PSF | GROMACS top/itp/gro | none (PDB for CHARMM-GUI) | none (XYZ) | Wolffia .wfm |
| MD engines | NAMD/CHARMM (PSF only, no inputs) | GROMACS | via CHARMM-GUI | – | NAMD |
| Validation | none shipped | 137 tests; grompp, minimization, 1 ps NVT; ITP comparison with CHARMM-GUI | 32 tests; geometry checks; manual CHARMM-GUI upload | examples | none |
| GUI | no | no | no | Jupyter + py3Dmol | no |
| Runs on Windows | no (needs Cygwin) | yes | yes | yes | no |

## What each tool does well

**Cellulose-Builder.** The reference method: fractional asymmetric unit plus
symmetry operation plus lattice translation, then cut to shape. It introduced
the periodic covalent bond along the chain axis and the choice of exposed
surfaces through translational symmetry. Its data files carry no literature
citation.

**CelluloseForge.** The strongest topology path. It writes complete GROMACS
topologies for two force fields, checks per-chain neutrality, verifies the
force-field archive checksum, and compares its CHARMM36 output record by record
with a CHARMM-GUI topology. Slabs are specified by Miller index. Weak points for
us: the `14bb` patch charges and end-cap coordinates are hard-coded, the GLYCAM
path needs an AmberTools install (`tleap`) and ParmEd, there are no impropers or
CMAP in its own generator, and only GROMACS is written.

**Cellulose Modeler.** The only cellulose tool with functionalization. Clean
provenance (COD CC0 CIFs, DOIs), deterministic seeded selection, and a
documented surface model. Weak points: chemistry is one hard-coded function per
modification, C6 only, Iβ only, one global protonation state, no counterions,
no clash check on carboxylates, and every modified residue is still named
`BGLC`. It produces no topology at all; CHARMM-GUI does the typing by manual
upload, and its own report lists recognition failures (BQUI misassignment,
cellulose II terminal residue detached).

**Nanocraft.** Not a polysaccharide tool, but it has the most complete
*placement* logic: staged site filters (element, already-capped, coordination,
facet), three density modes capped at the number of available sites, random or
farthest-point selection, rigid ligand placement in a local outward frame with
an azimuth scan, and skip-on-clash. It has no bond graph, charges, or periodic
boundaries, and its facets are Cartesian cubic families.

**functionalizedCellulose.** A research script set. Useful only as a record of
a workflow: remove the hydroxyl H, bond the linker carbon to the oxygen, fix the
oxygen charge, generate a density series.

**Nanopolysaccharide Builder** (added 2026-12-31; static read of commit
f17a265 and of its manual, after PolySacc Studio was written). A graphical
program (PySide, with VMD-Python, psfgen and AmberTools behind it; Linux and
macOS, GPL-3) that builds cellulose I-alpha, I-beta and II and alpha- and
beta-chitin in fixed cross sections (hexagon of 18, 24 or 36 chains, square,
rectangle, parallelogram), bundles of 4 or 7 crystallites, and a chitosan
chain, with finite or infinite chains. It is the one earlier tool that writes
a topology for a modified crystal: carboxylate at C6 (with a share of
protonated groups from a pH and a pKa of 3.25) and sulfate at C6 on chosen
crystal planes of the outer chains, and deacetylation of chitin, to a charge
density in mmol/g, with the achieved value reported. The sites are drawn with
`random` without a seed. The CHARMM36 topology comes from psfgen with residues
added to a copy of the topology file (PSF), the GLYCAM06j-1 one from LEaP
(PRMTOP; carboxylate only). The residue it uses for the protonated share, BGLD,
has the atoms and charges of BGLCA0 of the CHARMM file (the carboxylate with
charges of zero, no acid hydrogen); neither force-field file has a protonated
uronic acid, so this share cannot be offered here. BGLCA0 is described in the
CHARMM file as "with alchemical 0 partial charges on COO group": an end state
for free-energy calculations in which the carboxylate is switched off, not a
model of the acid. It has no acid hydrogen and no charges on C6 and its two
oxygens, so the group cannot donate or accept a hydrogen bond through
electrostatics; only the total charge of the crystal is that of a partly
protonated one. Counterions and water are not added by the program;
example scripts for VMD and LEaP do it. GROMACS files are made by the user
with TopoTools in VMD.

Of the gaps listed below, it covers 3 (for C6), 6 (for the carboxylate), 7 (for
its two groups), 9 (chitin crystals) and 11, which the list, written on
2026-12-16 without this tool, says nobody does.

Taken over from it as ideas for features, not as code, data or layouts
(2026-12-31 and 2027-01-01): that crystals can be bundled, that
cross-sections can have names, and that sizes can be lengths. The
cross-sections here are not its models: the 36-chain ones follow published
figures, the 18-chain ones the numbers of chains per layer in the abstract of
Kubicki et al. 2018 (doi:10.1038/s41598-018-32211-w), the 24-chain one was
laid out here, and any other is given sheet by sheet by the user. Not taken
over: the protonated share (see above). The chitin crystals (2027-01-01) are
built from the deposited diffraction structures of Sikorski et al. 2009 and
Nishiyama et al. 2011, not from its coordinate files, which are under GPL-3.

## Gaps that PolySacc Studio has to fill

No existing tool does any of the following:

1. Substitution at O2 or O3, or any per-hydroxyl choice. Only C6 is covered,
   by one tool.
2. Degree of substitution defined per anhydroglucose unit. Cellulose Modeler's
   "degree" is a fraction of the eligible surface pool.
3. Per-face selection on a real crystallographic face combined with chemistry.
   CelluloseForge has faces without chemistry; Cellulose Modeler has chemistry
   without faces.
4. Reducing-end modification or grafting.
5. Counterion placement and a neutral final system.
6. Mixed protonation states.
7. A topology for a functionalized structure. Every functionalized output today
   needs CHARMM-GUI or manual work.
8. Output for more than one MD engine. Nobody writes AMBER or LAMMPS inputs.
9. Any polysaccharide other than cellulose.
10. Data-driven chemistry. Residues, patches, and modifications are hard-coded
    everywhere.
11. A GUI.

## Reuse decisions

| Source | Decision |
|---|---|
| Cellulose-Builder | GPL. Reimplement the published method from the paper. Do not copy its coordinate tables or fragment lists. |
| CelluloseForge | GPL. Do not copy code or its JSON data. Adopt its validation ideas: checksum-pinned force fields, per-chain charge check, record-level comparison with a reference topology, grompp and minimization smoke tests. |
| Cellulose Modeler | MIT. Code and CIFs may be reused with attribution. The COD CIFs are CC0. Its hand-transcribed II and III_I CIFs must be checked against the primary papers first. |
| Nanocraft | MIT. Reuse the placement design (density modes, farthest-point sampling, local frame, azimuth scan). The code itself does not fit a bonded, periodic, residue-based model. |
| functionalizedCellulose | No license. Ideas only. |

Because PolySacc Studio's repository is MIT-licensed, GPL code cannot be
included without relicensing the project.
