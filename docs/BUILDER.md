# Building polysaccharides from a sequence

`build_glycan` builds one linear or branched molecule from a sequence of
monosaccharides. It is the general builder; `build_chain` (one linkage type,
no branches) and `build_crystal` (chains packed as in a published crystal
structure) remain for cellulose.

```python
from polysacc.build import build_glycan

cellobiose = build_glycan("DGlcpb1-4DGlcpb1-OH")
amylose = build_glycan("{DGlcpa1-4}19DGlcpa1-OH")              # 20 residues
xylan = build_glycan("{DXylpb1-4}9DXylpb1-OH")
branched = build_glycan("DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH")
amylopectin_branch = build_glycan("DGlcpa1-6[{DGlcpa1-4}4]DGlcpa1-4{DGlcpa1-4}3DGlcpa1-OH")
```

A polysaccharide need not be written out residue by residue: the polymer
generator writes the sequence from the units of the backbone, their number
and the side chains, with named polysaccharides (dextran, amylopectin,
glycogen, galactomannans and others) as starting points. See
`docs/POLYMERS.md`.

The result is a `System`, as from the other builders: it can be
functionalized (`polysacc.chem`), solvated, given a force field
(`polysacc.ff.assign`) and exported (`docs/EXPORT.md`).

## The sequence notation

The notation is the condensed one of GLYCAM-Web (https://glycam.org), read
from the non-reducing end on the left to the reducing end on the right.

| Part | Meaning | Example |
|---|---|---|
| `D` or `L` | configuration | `D` |
| three letters | monosaccharide | `Glc`, `Gal`, `Man`, `Xyl` |
| `p` or `f` | ring: pyranose or furanose | `p` |
| `a` or `b` | anomer: alpha or beta | `b` |
| `1-4` | bonded from its position 1 to position 4 of the next residue | `1-4` |
| `-OH` | the last residue: the reducing end, with a free hydroxyl | `DGlcpb1-OH` |
| `-OME` | in place of `-OH`: the reducing end as a methyl glycoside | `DGlcpb1-4DGlcpb1-OME` |
| `[...]` | a branch, written before the residue that carries it | `DManpa1-6[DManpa1-3]DManpb1-OH` |
| `{...}n` | the part in braces, n times | `{DGlcpb1-4}9DGlcpb1-OH` |

Spaces are ignored. Residues are numbered in the order written.

The same structure can be given as a list, which also lets one name the
linkage definition of each bond:

```python
from polysacc.build import Unit, build_glycan

units = [
    Unit("bDGlcp", parent=1, site="O4", linkage="b14"),   # bonded to O4 of residue 2
    Unit("bDGlcp"),                                       # the reducing end
]
```

## Residues and linkages available

| Residue id | Monosaccharide | CHARMM36 | GLYCAM06 |
|---|---|---|---|
| `bDGlcp` | beta-D-glucopyranose | `BGLC` | `GB` |
| `aDGlcp` | alpha-D-glucopyranose | `AGLC` | `GA` |
| `aDGalp`, `bDGalp` | alpha-, beta-D-galactopyranose | `AGAL`, `BGAL` | `LA`, `LB` |
| `aDManp`, `bDManp` | alpha-, beta-D-mannopyranose | `AMAN`, `BMAN` | `MA`, `MB` |
| `aDXylp`, `bDXylp` | alpha-, beta-D-xylopyranose | `AXYL`, `BXYL` | `XA`, `XB` |
| `aDGlcpNAc`, `bDGlcpNAc` | N-acetyl-alpha-, -beta-D-glucosamine | `AGLCNA`, `BGLCNA` | `YA`, `YB` |
| `aDGlcpA`, `bDGlcpA` | alpha-, beta-D-glucuronate (charge -1) | `AGLCA`, `BGLCA` | `ZA`, `ZB` |
| `aDGalpA` | alpha-D-galacturonate (charge -1) | `AGALA` | `OA` |
| `bDManpA` | beta-D-mannuronate (charge -1) | `BMANA` | none in GLYCAM06j-1 |
| `aLGulpA` | alpha-L-guluronate (charge -1) | `ALGULA` | none in GLYCAM06j-1 |
| `aDGalpNAc`, `bDGalpNAc` | N-acetyl-alpha-, -beta-D-galactosamine | `AGALNA`, `BGALNA` | `VA`, `VB` |
| `aLIdopA` | alpha-L-iduronate (charge -1) | `AIDOA` | `uA` |
| `aLFucp`, `bLFucp` | alpha-, beta-L-fucopyranose (6-deoxy) | `AFUC`, `BFUC` | `fA`, `fB` |
| `aLRhap`, `bLRhap` | alpha-, beta-L-rhamnopyranose (6-deoxy) | `ARHM`, `BRHM` | `hA`, `hB` |
| `bDGlcpN`, `aDGlcpN` | beta-, alpha-D-glucosamine, ammonium form (charge +1) | `BGLCN`, `AGLCN` | none in GLYCAM06j-1 |
| `bDGlcpN0` | beta-D-glucosamine, neutral amine | `2AGLC0` | none in GLYCAM06j-1 |
| `aLAraf`, `bLAraf` | alpha-, beta-L-arabinofuranose (five-membered ring) | `ALARB`, `BLARB` | `aD`, `aU` |

In a sequence the part after the ring letter names the variant: `DGlcpNAcb1-4`,
`DGalpAa1-4`, `LGulpAa1-4`. With these residues the builder makes chains of

| Polysaccharide | Sequence (six residues) | Force fields |
|---|---|---|
| chitin | `{DGlcpNAcb1-4}5DGlcpNAcb1-OH` | CHARMM36, GLYCAM06 |
| hyaluronan | `{DGlcpAb1-3DGlcpNAcb1-4}2DGlcpAb1-3DGlcpNAcb1-OH` | CHARMM36, GLYCAM06 |
| homogalacturonan (pectin) | `{DGalpAa1-4}5DGalpAa1-OH` | CHARMM36, GLYCAM06 |
| alginate | `{DManpAb1-4LGulpAa1-4}2DManpAb1-4LGulpAa1-OH` | CHARMM36 only |
| glucuronoxylan branch | `DGlcpAa1-2DXylpb1-4DXylpb1-OH` | CHARMM36, GLYCAM06 |
| chondroitin repeat | `DGlcpAb1-3DGalpNAcb1-OH` | CHARMM36, GLYCAM06 |
| rhamnan piece | `LRhapa1-2LRhapa1-3LRhapa1-OH` | CHARMM36, GLYCAM06 |
| chitosan | `{DGlcpNb1-4}2DGlcpN0b1-4DGlcpNAcb1-4DGlcpN0b1-4DGlcpNb1-OH` | CHARMM36 only |
| arabinoxylan piece | `DXylpb1-4[LArafa1-3]DXylpb1-4[LArafa1-2]DXylpb1-4DXylpb1-OH` | CHARMM36, GLYCAM06 |
| arabinan (backbone) | `{LArafa1-5}5LArafa1-OH` | CHARMM36, GLYCAM06 |

These are single chains with starting torsions, not crystal packings. The
uronate residues carry a charge of -1 as built; counterions (`counterions` in
a recipe, `--counterion`) are placed next to their carboxylate groups as for
added groups. The N-acetyl group of GLYCAM06 has 1-4 scaling factors that
differ from those of the sugar, which the AMBER files carry but the GROMACS
and LAMMPS writers do not write yet: with GLYCAM06, export N-acetylated
sugars to AMBER.

**Glucosamine.** CHARMM36 has the residue in two forms, and the choice is
the user's: `DGlcpN` is the ammonium form (charge +1), `DGlcpN0` the neutral
amine (beta anomer only). The amine of chitosan has a pKa of about 6.5, so
both forms occur near neutral pH; a chain can mix them with N-acetylated
residues. The nitrogen and its hydrogens have atom types of the CHARMM
general force field, whose parameters are read from `par_all36_cgenff.prm`
of the same release (`docs/FORCEFIELDS.md`). Counterions for the ammonium
groups are anions (`counterions: {ion: chloride}`). GLYCAM06j-1 has no
glucosamine unit in the files read: assignment is refused, not approximated.

**L-arabinofuranose.** A five-membered ring of C1 to C4 and O4, with C5
outside it; the hydroxyl sites are O1, O2, O3 and O5. What the force-field
files give decides what can be built:

- As the donor (bonded from its C1) it links to positions 2, 3, 4 and 6 of a
  pyranose and to O5 of another arabinofuranose (the backbone of arabinan);
  see the linkage table below.
- As the acceptor it takes a furanose on O5 only. No linkage is defined to
  its O2 or O3 (the side chains of arabinan), nor from a pyranose to any of
  its positions: the CHARMM36 files have patches for some of these, but do
  not say which arrangement at the ring carbon each is for.
- No modification can be placed on it, the methyl glycoside included: the
  patches and units of the modification definitions are those of six-membered
  rings, and assignment refuses the structure and says why.
- CHARMM36 marks its 1->5 arabinose patch as not validated against crystal
  structures (comment of patch `AR15`); treat arabinan as a starting model.

**L sugars.** The torsions of a linkage definition are those of D sugars in
the 4C1 chair. A ring of the other handedness with the same axial or
equatorial bonds (alpha-L-guluronate in the 1C4 chair) is their mirror image
and is built with the torsions of opposite sign: phi follows the ring of the
donor, psi the ring of the acceptor.

Linkages from position 1 to positions 2, 3, 4 and 6 are defined. A force
field does not treat a linkage by the names of the two sugars but by how the
two carbon-oxygen bonds stand on their rings, axial or equatorial; so do the
definitions. `l14_ax_eq` is a (1->4) linkage with an axial C1-O bond (as in
alpha-D-glucose) on an equatorial O4 (as in glucose); it is patch `14ab` of
CHARMM36. `find_linkage` picks the definition from the templates of the two
residues, so the sequence text needs no linkage names.

| Linkage ids | CHARMM36 patches |
|---|---|
| `l12_ax_ax`, `l12_ax_eq`, `l12_eq_ax`, `l12_eq_eq` | `12aa`, `12ab`, `12ba`, `12bb` |
| `l13_...` (four) | `13aa`, `13ab`, `13ba`, `13bb` |
| `l14_...` (four) | `14aa`, `14ab`, `14ba`, `14bb` |
| `l16_ax_ex`, `l16_eq_ex` | `16AT`, `16BT` |
| `b14` | `14bb`, with the torsions of the cellulose I-beta crystal; used when named |
| `f12_tr_eq` | `FP12AB`: from a furanose to position 2 of a pyranose |
| `f13_tr_ax`, `f13_tr_eq`, `f13_ci_ax`, `f13_ci_eq` | `FP13AA`, `FP13AB`, `FP13BA`, `FP13BB` |
| `f14_tr_ax`, `f14_ci_ax`, `f14_ci_eq` | `FP14AA`, `FP14BA`, `FP14BB` |
| `f15_tr_ex` | `FF15AT`: from a furanose to O5 of a furanose |
| `f16_ci_ex` | `FP16BT` |

A five-membered ring has no axial and equatorial positions that hold for all
its shapes. The donor of an `f` linkage is `trans` or `cis` instead: its
C1-O bond is on the other or on the same side of the ring as the carbon
outside the ring (C5 of arabinofuranose). Alpha-furanoses of the D and of the
L series are `trans`, beta-furanoses `cis`. The patch names carry this as
their third letter (A, B), which the data tool checks against the improper
torsion at C1 in the table of each patch; the comments of some of these
patches name the orientations differently, and the names and tables are
followed. Only the combinations the files hold are defined: a `trans` donor
on an axial position 2, for example, has no patch and is refused.

GLYCAM06 has no linkage entries: it names each residue by the positions that
are linked (`4GB`, `0GA`, ...), and the assignment finds that name.

Both force fields give a complete topology with no net charge for every
residue and linkage above (`tests/test_glycan.py`, ten sequences, with the
real force-field files).

## Where the geometry comes from

The new residues and linkages are generated by
`tools/make_carbohydrate_data.py` from the internal-coordinate tables of the
CHARMM36 carbohydrate topology file `top_all36_carb.rtf` (Guvench et al.,
J. Comput. Chem. 2008, 29, 2543; J. Chem. Theory Comput. 2009, 5, 2353,
doi 10.1021/ct900242e):

- each residue's atoms, bonds and a Cartesian template built from its table;
- each linkage's angle at the linking oxygen and its torsions phi
  (O5-C1-On-Cn) and psi (C1-On-Cn-Cx), from the table of its patch.

These are the force field's starting geometries. A built structure is a
starting structure for an energy minimization, not an experimental one, and
`build_glycan` relaxes nothing. `bDGlcp` and `b14` are the exception: they
are measured on the cellulose I-beta crystal structure.

The stereochemistry of every generated residue is tested against
beta-D-glucose from the crystal: each differs at the carbons its name says
(C1 for alpha, C2 for mannose, C4 for galactose) and nowhere else.

## Close contacts and overlaps

After placing the residues, the shortest distance between heavy atoms of
different residues is computed (glycosidic bonds left out) and stored in
`system.provenance["closest_contact"]`.

- Below 2.0 A: a `CloseContactWarning`. Minimize the structure before use.
- Below 1.0 A: an `OverlapError`; the structure is not returned unless
  `allow_overlap=True` is passed.

Fucose and rhamnose have a methyl group at C6 and no hydroxyl there, so
they take no linkage or group at position 6. GLYCAM06j-1 names that methyl
group `C6M` in beta-L-rhamnose and `C6` in the other three; the definitions
carry the names.

Known case: the patch for an equatorial C1 on an axial O4 (`l14_eq_ax`, as in
beta-(1->4)-galactan) has starting torsions that bring O2 and O3 of the two
residues to 1.88 A, and a chain of such linkages folds onto itself (0.49 A).
No linkage definition with torsions from a published structure of that
polysaccharide is included. The same holds for chondroitin and dermatan
(N-acetylgalactosamine on O4 of a uronate): `{DGlcpAb1-3DGalpNAcb1-4}2...`
starts with atoms 1.56 A apart, the dermatan sequence with iduronate is
refused at 0.83 A, and a fucose on O2 of a (1->4)-linked galactose starts at
1.46 A. The torsion search of the next section builds all of these without
contacts.

## Methyl glycosides: the ending `-OME`

A sequence that ends in `-OME` instead of `-OH` has a methyl group on O1 of
the reducing-end residue, so that the anomeric carbon is fixed as written
(alpha or beta) and cannot open. `polysacc build chain "DGlcpb1-4DGlcpb1-OME"`
and a recipe with such a sequence build the methyl glycoside; the log says
`reducing end: -OME, the group methyl at O1 of residue 2`.

- The group is the modification `methyl` at the site O1: the same definition
  and the same placement as a methyl group added by functionalization. It is
  not counted in the degree of substitution, and that site is not offered to
  later steps.
- CHARMM36 has one patch for an equatorial O1 (`1BOME`) and one for an axial
  O1 (`1AOME`), with the same atom types and charges; the one that fits the
  residue is applied (`patch_axial` in the modification definition).
- GLYCAM06j-1 has the residue `OME`, which holds the methyl group and the
  glycosidic oxygen and stands in place of the residue `ROH`; both have a
  charge of -0.194. For `DGlcpb1-4DGlcpb1-OME` the atom names, types and
  charges and the numbers of bonds, angles and torsions written for AMBER are
  those of the same molecule built by tleap (`sequence { OME 4GB 0GB }`,
  AmberTools 26).
- In the library the builder and the functionalization are separate:
  `build_glycan("...-OME")` builds the molecule with a hydroxyl group, records
  the ending in `system.provenance["end_group"]` and warns
  (`EndGroupWarning`); `polysacc.chem.add_end_group(system)` adds the group.
  A recipe run does both.
- The endings are listed in `ENDS` in `polysacc/build/glycan.py`: ending,
  then the id of the modification definition for O1. Another ending needs a
  modification with parameters at O1 in the force fields.

Only the methyl group has patches for both orientations of O1. Sulfate and
phosphate at O1 (`1BSUF`, `1BPH...`) are the patches for an equatorial O1, as
on the reducing end of cellulose.

## Torsion search

`build_glycan(sequence, search=TorsionSearch(step, clearance))` keeps the
torsions of the linkage definitions where the residues do not come too close,
and turns the linkages where they do. In a recipe:
`structure.torsion_search: {}` (with `step` and `clearance` if the defaults
do not suit); on the command line: `--torsion-search`.

- Residues are placed one after the other. Each is first tried with phi and
  psi of its linkage definition. If it comes too close to a residue already
  placed, phi and psi are changed in steps of `step` degrees (default 30),
  the smallest change first, until it fits. If no turn of a residue fits, the
  residue before it is turned further.
- "Too close" is as in a coil: a heavy atom nearer than `clearance` (default
  3.0 A) to a heavy atom of a residue it is not linked to, nearer than 2.5 A
  to one of the residue it is linked to, or a hydrogen atom bonded to carbon
  nearer than 1.5 A to an atom of another residue. Distances to the linking
  oxygen are left out: they are set by the template of the residue, not by
  the torsions.
- The turn found for one linkage is then the first choice for every linkage
  of the same kind (same definition, same two residues), and the molecule is
  built again, so that a repeating chain stays regular: in chondroitin every
  N-acetylgalactosamine on O4 of a glucuronate is turned by phi +30, psi -30
  degrees, and no other linkage is changed.
- Nothing is random; the same sequence gives the same structure. A sequence
  that has no contacts is built exactly as without the search.
- `system.provenance["torsion_search"]` and the log list every kind of
  linkage that was turned, by how much, and how often. When the number of
  tries passes 200 per residue plus 20,000, or no turn on the grid fits, the
  build ends with an error that says so (`TorsionSearchError`).

| Sequence | closest contact, plain | with the search | linkages turned |
| --- | --- | --- | --- |
| `{DGlcpAb1-3DGalpNAcb1-4}19DGlcpAb1-3DGalpNAcb1-OH` (chondroitin) | 1.56 A | 2.34 A | 19 of 39: GalNAc on GlcA, phi +30, psi -30 |
| `{LIdopAa1-3DGalpNAcb1-4}9LIdopAa1-3DGalpNAcb1-OH` (dermatan) | 0.83 A | 2.34 A | 9 of 19: GalNAc on IdoA, phi +90 |
| `LFucpa1-2DGalpb1-4DGlcpb1-OH` (2'-fucosyllactose) | 1.46 A | 2.17 A | 2 of 2: Gal psi -30; Fuc phi +60, psi -30 |
| `{DGalpb1-4}39DGalpb1-OH` (galactan) | 0.49 A | 2.17 A | 39 of 39: phi +30 |

What it is not: the turned torsions are the nearest ones on the grid without
contacts, not those of lowest energy and not those of a published structure.
The result is a start that a minimizer can take (the chondroitin hexamer:
10,338 kcal/mol as built, 684 with the search, CHARMM36, single molecule
without water); minimize and equilibrate it before use. A coil and a torsion
search cannot be combined.

## Adding a residue or a linkage

- A monosaccharide that `top_all36_carb.rtf` contains: add a line to
  `RESIDUES` in `tools/make_carbohydrate_data.py` (its CHARMM name, PDB name
  and GLYCAM code) and run the tool; residues of
  `stream/carb/toppar_all36_carb_imlab.str` are found as well. N-acetyl and
  carboxylate groups are handled; their GLYCAM atom names are listed in
  `GLYCAM_NAMES`. An internal-coordinate table that holds placeholders
  (lengths of 1.0000, angles of 120.00; alpha-GlcNAc has them for its acetyl
  group) is refused until `PLACEHOLDERS_FROM` names the residue whose table
  fills them. The internal-coordinate tables of the uronates give the
  carboxylate group the lengths and angles of a hydroxymethyl group (C6-O61
  1.416 A, C6-O62 1.094 A); for a carboxylate carbon (type `CC2O2`) the tool
  takes the lengths of its bonds and the angles at it from the equilibrium
  values of `par_all36_carb.prm` instead (C-O 1.260 A, C5-C6 1.480 A,
  C5-C6-O 114 and O-C-O 132 degrees), as IC PARAMETERS does in CHARMM. Other
  kinds of atoms (sulfates as part of the residue) need the tool extended
  first. For the residues in `PLACEHOLDERS_FROM_PARAMETERS` (glucosamine:
  the hydrogens of the nitrogen) placeholders are filled as CHARMM fills
  them: a length or angle that another entry of the table gives is taken
  from there, the others are equilibrium values of `par_all36_carb.prm`,
  `par_all36_cgenff.prm` and the parameter section of the stream file. The
  torsions of these placeholder entries put a hydrogen almost on the one the
  table places, so the tool sets the hydrogens 120 and 240 degrees about the
  C-N bond from that one instead.
- A furanose: the tool finds the ring oxygen (O4 or O5) and writes the ring
  with it; `FURANOSE_LINKAGES` lists the patches of the stream file for
  linkages from a furanose.
- Any other residue or linkage: write a definition file by hand, as described
  in `docs/ARCHITECTURE.md`; give its source.
- A linkage takes part in the automatic choice when its `donor.orientation`
  and `acceptor.orientation` are set.

## Random coils

`build_glycan(sequence, coil=Coil(spread, seed, clearance))` builds the
molecule as a coil instead of with the same torsions at every linkage. In a
recipe: `structure.coil: {spread: 40}`; on the command line: `--coil 40`.

- Each residue is placed with the torsions phi and psi of its linkage
  definition, each changed by a random angle drawn evenly between `-spread`
  and `+spread` degrees. Bond lengths, angles and rings are not changed.
- The placement is tried again with other angles while a heavy atom of the
  new residue is closer than `clearance` (default 3.5 A, about the contact
  distance of two carbon atoms) to a heavy atom of a residue it is not linked
  to. To the residue it is linked to, heavy atoms stay 2.5 A apart (pairs one
  or two bonds apart over the linkage left out), and hydrogen atoms bonded to
  carbon stay 1.5 A from the atoms of other residues.
- A residue that finds no place in 40 tries takes back the residues placed
  before it (2, 4, 8, ... up to 64) and the walk goes on from there. When the
  number of tries passes 200 per residue plus 20,000, the build ends with an
  error that says so (`CoilError`).
- The same seed gives the same coil. `system.provenance["coil"]` has the
  settings, the number of placements tried, the radius of gyration (heavy
  atoms) and the distance from the first to the last residue.

What it is not: the angles are not drawn from the energy map of the linkage,
so the coil is a starting shape and not a sample of the conformations in
solution, and the spread is a setting, not a measured flexibility. One
beta-(1->4)-glucan of 200 residues, seed 1: radius of gyration 306 A
straight, 279 A with a spread of 15 degrees, 165 A with 30, 155 A with 60
(other seeds give other values).

## Not yet done

- Coils with torsions drawn from published energy maps of the linkages; a
  coil with a set radius of gyration or inside a given box.

- Residues other than those above: beta-L-iduronate, D-arabinofuranose and
  the other furanoses (ribose, galactofuranose, fructose), alpha-D-glucosamine
  as the neutral amine (CHARMM36 has the beta anomer only).
- Linkages to O2 and O3 of a furanose, and from a pyranose to a furanose.
- Modifications on a furanose.
- Named polysaccharides whose numbers were not read in a source: xyloglucan,
  arabinoxylan (`docs/POLYMERS.md`).
- Linkage definitions with torsions from published structures for the
  linkages that the torsion search has to turn.
- Linkages from a position other than 1 (ketoses, sialic acids) and 1<->1.
- Ends other than `-OH` and `-OME` (for example `-OtBu`, or a glycoside of
  an amino acid).
- Crystal packings of polysaccharides other than cellulose and chitin.
- alpha-chitin with both positions of O6 in one crystal (the article proposes
  that they alternate between chains; `chitin_alpha` and `chitin_alpha_O6B`
  have one position each).
- Descriptions from the literature of the faces of the chitin crystals.
