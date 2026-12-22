# Polysaccharides from backbone and side chains

A sequence in the condensed notation (`docs/BUILDER.md`) names every residue.
For a polymer that is tedious, and for one with side chains at random places
it cannot be written by hand in a reproducible way. The polymer generator
writes the sequence from a description:

- the repeating units of the backbone, and how many;
- where units are mixed, their shares and how they are arranged;
- the kinds of side chain: what they are, on which position, how long, and
  how many, at random, evenly or at given residues.

The generator only writes a sequence. `build_glycan` builds it, so a
generated polysaccharide is functionalized, solvated, given a force field and
exported like any other chain. The sequence is in the log: built again as a
chain, it gives the same molecule. The same seed gives the same sequence.

Linear, branched and branch-on-branch molecules of every residue and linkage
in `docs/BUILDER.md` can be described. Crystals and surfaces remain
cellulose-only.

```sh
polysacc list polysaccharides                 # the named ones
polysacc build polymer dextran -p dextran     # a named one, with its numbers
polysacc build polymer dextran --length 40 --seed 3 -p dextran40
polysacc build polymer --unit DManpb1-4 --length 30 \
    --branch link=DGalpa1-6,fraction=0.5 -p galactomannan
polysacc build polymer amylopectin --sequence-only   # print the sequence, build nothing
```

## The description

In a recipe the structure has the type `polymer`:

```yaml
kind: recipe
name: arabinoxylan
seed: 5                       # decides everything that is random
structure:
  type: polymer
  length: 24                  # backbone units
  backbone:
    - unit: DXylpb1-4         # a part of a sequence, without an ending
  branches:
    - link: LArafa1-3         # the residue bonded to the chain, here to position 3
      fraction: 0.25          # of the backbone residues that have position 3 free
    - link: LArafa1-2
      count: 2
      spacing: 3              # residues between two branch points
  end: OH                     # or OME, a methyl glycoside
  torsion_search: {}          # the shape options of a chain: coil, torsion_search, allow_overlap
```

### Backbone

| Key | Meaning |
|---|---|
| `backbone` | the kinds of repeating unit; each has `unit`, and optionally `share` (default 1) and `block` |
| `length` | the number of units of the backbone, of all kinds together |
| `arrangement` | for mixed units: `random` (default), `blocks` or `alternating` |
| `block_length` | units in one block (default 4); `block` of a unit replaces it for that kind |

A unit is a part of a sequence that ends with the position it is bonded to:

| Unit | What it is |
|---|---|
| `DGlcpa1-6` | one residue: the backbone of dextran |
| `DGlcpa1-4DGlcpa1-4DGlcpa1-6` | three residues: the maltotriose unit of pullulan |
| `[DXylpa1-6]DGlcpb1-4` | a residue that always carries a side group (xyloglucan) |

Units of several kinds are counted out in the ratio of their shares (the
numbers are whole, with the largest remainders rounded up) and then

- `random`: shuffled with the seed (konjac glucomannan, mixed-linkage glucan);
- `blocks`: placed in runs of the block length, the kinds in turn, until each
  kind is used up (alginate);
- `alternating`: placed in the order given, again and again; the shares are
  not used.

The backbone is written from the non-reducing end. Its residues are numbered
as written, from 1; these numbers are the `positions` of a side chain.

### Side chains

| Key | Meaning |
|---|---|
| `link` | the unit bonded to the carrying chain; its last number is the branching position |
| `extension` | the unit repeated in front of `link` in side chains longer than 1 |
| `length` | units per side chain: one number, or `[shortest, longest]`, drawn evenly |
| `fraction` | the share of the residues that can carry the side chain |
| `count` | or: the number of side chains |
| `positions` | or: the residue numbers of the backbone that carry one |
| `pattern` | `random` (default) or `uniform` (evenly along the residues that can carry it) |
| `spacing` | the smallest number of residues between two branch points (default 0) |
| `generations` | 1 (default): on the backbone only; 2: the side chains carry side chains of the same kind in the same amount; and so on |
| `on` | residue ids that may carry the side chain |

A side chain of length 3 with `link: DGlcpa1-6` and `extension: DGlcpa1-4` is
`DGlcpa1-4DGlcpa1-4DGlcpa1-6`, bonded to position 6 of its carrier.

A residue can carry a side chain when it has the position and nothing is
bonded there yet. The kinds are placed in the order listed, on residues of
the backbone. A kind with `on` is also placed on the side chains that were
added before it and are of the residues named, which is how a galactose goes
on the xylose side units of a xyloglucan. A fraction is of the residues that
can carry the side chain and is rounded to the nearest whole number; the log
gives the number placed and the fraction reached. With a spacing that leaves
too little room the build stops and says how many fit.

Where the force field has no linkage for a pair (see "Residues and linkages
available" in `docs/BUILDER.md`), the generator stops and names the pair;
limit the carrying residues with `on`.

### What the log says

```
polymer: dextran, sequence written with seed 0: 105 residues, 100 backbone units (100 residues), 5 branch points (0.048 per residue)
  side chain DGlcpa1-3 extended by DGlcpa1-6, generation 1: 5 on 100 residues that can carry it (0.050), 1 unit long
  composition: 105 aDGlcp
  sequence: {DGlcpa1-6}12[DGlcpa1-3]...
```

`system.provenance["polymer"]` holds the same as data, and `polysacc build
polymer ... --sequence-only` and a dry run print it without building.

## Named polysaccharides

A definition file of kind `polysaccharide` (`src/polysacc/data/polysaccharides/`)
holds a description with the numbers of a published analysis. Naming it in a
recipe (`polysaccharide: dextran`) uses these numbers; every key given in the
recipe as well replaces the value of the definition. The citations of the
definition are written to the log.

| Id | Backbone | Side chains and arrangement | Numbers from |
|---|---|---|---|
| `dextran` | alpha-1,6 glucan, 100 | alpha-1,3 on 5 % of the residues, 1 or 2 residues long | Cifuente et al. 2024, doi:10.1021/acs.chemrev.3c00811; Meng et al. 2016, doi:10.1007/s00018-016-2245-7 |
| `amylopectin` | alpha-1,4 glucan, 40 | alpha-1,6 on 4.5 %, chains of 13 to 22, three generations | Pfister et al. 2020, doi:10.1007/s11120-019-00704-y |
| `glycogen` | alpha-1,4 glucan, 13 | two alpha-1,6 branches per inner chain, chains of 13, four tiers | Roach et al. 2012, doi:10.1042/bj20111416; Cifuente et al. 2024 |
| `guar_galactomannan` | beta-1,4 mannan, 60 | single alpha-1,6 galactose on half of the residues | Petitjean and Isasi 2022, doi:10.3390/molecules27238265 |
| `locust_bean_galactomannan` | beta-1,4 mannan, 60 | single alpha-1,6 galactose on a quarter | the same |
| `pullulan` | maltotriose units joined alpha-1,6, 30 units | none | Naik et al. 2023, doi:10.3389/fbioe.2023.1139611 |
| `laminarin` | beta-1,3 glucan, 25 | single beta-1,6 glucose on 10 % | Chen et al. 2021, doi:10.3390/md19100576; Pramanik et al. 2024, doi:10.1039/d3ra08161c |
| `glucuronoxylan` | beta-1,4 xylan, 50 | alpha-1,2 glucuronate on one residue in ten | Linares-Pasten et al. 2018, doi:10.2174/1389203717666160923155209 |
| `alginate_l_hyperborea` | guluronate and mannuronate, 60 | fraction of G 0.67, G blocks of 13 | Aarstad et al. 2017, doi:10.3390/polym9080378 |
| `alginate_m_pyrifera` | guluronate and mannuronate, 60 | fraction of G 0.41, G blocks of 5 | the same |
| `homogalacturonan` | alpha-1,4 galacturonan, 100 | none | Gawkowska et al. 2018, doi:10.3390/polym10070762 |
| `konjac_glucomannan` | beta-1,4 mannose and glucose 1.6 : 1, 60 | none; at random | Orcati et al. 2026, doi:10.1021/acsomega.5c11597 |
| `barley_beta_glucan` | cellotriosyl and cellotetraosyl units 2.8 : 1, joined beta-1,3, 30 units | none; at random | Lante et al. 2023, doi:10.3390/nu15092124 |

What to know about these numbers:

- Each was read in the paper named, which for most is a review that reports
  the primary analysis. The file of each polysaccharide says what the source
  states and what the file adds (its `note`); read it before relying on a
  model.
- They are averages for one source of the polysaccharide. Natural samples
  differ: the mannose to galactose ratio of locust bean gum is given as 3.5
  to 4, the ratio of the two units of barley beta-glucan as 2.3 to 3.4.
- The models are small. A glycogen molecule has up to 12 tiers and about
  55,000 residues; the definition builds four tiers (195 residues). Amylopectin
  is a cluster of a few chains. Set `length`, `generations` and the other
  keys for the size you can simulate.
- What the files do not hold: the 4-O-methyl group of the glucuronic acid of
  glucuronoxylan, acetyl groups (add them as a modification), the
  maltotetraose units of pullulan, the mannitol ends of laminarin, the
  alternating MG blocks of alginate as a separate kind of block.
- Alginate has no GLYCAM06j-1 units: CHARMM36 only.
- Dextran, amylopectin, glycogen, laminarin and pullulan fold onto
  themselves with the starting torsions of their linkages. Their definitions
  say so (`torsion_search`), and they are built with the torsion search
  unless the recipe asks for a coil or sets its own search. Pullulan uses a
  clearance of 2.5 A, because the search finds none of 3 A for 30 units.

Not included, because no source with the numbers was read: xyloglucan with
the ratio of its XXXG, XLXG, XXLG and XLLG units, and arabinoxylan with its
degree of substitution. Both can be described with the keys above; the
xyloglucan units are `[DXylpa1-6]DGlcpb1-4` and `DGlcpb1-4`, with galactose
added by a side chain `link: DGalpb1-2` and `on: [aDXylp]`.

### Adding a named polysaccharide

Write a file like those in `src/polysacc/data/polysaccharides/` and put it in
a directory named under `definitions` in the recipe (or `--definitions`):

```yaml
kind: polysaccharide
id: my_xylan
name: Arabinoxylan of my sample
description: Beta-1,4 xylan with arabinofuranose on position 3 of a fifth of the residues.
sources:
  - citation: "where the numbers come from"
    doi: 10.xxxx/xxxxx
backbone:
  - unit: DXylpb1-4
length: 40
branches:
  - link: LArafa1-3
    fraction: 0.2
```

`sources` is required: a named polysaccharide without a source for its
numbers is refused.

## In Python

```python
from polysacc.build import Polymer, build_glycan, generate
from polysacc.defs.models import BackboneUnit, BranchDef

polymer = Polymer(
    backbone=(BackboneUnit(unit="DGlcpa1-4"),),
    length=40,
    branches=(
        BranchDef(link="DGlcpa1-6", extension="DGlcpa1-4", length=(13, 22),
                  fraction=0.045, generations=3, spacing=2),
    ),
    seed=1,
)
made = generate(polymer)
print(made.sequence, made.record["degree_of_branching"])
system = build_glycan(made.sequence)
```

`polysacc.build.format_sequence(units)` writes the sequence of any list of
`Unit`, and `parse_fragment` reads a part of a sequence without an ending.

## In the window

Under "Structure", the type "Polysaccharide from backbone and side chains"
shows the same description as a form: a list of named polysaccharides, the
backbone units, the length, the arrangement, the side chains and the end.
"Add unit" and "Add side chain" open a dialog in which a residue and the
position it is bonded to are chosen from lists and added with a button; the
text can also be typed. The sequence the form gives is shown below it as it
changes, with the number of residues and branch points, and can be copied.
Choosing a named polysaccharide fills the form with its numbers, which can
then be changed. See `docs/GUI.md`.

## Limits

- A fraction counts residues that can carry a side chain, not all residues of
  the molecule; the degree of branching of the whole molecule is in the log.
- Side-chain lengths are drawn evenly between the shortest and the longest;
  other distributions are not offered.
- Generations repeat one kind of side chain on itself. A side chain of one
  kind on a side chain of another kind is placed with `on`.
- The shape is that of the builder: the starting torsions of the linkage
  definitions, a torsion search, or a random coil. It is a starting
  structure, not an equilibrated conformation.

## Charged residues and counterions

Uronates and protonated glucosamine carry their charge as residues, not as
added groups. To balance it, name an ion without a modification step:
`functionalize: {counterions: {ion: chloride}}` in a recipe,
`--counterion chloride` with `polysacc build polymer` (and `build chain`), or
**Counterions for charged groups** on the Modifications page of the window.

## Worked examples

Tutorials 10 to 12 in `docs/tutorials/`: a dextran from the named
polysaccharide, an arabinoxylan from backbone and side chains, and a
chitosan chain with chloride counterions.
