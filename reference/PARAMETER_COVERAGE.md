# Parameter coverage

(polysaccharide or functional group) × (force field), checked against the files
in `reference/forcefields/` on 2026-12-16.

How to read it:

- An entry name (for example `BGLC + 14bb`) means that residue or patch **exists
  in the downloaded file**. It does not mean it has been validated for a crystal
  or a surface; that happens in Phases 4–5.
- **not found** means a search of the downloaded files found no entry. It may
  exist elsewhere (a later release, a paper's SI). Per the project rules, the
  builder must refuse these cases, not approximate them.
- **check** means an entry probably exists but was not confirmed.

Files searched:

- CHARMM36 (Feb 2026): `top_all36_carb.rtf`, `stream/carb/toppar_all36_carb_imlab.str`,
  `toppar_all36_carb_model.str`, `toppar_water_ions.str`; `par_all36_cgenff.prm` for the
  parameters of general-force-field atom types that the carbohydrate files use
- GLYCAM06j-1: `GLYCAM_06j-1.prep`, `GLYCAM_06j.dat`
- GROMOS 56A6@CARBO: `56a6@CARBO_carbo.mtb`, `56a6@CARBO.ifp`, and the two
  GROMACS ports

## Force fields proposed for support

| Force field | Verdict | Reason |
|---|---|---|
| CHARMM36 carbohydrates | **Supported, first** | Widest coverage of the functional groups we care about, as named patches at C2/C3/C6. Native formats for CHARMM, NAMD, GROMACS. |
| GLYCAM06j-1 | **Supported, second** | Complete backbone coverage. Derivatives exist (sulfate, methyl, acetyl) but as generic groups that need a documented charge adjustment on the sugar. |
| GROMOS 56A6@CARBO / CARBO_R | **Backbone only, later** | Hexopyranoses and some uronates. No derivative groups found. Needs special 1-4/1-5 LJ exclusions. Redistribution status unclear. |

## Polysaccharide backbones

| Polysaccharide | Repeat and linkage | CHARMM36 | GLYCAM06j-1 | GROMOS 56A6@CARBO |
|---|---|---|---|---|
| Cellulose | β-D-Glc (1→4) | `BGLC` + `14bb` | `4GB`, `0GB`, `ROH` | glucose 1→4 blocks (`GLC0`/`GLC`/`GLCN` in the ports) |
| Amylose | α-D-Glc (1→4) | `AGLC` + `14ab` (axial C1 on equatorial O4; built and assigned, Phase 6) | `4GA`, `0GA` (assigned, Phase 6) | all hexopyranose anomers and linkages listed in the mtb |
| Amylopectin branch | α-D-Glc (1→6) | `16AT` (assigned, Phase 6) | 4,6-branch residue found by its atoms (assigned, Phase 6) | 1→6 blocks present; branch residue: check |
| Chitin | β-D-GlcNAc (1→4) | `BGLCNA` + `14bb` (assigned, Phase 6) | `4YB`, `0YB` (assigned, Phase 6) | not found |
| Chitosan | β-D-GlcN (1→4) | `2AGLC0` (neutral), `BGLCN` (+1) + `14bb`, with the amine parameters of `par_all36_cgenff.prm` (assigned, builder gaps 2026-12-21); `2AGLC1` (+1) exists, not used | not found in this bundle: refused | not found |
| Xylan | β-D-Xyl (1→4) | `BXYL` + `14bb` (assigned, Phase 6) | `4XB`, `0XB` (assigned, Phase 6) | not found (hexopyranoses only) |
| Arabinoxylan, arabinan | α-L-Araf on Xyl (1→2), (1→3); α-L-Araf (1→5) | `ALARB`, `BLARB` + `FP12AB`, `FP13AB`, `FF15AT` and the other `FP` patches listed in `docs/BUILDER.md` (assigned, 2026-12-21); branches on O2/O3 of a furanose: not defined | `aD`, `aU` units (assigned, 2026-12-21) | not found |
| Mannan | β-D-Man (1→4) | `BMAN` + `14bb` (assigned, Phase 6) | `4MB`, `0MB` (assigned, Phase 6) | present (all hexopyranose epimers) |
| Xyloglucan | Glc backbone, α-Xyl (1→6), Gal, Fuc | `BGLC`, `AXYL`, `BGAL`, `AFUC` + `16AT`; branch patches: check | `4GB`, `0XA`: check; branch residues: check | not found (needs xylose) |
| Alginate | β-D-ManA, α-L-GulA (1→4) | `BMANA` (−1), `ALGULA` (α-L-guluronic, −1) + `14bb`, `14aa`, `14ba`, `14ab` (assigned, Phase 6) | no mannuronate or guluronate unit in GLYCAM_06j-1.prep: refused | uronate blocks `MB4U`, `LA4U` named in the header |
| Pectin (homogalacturonan) | α-D-GalA (1→4) | `AGALA` (−1) + `14aa` (assigned, Phase 6) | `4OA`, `0OA` (assigned, Phase 6) | uronate block named in the header: check which |
| Hyaluronan | β-D-GlcA (1→3) β-D-GlcNAc (1→4) | `BGLCA` (−1), `BGLCNA`, `13bb`, `14bb` (assigned, Phase 6) | `4ZB`, `3YB` (assigned, Phase 6) | GlcA `GB4U` yes; GlcNAc not found |

## Functional groups

| Group | Typical site | CHARMM36 | GLYCAM06j-1 | GROMOS 56A6@CARBO |
|---|---|---|---|---|
| Carboxylate (TEMPO oxidation) | C6 | `BGLCA` residue (−1) or patch `6TCOO` (−1) | `4ZB`, `0ZB` (GlcA, −1) | `GB4U` |
| Carboxylic acid (protonated) | C6 | not found. `BGLCA0` (0) is not the acid: the file calls it a state "with alchemical 0 partial charges on COO group", and it has no acid hydrogen | not found | not found |
| Sulfate half-ester | O6 | `6TSUF` (−1) | `SO3` + charge adjustment on the linking oxygen | not found |
| Sulfate half-ester | O2, O3 | `2BSUF`, `3BSUF` (−1) | `SO3` (same rule) | not found |
| Sulfate half-ester (chain ends) | O1, O4 | `1BSUF`, `4BSUF` (−1) (assigned) | not assigned | not found |
| O-acetyl | O2, O3, O6; O4 on the non-reducing end | `2BAC`, `3BAC`, `6TAC`; `4BAC` (assigned) | `ACX` (+0.008 on the ring carbon, per the prep comment) | not found |
| O-methyl | O2, O3, O6 | `2BOME`, `3BOME`, `6TOME` | `MEX` (charge adjustment on the nearest carbon) | not found |
| O-methyl (chain ends) | O1, O4 | `1BOME`, `4BOME` (assigned), and `1AOME` for an axial O1; `OMEB` and `OMEA` are the older forms of `1BOME` and `1AOME` | `OME` for O1 (assigned: the methyl glycoside residue, in place of `ROH`) | `GLBM` and `GL4M` in the CARBO_R port |
| Phosphate monoester, three protonation states | O2, O3; O1 on the reducing end | `2BPH1`, `3BPH1`, `1BPH1` (−1); `2BPH`, `3BPH`, `1BPH` (−2); `2BPH0`, `3BPH0`, `1BPH0` (0) (all assigned) | not found | not found |
| Phosphate monoester | O6 | patches `6TPH1`, `6TPH`, `6TPH0` exist, but the angle `CC321-OC30P-PC` and the torsions `CC321-OC30P-PC-OC2DP`, `CC321-OC30P-PC-OC312`, `HCA2-CC321-OC30P-PC` are commented out in `toppar_all36_carb_imlab.str`, which refers to `stream/na/toppar_all36_na_rna_modified.str` for them (a file for modified RNA that is not read): **refused** | not found | not found |
| Phosphate monoester | O4 on the non-reducing end | patches `4BPH1`, `4BPH`, `4BPH0` exist, but the torsion `CC3163-CC3161-OC30P-PC` is in none of the files read: **refused** | not found | not found |
| Amine (deoxy-amino) | C6 | `6TAM` (neutral, assigned). There is no patch for the protonated form R-NH3(+) | not found | not found |
| Amine (deoxy-amino) | C2, C3 | `2BAM`, `3BAM` (neutral); not assigned: the builder cannot yet put a group in the place of a ring hydroxyl oxygen | not found | not found |
| Amide of the C6 acid | C6 | `6TAN` (−CONH2), `6TNG` (glycine amide, −1); not assigned yet | not found | not found |
| Methyl ester of the C6 acid | C6 | `6COOME`; not assigned yet | not found | not found |
| Alkyl ether (octyl, decyl, dodecyl) | O2, O3, O6 | `3BC8`, `6TC8`, `2BC10`, `3BC10`, `6TC10`, `2BC12`, `3BC12`, `6TC12`; they use lipid atom types (`CTL2`, `HAL2`), so they need `par_all36_lipid.prm`, which is not read; not assigned | not found | not found |
| Carboxyethyl (lactyl ether) | O3 | `3BRLAC`, `3BSLAC` (−1); not assigned yet | not found | not found |
| N-acetyl | C2 | `2BNAC` or `BGLCNA` | `4YB` | not found |
| Deoxy | C2, C3, C6 | `2DEO`, `3DEO`, `6DEO` | check | not found |
| Thiol | C2, C3 | `2BSH`, `3BSH` | not found | not found |
| Carboxymethyl (CMC) | O2, O3, O6 | not found in the carbohydrate files | not found | not found |
| Hydroxyethyl, hydroxypropyl (HEC, HPC) | O2, O3, O6 | not found in the carbohydrate files | not found | not found |
| Quaternary ammonium (cationic CNC) | O6 | not found | not found | not found |
| 2,3-dialdehyde (periodate oxidation) | C2, C3 | not found | not found | not found |
| Polymer graft | any O | not found | not found | not found |
| Reducing-end open-chain aldehyde | C1 | not found as a patch for a linked residue | not found | not found |

Carboxymethyl, hydroxyethyl, and hydroxypropyl fragments appear in the CGenFF
topology file (`top_all36_cgenff.rtf`). CGenFF belongs to the CHARMM family and
is designed to combine with CHARMM36, so using it would not break the
"one family per topology" rule, but the charges at the junction with the sugar
are not provided. That is a parameterization decision, not something the
builder may guess.

## Counterions

| Ion | CHARMM36 | GLYCAM06j-1 / AMBER | GROMOS |
|---|---|---|---|
| Na⁺ | `SOD` in `toppar_water_ions.str` (the file also carries carboxylate–sodium NBFIX terms) | loaded by `leaprc.GLYCAM_06j-1` from `atomic_ions.lib`, which is part of AmberTools and **not in the downloaded bundle** | `ions.itp` in the 53A6-based port |
| K⁺, Ca²⁺, Mg²⁺, Cl⁻ | `POT`, `CAL`, `MG`, `CLA` in `toppar_water_ions.str` | as above | check |

## Findings that affect the design

1. **CHARMM36 is the only family where most target modifications already exist
   as position-specific patches.** It should be the first force field wired to
   the functionalization engine.
2. **CHARMM patches change charges on neighbouring atoms** (for example `14bb`
   carries +0.02, `6TAC` −0.18 before redistribution). Patches must be applied
   from the parsed RTF, never from hard-coded numbers.
3. **GLYCAM derivatives need a per-group charge adjustment** written only as
   comments in the prep file. Each rule must be traced to its source before
   use. Traced in Phase 4: the amounts (+0.031 on the linking oxygen for
   `SO3`, −0.039 on the carbon for `MEX`, +0.008 on the carbon for `ACX`) are
   tabulated on the GLYCAM page "Adding chemical derivatives to GLYCAM
   residues"
   (https://glycam.org/docs/help/2014/04/04/adding-chemical-derivatives-to-glycam-residues/).
4. **The GROMACS `pdb2gmx` route cannot apply CHARMM `PRES` patches** to
   arbitrary sites. The builder has to assemble topologies itself from the
   force-field files.
5. **Industrially important ethers (CMC, HEC, HPC), cationic groups,
   dialdehyde cellulose, and grafts have no ready parameters in any of the
   three families.** These need a decision from you; see
   `docs/ARCHITECTURE.md`.
6. **Redistribution terms are unstated for all three force fields.** The safe
   default is to download and checksum them at install time, as CelluloseForge
   does, and not ship them in the package.
