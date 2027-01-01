# Reference inventory

Collected 2026-12-16. Paths are relative to `reference/`. Everything under
`code/`, `forcefields/`, and `papers/` is git-ignored; this file is the record.
SHA-1 is of the downloaded archive or file.

License flags: **GPL** = copyleft, reimplement the method only, do not copy code
or transcribed data. **NONE** = no license granted, ideas only.

## Codes

| Project | Type | URL | Version / commit | License | Local path | Status |
|---|---|---|---|---|---|---|
| Cellulose-Builder | code (Bash, Octave, psfgen) | https://code.google.com/archive/p/cellulose-builder/ | July 2013 release, SHA-1 `92d8d86ea0c74992aaaae2783a53a77f435f8365` (matches the archive's published checksum) | **GPL-3.0-or-later** | `code/cellulose-builder/cellulose-builder_July_2013/` | downloaded |
| Cellulose-Builder wiki | docs | same (source-archive.zip; contains only wiki pages, no trunk code) | SHA-1 `5d9661646132aa91081d30cd782d4f10ef45e783` | **GPL-3.0** | `code/cellulose-builder/cellulose-builder/wiki/` | downloaded |
| CelluloseForge | code (Python) | https://github.com/askforarun/cellulose-forge | v1.1.0 source zip, tag commit `1bb82d8`; SHA-1 `8920643d85bfac527468074090733f4dfb1db987` | **GPL-3.0-or-later** | `code/cellulose-forge/cellulose-forge-1.1.0/` | already present (extracted in place) |
| Cellulose Modeler | code (Python) | https://github.com/andre-aracaetano/cellulose-modeler | v0.8.0, commit `f9a15997b95e13e0b4073bb9d5a4b79927621a18` (2026-10-19) | MIT | `code/cellulose-modeler/` | downloaded (git clone) |
| Nanocraft | code (Python, Jupyter) | https://github.com/jgrll/Nanocraft/ | v1.0.0, commit `84e57715692c27c93cb1026f8e8245739bb35717` (2026-12-15) | MIT | `code/Nanocraft/` | downloaded (git clone) |
| Nanopolysaccharide Builder (NPB) | code (Python, GUI; needs VMD-Python, psfgen, AmberTools) | https://github.com/Hugo-Wan/Nanopolysaccharide-Builder | `main`, commit `f17a2653b37f087d2ecc486d33f5ee8ac68e01b6` (2025-09-22); tags up to v1.1.7 | **GPL-3.0** | `code/nanopolysaccharide-builder/` | downloaded (git clone, 2026-12-31) |
| functionalizedCellulose | code (Python 2 scripts) | https://github.com/jordancaraballo/functionalizedCellulose | commit `1bbd48be275706b8030f8f92e93dcdf20f080d22` (2019-09-04) | **NONE** (no license file or statement anywhere in the tree) | `code/functionalizedCellulose/` | downloaded (git clone) |
| Packmol | program (optional packer for the solvent; run as installed, no code of it is used or included) | https://m3g.github.io/packmol/ ; https://github.com/m3g/packmol ; paper https://doi.org/10.1002/jcc.21224 | checked with 100.4.0 (conda-forge), 2026-12-19 | MIT | none (installed by the user; in WSL here: conda environment `packmol`) | not collected: external program only |

Notes

- CelluloseForge upstream is now at v1.2.0 (tags v1.1.1, v1.1.2, v1.2.0 exist).
  The local copy is v1.1.0 as supplied; it was not re-downloaded. Fetch v1.2.0
  if the newer features matter for the comparison.
- CelluloseForge's crystallographic JSON files are transcribed from
  Cellulose-Builder, so they inherit the GPL question. Use the COD CIFs and the
  primary papers instead (see Structures).
- Nanopolysaccharide Builder was added on 2026-12-31, after the program was
  written, for the comparison in the paper; nothing of it was used. Its
  `topology/charmm36/top_all36_carb.rtf` is a changed copy of the CHARMM file
  (added residues such as BGLS, BGLA, BGLD); do not take it for the original.
- functionalizedCellulose depends on Wolffia classes that are not in its repo.
- The Cellulose-Builder archive bundles `top_all36_carb.rtf` (CHARMM, v1.98,
  2011-07-20). It is superseded by the Feb 2026 toppar below.

## Papers

| Project | Type | URL / DOI | License | Local path | Status |
|---|---|---|---|---|---|
| Cellulose-Builder (Gomes & Skaf, J. Comput. Chem. 2012, 33, 1338) | paper | https://doi.org/10.1002/jcc.22959 | publisher copyright | `papers/cellulose-builder/J Comput Chem - 2012 - Gomes - Cellulose‐Builder  A toolkit for building crystalline structures of cellulose.pdf` | already present |
| Nanocraft (Grill et al., ChemRxiv 2026) | preprint | https://doi.org/10.26434/chemrxiv.15009532/v1 | see ChemRxiv page | `papers/nanocraft/chemrxiv.15009532_v1.pdf` | already present |
| CelluloseForge (Sridhar & Bajada, ChemRxiv 2026, posted 2026-11-09) | preprint | https://doi.org/10.26434/chemrxiv.15011884/v1 | CC-BY 4.0 | none in the repository (supplied by the owner on 2026-12-31; kept with the paper) | read |
| Nanopolysaccharide Builder manual | docs | in repo | GPL-3.0 | `code/nanopolysaccharide-builder/manual.pdf` | downloaded (with clone) |
| Nanocraft user guide | docs | in repo | MIT | `code/Nanocraft/docs/Nanocraft_User_Guide_release.pdf` | downloaded (with clone) |
| Cellulose Modeler citation file | citation | https://github.com/andre-aracaetano/cellulose-modeler/blob/main/CITATION.cff | MIT | `code/cellulose-modeler/CITATION.cff` | downloaded (with clone) |
| Cellulose Iβ structure (Nishiyama, Langan, Chanzy, J. Am. Chem. Soc. 2002, 124, 9074) | paper | https://doi.org/10.1021/ja0257319 | publisher copyright (ACS) | `papers/cellulose-structures/ja0257319.pdf`, SHA-1 `4590674984b10a90ca7a5387d63d15734c7e0359` | already present (supplied by the project owner, 2026-12-16) |
| Cellulose Iα structure (Nishiyama, Sugiyama, Chanzy, Langan, J. Am. Chem. Soc. 2003, 125, 14300) | paper | https://doi.org/10.1021/ja037055w | publisher copyright (ACS) | `papers/cellulose-structures/ja037055w.pdf`, SHA-1 `ee0517233f3c31a410fa3f61b3f5d78146dad198` | already present (supplied by the project owner, 2026-12-16) |
| Cellulose II, X-ray (Langan, Nishiyama, Chanzy, Biomacromolecules 2001, 2, 410) | paper | https://doi.org/10.1021/bm005612q | publisher copyright (ACS) | `papers/cellulose-structures/bm005612q.pdf`, SHA-1 `81a1d4741fc62724dd66d49f4cab98ad32ec159b` | already present (supplied by the project owner, 2026-12-16) |
| Cellulose II, neutron (Langan, Nishiyama, Chanzy, J. Am. Chem. Soc. 1999, 121, 9940) | paper | https://doi.org/10.1021/ja9916254 | publisher copyright (ACS) | `papers/cellulose-structures/ja9916254.pdf`, SHA-1 `db78d38f0a3302ee3011d0456f2a5d3291a0491e` | already present (supplied by the project owner, 2026-12-16) |
| Cellulose III_I structure (Wada, Chanzy, Nishiyama, Langan, Macromolecules 2004, 37, 8548) | paper | https://doi.org/10.1021/ma0485585 | publisher copyright (ACS) | `papers/cellulose-structures/ma0485585.pdf`, SHA-1 `40bca9a4a8f224b23334415f4989e3c02667279e` | already present (supplied by the project owner, 2026-12-16) |

## Force fields

| Project | Type | URL | Version | License | Local path | Status |
|---|---|---|---|---|---|---|
| CHARMM36 toppar (CHARMM format) | force field | https://mackerell.umaryland.edu/charmm_ff.shtml (`toppar_c36_feb26.tgz`) | Feb 2026; SHA-1 `b344e0e1b9756713f35b7ce217ef5f296483ed1d` | No explicit license; freely distributed by the MacKerell lab, citation required. **Confirm redistribution terms before bundling.** | `forcefields/charmm36/toppar/` | downloaded |
| Residue and linkage data derived from CHARMM36 toppar | derived data | generated by `tools/make_carbohydrate_data.py` from `top_all36_carb.rtf` | Feb 2026 | **Flag**: the definition files under `src/polysacc/data/residues/` (all but `bDGlcp`) and `src/polysacc/data/linkages/l1*` hold atom lists, bonds, Cartesian templates and torsions computed from the internal-coordinate tables of this file, and are in the repository. The file itself has no explicit license (see the row above). To be settled in the Phase 10 license review. | `src/polysacc/data/` | generated |
| CHARMM36 GROMACS port | force field | same page (`charmm36-feb2026_cgenff-5.0.ff.tgz`) | Feb 2026 + CGenFF 5.0, charmm2gmx 1.0.4.dev2; SHA-1 `2af52602f293394d3481cf193e9d2049dd39f4db` | as above | `forcefields/charmm36/charmm36-feb2026_cgenff-5.0.ff/` | downloaded |
| GLYCAM06j-1 | force field | https://glycam.org/docs/forcefield/all-parameters/ (`leaprc_GLYCAM_06j-1_2014-03-14.zip`) | 06j-1 (2014-03-14); SHA-1 `70fe87100800c09dcc43bab7e08f32008a6bc60e` | "Copyright CCRC 2011" header, no license text; freely downloadable, also shipped in AmberTools. **Confirm redistribution terms before bundling.** | `forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14/` | downloaded |
| GLYCAM06 update notes | docs | same site | `06_updates-1.txt`, `06j-1_docs.txt` | as above | `forcefields/glycam06/` | downloaded |
| AmberTools 26: water and ion parameter files | force field | https://ambermd.org/GetAmber.php (`ambertools26.tar.bz2`, download form; supplied by the user 2026-12-17) | AmberTools 26; MD5 `370620f5ddb646e552a182ce8625b78e` (as stated on the page). Extracted from `dat/leap`: `lib/solvents.lib`, `lib/atomic_ions.lib`, `parm/frcmod.tip*`, `frcmod.spc*`, `frcmod.opc*`, `frcmod.ions*`, `cmd/leaprc.water.*`, and the GLYCAM_06j-1 files (prep and leaprc identical to the GLYCAM release; `GLYCAM_06j.dat` differs in white space only) | Public domain: `AmberTools/LICENSE` says "The force field parameter files in the ../dat/leap subdirectory have been placed in the public domain by their authors." | `forcefields/ambertools26/ambertools26_src/dat/leap/` | extracted from the user's download |
| AmberTools 26: LEaP source | code | same archive | AmberTools 26; `AmberTools/src/leap/src/leap/*.c, *.h` and `AmberTools/LICENSE` | **GPL** v3 (`AmberTools/LICENSE`). Read only to learn LEaP's rule for water angles (`unit.c`, `zbUnitIgnoreAngle`); no code copied. | `code/ambertools26/` | extracted from the user's download |
| CHARMM c51b1 (program) | code | https://academiccharmm.org/program (`c51b1.tar.gz`, registration; supplied by the user 2026-12-17) | c51b1 (git 283fed8b0); MD5 `034c42b2d646932ea498ec61769f5ba2` | **Non-commercial**: free to academic and non-profit users by registration, commercial use is licensed through BIOVIA; the archive holds no license file. Used only as a program, to run the exported CHARMM files; no code read or copied. | not in the repository (built in WSL, `~/charmm_install`) | supplied by the user |
| NAMD 3.0.3 (program) | code | https://www.ks.uiuc.edu/Development/Download/download.cgi?PackageName=NAMD (`NAMD_3.0.3_Linux-x86_64-multicore-CUDA.tar.gz`, registration; supplied by the user 2026-12-17) | 3.0.3; MD5 `478f2d1dbfab54b16c1f4a2be235b76f` | **Non-commercial**: University of Illinois Non-Exclusive, Non-Commercial Use License (`license.txt` in the archive). Used only as a program, to run the exported NAMD files; no code read or copied. | not in the repository (unpacked in WSL, `~/namd`) | supplied by the user |
| PySide6 (Qt for Python) | code (optional dependency of the GUI) | https://pypi.org/project/PySide6/ | 6.12.1 (pip) | **LGPL-3.0** (also GPL and commercial). Used as an unmodified library, installed separately by the user (`polysacc[gui]`); not bundled. To review for the installers in Phase 10 | not stored (pip) | installed in `.venv` |
| VTK | code (optional dependency of the GUI) | https://pypi.org/project/vtk/ | 9.7.2 (pip) | BSD-3-Clause | not stored (pip) | installed in `.venv` |
| PyVista, pyvistaqt | code (optional dependency of the GUI) | https://pypi.org/project/pyvista/ , https://pypi.org/project/pyvistaqt/ | 0.49.3, 0.14.2 (pip; pyvistaqt brings QtPy 2.4.3, MIT) | MIT | not stored (pip) | installed in `.venv` |
| GROMOS 56A6@CARBO (GROMOS11 format) | force field | https://atb.uq.edu.au/forcefield_files/ (`ifp/56a6@CARBO.ifp`, `mtb/56a6@CARBO.mtb`, `mtb/56a6@CARBO_carbo.mtb`) | files dated Jul–Aug 2012 | No license text. File header says "local usage only (no web distribution yet)". **Confirm with the authors before bundling.** | `forcefields/gromos56a6carbo/` | downloaded |
| GROMOS 56A_CARBO GROMACS port (Plazinski & Drach) | force field | https://www.gromacs.org/user_contributions.html (`56a_CARBO4GROMACS.rar`) | based on gromos53a6.ff from GROMACS 4.5.3; SHA-1 `eafa88e003ced96bae966603cb6fa981f3a0358e` | none stated; "not verified or tested by the GROMACS developers" | `forcefields/gromos56a6carbo/56a_CARBO4GROMACS/` | downloaded |
| GROMOS 56A6_CARBO_R GROMACS files | force field | same page (`GROMOS_56a6_CARBO_R.zip`) | Jan 2016; SHA-1 `5c0ebf66721d72717ae25d84801f5939d4927664` | none stated | `forcefields/gromos56a6carbo/GROMOS_56a6_CARBO_R/` | downloaded |

`GLYCAM_06j.html` and `sulfate.html` in `forcefields/glycam06/` are raw text
copies of the parameter file and the SO3 prep entry served with an `.html`
name by the glycam.org mirror; the zip is the authoritative copy.

## Structures

| Project | Type | URL | License | Local path | Status |
|---|---|---|---|---|---|
| Cellulose Iα (Nishiyama et al., JACS 2003, 125, 14300; doi 10.1021/ja037055w) | CIF, COD 4114383 | https://www.crystallography.net/cod/4114383.cif | CC0 (COD) | `structures/cellulose/COD_4114383.cif` | downloaded |
| Cellulose Iβ (Nishiyama et al., JACS 2002, 124, 9074; doi 10.1021/ja0257319) | CIF, COD 4114994 | https://www.crystallography.net/cod/4114994.cif | CC0 (COD) | `structures/cellulose/COD_4114994.cif` | downloaded |
| Cellulose II (Langan et al., Biomacromolecules 2001, 2, 410) | CIF transcribed by Cellulose Modeler | in clone | MIT repo; no separate data license | `code/cellulose-modeler/cellulose_modeler/data/cellulose_II_Langan2001.cif` | downloaded (with clone) |
| Cellulose III_I (Wada et al., Macromolecules 2004, 37, 8548) | CIF transcribed by Cellulose Modeler | in clone | MIT repo; no separate data license | `code/cellulose-modeler/cellulose_modeler/data/cellulose_IIII_Wada2004.cif` | downloaded (with clone) |

Checked on 2026-12-16 against the primary papers (text extracted from the PDFs
in `papers/cellulose-structures/`): the Cellulose Modeler transcription of
cellulose II agrees with Table 2 of doi:10.1021/bm005612q for all 36 atoms,
and that of cellulose III_I agrees with Table 2 of doi:10.1021/ma0485585 for
its 18 atoms, to every printed digit. The III_I table also lists three hydroxyl
deuterium positions (oH2, oH3, oH6) that the Cellulose Modeler file leaves
out. The Iα and Iβ papers print no coordinate table (the coordinates are in
their supporting information, which is what COD holds); their cell parameters
agree with the COD files, except that the Iβ paper prints γ = 96.5° and COD
96.55°.

The files PolySacc uses for these two allomorphs are its own transcriptions
of the printed tables, not copies of the Cellulose Modeler files:

| Project | Type | URL | License | Local path | Status |
|---|---|---|---|---|---|
| Cellulose II (Langan, Nishiyama, Chanzy, Biomacromolecules 2001, 2, 410) | CIF transcribed from Table 2 and Table 1 of the paper | https://doi.org/10.1021/bm005612q | numerical data from the paper; cite the paper | `structures/cellulose/Langan2001_cellulose_II.cif` | transcribed 2026-12-16, in the repository |
| Cellulose III_I (Wada, Chanzy, Nishiyama, Langan, Macromolecules 2004, 37, 8548) | CIF transcribed from Table 2 and Table 1 of the paper | https://doi.org/10.1021/ma0485585 | numerical data from the paper; cite the paper | `structures/cellulose/Wada2004_cellulose_IIII.cif` | transcribed 2026-12-16, in the repository |

## Needs manual download

The five primary cellulose structure papers that were listed here were
supplied on 2026-12-16 and are now rows in the Papers table. They were
uploaded to the repository root of `reference/` on the `main` branch; the
working copies were moved to `papers/cellulose-structures/`, which is
git-ignored. The copies committed to `main` are still in the git history.

Not attempted or not obtainable automatically. Nothing was worked around.

Tools:

- Nanopolysaccharide Builder: Wan et al., J. Chem. Inf. Model. 2025, 65, 11915,
  https://doi.org/10.1021/acs.jcim.5c01204: not open access; the abstract was
  read on 2026-12-31 and the article on 2027-01-01 from a copy the user
  provided (kept with the paper, not in the repository). The article gives the
  ratio of charged to protonated carboxyl groups from the pH and a pKa of 3.25
  and does not say how the protonated group is represented; that is known from
  the repository (residue BGLD, see `FEATURES.md`).

Force-field papers:

- GROMOS 56A6_CARBO: Hansen & Hünenberger, https://doi.org/10.1002/jcc.21675
- GROMOS 56A6_CARBO_R: Plazinski, Lonardi & Hünenberger, J. Comput. Chem. 2016, 37, 354 (DOI to be confirmed)
- GLYCAM06: Kirschner et al., https://doi.org/10.1002/jcc.20820
- CHARMM36 carbohydrates: Guvench et al. 2008 (PMID 18470966), https://doi.org/10.1021/ct900242e, https://doi.org/10.1021/ct9000608; later papers are cited in the header of `top_all36_carb.rtf`

Crystal faces (surfaces of crystal models):

- Oehme et al., Plant Physiol. 2015, 168, 3-17, https://doi.org/10.1104/pp.114.254664:
  read online on 2026-12-17 at https://pmc.ncbi.nlm.nih.gov/articles/PMC4424011
  (free to read, copyright American Society of Plant Biologists, not an open
  licence); not stored. Source of the hydrophilic (110)/(1-10) and hydrophobic
  (100)/(200) statements for cellulose I-beta in `cellulose_Ibeta.yaml`.
- Ding & Himmel, J. Agric. Food Chem. 2006, 54, 597, https://doi.org/10.1021/jf051851z
  (the hexagonal 36-chain model): not obtained.
- Matthews et al., Carbohydr. Res. 2006, 341, 138-152 (PMID 16297893; DOI to be
  confirmed; the diamond-shaped 36-chain model): not obtained.
- Kubicki, Yang, Sawada, O'Neill, Oehme & Cosgrove, Sci. Rep. 2018, 8, 13983,
  https://doi.org/10.1038/s41598-018-32211-w (CC BY 4.0): the abstract was
  read on 2027-01-01 through the Crossref record of the DOI (the journal's
  site refuses automated reading); not stored. Source of the numbers of
  chains per layer of the two ready-made 18-chain cross-sections
  (`fibril_18_hexagonal`: "234432"; `fibril_18_34443`: "34443", which the
  abstract calls the most probable). The full text and its figures were not
  read: that the layers are the sheets parallel to (1 0 0) and where each
  sheet lies is this program's reading, and the definitions say so.
- `fibril_24_hexagonal` (3, 4, 5, 5, 4, 3) was laid out in this project at the
  user's instruction of 2027-01-01 and says so. No cross-section is taken
  from Nanopolysaccharide Builder or any other program (the user's wish of
  2027-01-01; an earlier definition that cited that program's rows was
  replaced the same day, before any release).
- No statement about the surfaces of cellulose II or III_I was found in the
  collected papers; these crystals have no described faces.

Chitin crystals (chosen by the user on 2026-12-31; built on 2027-01-01 from
the supporting information, which the user downloaded that day after the
publisher's site had refused an automated download, HTTP 403, not worked
around). The articles are kept with the paper, not in the repository.

| Project | Type | URL | License | Local path | Status |
| --- | --- | --- | --- | --- | --- |
| alpha-chitin, Sikorski, Hori & Wada, Biomacromolecules 2009, 10, 1100-1105 | structure (supporting information: `300Kmod.pdb`, `300K.cif`) | https://doi.org/10.1021/bm801251e | supporting information, free of charge, no open license; coordinates are facts | `reference/structures/chitin/Sikorski2009_alpha_chitin_300K.pdb` (the coordinate lines of `300Kmod.pdb`, unchanged, under a header with the source; cell and symmetry of `300K.cif`) | downloaded (by the user) |
| beta-chitin, anhydrous, Nishiyama, Noishiki & Wada, Macromolecules 2011, 44, 950-957 | structure (supporting information: CIF) | https://doi.org/10.1021/ma102240r | as above | `reference/structures/chitin/Nishiyama2011_beta_chitin.cif` (cell, symmetry and atom sites of the deposited file, unchanged) | downloaded (by the user) |

- alpha-chitin: orthorhombic, P2(1)2(1)2(1), two antiparallel chains. The
  deposited cell at 300 K is a = 4.750, b = 18.890, c = 10.333 A (the article
  prints 4.749, 18.89, 10.33). O6 is in two positions (0.61 and 0.39);
  `chitin_alpha` has the more populated one, `chitin_alpha_O6B` the other, in
  the position the authors modified. `100K.cif`, `100Kmod.pdb` and the tables
  of reflections were not used.
- beta-chitin: monoclinic, P2(1), one chain. The deposited cell is a = 4.819,
  b = 9.239, c = 10.384 A, gamma = 97.16 degrees, volume 458.72 A^3; the text
  of the article gives 4.820, 9.247, 10.390 A and 97.21 degrees. The deposited
  one is used, because the coordinates belong to it.
- Generated by `tools/make_chitin_data.py`; the built crystals reproduce the
  densities of the deposited files (1.456 and 1.471 g/cm3;
  `tests/test_chitin.py`) and were minimized in GROMACS (CHARMM36) and sander
  (GLYCAM06j-1) on 2027-01-01.
- beta-chitin dihydrate: Sawada et al., PLoS ONE 2012, 7, e39376,
  https://doi.org/10.1371/journal.pone.0039376: open access; not yet fetched
  (only wanted if the hydrate is to be built).

The coordinate files of chitin in `code/nanopolysaccharide-builder/` are under
GPL-3 and are not used.

Functionalization models:

- TEMPO-oxidized surface model: Paajanen et al., https://doi.org/10.1007/s10570-016-1076-x

Not yet collected (Phase 6 targets, no source chosen yet): crystal structures
for α/β-chitin, chitosan, xylan, mannan, amylose (A/B/V), alginate, pectin,
hyaluronan. A COD text search for chitin returned no usable result; these need
a deliberate literature pass.

Not in `sources.txt` but relevant, not downloaded: CHARMM-GUI Glycan
Modeler / Polymer Builder, doGlycans, GLYCAM-Web carbohydrate builder, PolyGraft.
Add them to `sources.txt` if they should be part of the comparison.
