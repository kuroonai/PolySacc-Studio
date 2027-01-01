# What was taken from the references, and the license review

Written on 2026-12-19 for the project owner, as the Phase 10 license review.
It answers three questions: what PolySacc Studio uses from each code, tool,
force field and paper it was built with; whether any code or distinctive
method was copied; and what has to be done to stay clear of copyright and
license problems. It is a technical review, not legal advice. Where a
decision carries legal weight, that is said, and the safe course is given.

PolySacc Studio itself is under the MIT license (`LICENSE`).

## Summary

- **No code was copied** from any reference code. All of `src/` and `tools/`
  was written for this project. A mechanical comparison (below) finds 23 of
  14,183 lines in common with the reference codes, all of them single lines
  of general use.
- **Methods were reimplemented from publications.** Copyright protects code
  and text, not methods or facts, so this needs citation, which is in place,
  and no permission. Patents were not searched; none is known for these
  methods, which are standard crystallography and geometry.
- **No force-field file, program or paper is distributed** with the package.
  The user downloads the force fields and installs the simulation programs.
- **Four points needed the owner's decision or action,** and all four are
  decided (2026-12-19 and 2026-12-21). They are listed under
  "Open points" at the end: data derived from the CHARMM36 topology file that
  is in the repository; five publisher PDFs in the git history; an
  acknowledgement file; and the terms that apply when installers bundle Qt.

## How the comparison was made

`python tools/check_reference_overlap.py` reads every source and data file
under `reference/code/` (337 files of six projects: Cellulose-Builder,
CelluloseForge, Cellulose Modeler, Nanocraft, functionalizedCellulose and the
LEaP source of AmberTools), and every Python and YAML file under `src/` and
`tools/`. It strips white space and reports each line of ours of 30
characters or more, other than imports, comments and bare `return` or `raise`
lines, that also occurs in a reference file.

Result on 2026-12-30 (version 0.5.1): 14,183 lines of ours were compared;
17 occur in CelluloseForge and 6 in Cellulose Modeler (some in both), none in
the others; they are of the kinds named below. A first run that day also found
two lines of the rotation formula of Rodrigues in `draw/camera.py` that occur
in Nanocraft (MIT); the formula is a textbook one, but the function was
written anew with the rotation of SciPy and gives the same result to
rounding. A second comparison, of runs of three consecutive lines, exact and
with the names of variables replaced, finds none in common with any
reference code.

On 2026-12-31 Nanopolysaccharide Builder (GPL-3.0; commit f17a265, 1,499
files) was added under `reference/code/` for the comparison in the paper, and
both comparisons were repeated: no line of ours occurs in it, the count stays
at 23 of 14,183, and there is still no run of three lines. It was read after
the program was written, and nothing of it was used.

Result on 2026-12-19: 7,892 lines of ours were compared; 14 occur in
CelluloseForge and 5 in Cellulose Modeler (some in both), none in the others.
They are lines such as `directory.mkdir(parents=True, exist_ok=True)`,
`parser = argparse.ArgumentParser(`, `FloatArray = NDArray[np.float64]`,
`text = path.read_text(encoding="utf-8")` and a list of the bonds of the
hydroxymethyl group. None is distinctive. The check finds identical lines; it
cannot find code that was rewritten with other names. For that the evidence
is how the code was made: the reference codes were read once, in Phase 1, to
write `reference/FEATURES.md`, and the builders were then written from the
papers and from this project's own design (`docs/ARCHITECTURE.md`), with a
different data model (data-driven definitions, a bond graph with periodic
images) from every one of them.

## Codes read as references

| Code | License | What was used | Copied? |
| --- | --- | --- | --- |
| Cellulose-Builder (Gomes and Skaf 2012) | GPL-3.0-or-later | The published method: asymmetric unit, symmetry operations, lattice translations, cut to shape; a covalent bond across the box for infinite chains. Taken from the paper (doi:10.1002/jcc.22959). | No code, no coordinate tables, no fragment lists. Our coordinates come from the COD files and the primary papers. |
| CelluloseForge 1.1.0 | GPL-3.0-or-later | Ideas for checking the output: checksums of the force-field files, a charge check per chain, comparison of a topology with a reference one, a test minimization. Slabs named by Miller indices is ordinary crystallography. | No code and none of its JSON data (which is transcribed from Cellulose-Builder). |
| Cellulose Modeler 0.8.0 | MIT | The idea of a seeded, reproducible choice of sites and of a surface model for C6 groups. Its transcriptions of cellulose II and III_I were compared with the papers as a check. | No code. Our II and III_I files are our own transcriptions of the printed tables. |
| Nanocraft 1.0.0 | MIT | The design of placing groups: amounts capped by the sites available, evenly spread choice of sites, a group placed in a local outward frame and turned until it fits, a site skipped when nothing fits. | No code. The design was written anew for a bonded, periodic, residue-based model. |
| functionalizedCellulose | none (all rights reserved) | Read only as a record of a workflow. Nothing taken. | No. |
| Nanopolysaccharide Builder (commit f17a265) | GPL-3.0 | Read on 2026-12-31 for the comparison in the paper, after the program was written. Nothing taken. | No. |
| AmberTools 26, LEaP source | GPL-3.0 | Read to learn two rules that the AMBER file format depends on: which atoms get an improper term, and how a water molecule is written (a third bond, no angle). Both are behaviour that a compatible file must reproduce. | No code. The rules are described in `docs/FORCEFIELDS.md` and `docs/EXPORT.md` with the place they were read. |

GPL code may be read. What the GPL forbids is distributing a work that
contains it, or is derived from it, under other terms. Nothing here is.

## Programs run, not included

These are started as separate programs on files that PolySacc Studio writes.
Running a program through its command line does not make our code a
derivative of it, and none of them is shipped with the package. Their terms
bind the person who installs and uses them.

| Program | Terms | Role here |
| --- | --- | --- |
| GROMACS | LGPL-2.1 | optional: runs the exported files |
| LAMMPS | GPL-2.0 | optional: runs the exported files |
| AmberTools (sander, tleap) | mostly GPL and LGPL; see its LICENSE | optional: runs the exported files |
| Amber (pmemd) | its own license, separate from AmberTools; see ambermd.org | optional: can run the exported files; not used in our checks |
| CHARMM | free for academic, government and non-profit use by registration; commercial use through BIOVIA | optional: runs the exported files |
| NAMD | University of Illinois non-exclusive, non-commercial license; registration | optional: runs the exported files |
| OpenMM | MIT, with LGPL parts | development only: an independent reader for the energy comparison in the tests |
| Packmol | MIT | optional: places the solvent |

The manual must say, and does, that CHARMM and NAMD are not free for
commercial use.

## Libraries the package needs

| Library | License | Note |
| --- | --- | --- |
| NumPy, SciPy | BSD-3-Clause | required |
| PyYAML | MIT | required |
| pydantic | MIT | required |
| PySide6 (Qt for Python) | LGPL-3.0, or GPL, or commercial | optional, for the window |
| VTK | BSD-3-Clause | optional, for the window |
| PyVista, pyvistaqt | MIT | optional, for the window |

All are installed by `pip` from their own distributions and used unchanged.
Nothing of them is in this repository.

## Force fields and parameter files

No parameter file is in the repository or in the package. The user downloads
them and tells the program where they are; the program reads them at run time
and writes the parameters it needs into the exported topology, with the file
names and checksums in the log.

| Files | Terms found | What is in the repository |
| --- | --- | --- |
| CHARMM36 toppar (MacKerell lab) | no license text; freely downloadable; citations asked for | nothing of the files; **but see open point 1** |
| GLYCAM06j-1 (Woods group) | "Copyright CCRC 2011" in the header, no license text; freely downloadable; also in AmberTools | nothing of the files |
| AmberTools `dat/leap` (water, ions, and a copy of GLYCAM06j-1) | public domain, by the AmberTools LICENSE file | nothing of the files |
| GROMOS 56A6_CARBO files | no license; one header says "local usage only" | nothing; the force field is not supported yet |

What the repository does hold from these sources:

- `src/polysacc/data/forcefields/*.yaml`: names of the files to read, their
  checksums, and citations. No parameters.
- `src/polysacc/data/modifications/*.yaml`, `ions/`, `solvents/`: written by
  hand. They name atom types and residue or patch names of the force fields,
  and hold a small number of values, each with its source: the geometry of a
  group (bond lengths and angles taken from a force-field file or paper), and
  the charge corrections that the GLYCAM documentation prescribes for a
  derivative. These are short factual values with citation.
- `src/polysacc/data/residues/*.yaml` and `linkages/l1*.yaml`: see open
  point 1.

An exported topology contains the parameters of the force field. A user who
publishes such files is redistributing those parameters. That is common
practice and what the force fields are for, and the log lists what to cite.

## Structures and papers

| Source | Terms | Use |
| --- | --- | --- |
| COD entries 4114383 (I-alpha), 4114994 (I-beta) | CC0 | in the repository; the source of the crystal definitions |
| Cellulose II (Langan et al. 2001), III_I (Wada et al. 2004) | the papers are under publisher copyright; numbers in a table are facts | our own transcriptions of the coordinate tables, with the citation in each file |
| alpha-chitin (Sikorski et al. 2009), beta-chitin (Nishiyama et al. 2011) | supporting information of the articles, "available free of charge" on the publisher's site; no open license; coordinates and cells are facts | the coordinate lines of `300Kmod.pdb` and the cell, symmetry and atom sites of the beta-chitin CIF, unchanged, with the citation in each file (`reference/structures/chitin/`); downloaded by the owner on 2027-01-01. The other items of the deposited files are not in the repository |
| Kubicki et al. 2018 (18-chain arrangements) | CC BY 4.0 | two phrases of the abstract quoted and cited in `cellulose_Ibeta.yaml`; only the numbers of chains per layer are used |
| The papers themselves (PDF) | publisher copyright | not to be distributed; kept outside git. **See open point 2** |
| Oehme et al. 2015 (crystal faces) | free to read, not an open license | statements about which faces are hydrophilic, paraphrased and cited |
| GLYCAM-Web | a notation for sequences | the condensed notation is read by our own parser; cited in `docs/BUILDER.md` |

Unit-cell parameters and atomic coordinates are facts of nature as measured.
They are not protected by copyright in themselves, and citing the paper is
the obligation that science sets. A collection of data can carry database
rights in some countries; COD avoids that by CC0.

## Methods

Every method in the code has its citation next to it. None is taken from a
reference code's implementation.

| Method | Source |
| --- | --- |
| Crystal from asymmetric unit, symmetry and lattice | standard crystallography; Gomes and Skaf 2012 for cellulose |
| Solvent exposure and accessible area | Shrake and Rupley 1973; Lee and Richards 1971 |
| Solvent-excluded volume for the amount of water | Richards 1977; Connolly 1983 |
| Outer shape | convex hull (Qhull, through SciPy) |
| Minimum-image check | Allen and Tildesley 2017 |
| Site choice, spread evenly | farthest-point sampling, a textbook method; design after Nanocraft |
| Improper terms and water in AMBER files | behaviour of LEaP, AmberTools |
| Packing by Packmol | the program itself, run as installed; Martinez et al. 2009 |

## How to stay clear in future

1. **Do not paste code** from `reference/code/`. For a GPL or unlicensed code
   this applies without exception. For an MIT code it would be allowed with
   its copyright notice, but keep to one rule: write it here.
2. **Read papers, not implementations,** when adding a method, and cite the
   paper next to the code.
3. **Never commit** force-field files, programs, or PDFs of papers. The
   `.gitignore` covers `reference/code/`, `reference/forcefields/`,
   `reference/papers/` and PDFs.
4. **Every number cites its source,** as the project rules already say.
5. **Run `tools/check_reference_overlap.py`** before a release and put the
   result in this file.
6. **Record every new source** in `reference/INVENTORY.md` with its license
   before using it.
7. **Say what the user must cite.** The log of every run does; keep it so.

## Open points

1. **Data derived from the CHARMM36 topology file.** The residue definitions
   other than beta-glucose, and the `l1*` linkages, were generated by
   `tools/make_carbohydrate_data.py` from `top_all36_carb.rtf`: atom names,
   bonds, and Cartesian templates computed from its internal-coordinate
   tables. They are in the repository and in the package. The file has no
   license text. Atom names and connectivity are chemistry; the internal
   coordinates are the authors' model geometries. The risk is low, since the
   lab distributes the files freely and asks only for citation, but it is not
   zero, and it is the only place where something derived from an unlicensed
   file is redistributed. Three ways to close it, in order of effort:
   (a) ask the MacKerell lab for permission to distribute derived residue
   geometries with citation, and record the answer here;
   (b) generate these definitions on the user's computer from the user's own
   copy of the toppar files, at first use, and remove them from the
   repository;
   (c) rebuild the templates from another source with clear terms.
   For cellulose alone the question does not arise: `bDGlcp` and `b14` come
   from the CC0 crystal structures.
   Recommended: (a), and (b) if no answer comes.
   **Decided by the owner on 2026-12-19:** the derived files stay in the
   repository as they are; the owner will add a note and ask the MacKerell
   lab for permission before the program is released for general use. Route
   (b) is ready in the meantime: `python tools/make_carbohydrate_data.py
   --toppar DIR --output DIR` writes the same definitions on any computer
   from the user's own copy of the files (the output for toppar_c36_feb26 is
   identical, byte for byte, to the files in the repository).
   **Decided by the owner on 2026-12-21:** no permission will be asked. The
   lab distributes the files freely and asks for citation only, and the
   owner takes that as enough for definitions derived from them; the
   citation goes with every run (the log) and is in `CITATION.cff`. This
   replaces the condition of 2026-12-19: a release no longer waits for an
   answer from the lab. The file still has no license text, so the point is
   settled by the owner's judgment, not by a grant; route (b) stays
   available if the lab should ever object.
2. **Five publisher PDFs are in the git history.** Commit `0a8cd9a`
   ("Add files via upload", 2026-12-16) added the five cellulose structure
   papers (ACS) to `reference/`. They were moved out of git afterwards, but
   every clone of the repository still contains them. If the repository is or
   becomes public, that is distribution of copyrighted papers. Removing them
   means rewriting the history and force-pushing, which changes every commit
   after that one; it should be done before the repository is made public,
   and only on your instruction.
   **Done on 2026-12-19, on the owner's instruction:** the five files were
   removed from every commit of every branch with `git filter-repo`, and all
   branches were force-pushed. No PDF other than the project's own manual is
   in the history now. Two things the rewrite cannot reach: (i) GitHub keeps
   the old commits reachable through the references of the two merged pull
   requests (`refs/pull/1/head`, `refs/pull/2/head`; the second holds the
   upload); only GitHub Support can remove those and run the clean-up of
   unreachable objects, or the repository can be deleted and created anew
   from the rewritten history. (ii) Any other clone made before this date
   still holds them and must be cloned again, not pulled.
   **Decided by the owner on 2026-12-21:** the old commits that GitHub keeps
   behind the two pull-request references are left as they are; GitHub
   Support will not be asked. The repository is private. Before it is made
   public, this point should be looked at again, because those references
   become readable by everyone then.
3. **Acknowledgements.** MIT asks for its notice only when code is copied,
   and none was. Naming the tools whose published ideas were used is still
   right: `CITATION.cff` and the manual list them.
4. **Installers that bundle Qt.** A `pip` install leaves PySide6 as a
   separate package, which meets the LGPL. A one-file installer that contains
   Qt must ship the LGPL text, say that Qt is used, and leave the user able
   to replace the Qt libraries. Decided on 2026-12-19: the installers are
   built as a directory (PyInstaller one-directory mode,
   `packaging/polysacc.spec`), so the Qt libraries stay separate, replaceable
   files; `packaging/README.md` records this and forbids the one-file mode.
   The bundle carries `THIRD_PARTY_NOTICES.md` (Qt and PySide6 are used
   under the LGPL v3, where their source is, how to replace them), the texts
   of the LGPL v3 and the GPL v3 in `licenses/`, and the licence files of the
   bundled Python packages. The Windows installer links the notice in the
   Start menu.
5. **GROMOS 56A6_CARBO** is listed as a target force field. Its files say
   "local usage only". Ask the authors before supporting it.
