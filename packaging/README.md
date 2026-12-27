# Packaging and releases

How the installers of PolySacc Studio are made, and how a release is published.

## What is used

| Step | Tool | Licence | Notes |
|---|---|---|---|
| Collect Python, the packages and the program into one directory | [PyInstaller](https://pyinstaller.org) | GPL with an exception that allows bundling programs of any licence | described by `polysacc.spec` |
| Windows installer (`-setup.exe`) | [Inno Setup](https://jrsoftware.org/isinfo.php), compiler `ISCC.exe` | free, own licence | script `windows/polysacc.iss` |
| macOS disk image (`.dmg`) | `hdiutil`, part of macOS | | |
| Linux AppImage | [appimagetool](https://github.com/AppImage/appimagetool), release 1.9.1, downloaded to `build/` when not installed and checked against a SHA-256 in the script | MIT | one file that runs on most distributions; `--cli` as first argument gives the command line |
| Linux archive (`.tar.gz`) | Python `tarfile` | | |
| Python package (wheel, sdist) | `python -m build` with hatchling | MIT | for `pip install` |

PyInstaller does not cross-compile: each installer is built on its own
operating system. The GitHub workflow does this on three runners.

## Files here

| File | Purpose |
|---|---|
| `build_installer.py` | the one command; runs PyInstaller, then the packer of the system |
| `polysacc.spec` | what goes into the bundle, and which Qt modules are left out |
| `run_cli.py`, `run_studio.py` | entry points of the two programs in the bundle |
| `windows/polysacc.iss` | the Windows installer: Start-menu entry, optional search path, uninstaller |
| `icon.png`, `icon.ico`, `icon_small.bmp`, `make_icon.py` | the application icon, its small picture for the pages of the Windows installer, and the script that draws them (it also writes the copy in `src/polysacc/gui/` for the window) |
| `install_test.sh` | runs the tutorials with an installed copy as a new user would; see "Trying an installer on a clean system" |

## Building on your computer

```
python -m pip install ".[gui,package]"
python packaging/build_installer.py --wheel
```

Output, in `dist/` (ignored by git):

```
dist/polysacc-studio/                                   the bundle; test it here
dist/polysacc-studio-<version>-windows-x86_64.zip
dist/polysacc-studio-<version>-windows-x86_64-setup.exe    (when Inno Setup is installed)
dist/polysacc-studio-<version>-macos-arm64.dmg
dist/polysacc-studio-<version>-linux-x86_64.AppImage
dist/polysacc-studio-<version>-linux-x86_64.tar.gz
dist/polysacc-<version>-py3-none-any.whl, polysacc-<version>.tar.gz
```

Inno Setup on Windows: install it from its page, or `winget install JRSoftware.InnoSetup`.
The script finds `ISCC.exe` on the search path, in `C:\Program Files (x86)\Inno Setup 6`
(or `7`), or in `%LOCALAPPDATA%\Programs\Inno Setup 6` (where winget puts it).

Build the Linux files on the oldest distribution to be supported (the release
workflow uses the GitHub runner): a bundle needs a C library at least as new
as the one it was built with. The build system must have the libraries of Qt
that the workflow installs (step "Libraries of Qt": glib, EGL, GL, xkbcommon,
D-Bus, fontconfig, the `libxcb-*` helpers with `libxcb-cursor0`, Wayland).
PyInstaller collects the display plugins only when Qt loads on the build
system; without glib the bundle is built without an error and has no display
plugin, so the command line works and the window cannot start. Check:
`ls dist/polysacc-studio/_internal/PySide6/Qt/plugins/platforms`.

Test before handing a build on:

```
dist/polysacc-studio/polysacc --version
dist/polysacc-studio/polysacc list
dist/polysacc-studio/polysacc run docs/tutorials/recipes/01_nanocrystal.yaml --dry-run
dist/polysacc-studio/polysacc studio      # the window, with error messages in the terminal
dist/polysacc-studio/polysacc-studio
```

`polysacc-studio` has no terminal, so a failure at start shows only a small
message box; `polysacc studio` runs the same window and prints the reason.

## Trying an installer on a clean system

`install_test.sh` runs every recipe and the command-line steps of every
tutorial with an installed copy, with an empty home directory, a search path
of the system alone and none of the variables of the calling shell, and
starts the window offscreen (`WINDOW=1`). It needs the force-field files,
which a user downloads; without the GLYCAM06 directories tutorials 4 and 8
are left out.

```
bash packaging/install_test.sh <installed polysacc> docs/tutorials <toppar> [<GLYCAM dir> <AmberTools dat/leap>]
```

- **Linux:** in a container of the bare distribution image, which holds no
  Python and no libraries beyond the base system. The bundle built on
  Ubuntu 24.04 needs a C library of version 2.38 or newer.
- **Windows:** install with `/VERYSILENT /CURRENTUSER /DIR=<directory>`, run
  the script from Git Bash, uninstall with `unins000.exe /VERYSILENT`.
- The release workflow runs the same script on fresh runners of the three
  systems for the CHARMM36 tutorials (job "Tutorials with the installed
  program"); it downloads `toppar_c36_feb26.tgz` from the MacKerell page as a
  user would and checks its SHA-1.

Results for 0.1.0 are in `CHANGELOG.md`.

## Where installers go

**Not into the repository.** A bundle is several hundred megabytes; GitHub
blocks files over 100 MiB, and git would keep every version for ever.
Installers are attached to a **GitHub release** as assets. Only the scripts
that make them are committed.

## Publishing a release

1. Set the version in `src/polysacc/__init__.py` (for example `0.1.0`) and in
   `CITATION.cff`; move the "Unreleased" notes in `CHANGELOG.md` under that
   version with the date. Commit on `main`.
2. Tag and push:
   ```
   git tag v0.1.0
   git push origin v0.1.0
   ```
3. The workflow `.github/workflows/release.yml` builds on Windows, macOS and
   Linux and runs the tutorials with each installed copy (job "Tutorials
   with the installed program"). When that has passed on Linux and Windows
   it publishes the release `v0.1.0` as the latest, with the installers,
   `SHA256SUMS.txt` and the section of the changelog as its notes, and
   uploads the Python package to PyPI. Nothing is pressed by hand. The macOS
   disk image is attached when its build and its tutorials have passed too.
   When GitHub has no macOS runner (the job is cancelled with "The job was
   not acquired by Runner of type hosted", as on 2026-12-26), the release is
   published without the image and says so in its notes: start the failed
   jobs again later (Actions > the run > Re-run failed jobs); the release
   job then runs again, attaches the image and takes the note away. PyPI is
   not uploaded twice (`skip-existing`).
4. If the tutorial job fails on Linux or Windows, no release is published: read the job, and
   start the failed jobs again (Actions > the run > Re-run failed jobs) or
   correct the fault in a new version. Up to 0.4.1 the release was a draft
   that a person published.

To try the build without a release, push a branch named `installers`, or
start the workflow by hand (Actions > Release > Run workflow). The files are
then kept as artifacts of the workflow run only (Actions > the run >
Artifacts).

## The Python package on PyPI

Not published yet (2026-12-21: neither `polysacc` nor `polysacc-studio`
exists on pypi.org). The project name in `pyproject.toml` is `polysacc`.

```
python -m pip install build twine
python -m build                      # dist/polysacc-<version>-py3-none-any.whl and .tar.gz
python -m twine check dist/polysacc-<version>*
python -m twine upload --repository testpypi dist/polysacc-<version>-py3-none-any.whl dist/polysacc-<version>.tar.gz
python -m twine upload dist/polysacc-<version>-py3-none-any.whl dist/polysacc-<version>.tar.gz
```

- An account on pypi.org (and on test.pypi.org for the trial) with two-factor
  sign-in, and an API token of it; `twine` asks for it (user `__token__`).
- A version that was uploaded cannot be replaced, only followed by a newer
  one. Try TestPyPI first:
  `pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple polysacc`.
- The source archive holds `src`, `tests`, `tools`, the documents and the
  tutorials (`[tool.hatch.build.targets.sdist]`); not `reference/`, the
  installers or any force-field file. Look before uploading:
  `tar tzf dist/polysacc-<version>.tar.gz`.
- Publishing on PyPI makes the source public, whatever the visibility of the
  GitHub repository.

The release workflow uploads by itself (job "Upload to PyPI") on a tag `v*`,
and when it is started by hand from `main` or a tag `v*` with "pypi" ticked
(from any other branch the job is skipped). It uses PyPI's trusted
publisher, so no token is stored. Set up once:

1. pypi.org > Your account > Publishing > add a (pending) publisher for
   GitHub: project `polysacc`, owner `kuroonai`, repository
   `PolySacc-Studio`, workflow `release.yml`, environment `pypi`.
2. GitHub > the repository > Settings > Environments > New environment
   `pypi`. Add yourself as a required reviewer there to approve every upload
   by hand: a version on PyPI cannot be replaced. Under "Deployment branches
   and tags" of the environment, allow only `main` and tags `v*`.

Until step 1 is done the job fails; the installers and the release do
not depend on it. To upload a version whose tag is pushed already: Actions >
Release > Run workflow, choose the tag under "Use workflow from" if the tag
holds this job, otherwise `main` while it still has that version, and tick
"pypi".

## Licences of what is bundled

The bundle contains Python, NumPy, SciPy, PyYAML, pydantic (BSD/MIT/PSF),
VTK and PyVista (BSD/MIT), and Qt with PySide6 (LGPL v3). For the LGPL the
bundle is a directory, not a single file: the Qt libraries are separate
files under `_internal/PySide6` that a user can replace, and `LICENSE` and
this note go with it. Do not switch to `--onefile`. No force-field file and
no simulation program is bundled. See `docs/LICENSE_REVIEW.md`.

## Signing (not done)

The installers are not code-signed. Windows shows "Windows protected your
PC" (More info > Run anyway) and macOS asks for right click > Open. The
release carries `SHA256SUMS.txt` so that a download can be checked.

What signing needs, when it is wanted:

- **Windows.** An Authenticode certificate in the name of a person or a
  company. Three routes: Azure Trusted Signing (a monthly fee, no hardware
  token, signs from the workflow; check who is eligible), a certificate from
  a certificate authority (the key must be on a hardware token or in a cloud
  key store), or SignPath Foundation (free, for open-source projects with a
  public repository and a public build). Sign `polysacc.exe` and
  `polysacc-studio.exe` in the bundle before Inno Setup packs them, then the
  installer; Inno Setup does the second with a `SignTool` line in
  `windows/polysacc.iss`. The SmartScreen warning fades as a signed
  installer collects downloads.
- **macOS.** Membership of the Apple Developer Program, which gives a
  "Developer ID Application" certificate. Sign the application with
  `codesign --options runtime`, send the disk image to the notary service
  with `xcrun notarytool submit --wait`, and attach the ticket with
  `xcrun stapler staple`. All three run on the macOS runner with the
  certificate and an app-specific password as secrets.
- **Linux.** Nothing is required; the checksums are the usual practice.

## Not done

- The macOS disk image has not been tried on a Mac by a person; the workflow
  runs the tutorials with it on a macOS runner.
- The macOS application is built for the processor of the runner (Apple
  silicon on `macos-latest`); an Intel build needs an Intel runner.
