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
| `icon.png`, `icon.ico`, `make_icon.py` | the application icon and the script that draws it |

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
as the one it was built with.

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
   Linux, tests each bundle, and attaches the files to the release `v0.1.0`
   as a draft.
4. Open the draft on GitHub, paste the changelog section, download and try
   one installer, then publish.

To try the build without a release, push a branch named `installers`, or
start the workflow by hand (Actions > Release > Run workflow). The files are
then kept as artifacts of the workflow run only (Actions > the run >
Artifacts).

## Licences of what is bundled

The bundle contains Python, NumPy, SciPy, PyYAML, pydantic (BSD/MIT/PSF),
VTK and PyVista (BSD/MIT), and Qt with PySide6 (LGPL v3). For the LGPL the
bundle is a directory, not a single file: the Qt libraries are separate
files under `_internal/PySide6` that a user can replace, and `LICENSE` and
this note go with it. Do not switch to `--onefile`. No force-field file and
no simulation program is bundled. See `docs/LICENSE_REVIEW.md`.

## Not done

- The installers are not code-signed. Windows shows "Windows protected your
  PC" (More info > Run anyway) and macOS asks for right click > Open. Signing
  needs a certificate (Windows) and an Apple Developer ID with notarization
  (macOS).
- The macOS application is built for the processor of the runner (Apple
  silicon on `macos-latest`); an Intel build needs an Intel runner.
