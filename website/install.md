# Install

## Installers

Each [release](https://github.com/kuroonai/PolySacc-Studio/releases) carries
installers that need nothing else installed, not even Python.

| System | File | Notes |
|---|---|---|
| Windows | `polysacc-studio-<version>-windows-x86_64-setup.exe` | Start-menu entry, optional `polysacc` on the search path, uninstaller. Also a `.zip` of the same directory. |
| Linux | `polysacc-studio-<version>-linux-x86_64.AppImage` | One file; make it executable and run it. `--cli` as first argument gives the command line. Needs glibc 2.38 or newer: Ubuntu 24.04, Debian 13 and Fedora 43 were tried; Ubuntu 22.04 is too old. Also a `.tar.gz`. |
| macOS | `polysacc-studio-<version>-macos-arm64.dmg` | Apple silicon. Not yet tried on a Mac by a person. |

The installers are not code-signed. Windows shows "Windows protected your
PC": choose More info > Run anyway. macOS asks for right click > Open. Each
release has `SHA256SUMS.txt` to check a download against.

## From source

You need Python 3.11 or newer and git.

```bash
git clone https://github.com/kuroonai/PolySacc-Studio.git
cd PolySacc-Studio
python -m venv .venv
```

Activate the environment (`.venv\Scripts\Activate.ps1` in PowerShell,
`source .venv/bin/activate` on macOS and Linux), then:

```bash
python -m pip install --upgrade pip
python -m pip install ".[gui]"      # without [gui]: the command line only
```

The newest features (systems of several components) are in the source before
they are in a release.

## The force-field files

They are not part of the program. Download them once:

- **CHARMM36**: the `toppar` directory from
  <https://mackerell.umaryland.edu/charmm_ff.shtml>.
- **GLYCAM06j-1**: the directory of the release from
  <https://glycam.org/docs/forcefield/all-parameters/>, and for water and
  ions the directory `dat/leap` of AmberTools.

Then say where they are, in the window under Tools > Settings, page "Force
fields", or:

```bash
polysacc config --ff-dir charmm36 /path/to/toppar
polysacc config --ff-dir glycam06 /path/to/leaprc_GLYCAM_06j-1_2014-03-14
polysacc config --water-dir glycam06 /path/to/amber/dat/leap
```

![Settings, page Force fields](img/settings_forcefields.png)

## Simulation programs (optional)

PolySacc Studio writes the files; it does not need GROMACS, LAMMPS, NAMD,
CHARMM or AmberTools. If one is installed, the starter minimization can be
run from the window or with `polysacc minimize`:

```bash
polysacc config --engine gromacs gmx
polysacc config --engine gromacs "wsl gmx"     # Windows, program in WSL
```

The [manual](manual/polysacc_manual.pdf) describes how to install each
program on each system and how to link it.
