# Third-party software in this bundle

PolySacc Studio itself is released under the MIT licence (file `LICENSE`).
The installers and bundles also contain the software below, each under its
own licence. No force-field file and no simulation program is included.

## Qt and PySide6 (LGPL v3)

The window of PolySacc Studio uses **Qt 6** through **PySide6** (Qt for
Python), copyright The Qt Company Ltd. and other contributors. They are used
here under the **GNU Lesser General Public License, version 3**. The text of
that licence is in `licenses/LGPL-3.0.txt`, and that of the GNU General
Public License version 3, which it refers to, in `licenses/GPL-3.0.txt`.

- Qt and PySide6 are included unmodified, as the files published on the
  Python Package Index (`PySide6`, `PySide6_Essentials`, `PySide6_Addons`,
  `shiboken6`).
- Their source code is available from <https://download.qt.io/> and
  <https://code.qt.io/cgit/pyside/pyside-setup.git/>.
- You may replace them. The libraries are separate files in the directory
  `_internal/PySide6` (and `_internal/shiboken6`) of the bundle; put another
  build of the same version series in their place and PolySacc Studio uses
  it. Installing from source (`pip install ".[gui]"`) uses whatever PySide6
  you install.

## Other packages

| Package | Licence |
|---|---|
| Python | Python Software Foundation License |
| NumPy, SciPy | BSD 3-Clause |
| pydantic, PyYAML | MIT |
| VTK | BSD 3-Clause |
| PyVista, pyvistaqt | MIT |
| Matplotlib (needed by PyVista) | Matplotlib License (PSF-based) |
| Pillow (needed by Matplotlib) | MIT-CMU (HPND) |

The licence file of each Python package is in its `*.dist-info` directory
under `_internal`.

The bundle was made with PyInstaller, whose bootloader is included under the
GPL with an exception that allows it to be distributed with programs of any
licence.
