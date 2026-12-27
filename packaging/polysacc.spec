# PyInstaller description of the bundle. Run from the repository root:
#
#     pyinstaller --noconfirm packaging/polysacc.spec
#
# or, better, 'python packaging/build_installer.py', which also makes the
# installer of the operating system. The result is the directory
# dist/polysacc-studio with two programs that share one set of libraries:
# 'polysacc' (the command line) and 'polysacc-studio' (the window).
#
# A one-directory bundle is used on purpose: Qt (LGPL) stays in separate
# library files that a user can replace, see docs/LICENSE_REVIEW.md.
import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, copy_metadata

ROOT = Path(SPECPATH).parent
sys.path.insert(0, str(ROOT / "src"))
from polysacc import __version__  # noqa: E402

datas = collect_data_files("polysacc") + copy_metadata("polysacc")
datas += [(str(ROOT / "LICENSE"), "."), (str(ROOT / "CITATION.cff"), ".")]
# what the LGPL asks for: the notice that Qt is used, and the licence texts
datas += [(str(ROOT / "packaging" / "THIRD_PARTY_NOTICES.md"), ".")]
datas += [(str(path), "licenses") for path in sorted((ROOT / "packaging" / "licenses").glob("*.txt"))]
# the licence files of the bundled packages (their dist-info directories)
for package in ("PySide6", "PySide6_Essentials", "PySide6_Addons", "shiboken6", "numpy", "scipy",
                "pydantic", "PyYAML", "vtk", "pyvista", "pyvistaqt", "matplotlib", "pillow"):  # fmt: skip
    try:
        datas += copy_metadata(package)
    except Exception:  # a package without metadata on this system: nothing to copy
        pass
manual = ROOT / "docs" / "manual" / "polysacc_manual.pdf"
if manual.exists():
    datas.append((str(manual), "."))

# Qt modules that the window does not use; leaving them out roughly halves the bundle.
# matplotlib must stay: pyvista imports it for its colours.
excludes = [
    "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.QtWebEngineQuick",
    "PySide6.QtQml", "PySide6.QtQuick", "PySide6.QtQuick3D", "PySide6.QtPdf",
    "PySide6.QtMultimedia", "PySide6.Qt3DCore", "PySide6.QtCharts", "PySide6.QtDataVisualization",
    "PySide6.QtDesigner", "PySide6.QtBluetooth", "PySide6.QtSql", "PySide6.QtTest",
    "tkinter", "IPython", "pytest", "hypothesis", "openmm",
    # development tools. PyVista loads its mypy plug-in whenever mypy is found,
    # and a bundle built where mypy is installed would hold half of it and fail.
    "mypy", "mypyc", "ruff",
]  # fmt: skip
hidden = ["vtkmodules.all", "pyvistaqt"]


def analysis(script):
    return Analysis(
        [str(ROOT / "packaging" / script)],
        pathex=[str(ROOT / "src")],
        datas=datas,
        hiddenimports=hidden,
        excludes=excludes,
        noarchive=False,
    )


# the icon: .ico on Windows; on macOS PyInstaller converts the .png (needs Pillow)
icon = str(ROOT / "packaging" / ("icon.ico" if sys.platform == "win32" else "icon.png"))
if sys.platform.startswith("linux"):
    icon = None

cli = analysis("run_cli.py")
studio = analysis("run_studio.py")
cli_exe = EXE(
    PYZ(cli.pure), cli.scripts, [], exclude_binaries=True, name="polysacc", console=True,
    icon=icon,
)  # fmt: skip
studio_exe = EXE(
    PYZ(studio.pure), studio.scripts, [], exclude_binaries=True, name="polysacc-studio",
    console=False, icon=icon,
)  # fmt: skip
bundle = COLLECT(
    cli_exe, cli.binaries, cli.datas, studio_exe, studio.binaries, studio.datas,
    name="polysacc-studio",
)  # fmt: skip
if sys.platform == "darwin":
    app = BUNDLE(
        bundle,
        name="PolySacc Studio.app",
        icon=icon,
        bundle_identifier="org.polysacc.studio",
        version=__version__.split(".dev")[0],
    )
