"""Build the installer of PolySacc Studio for the operating system this runs on.

    python packaging/build_installer.py            bundle and installer
    python packaging/build_installer.py --wheel    also the wheel and source archive

PyInstaller collects Python, the packages and the program into the directory
``dist/polysacc-studio``; it does not cross-compile, so each installer is
built on its own operating system. The directory is then packed:

    Windows   an installer (.exe) with Inno Setup when its compiler ISCC is
              found, and always a .zip of the directory
    macOS     a disk image (.dmg) with the application, made with hdiutil
    Linux     a .tar.gz of the directory

Everything is written to ``dist/``, which is not committed: installers are
attached to a release (see packaging/README.md).
"""

from __future__ import annotations

import argparse
import platform
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "dist"
NAME = "polysacc-studio"


def version() -> str:
    scope: dict[str, str] = {}
    for line in (ROOT / "src" / "polysacc" / "__init__.py").read_text("utf-8").splitlines():
        if line.startswith("__version__"):
            exec(line, scope)
    return scope["__version__"]


def run(*command: str) -> None:
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def machine() -> str:
    return {"AMD64": "x86_64", "aarch64": "arm64"}.get(platform.machine(), platform.machine())


def find_iscc() -> str | None:
    found = shutil.which("ISCC") or shutil.which("iscc")
    if found:
        return found
    for base in (r"C:\Program Files (x86)", r"C:\Program Files"):
        for folder in ("Inno Setup 7", "Inno Setup 6"):
            candidate = Path(base) / folder / "ISCC.exe"
            if candidate.exists():
                return str(candidate)
    return None


def pack_windows(stem: str, number: str) -> list[Path]:
    made = [Path(shutil.make_archive(str(DIST / stem), "zip", DIST, NAME))]
    iscc = find_iscc()
    if iscc is None:
        print("Inno Setup (ISCC.exe) was not found: only the .zip was made.")
        return made
    run(iscc, f"/DAppVersion={number}", str(ROOT / "packaging" / "windows" / "polysacc.iss"))
    return [*made, DIST / f"{NAME}-{number}-windows-x86_64-setup.exe"]


def pack_macos(stem: str) -> list[Path]:
    image = DIST / f"{stem}.dmg"
    image.unlink(missing_ok=True)
    stage = DIST / "dmg"
    shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir()
    shutil.copytree(DIST / "PolySacc Studio.app", stage / "PolySacc Studio.app", symlinks=True)
    (stage / "Applications").symlink_to("/Applications")
    run("hdiutil", "create", "-volname", "PolySacc Studio", "-srcfolder", str(stage),
        "-ov", "-format", "UDZO", str(image))  # fmt: skip
    shutil.rmtree(stage)
    return [image]


def pack_linux(stem: str) -> list[Path]:
    archive = DIST / f"{stem}.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(DIST / NAME, arcname=NAME)
    return [archive]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--wheel", action="store_true", help="also build the wheel and sdist")
    args = parser.parse_args()
    number = version()
    run(sys.executable, "-m", "PyInstaller", "--noconfirm", "--distpath", str(DIST),
        "--workpath", str(ROOT / "build" / "pyinstaller"), "packaging/polysacc.spec")  # fmt: skip
    system = {"Windows": "windows", "Darwin": "macos"}.get(platform.system(), "linux")
    stem = f"{NAME}-{number}-{system}-{machine()}"
    if system == "windows":
        made = pack_windows(stem, number)
    elif system == "macos":
        made = pack_macos(stem)
    else:
        made = pack_linux(stem)
    if args.wheel:
        run(sys.executable, "-m", "build", "--outdir", str(DIST))
        made += sorted(DIST.glob(f"polysacc-{number}*"))
    print("\nwritten:")
    for path in made:
        print(f"  {path.relative_to(ROOT)}  ({path.stat().st_size / 1e6:.0f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
