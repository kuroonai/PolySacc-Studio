"""Build the installer of PolySacc Studio for the operating system this runs on.

    python packaging/build_installer.py            bundle and installer
    python packaging/build_installer.py --wheel    also the wheel and source archive

PyInstaller collects Python, the packages and the program into the directory
``dist/polysacc-studio``; it does not cross-compile, so each installer is
built on its own operating system. The directory is then packed:

    Windows   an installer (.exe) with Inno Setup when its compiler ISCC is
              found, and always a .zip of the directory
    macOS     a disk image (.dmg) with the application, made with hdiutil
    Linux     an AppImage (one file that runs on most distributions), made
              with appimagetool, which is downloaded when it is not installed,
              and always a .tar.gz of the directory

Everything is written to ``dist/``, which is not committed: installers are
attached to a release (see packaging/README.md).
"""

from __future__ import annotations

import argparse
import hashlib
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import urllib.request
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
    local = os.environ.get("LOCALAPPDATA", "")
    bases = [r"C:\Program Files (x86)", r"C:\Program Files"]
    for base in [*bases, str(Path(local) / "Programs")] if local else bases:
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


APPRUN = """#!/bin/sh
# Starts the window. The command line is reached with '--cli' as the first
# argument, or through a link to this file that is named 'polysacc'.
HERE="$(dirname "$(readlink -f "$0")")"
BUNDLE="$HERE/usr/lib/polysacc-studio"
if [ "$(basename "${ARGV0:-$0}")" = "polysacc" ]; then
    exec "$BUNDLE/polysacc" "$@"
fi
if [ "$1" = "--cli" ]; then
    shift
    exec "$BUNDLE/polysacc" "$@"
fi
exec "$BUNDLE/polysacc-studio" "$@"
"""
DESKTOP = """[Desktop Entry]
Type=Application
Name=PolySacc Studio
Comment=Polysaccharide structure and simulation-input builder
Exec=polysacc-studio %f
Icon=polysacc-studio
StartupWMClass=polysacc studio
Categories=Science;Chemistry;Education;
Terminal=false
"""
# A fixed release of appimagetool and the SHA-256 of its files (computed from the
# release files on 2026-12-19). To move to another release, change the version and
# both digests together.
APPIMAGETOOL_VERSION = "1.9.1"
APPIMAGETOOL = (
    "https://github.com/AppImage/appimagetool/releases/download/"
    + APPIMAGETOOL_VERSION
    + "/appimagetool-{}.AppImage"
)
APPIMAGETOOL_SHA256 = {
    "x86_64": "ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0",
    "aarch64": "f0837e7448a0c1e4e650a93bb3e85802546e60654ef287576f46c71c126a9158",
}


def find_appimagetool() -> str:
    found = shutil.which("appimagetool")
    if found:
        return found
    arch = platform.machine()
    expected = APPIMAGETOOL_SHA256.get(arch)
    if expected is None:
        raise SystemExit(f"no appimagetool is known for {arch}; install it and put it on PATH")
    tool = ROOT / "build" / f"appimagetool-{APPIMAGETOOL_VERSION}-{arch}.AppImage"
    if not tool.exists():
        tool.parent.mkdir(parents=True, exist_ok=True)
        url = APPIMAGETOOL.format(arch)
        print("+ download", url, flush=True)
        urllib.request.urlretrieve(url, tool)
    # checked every time, also for a copy that was already there, before it is run
    digest = hashlib.sha256(tool.read_bytes()).hexdigest()
    if digest != expected:
        tool.unlink()
        raise SystemExit(
            f"appimagetool: the SHA-256 of the downloaded file is {digest}, expected "
            f"{expected}; the file was deleted and nothing was run"
        )
    tool.chmod(0o755)
    return str(tool)


def pack_linux(stem: str) -> list[Path]:
    archive = DIST / f"{stem}.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(DIST / NAME, arcname=NAME)
    appdir = ROOT / "build" / "PolySaccStudio.AppDir"
    shutil.rmtree(appdir, ignore_errors=True)
    shutil.copytree(DIST / NAME, appdir / "usr" / "lib" / NAME, symlinks=True)
    (appdir / "AppRun").write_text(APPRUN, encoding="utf-8", newline="\n")
    (appdir / "AppRun").chmod(0o755)
    (appdir / f"{NAME}.desktop").write_text(DESKTOP, encoding="utf-8", newline="\n")
    shutil.copy(ROOT / "packaging" / "icon.png", appdir / f"{NAME}.png")
    image = DIST / f"{stem}.AppImage"
    # the tool is an AppImage itself; unpacking it needs no FUSE (containers, CI)
    # and it is given only the variables it needs, not the whole environment
    environment = {
        name: os.environ[name] for name in ("PATH", "HOME", "TMPDIR") if name in os.environ
    }
    environment |= {"ARCH": platform.machine(), "APPIMAGE_EXTRACT_AND_RUN": "1"}
    command = [find_appimagetool(), "--no-appstream", str(appdir), str(image)]
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True, env=environment)
    return [archive, image]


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
