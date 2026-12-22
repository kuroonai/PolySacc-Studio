#!/bin/bash
# Runs the tutorials with an installed copy of PolySacc Studio, as a new user
# would: an empty home directory (no settings), a search path of the system
# alone, and none of the variables of the calling shell. Used on a clean
# system before a release (packaging/README.md) and by the release workflow.
#
#   install_test.sh POLYSACC TUTORIALS CHARMM_TOPPAR [GLYCAM_DIR AMBER_LEAP_DIR]
#
#   POLYSACC        the installed command (polysacc, polysacc.exe, or the AppRun
#                   of an unpacked AppImage; then set POLYSACC_ARGS=--cli)
#   TUTORIALS       docs/tutorials of the repository
#   CHARMM_TOPPAR   the user's "toppar" directory of CHARMM36
#   GLYCAM_DIR, AMBER_LEAP_DIR   the GLYCAM06j-1 directory and dat/leap of
#                   AmberTools; without them tutorials 4 and 8 are left out
#
# Set WINDOW=1 to start the window as well (offscreen, for 20 seconds).
# Packmol is used for tutorial 5 when PACKMOL names it; otherwise that tutorial
# runs with the built-in lattice, as its recipe allows.
set -uo pipefail

polysacc=$1
tutorials=$(cd "$2" && pwd)
toppar=$3
glycam=${4:-}
leap=${5:-}
work=$(mktemp -d)
mkdir "$work/home"
fail=0

case "$(uname -s)" in
MINGW* | MSYS* | CYGWIN*)
    system_path="$(cygpath "$SYSTEMROOT")/System32:$(cygpath "$SYSTEMROOT")"
    home=$(cygpath -w "$work/home")
    ;;
*)
    system_path="/usr/bin:/bin"
    home="$work/home"
    ;;
esac

run() {
    # shellcheck disable=SC2086
    env -i PATH="$system_path" HOME="$home" USERPROFILE="$home" \
        SYSTEMROOT="${SYSTEMROOT:-}" TEMP="${TEMP:-/tmp}" TMP="${TMP:-/tmp}" \
        LANG=C.UTF-8 QT_QPA_PLATFORM="${QT_QPA_PLATFORM:-}" \
        APPIMAGE_EXTRACT_AND_RUN="${APPIMAGE_EXTRACT_AND_RUN:-}" \
        "$polysacc" ${POLYSACC_ARGS:-} "$@"
}
step() {
    local label=$1
    shift
    if "$@" >"$work/last.txt" 2>&1; then
        echo "    ok: $label"
    else
        echo "    FAILED: $label"
        tail -n 5 "$work/last.txt" | sed 's/^/        /'
        fail=1
    fi
}

echo "### the program"
run --version || fail=1
step "list" run list

echo "### settings"
step "CHARMM36 directory" run config --ff-dir charmm36 "$toppar"
if [ -n "$glycam" ]; then
    step "GLYCAM06 directory" run config --ff-dir glycam06 "$glycam"
    step "GLYCAM06 water directory" run config --water-dir glycam06 "$leap"
fi
if [ -n "${PACKMOL:-}" ]; then
    step "Packmol" run config --tool packmol "$PACKMOL"
fi

echo "### the recipes"
cp -r "$tutorials/recipes" "$work/recipes"
rm -rf "$work/recipes/out"
cd "$work/recipes" || exit 1
for recipe in [0-9][0-9]_*.yaml; do
    if grep -q "id: glycam06" "$recipe" && [ -z "$glycam" ]; then
        echo "    left out (no GLYCAM06 files): $recipe"
        continue
    fi
    if grep -q "packer: packmol" "$recipe" && [ -z "${PACKMOL:-}" ]; then
        sed -i.bak '/packer: packmol/d' "$recipe"
        echo "    (no Packmol: $recipe runs with the built-in lattice)"
    fi
    step "run $recipe" run run "$recipe"
done
for log in out/*/*.log; do
    [ -e "$log" ] || continue
    echo "    $(dirname "$log" | cut -d/ -f2): $(grep "^final structure" "$log" | tail -n 1)"
done

echo "### the command-line steps of each tutorial"
for page in "$tutorials"/[0-9][0-9]_*.md; do
    number=$(basename "$page" | cut -c1-2)
    # the block under "## Command line", continuation lines joined
    commands=$(awk '/^## Command line/{on=1; next} /^## /{on=0} on' "$page" |
        awk '/^```/{inside=!inside; next} inside' |
        sed -e ':a' -e '/\\$/N; s/\\\n *//; ta')
    [ -n "$commands" ] || continue
    if grep -q "forcefield glycam06" <<<"$commands" && [ -z "$glycam" ]; then
        echo "    left out (no GLYCAM06 files): tutorial $number"
        continue
    fi
    mkdir -p "$work/steps/$number"
    cd "$work/steps/$number" || exit 1
    ok=1
    while IFS= read -r line; do
        [ -n "$line" ] || continue
        if [ -z "${PACKMOL:-}" ]; then
            case "$line" in *"config --tool packmol"*) continue ;; esac
            line=${line/ --packer packmol/}
        fi
        if ! eval "run ${line#polysacc }" >"$work/last.txt" 2>&1; then
            echo "    FAILED: tutorial $number: $line"
            tail -n 5 "$work/last.txt" | sed 's/^/        /'
            ok=0
            fail=1
            break
        fi
    done <<<"$commands"
    [ $ok = 1 ] && echo "    ok: tutorial $number"
done

if [ "${WINDOW:-0}" = 1 ]; then
    echo "### the window"
    cd "$work" || exit 1
    QT_QPA_PLATFORM=offscreen run studio >"$work/window.txt" 2>&1 &
    pid=$!
    sleep 20
    if kill -0 "$pid" 2>/dev/null; then
        if [ -r "/proc/$pid/winpid" ]; then
            # Git Bash: kill would end its own process and leave the program running
            taskkill //F //T //PID "$(cat "/proc/$pid/winpid")" >/dev/null
            # the program itself can outlive that tree; end what runs from this copy
            powershell -NoProfile -Command "Get-Process | Where-Object { \$_.Path -eq '$(cygpath -w "$polysacc")' } | Stop-Process -Force" >/dev/null 2>&1
        else
            kill "$pid"
        fi
        echo "    ok: the window started and stayed open"
    else
        echo "    FAILED: the window did not stay open"
        tail -n 8 "$work/window.txt" | sed 's/^/        /'
        fail=1
    fi
fi

if [ $fail = 0 ]; then echo "### result: PASSED"; else echo "### result: FAILED"; fi
exit $fail
