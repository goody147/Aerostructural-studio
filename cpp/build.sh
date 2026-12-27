#!/usr/bin/env bash
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# Build the core, the input-deck program rotordyn and the tests with g++ (MSYS2 UCRT64 on Windows; put its bin folder
# on PATH or set CXX and CC). The engine element links the gas-path library of ../gaspath (C99).
#   ./build.sh [-j N]            build everything into build/ with N compilations at a time (default 1)
#   ./build.sh [-j N] check      build, then run every test; with N above 1 the tests run N at a time, the output of
#                                each goes to build/<test>.log, and a summary with the exit codes is printed
set -e
JOBS=1
if [ "$1" = "-j" ]; then
    JOBS=$2
    shift 2
fi
cd "$(dirname "$0")"
CXX=${CXX:-g++}
CC=${CC:-gcc}
GASPATH=../gaspath/src
# -O3 and EIGEN_NO_DEBUG (no index checks inside Eigen) shorten the run time by a quarter to a third with results
# identical to -O2. Do not add -ffast-math or -march=native: reordered sums and fused multiply-adds change the rounding.
FLAGS="-std=c++17 -O3 -Wall -Wextra -DEIGEN_MPL2_ONLY -DEIGEN_NO_DEBUG -isystem third_party/eigen-3.4.0 -Isrc -I$GASPATH"
mkdir -p build/obj build/tmp
# native compilers need a writable Windows temporary folder
if command -v cygpath >/dev/null 2>&1; then
    export TMP="$(cygpath -w "$PWD/build/tmp")" TEMP="$(cygpath -w "$PWD/build/tmp")"
fi
CORE="src/mb/model.cpp src/mb/dynamics.cpp src/elem/rdgear_core.cpp src/elem/rdengine_core.cpp src/elem/rdgovernor_core.cpp src/elem/aero.cpp"
CORE="$CORE src/elem/wake.cpp src/mb/inflow.cpp src/mb/steady.cpp src/mb/loose.cpp src/mb/balance.cpp src/core/process.cpp"
CORE="$CORE src/lat/system.cpp src/lat/analysis.cpp src/lat/runup.cpp src/lat/nonlinear.cpp src/lat/bow.cpp"
CORE="$CORE src/thermal/correlations.cpp src/thermal/network.cpp src/thermal/level1.cpp src/thermal/level2.cpp"
CORE="$CORE src/thermal/films.cpp src/thermal/bow.cpp src/gas/engine_model.cpp"
CORE="$CORE src/geom/profile.cpp src/geom/delaunay.cpp src/geom/sections.cpp src/geom/load_path.cpp src/geom/solid_bending.cpp src/lat/shaft_geometry.cpp"
DECK="src/deck/deck.cpp src/deck/builder.cpp src/deck/run.cpp src/deck/lateral.cpp src/deck/thermal.cpp"
DECK="$DECK src/deck/engine.cpp src/deck/mbdeck.cpp src/deck/study.cpp src/deck/profile_input.cpp"
DECK="$DECK src/deck/points.cpp src/deck/info.cpp src/deck/describe.cpp"
# start page and report of the program
UI="src/ui/folders.cpp src/ui/json.cpp src/ui/table.cpp src/ui/assets.cpp src/ui/report.cpp src/ui/catalog.cpp"
UI="$UI src/ui/child.cpp src/ui/http.cpp src/ui/app.cpp"
# requests in words to a language model of the package folder
UI="$UI src/ui/reading.cpp src/ui/units.cpp src/ui/language_model.cpp src/ui/assistant.cpp"
TESTS="t_rotation t_geb_fd t_geb_static t_geb_dynamics t_mb_fd t_mb_rigid t_mb_eigen t_mb_gear t_mb_engine"
TESTS="$TESTS t_aero t_deck t_lat t_runup t_thermal t_study t_geom t_shaft t_running t_airframe t_engine t_rotor"
TESTS="$TESTS t_propeller t_drive t_start t_wake t_ui"
HDRS="$(ls src/*/*.hpp src/*/*.h | grep -v "^src/ui/") $GASPATH/gaspath.h"
UHDRS="$HDRS $(ls src/ui/*.hpp)"
ASSETS=$(ls src/ui/assets/*)  # files that src/ui/assets.cpp takes into the program
newer() {  # newer <target> <sources...>: true if the target does not exist or is older than a source
    local t=$1; shift
    [ -f "$t" ] || return 0
    for s in "$@"; do [ "$s" -nt "$t" ] && return 0; done
    return 1
}
obj() {  # obj <source>: its object file, named after folder and file (two folders hold a file of the same name)
    local s=${1#src/}
    s=${s%.cpp}
    echo "build/obj/${s//\//_}.o"
}
run_jobs() {  # run_jobs <function> <lines>: calls the function with the words of each line, JOBS lines at a time
    [ -n "$2" ] || return 0
    printf "%s" "$2" | xargs -P "$JOBS" -L 1 bash -c "$1"' "$@" || exit 255' _
}
compile() {  # compile <source> <object>
    echo "CXX $1"
    $CXX $FLAGS -c "$1" -o "$2"
}
link() {  # link <source> <program> ui|deck|core
    echo "LINK $(basename "$2" .exe)"
    local o=$OBJS
    [ "$3" = deck ] && o="$DOBJS $OBJS"
    [ "$3" = ui ] && o="$UOBJS $DOBJS $OBJS"
    local l=
    [ "$3" = ui ] && l=$LIBS
    $CXX $FLAGS "$1" $o -o "$2" -static $l
}
run_test() {  # run_test <test>: the output goes to build/<test>.log
    local rc=0
    "./build/$1.exe" > "build/$1.log" 2>&1 || rc=$?
    echo "$1 exit $rc: $(tail -1 "build/$1.log")"
}
export CXX FLAGS
export -f compile link run_test
OBJS=""
LIST=""
NL=$'\n'
if newer build/obj/gaspath.o $GASPATH/gaspath.c $GASPATH/gaspath.h; then
    echo "CC $GASPATH/gaspath.c"
    $CC -std=c99 -O2 -Wall -Wextra -c $GASPATH/gaspath.c -o build/obj/gaspath.o
fi
OBJS="build/obj/gaspath.o"
for c in $CORE; do
    [ -f "$c" ] || continue
    o=$(obj "$c")
    if newer "$o" "$c" $HDRS; then LIST="$LIST$c $o$NL"; fi
    OBJS="$OBJS $o"
done
DOBJS=""
for c in $DECK; do
    o=$(obj "$c")
    if newer "$o" "$c" $HDRS; then LIST="$LIST$c $o$NL"; fi
    DOBJS="$DOBJS $o"
done
UOBJS=""
LIBS=""
for c in $UI; do
    o=$(obj "$c")
    E=""
    [ "$c" = src/ui/assets.cpp ] && E=$ASSETS
    if newer "$o" "$c" $UHDRS $E; then LIST="$LIST$c $o$NL"; fi
    UOBJS="$UOBJS $o"
done
run_jobs compile "$LIST"
case "$(uname -s)" in MINGW* | MSYS* | CYGWIN*)  # Windows: manifest of the programs
    if newer build/obj/manifest.o src/app/rotordyn.rc; then
        echo "RC src/app/rotordyn.rc"
        ${WINDRES:-windres} src/app/rotordyn.rc build/obj/manifest.o
    fi
    OBJS="$OBJS build/obj/manifest.o"
    LIBS="-lws2_32"
    if newer "build/RotorDyn Studio.exe" src/app/studio.cpp; then  # starter of the page of the program
        echo "LINK RotorDyn Studio"
        $CXX $FLAGS src/app/studio.cpp build/obj/manifest.o -o "build/RotorDyn Studio.exe" -static -mwindows
    fi ;;
esac
export OBJS DOBJS UOBJS LIBS
LIST=""
if newer build/rotordyn.exe src/app/rotordyn.cpp $OBJS $DOBJS $UOBJS $UHDRS; then
    LIST="src/app/rotordyn.cpp build/rotordyn.exe ui$NL"
fi
for t in $TESTS; do
    [ -f "tests/$t.cpp" ] || continue
    LOBJS="$OBJS"
    KIND=core
    case $t in t_aero | t_deck | t_lat | t_runup | t_thermal | t_study | t_geom | t_shaft | t_running | t_airframe | \
        t_engine | t_rotor | t_propeller | t_drive | t_start | t_wake)
        LOBJS="$DOBJS $OBJS"
        KIND=deck ;;
    t_ui)
        LOBJS="$UOBJS $DOBJS $OBJS $UHDRS"
        KIND=ui ;;
    esac
    if newer "build/$t.exe" "tests/$t.cpp" $LOBJS $HDRS; then LIST="${LIST}tests/$t.cpp build/$t.exe $KIND$NL"; fi
done
run_jobs link "$LIST"
if [ "$1" = "check" ] && [ "$JOBS" -gt 1 ]; then
    LIST=""
    for t in $TESTS; do
        if [ -f "build/$t.exe" ]; then LIST="$LIST$t$NL"; fi
    done
    run_jobs run_test "$LIST" | tee build/check.log
    n=$(grep -c "" build/check.log)
    ok=$(grep -c " exit 0: " build/check.log || true)
    echo "$ok of $n tests passed"
    [ "$ok" = "$n" ]
elif [ "$1" = "check" ]; then
    for t in $TESTS; do
        [ -f "build/$t.exe" ] || continue
        echo "== $t"
        "./build/$t.exe"
    done
fi
