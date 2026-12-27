#!/bin/bash
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
# Build the gas-path library for other programs: shared library and the stand-alone example.
# Any C99 compiler works, for example the gcc of WinLibs or of MSYS2 (UCRT64) in Git Bash. The program rotordyn does
# not use these files: its own build script compiles src/gaspath.c into the program.
#   bash build.sh            -> build/gaspath.dll (Windows) or build/libgaspath.so, build/gp_selftest(.exe)
set -e
cd "$(dirname "$0")"                # relative paths below: the folder may have spaces and letters of any language
mkdir -p build
case "$(uname -s)" in
  MINGW*|MSYS*|CYGWIN*) LIB=build/gaspath.dll; EXE=.exe ;;
  *) LIB=build/libgaspath.so; EXE= ;;
esac
CC=${CC:-gcc}
$CC -std=c99 -O2 -Wall -Wextra -DGP_BUILD_DLL -shared -o $LIB src/gaspath.c -lm
# the same source must also compile as C++
${CXX:-g++} -x c++ -O2 -Wall -fsyntax-only src/gaspath.c
$CC -std=c99 -O2 -Wall -o build/gp_selftest$EXE src/gp_selftest.c src/gaspath.c -lm
ls -la $LIB build/gp_selftest$EXE
