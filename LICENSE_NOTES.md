# License notes

The package `RotorDynStudio_<date>_public.zip` contains the program `rotordyn`, the workbench for FreeCAD, their
source, examples and tests. It does not contain FreeCAD. A variant `RotorDynStudio_<date>_public_full.zip`, where a
release offers it, adds the unmodified archive of FreeCAD 1.1.4 in `freecad/`. The license texts are in `licenses/`
(index: `licenses/INDEX.md`) and, for FreeCAD, in `freecad/licenses/` of that variant.

## 1. Summary

| Component | License | Files | License text |
|---|---|---|---|
| Code, documents and examples of this project: `cpp/` without `cpp/third_party/`, `gaspath/`, `RotorDyn/`, `examples/`, `tests/`, `docs/`, installation scripts | **BSD-3-Clause**, Copyright (c) 2026 RotorDyn Studio contributors; `SPDX-License-Identifier: BSD-3-Clause` in the source files | sources; `RotorDyn Studio.exe`, `bin/rotordyn.exe` | `LICENSE`, `licenses/RotorDynStudio_BSD-3-Clause.txt` |
| Eigen 3.4.0 (eigen.tuxfamily.org), header library of linear algebra | **MPL-2.0**; some files BSD-3-Clause or Apache-2.0. The program is compiled with `EIGEN_MPL2_ONLY`, which excludes the parts under the LGPL | unmodified headers in `cpp/third_party/eigen-3.4.0/`; compiled into `bin/rotordyn.exe` | `cpp/third_party/eigen-3.4.0/COPYING.*`, `licenses/Eigen_COPYING.MPL2.txt`, `licenses/Eigen_COPYING.BSD.txt`, `licenses/Eigen_COPYING.APACHE.txt`, `licenses/Eigen_COPYING.MINPACK.txt` |
| Runtime libraries of the GNU compiler 16.2.0 | GPL-3.0-or-later with the GCC Runtime Library Exception 3.1 | libstdc++ and libgcc linked into `bin/rotordyn.exe` and `RotorDyn Studio.exe` | `licenses/GCC_COPYING3_GPL-3.0.txt`, `licenses/GCC_COPYING.RUNTIME_exception-3.1.txt` |
| winpthreads (mingw-w64 14.0.0) | MIT and BSD-3-Clause | linked into `bin/rotordyn.exe` and `RotorDyn Studio.exe` | `licenses/winpthreads_COPYING_MIT_BSD-3.txt` |
| Runtime of mingw-w64 14.0.0 (start code and C library supplements) | permissive licenses named in its text | linked into `bin/rotordyn.exe` and `RotorDyn Studio.exe` | `licenses/MinGW-w64_COPYING.runtime.txt`, `licenses/MinGW-w64_COPYING.txt` |
| FreeCAD 1.1.4 with its Python, numpy, scipy, matplotlib, PySide6, gmsh, CalculiX and the other packages listed in its `packages.txt` | FreeCAD: LGPL-2.1-or-later; the other packages under their own licenses (gmsh: GPL-2.0-or-later, CalculiX: GPL-2.0) | only in the variant with FreeCAD: the unmodified release archive `freecad/FreeCAD_1.1.4-Windows-x86_64-py311.7z` | `freecad/licenses/` |

The two programs use no other library than those of Windows.

A package `RotorDynStudio_<date>_offline` adds, besides the archive of FreeCAD, a language model and the program that
runs it in the folder `llm`. They are separate from the components above: `rotordyn` starts `llm/bin/llama-server.exe`
as a process of its own. `llm/licenses/INDEX.md` lists their licenses (llama.cpp: MIT; Qwen4-35B-A3B: Apache-2.0;
libraries of NVIDIA and Microsoft under their own terms).

## 2. Notices

- **Eigen**: the source of the version in the program is in `cpp/third_party/eigen-3.4.0/`, unmodified; the original
  is at https://eigen.tuxfamily.org. `rotordyn --version` names the library and its license.
- **GCC runtime**: the exception permits a program that is compiled with GCC to be distributed under the terms of its
  own license. The source of the compiler and its libraries is at https://gcc.gnu.org.
- **winpthreads and the mingw-w64 runtime**: the copyright notices are in the license texts named above.
- **FreeCAD, gmsh and CalculiX** are separate programs. The workbench is an add-on in the folder `Mod/` of FreeCAD and
  uses its public Python interface; it starts `rotordyn`, gmsh and CalculiX as separate processes and reads their result
  files. The user can replace FreeCAD or its libraries.
- **FreeCAD archive of the variant with FreeCAD**: the file of the release 1.1.4
  (https://github.com/FreeCAD/FreeCAD/releases/tag/1.1.4), 418,088,341 bytes, SHA-256
  `4828741fc91ee37fafcdb97a1abacb18b04ba451ac4372d9ff7a7349b36f4d6d`. The source is at
  https://github.com/FreeCAD/FreeCAD, tag `1.1.4`; the sources of the other packages are named in
  `freecad/licenses/ThirdPartyLibraries.html` and `packages.txt`.

## 3. Data

The data files are distributed under BSD-3-Clause, like the code. They are model data and not data of a manufacturer.

| Data | Origin | Notice |
|---|---|---|
| Engine file of the TPE331 class, `gaspath/data/tpe331qp5.gpe` | inferred by this project from the cycle design point and a public compressor map (NASA CR-120943) | `gaspath/data/NOTICE.md` |
| Engine file of the T700 class, `gaspath/data/t700_ballin.*` | functions and constants of Ballin, NASA TM-100991 (1988), digitized and converted by this project | `gaspath/data/NOTICE.md` |
| Engine files of the P400 class, `gaspath/data/p400_inferred*` | inferred by this project at the public design point of the JetCat P400-PRO | `gaspath/data/NOTICE.md` |
| Propeller, `RotorDyn/Resources/propellers/mq9_prop_v2/` and `cpp/tests/data/mq9_prop_v2/` | design of this project; section tables digitized from public NACA reports | `NOTICE.md` in both folders |
| Rotors, casings and supports of the examples | public reports and envelopes; the other dimensions are inferred or assumed as stated in each README | `examples/*/README.md` |
| Stored results in `tests/ref/` and `cpp/tests/ref_*.txt` | results of this project's programs | `tests/ref/REF_README.md`, `cpp/README.md` |
