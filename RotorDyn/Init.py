# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
# RotorDyn workbench (RotorDyn Studio), App-side initialisation.
# The add-on folder itself is on sys.path (FreeCAD adds every Mod folder), so the packages convert, fc and rdgui
# import directly.  BLAS threads are limited to 4 (shared machine) unless set already.
import os

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
