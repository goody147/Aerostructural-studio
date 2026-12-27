/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * process.hpp - settings of the running process, made by the first statement of main:
 *
 *   speed     Windows 11 limits the speed of processes that have no visible window (power throttling): their threads
 *             run on the efficiency cores of the processor, at a lower clock frequency, and start up to milliseconds
 *             after they are woken. A program started from a script or from the FreeCAD workbench is such a process.
 *             The limit is switched off for the calling process; other systems and versions of Windows have no limit.
 *   results   Eigen chooses the block sizes of its matrix products from the cache sizes of the processor core on which
 *             the program starts. The order of the sums, and with it the last digits of a result, would depend on the
 *             processor and on the type of the core. The program sets the cache sizes to fixed values instead.
 *   texts     The texts of the program are UTF-8. The manifest of the program (app/rotordyn.rc) gives it arguments and
 *             file names in UTF-8, and here the C library is told to show such texts correctly in a console window.
 */
#pragma once

#include <string>

namespace rd {

void start_process();
std::string program_path();  // path of the running program, "" if the system does not tell it
long process_number();       // number that the system gives to the running program
bool own_console();     // Windows: the console window belongs to this program alone, started by a double click
void leave_console();   // closes such a window

}  // namespace rd
