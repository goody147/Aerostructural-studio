/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * process.cpp - settings of the running process (process.hpp).
 */
#include "core/process.hpp"

#include <Eigen/Core>

#include <vector>

#ifdef _WIN32
#include <clocale>
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <unistd.h>
#endif

namespace rd {

void start_process() {
#if defined(_WIN32) && defined(PROCESS_POWER_THROTTLING_EXECUTION_SPEED)
    PROCESS_POWER_THROTTLING_STATE s;
    s.Version = PROCESS_POWER_THROTTLING_CURRENT_VERSION;
    s.ControlMask = PROCESS_POWER_THROTTLING_EXECUTION_SPEED;  // the program sets this property itself
    s.StateMask = 0;                                           // and switches it off
    SetProcessInformation(GetCurrentProcess(), ProcessPowerThrottling, &s, sizeof s);
#endif
#ifdef _WIN32
    std::setlocale(LC_CTYPE, ".UTF8");  // of the characters alone: numbers are written and read as before
#endif
    Eigen::setCpuCacheSizes(32 << 10, 4 << 20, 36 << 20);  // bytes of the levels 1, 2 and 3
}

long process_number() {
#ifdef _WIN32
    return long(GetCurrentProcessId());
#else
    return long(getpid());
#endif
}

std::string program_path() {
    std::vector<char> b(32768);
#ifdef _WIN32
    const DWORD n = GetModuleFileNameA(nullptr, b.data(), DWORD(b.size()));  // UTF-8 by the manifest
    return n > 0 && n < b.size() ? std::string(b.data(), n) : std::string();
#else
    const ssize_t n = readlink("/proc/self/exe", b.data(), b.size());
    return n > 0 ? std::string(b.data(), size_t(n)) : std::string();
#endif
}

bool own_console() {
#ifdef _WIN32
    DWORD list[2];
    return GetConsoleProcessList(list, 2) == 1;
#else
    return false;
#endif
}

void leave_console() {
#ifdef _WIN32
    if (own_console()) FreeConsole();
#endif
}

}  // namespace rd
