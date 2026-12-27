/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * studio.cpp - starter of the page of the program for Windows: "RotorDyn Studio.exe" in the package folder starts
 * bin/rotordyn.exe --gui without a console window.
 */
#include <string>

#define WIN32_LEAN_AND_MEAN
#include <windows.h>

int WINAPI WinMain(HINSTANCE, HINSTANCE, LPSTR, int) {
    wchar_t path[32768];
    const DWORD n = GetModuleFileNameW(nullptr, path, 32768);
    std::wstring folder(path, n);
    folder.resize(folder.find_last_of(L'\\') + 1);
    for (const wchar_t* place : {L"bin\\rotordyn.exe", L"rotordyn.exe", L"cpp\\build\\rotordyn.exe"}) {
        const std::wstring program = folder + place;
        if (GetFileAttributesW(program.c_str()) == INVALID_FILE_ATTRIBUTES) continue;
        std::wstring line = L"\"" + program + L"\" --gui";
        STARTUPINFOW si = {};
        si.cb = sizeof si;
        PROCESS_INFORMATION pi = {};
        if (!CreateProcessW(program.c_str(), &line[0], nullptr, nullptr, FALSE, CREATE_NO_WINDOW, nullptr,
            nullptr, &si, &pi))
            break;
        CloseHandle(pi.hThread);
        CloseHandle(pi.hProcess);
        return 0;
    }
    MessageBoxW(nullptr, L"The program bin\\rotordyn.exe is not in this folder, or Windows did not start it.\n"
                         L"Extract the whole package first.",
                L"RotorDyn Studio", MB_ICONERROR);
    return 1;
}
