/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * child.cpp - programs started by this one (child.hpp).
 */
#include "ui/child.hpp"

#include <cctype>
#include <cstdio>
#include <cstring>
#include <stdexcept>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <shellapi.h>
#else
#include <cerrno>
#include <csignal>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace rd {
namespace ui {

Child::~Child() {
    stop();
    release();
}

#ifdef _WIN32

namespace {

// argument as the C library of the started program reads it: quotes around it, backslashes before a quote doubled
std::string quoted(const std::string& a) {
    std::string s = "\"";
    size_t slashes = 0;
    for (char c : a) {
        if (c == '\\') {
            ++slashes;
        } else {
            if (c == '"') s.append(slashes + 1, '\\');
            slashes = 0;
        }
        s += c;
    }
    s.append(slashes, '\\');
    return s + "\"";
}

// starts a program; if output is not empty, its output goes to this file, and the job, if any, ends it with this one
HANDLE launch(const std::string& program, const std::vector<std::string>& arguments, const std::string& output,
              HANDLE job) {
    std::string line = quoted(program);
    for (const std::string& a : arguments) line += " " + quoted(a);
    line += '\0';
    STARTUPINFOEXA si;
    ZeroMemory(&si, sizeof si);
    si.StartupInfo.cb = sizeof si;
    PROCESS_INFORMATION pi;
    ZeroMemory(&pi, sizeof pi);
    HANDLE file = INVALID_HANDLE_VALUE;
    std::vector<char> list;
    DWORD flags = CREATE_NO_WINDOW | CREATE_SUSPENDED;
    if (!output.empty()) {  // of all handles of this program, the started one receives that of the file alone
        SECURITY_ATTRIBUTES sa = {sizeof sa, nullptr, TRUE};
        file = CreateFileA(output.c_str(), GENERIC_WRITE, FILE_SHARE_READ | FILE_SHARE_WRITE, &sa, CREATE_ALWAYS,
                           FILE_ATTRIBUTE_NORMAL, nullptr);
        if (file == INVALID_HANDLE_VALUE) throw std::runtime_error("cannot write '" + output + "'");
        SIZE_T size = 0;
        InitializeProcThreadAttributeList(nullptr, 1, 0, &size);
        list.resize(size);
        si.lpAttributeList = reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(list.data());
        InitializeProcThreadAttributeList(si.lpAttributeList, 1, 0, &size);
        UpdateProcThreadAttribute(si.lpAttributeList, 0, PROC_THREAD_ATTRIBUTE_HANDLE_LIST, &file, sizeof file, nullptr,
                                  nullptr);
        si.StartupInfo.dwFlags = STARTF_USESTDHANDLES;
        si.StartupInfo.hStdOutput = si.StartupInfo.hStdError = file;
        flags |= EXTENDED_STARTUPINFO_PRESENT;
    }
    const BOOL ok = CreateProcessA(program.c_str(), &line[0], nullptr, nullptr, output.empty() ? FALSE : TRUE, flags,
                                   nullptr, nullptr, &si.StartupInfo, &pi);
    const DWORD error = GetLastError();
    if (si.lpAttributeList) DeleteProcThreadAttributeList(si.lpAttributeList);
    if (file != INVALID_HANDLE_VALUE) CloseHandle(file);
    if (!ok) throw std::runtime_error("cannot start '" + program + "' (Windows error " + std::to_string(error) + ")");
    if (job) AssignProcessToJobObject(job, pi.hProcess);
    ResumeThread(pi.hThread);
    CloseHandle(pi.hThread);
    return pi.hProcess;
}

std::string registered_program(const char* name) {  // path of a program that Windows knows by its name
    const std::string key = std::string("SOFTWARE\\Microsoft\\Windows\\CurrentVersion\\App Paths\\") + name;
    for (HKEY root : {HKEY_CURRENT_USER, HKEY_LOCAL_MACHINE}) {
        char path[1024];
        DWORD size = sizeof path;
        if (RegGetValueA(root, key.c_str(), nullptr, RRF_RT_REG_SZ, nullptr, path, &size) == ERROR_SUCCESS)
            return path;
    }
    return "";
}

}  // namespace

void Child::start(const std::string& program, const std::vector<std::string>& arguments, const std::string& output) {
    release();
    HANDLE job = CreateJobObjectA(nullptr, nullptr);
    if (job) {
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION x;
        ZeroMemory(&x, sizeof x);
        x.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
        SetInformationJobObject(job, JobObjectExtendedLimitInformation, &x, sizeof x);
    }
    job_ = job;
    process_ = launch(program, arguments, output, job);
    started_ = true;
    finished_ = stopped_ = false;
}

bool Child::running() {
    if (!started_ || finished_) return false;
    if (WaitForSingleObject(process_, 0) == WAIT_TIMEOUT) return true;
    DWORD c = 1;
    GetExitCodeProcess(process_, &c);
    code_ = int(c);
    finished_ = true;
    return false;
}

int Child::exit_code() {
    if (started_ && !finished_) WaitForSingleObject(process_, INFINITE);
    running();
    return code_;
}

void Child::stop() {
    if (!running()) return;
    if (job_) TerminateJobObject(job_, 1);
    else TerminateProcess(process_, 1);
    stopped_ = true;
    exit_code();
}

void Child::release() {
    if (process_) CloseHandle(process_);
    if (job_) CloseHandle(job_);
    process_ = job_ = nullptr;
    started_ = false;
}

bool open_window(const std::string& address) {
    for (const char* name : {"msedge.exe", "chrome.exe"}) {
        const std::string browser = registered_program(name);
        if (browser.empty()) continue;
        try {
            CloseHandle(launch(browser, {"--app=" + address, "--window-size=1400,940"}, "", nullptr));
            return true;
        } catch (const std::exception&) {  // the next one
        }
    }
    return reinterpret_cast<INT_PTR>(ShellExecuteA(nullptr, "open", address.c_str(), nullptr, nullptr,
        SW_SHOWNORMAL)) > 32;
}

bool open_folder(const std::string& path) {
    std::string p = path;
    for (char& c : p)
        if (c == '/') c = '\\';
    return reinterpret_cast<INT_PTR>(ShellExecuteA(nullptr, "explore", p.c_str(), nullptr, nullptr,
        SW_SHOWNORMAL)) > 32;
}

#else  // POSIX systems

namespace {

int launch(const std::string& program, const std::vector<std::string>& arguments, const std::string& output,
           bool search) {
    std::vector<char*> argv = {const_cast<char*>(program.c_str())};
    for (const std::string& a : arguments) argv.push_back(const_cast<char*>(a.c_str()));
    argv.push_back(nullptr);
    const int f = open(output.empty() ? "/dev/null" : output.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (f < 0) throw std::runtime_error("cannot write '" + output + "'");
    const int pid = fork();
    if (pid == 0) {
        setpgid(0, 0);
        dup2(f, 1);
        dup2(f, 2);
        for (int k = 3; k < 1024; ++k) close(k);
        if (search) execvp(argv[0], argv.data());
        else execv(argv[0], argv.data());
        _exit(127);
    }
    close(f);
    if (pid < 0) throw std::runtime_error("cannot start '" + program + "': " + std::strerror(errno));
    return pid;
}

}  // namespace

void Child::start(const std::string& program, const std::vector<std::string>& arguments, const std::string& output) {
    release();
    pid_ = launch(program, arguments, output, false);
    started_ = true;
    finished_ = stopped_ = false;
}

bool Child::running() {
    if (!started_ || finished_) return false;
    int status = 0;
    if (waitpid(pid_, &status, WNOHANG) == 0) return true;
    code_ = WIFEXITED(status) ? WEXITSTATUS(status) : 1;
    finished_ = true;
    return false;
}

int Child::exit_code() {
    if (started_ && !finished_) {
        int status = 0;
        waitpid(pid_, &status, 0);
        code_ = WIFEXITED(status) ? WEXITSTATUS(status) : 1;
        finished_ = true;
    }
    return code_;
}

void Child::stop() {
    if (!running()) return;
    kill(-pid_, SIGKILL);
    kill(pid_, SIGKILL);
    stopped_ = true;
    exit_code();
}

void Child::release() {
    pid_ = -1;
    started_ = false;
}

bool open_window(const std::string& address) {
#ifdef __APPLE__
    const char* opener = "open";
#else
    const char* opener = "xdg-open";
#endif
    try {
        const int pid = launch(opener, {address}, "", true);
        int status = 0;
        waitpid(pid, &status, 0);
        return WIFEXITED(status) && WEXITSTATUS(status) == 0;
    } catch (const std::exception&) {
        return false;
    }
}

bool open_folder(const std::string& path) { return open_window(path); }

#endif

std::string file_address(const std::string& path) {
    std::string s;
    for (char c : path) {
        const unsigned char u = static_cast<unsigned char>(c);
        if (c == '\\') c = '/';
        if (std::isalnum(u) && u < 128) {
            s += c;
        } else if (std::strchr("/:-_.~", c) && c) {
            s += c;
        } else {
            char b[4];
            std::snprintf(b, sizeof b, "%%%02X", unsigned(u));
            s += b;
        }
    }
    return (s.compare(0, 2, "//") == 0 ? "file:" : s.compare(0, 1, "/") == 0 ? "file://" : "file:///") + s;
}

}  // namespace ui
}  // namespace rd
