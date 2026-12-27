/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * child.hpp - a program started by this one, with its output in a file. It ends together with this program.
 */
#pragma once

#include <string>
#include <vector>

namespace rd {
namespace ui {

class Child {
public:
    Child() = default;
    Child(const Child&) = delete;
    Child& operator=(const Child&) = delete;
    ~Child();  // stops the program if it runs
    // throws std::runtime_error if the program cannot be started
    void start(const std::string& program, const std::vector<std::string>& arguments, const std::string& output);
    bool running();
    int exit_code();  // of the finished program; waits for its end
    void stop();      // ends the program at once
    bool stopped() const { return stopped_; }

private:
    void release();
    bool started_ = false, finished_ = false, stopped_ = false;
    int code_ = -1;
#ifdef _WIN32
    void *process_ = nullptr, *job_ = nullptr;
#else
    int pid_ = -1;
#endif
};

// shows a page of the program in a window of its own, or else in the browser of the user; opens a folder
bool open_window(const std::string& address);
// address "file:///..." of a file given by its absolute path; spaces and letters outside ASCII are written as codes,
// because a browser does not take them in the address of a window
std::string file_address(const std::string& path);
bool open_folder(const std::string& path);

}  // namespace ui
}  // namespace rd
