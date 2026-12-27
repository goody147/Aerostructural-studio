/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * folders.cpp - package folder and folders of the user (folders.hpp).
 */
#include "ui/folders.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "core/process.hpp"

namespace fs = std::filesystem;

namespace rd {
namespace ui {

bool exists(const std::string& path) {
    std::error_code ec;
    return fs::exists(fs::path(path), ec);
}

bool is_folder(const std::string& path) {
    std::error_code ec;
    return fs::is_directory(fs::path(path), ec);
}

bool writable(const std::string& folder) {
    std::error_code ec;
    fs::path p(folder);
    while (!p.empty() && !fs::is_directory(p, ec)) {
        const fs::path up = p.parent_path();
        if (up == p) return false;
        p = up;
    }
    // The name is new for each call, so that programs which start at the same time do not disturb each other and a file
    // that could not be removed has no effect. A virus scanner can hold the file for a moment.
    static std::atomic<int> calls{0};
    const std::string name = std::to_string(process_number()) + "_" + std::to_string(++calls),
                      probe = (p / ("rotordyn_write_test_" + name + ".tmp")).string();
    FILE* f = std::fopen(probe.c_str(), "w");
    if (!f) return false;
    std::fclose(f);
    for (int k = 0; k < 20 && std::remove(probe.c_str()) != 0; ++k)
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    return true;
}

bool replace_file(const std::string& part, const std::string& path) {
    for (int k = 0; k < 100; ++k) {
        std::error_code ec;
        fs::rename(fs::path(part), fs::path(path), ec);
        if (!ec) return true;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

std::vector<std::string> files_of(const std::string& folder, const std::string& extension) {
    std::vector<std::string> out;
    std::error_code ec;
    for (fs::directory_iterator it(fs::path(folder), ec), end; !ec && it != end; it.increment(ec)) {
        std::error_code e2;
        if (it->is_regular_file(e2) && it->path().extension().string() == extension)
            out.push_back(it->path().generic_string());
    }
    std::sort(out.begin(), out.end());
    return out;
}

std::string file_text(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot read '" + path + "'");
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
}

std::string base_name(const std::string& path) {
    const size_t k = path.find_last_of("/\\");
    return k == std::string::npos ? path : path.substr(k + 1);
}

std::string stem(const std::string& path) {
    const std::string b = base_name(path);
    const size_t k = b.find_last_of('.');
    return k == std::string::npos || k == 0 ? b : b.substr(0, k);
}

std::string without_folders(std::string text, const std::vector<std::string>& folders) {
    for (const std::string& folder : folders) {
        if (folder.size() < 3) continue;
        for (const char* slash : {"/", "\\"})
            for (size_t k = 0; (k = text.find(folder + slash, k)) != std::string::npos;) text.erase(k,
                folder.size() + 1);
    }
    return text;
}

Folders find_folders(const std::string& program, const std::string& local) {
    Folders f;
    const fs::path dir = fs::path(program).parent_path();
    for (const fs::path& p : {dir.parent_path(), dir.parent_path().parent_path()}) {
        if (p.empty() || !is_folder((p / "gaspath" / "data").string())) continue;
        f.root = p.generic_string();
        break;
    }
    if (!f.root.empty()) {
        const std::string examples = f.root + "/cpp/examples";
        if (is_folder(examples)) f.examples = examples;
        for (const char* s : {"/cpp/examples", "/gaspath/data", "/cpp/tests/data/mq9_prop_v2/c81", "/cpp/tests/data"})
            if (is_folder(f.root + s)) f.library.push_back(f.root + s);
    }
    const std::string home = !f.root.empty() && writable(f.root) ? f.root
                             : !local.empty()                     ? local + "/RotorDynStudio"
                                                                  : dir.generic_string();
    f.decks = home + "/my_decks";
    f.runs = home + "/runs";
    f.library.push_back(f.decks);
    return f;
}

Folders program_folders() {
    const char* local = std::getenv("LOCALAPPDATA");
    if (!local || !*local) local = std::getenv("HOME");
    std::string l = local ? local : "";
    std::replace(l.begin(), l.end(), '\\', '/');
    return find_folders(program_path(), l);
}

}  // namespace ui
}  // namespace rd
