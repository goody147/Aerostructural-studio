/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * folders.hpp - the package folder around the program and the folders that a user works in.
 */
#pragma once

#include <string>
#include <vector>

namespace rd {
namespace ui {

struct Folders {
    std::string root;      // package folder: the program is <root>/bin/rotordyn or <root>/cpp/build/rotordyn; empty
                           // for a program that stands alone
    std::string examples;  // <root>/cpp/examples: example decks, with their common models in models/
    std::string decks;     // <root>/my_decks: decks of the user
    std::string runs;      // <root>/runs: results of the runs started from the page of the program
    // folders in which the files named in a deck are looked for after the folder of the deck: engine files, airfoil
    // tables, models of the examples
    std::vector<std::string> library;
};

// the folders of the program file <program>. A package folder that cannot be written to (a folder of the system)
// keeps the decks and the runs of the user in <local>/RotorDynStudio
Folders find_folders(const std::string& program, const std::string& local);
Folders program_folders();  // the folders of the running program

// file names: is there a file or folder; the paths of the files of a folder that end in <extension>, sorted
bool exists(const std::string& path);
bool is_folder(const std::string& path);
bool writable(const std::string& folder);  // the folder, or the one in which it would be made, accepts a new file
// puts the finished file 'part' in the place of 'path'; waits up to 0.5 s if another program reads the old file
bool replace_file(const std::string& part, const std::string& path);
std::vector<std::string> files_of(const std::string& folder, const std::string& extension);
std::string file_text(const std::string& path);  // content; throws std::runtime_error if it cannot be read
std::string base_name(const std::string& path);  // name without its folder
std::string stem(const std::string& path);       // name without its folder and extension
// a text without the names of these folders: reports are given to others, and the files are known by their names
std::string without_folders(std::string text, const std::vector<std::string>& folders);

}  // namespace ui
}  // namespace rd
