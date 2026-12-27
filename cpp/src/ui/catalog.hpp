/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * catalog.hpp - what the page of the program shows of a deck before it runs: title, description, expected run time and
 * the inputs with their present values. The model is not built, so that a list of many decks appears at once.
 */
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "deck/info.hpp"

namespace rd {
namespace ui {

struct DeckCard {
    struct Input {
        deck::InputInfo info;
        std::string value;  // expression of the deck
    };
    deck::Texts title, description;
    double run_time = 0.0;  // [s]; 0: not given
    int threads = 1;
    std::vector<Input> inputs;
    std::vector<std::pair<std::string, std::string>> parameters;  // all parameters of the deck and their expressions
    std::string error;  // the deck cannot be read: the message of the parser
};

// name: file name for the messages; dir: folder for the files that the deck includes
DeckCard read_card(const std::string& text, const std::string& name, const std::string& dir);

// parameters in the parameter blocks of a text, without those of the files that it includes
struct ParameterText {
    std::string name, value;
    std::string comment;           // behind the parameter on its line, without the mark of the comment
    size_t begin = 0, end = 0;     // position of the value between its braces
    int line = 0;
};
std::vector<ParameterText> parameter_texts(const std::string& text);

// deck with other expressions for some of its parameters: in its own blocks @SET_PARAMETERS and @PARAMETERS, or, for
// other parameters of the files that it includes, in a new block @SET_PARAMETERS. Throws std::runtime_error for a text
// that is no expression
std::string with_values(const std::string& text, const std::map<std::string, std::string>& values);

// the same deck in one text: the texts of the files that it includes stand in the place of their @INCLUDE blocks, and
// the values of its @SET_PARAMETERS blocks in the parameter blocks. dir: folder for the names of the files
std::string with_included_files(const std::string& text, const std::string& dir);

}  // namespace ui
}  // namespace rd
