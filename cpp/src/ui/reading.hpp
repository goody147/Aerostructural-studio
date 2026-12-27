/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * reading.hpp - decks, results and the manual as texts for a language model, and checks of what it writes: the marks of
 * the values in a deck, and the numbers and the language of an answer.
 */
#pragma once

#include <map>
#include <set>
#include <string>
#include <vector>

#include "deck/info.hpp"
#include "ui/table.hpp"

namespace rd {
namespace ui {

// ------------------------------------------------------------------------------------------------ values of a deck
// Value of the parameter block of a deck, with the mark in its comment:
//     @SPAN {540}    ! [mm] USER: Distance between the bearings
//     @KB   {2e7}    ! [N/m] ASSUMED: Stiffness of each bearing (typical of a ball bearing of this size)
struct DeckValue {
    enum Kind { NONE, USER, ASSUMED, SETTING, COMPUTED };  // COMPUTED: only from compute_values
    std::string name, value, unit, label, reason;
    Kind kind = NONE;
    bool plain = true;  // the value uses no other parameter
    int line = 0;
};
std::vector<DeckValue> deck_values(const std::string& text);
// what is wrong with the marks of a deck, "" if they are complete; words: the messages of the user, in which the values
// with the mark USER must stand, or their ratio to an earlier value of the same parameter: twice, a half, 20 % more
typedef std::multimap<std::string, std::string> EarlierValues;
std::vector<double> value_ratios(const std::vector<DeckValue>& values, const EarlierValues& earlier);
std::string check_marks(const std::vector<DeckValue>& values, const std::string& words,
                        const EarlierValues& earlier = EarlierValues());
// physical data in the blocks and expressions of a deck that neither a message of the user nor a parameter with a mark
// holds, so that the user would not see them; "" if there are none. known: places of other decks that are not reported,
// each with the name of its deck; the ones among the data get into taken
typedef std::map<std::string, std::string> Places;
std::string check_data(const std::string& deck, const std::string& words, const Places& known = Places(),
                       std::vector<std::string>* taken = nullptr);
// a place "@NAME {value}" of a deck in the form in which places are compared
std::string place_of(const std::string& name, const std::string& value);
// adds the place of each innermost group of a text with decks
void add_places(Places& places, const std::string& text, const std::string& name);
// files that a deck names with an absolute path or with .. although neither a message of the user nor the original deck
// names them, as a message to the model; "" if there are none
std::string check_files(const std::string& deck, const std::string& words, const std::string& original = "");
// for the page: a value that is computed from others and has a mark gets its number in the place of its expression. One
// without a mark, but with a comment, gets the kind COMPUTED too, and its expression as the reason: it can hold what
// the model concludes from the data of the user, such as a radius that fits a given inertia
void compute_values(std::vector<DeckValue>& values);
// deck with an information block made of its title and its marks, if it has none
std::string with_information(const std::string& deck, const std::string& title);
// deck without its blocks @INFORMATION and @GRAPH_DEFINITION, which hold texts for the page
std::string without_information(const std::string& deck);

// ------------------------------------------------------------------------------------------------ numbers in texts
struct TextNumber {
    double value = 0.0, step = 0.0;  // step: one unit of the last digit
    std::string text;
    size_t end = 0;  // position behind the number
};
// numbers as people and programs write them: 10,000; 37,5; 2e6; 2×10^6; 2 x 10⁶; 60x20. Digits inside a name are left
// out
std::vector<TextNumber> numbers_of(const std::string& text);
// numbers of a message of the user in every way of reading it: also those behind letters (D40, G2.5), and 50,850 also
// as 50 and 850
std::vector<TextNumber> given_numbers(const std::string& words);
// text in which the groups of digits of a number, such as 16 500, stand without spaces between them if the sources have
// the whole number, also in another decimal unit
std::string join_digits(const std::string& text, const std::string& sources);
// numbers of the messages of the user that are not in the deck, also not in another decimal unit; the values that the
// deck marks as assumed do not count; ratios: of changed values, whose numbers (2.5 times, 20 % more) are used
std::vector<std::string> unused_numbers(const std::string& words, const std::string& deck,
                                        const std::vector<double>& ratios = std::vector<double>());
// numbers of an answer that are not in the sources, also not rounded, in another decimal unit or converted to a unit
// that the answer names, and that are not computed from numbers near them that the sources have, in the same line, in
// the same column of a table or a few numbers away: a sum, difference, product, ratio, mean or resultant; without
// percent: only numbers that no % follows. texts: further sources, whose numbers count only as they are written
std::vector<std::string> unknown_numbers(const std::string& answer, const std::string& sources, bool percent = true,
                                         const std::string& texts = "");
// what is wrong with the language of an answer, "" if it is that of the user: words in a script that the user does not
// write, which language models sometimes mix into an answer, an answer without the script of the user, or one in
// another language with Latin letters. words: the messages of the user; last: the last one, whose language counts if
// it can be seen. A message that names a language, such as "in English", ends the check
std::string check_language(const std::string& answer, const std::string& words, const std::string& last = "");
// the same for the labels of a deck, one on each line, in which also a word such as "of" beside Korean words is foreign
std::string check_labels(const std::string& labels, const std::string& words);
// the same for a title, in which one word such as "und" shows another language
std::string check_title(const std::string& title, const std::string& words);
// deck without its comments that have words of another language; its lines keep their numbers
std::string without_foreign_comments(const std::string& deck, const std::string& words);

// ------------------------------------------------------------------------------------------------ results of a run
// overview: values that the deck defines, short tables, and the largest and smallest values of long ones; those of each
// value of a parameter study stand apart. Speeds are given in rpm
std::string results_overview(const std::string& folder, size_t limit);
// rows of one result file. from, to and at refer to its first column, in rpm if this is a speed; at interpolates. In a
// parameter study they refer to the parameter, and to the next column if they are no values of the parameter
struct ResultQuery {
    std::string file;
    std::vector<std::string> columns;  // names or parts of names; all columns if empty
    bool has_range = false, has_at = false;
    double from = 0.0, to = 0.0, at = 0.0;
};
std::string result_rows(const std::string& folder, const ResultQuery& q);
// what is wrong with the factor of a result, "" if its value is in its unit or nothing can be said: a column in rad/s
// with @UNIT {"rpm"} and without @SCALE. t: the table of the column, nullptr if there is none yet
std::string wrong_scale(const deck::ResultInfo& r, const Table* t = nullptr);

// ------------------------------------------------------------------------------------------------ manual
class Manual {
public:
    explicit Manual(const std::string& markdown);
    // text of the section with this heading or keyword, in parts of at most limit bytes, counted from 1; if there is
    // none, the headings that have a word in common with it
    std::string section(const std::string& heading, int part, size_t limit) const;
    std::string search(const std::string& words, size_t limit) const;  // the paragraphs that hold most of the words
    std::string headings() const;  // of the sections, one on each line

private:
    struct Section {
        int level;
        std::string heading, text;
    };
    std::vector<Section> sections_;
};

}  // namespace ui
}  // namespace rd
