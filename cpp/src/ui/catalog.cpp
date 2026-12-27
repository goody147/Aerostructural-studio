/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * catalog.cpp - title, description and inputs of a deck (catalog.hpp).
 */
#include "ui/catalog.hpp"

#include <algorithm>
#include <cctype>
#include <exception>
#include <map>
#include <stdexcept>

#include "deck/deck.hpp"
#include "ui/folders.hpp"

namespace rd {
namespace ui {

DeckCard read_card(const std::string& text, const std::string& name, const std::string& dir) {
    DeckCard c;
    try {
        std::map<std::string, std::string> expressions;
        std::map<std::string, double> values;  // the information blocks need the names of the parameters alone
        std::vector<deck::Block> info;
        for (const deck::Block& b : deck::parse_text(text, name, dir)) {
            if (b.key == "INFORMATION") info.push_back(b);
            if (b.key != "PARAMETERS") continue;
            for (const deck::Group& g : b.groups)
                for (const deck::Block& p : g.children)
                    if (p.groups.size() == 1 && p.groups[0].values.size() == 1) {
                        expressions[p.key] = p.groups[0].values[0];
                        c.parameters.emplace_back(p.key, p.groups[0].values[0]);
                        double v = 0.0;
                        try {
                            v = deck::eval_number(p.groups[0].values[0], values, name);
                        } catch (const std::exception&) {  // it uses a quantity of an operating point
                        }
                        values[p.key] = v;
                    }
        }
        const deck::DeckInfo d = deck::read_info(info, values);
        c.title = d.title;
        c.description = d.description;
        c.run_time = d.run_time;
        c.threads = std::max(d.threads, 1);
        for (const deck::InputInfo& x : d.inputs) c.inputs.push_back({x, expressions[x.name]});
    } catch (const std::exception& e) {
        c.error = e.what();
    }
    return c;
}

namespace {

// reads the text of a deck from left to right without its comments
struct Reader {
    const std::string& s;
    size_t k = 0;
    int line = 1;
    bool end() const { return k >= s.size(); }
    void step() {
        if (s[k] == '\n') ++line;
        ++k;
    }
    void skip() {  // spaces and comments
        while (!end() && (std::isspace(static_cast<unsigned char>(s[k])) || s[k] == '!')) {
            if (s[k] != '!') step();
            else while (!end() && s[k] != '\n') step();
        }
    }
    std::string name() {
        const size_t a = k;
        while (!end() && (std::isalnum(static_cast<unsigned char>(s[k])) || s[k] == '_')) ++k;
        return s.substr(a, k - a);
    }
    void quoted() {  // from a quotation mark to the one that closes it, on the same line
        do step();
        while (!end() && s[k] != '"' && s[k] != '\n');
        if (!end() && s[k] == '"') step();
    }
    void group() {  // from an opening brace to the one that closes it
        int depth = 0;
        while (!end()) {
            if (s[k] == '!') {
                skip();
                continue;
            }
            if (s[k] == '"') {
                quoted();
                continue;
            }
            if (s[k] == '{') ++depth;
            if (s[k] == '}') --depth;
            step();
            if (depth == 0) return;
        }
    }
};

// the parameters in the blocks with a keyword; blocks: the begin and the end of these blocks in the text
std::vector<ParameterText> parameters_in(const std::string& text, const std::string& key,
                                         std::vector<std::pair<size_t, size_t>>* blocks = nullptr) {
    std::vector<ParameterText> out;
    Reader r{text};
    for (r.skip(); !r.end(); r.skip()) {
        if (text[r.k] != '@') {
            if (text[r.k] == '{') r.group();
            else r.step();
            continue;
        }
        const size_t at = r.k;
        r.step();
        if (r.name() != key) continue;
        r.skip();
        if (r.end() || text[r.k] != '{') continue;
        r.step();
        for (r.skip(); !r.end() && text[r.k] == '@'; r.skip()) {
            ParameterText p;
            p.line = r.line;
            r.step();
            p.name = r.name();
            r.skip();
            if (r.end() || text[r.k] != '{') return out;  // no deck that can be read
            p.begin = r.k + 1;
            r.group();
            p.end = r.k > p.begin ? r.k - 1 : p.begin;
            size_t a = p.begin, b = p.end;
            while (a < b && std::isspace(static_cast<unsigned char>(text[a]))) ++a;
            while (b > a && std::isspace(static_cast<unsigned char>(text[b - 1]))) --b;
            p.value = text.substr(a, b - a);
            size_t c = r.k;
            while (c < text.size() && (text[c] == ' ' || text[c] == '\t')) ++c;
            if (c < text.size() && text[c] == '!') {
                p.comment = text.substr(c + 1, std::min(text.find_first_of("\r\n", c), text.size()) - c - 1);
                while (!p.comment.empty() && p.comment.front() == ' ') p.comment.erase(0, 1);
                while (!p.comment.empty() && p.comment.back() == ' ') p.comment.pop_back();
            }
            out.push_back(p);
        }
        if (blocks && !r.end()) blocks->emplace_back(at, r.k + 1);
    }
    return out;
}

// the expression between the braces of a parameter on one line, without comments
std::string expression_of(const ParameterText& p) {
    std::string o;
    Reader r{p.value};
    for (r.skip(); !r.end(); r.skip()) {
        if (!o.empty()) o += ' ';
        while (!r.end() && p.value[r.k] != '!' && !std::isspace(static_cast<unsigned char>(p.value[r.k])))
            o += p.value[r.k++];
    }
    return o;
}

// a text without blanks at its end: its last line has a comment
bool ends_in_comment(const std::string& text) {
    Reader r{text};
    while (!r.end()) {
        const size_t a = r.k;
        r.skip();
        if (r.end()) return r.k > a;
        if (text[r.k] == '{') r.group();
        else if (text[r.k] == '"') r.quoted();
        else r.step();
    }
    return false;
}

std::string with_files(const std::string& text, const std::string& dir, int depth) {
    if (depth > 20) throw std::runtime_error("@INCLUDE nested too deeply");
    std::string out;
    size_t from = 0;
    Reader r{text};
    for (r.skip(); !r.end(); r.skip()) {
        if (text[r.k] != '@') {
            if (text[r.k] == '{') r.group();
            else r.step();
            continue;
        }
        const size_t at = r.k;
        r.step();
        if (r.name() != "INCLUDE") continue;
        r.skip();
        if (r.end() || text[r.k] != '{') continue;
        size_t a = r.k + 1;
        r.group();
        size_t b = r.k - 1;
        const auto edge = [&](size_t i) { return std::isspace(static_cast<unsigned char>(text[i])) || text[i] == '"'; };
        while (a < b && edge(a)) ++a;
        while (b > a && edge(b - 1)) --b;
        const std::string path = deck::find_file(dir, text.substr(a, b - a));
        std::string part = with_files(file_text(path), deck::dir_of(path), depth + 1);
        while (!part.empty() && std::isspace(static_cast<unsigned char>(part.back()))) part.pop_back();
        if (ends_in_comment(part)) part += '\n';  // the text behind the block is not part of the comment
        out += text.substr(from, at - from) + part;
        from = r.k;
    }
    return out + text.substr(from);
}

}  // namespace

std::vector<ParameterText> parameter_texts(const std::string& text) { return parameters_in(text, "PARAMETERS"); }

std::string with_included_files(const std::string& text, const std::string& dir) {
    std::string all = with_files(text, dir, 0);
    std::vector<std::pair<size_t, size_t>> blocks;
    std::map<std::string, std::string> values;
    for (const ParameterText& p : parameters_in(all, "SET_PARAMETERS", &blocks)) values[p.name] = expression_of(p);
    for (size_t i = blocks.size(); i-- > 0;) {
        size_t e = blocks[i].second;
        if ((blocks[i].first == 0 || all[blocks[i].first - 1] == '\n') && e < all.size() && all[e] == '\n') ++e;
        all.erase(blocks[i].first, e - blocks[i].first);
    }
    return values.empty() ? all : with_values(all, values);
}

std::string with_values(const std::string& deck, const std::map<std::string, std::string>& values) {
    std::string text = deck, others;
    std::map<std::string, std::string> left = values;
    for (const auto& kv : values)
        if (kv.second.empty() || kv.second.find_first_of("{}@!\"\n") != std::string::npos)
            throw std::runtime_error("'" + kv.second + "' is no value for the parameter " + kv.first);
    // The place of the value that counts: the last one of the blocks @SET_PARAMETERS, or the last one of the blocks
    // @PARAMETERS for a parameter that no block sets
    std::map<std::string, ParameterText> place;
    for (const char* key : {"PARAMETERS", "SET_PARAMETERS"})
        for (const ParameterText& p : parameters_in(deck, key))
            if (left.count(p.name)) place[p.name] = p;
    std::vector<ParameterText> own;
    for (const auto& kv : place) own.push_back(kv.second);
    std::sort(own.begin(), own.end(), [](const ParameterText& a, const ParameterText& b) { return a.begin > b.begin; });
    for (const ParameterText& p : own) {  // from the end, so that the positions before it stay
        text.replace(p.begin, p.end - p.begin, left[p.name]);
        left.erase(p.name);
    }
    for (const auto& kv : left) others += "    @" + kv.first + " {" + kv.second + "}\n";
    if (others.empty()) return text;
    // before the first file that the deck includes
    size_t k = text.compare(0, 8, "@INCLUDE") == 0 ? 0 : text.find("\n@INCLUDE");
    k = k == std::string::npos ? text.size() : k == 0 ? 0 : k + 1;
    text.insert(k, (k > 0 && text[k - 1] != '\n' ? "\n" : "") +
                       ("@SET_PARAMETERS {        ! values of parameters of the included files\n" + others) + "}\n");
    return text;
}

}  // namespace ui
}  // namespace rd
