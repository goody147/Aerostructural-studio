/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * reading.cpp - decks, results and the manual as texts for a language model (reading.hpp).
 */
#include "ui/reading.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

#include "deck/deck.hpp"
#include "ui/catalog.hpp"
#include "ui/folders.hpp"
#include "ui/table.hpp"
#include "ui/units.hpp"

namespace rd {
namespace ui {

namespace {

const double PI = 3.14159265358979323846;

bool is_letter(char c) { return std::isalpha(static_cast<unsigned char>(c)) || c == '_'; }
bool is_digit(char c) { return c >= '0' && c <= '9'; }

std::string trimmed(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}
std::string upper(std::string s) {
    for (char& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
std::string number(double v, int digits = 6) {
    char b[40];
    std::snprintf(b, sizeof b, "%.*g", digits, v);
    return b;
}
std::string joined(const std::vector<std::string>& v, const char* between = ", ") {
    std::string o;
    for (const std::string& s : v) o += (o.empty() ? "" : between) + s;
    return o;
}
// the part of a text that ends before the byte limit, at the end of a line
size_t cut_at(const std::string& s, size_t from, size_t limit) {
    if (s.size() - from <= limit) return s.size();
    const size_t k = s.rfind('\n', from + limit);
    return k == std::string::npos || k <= from ? from + limit : k + 1;
}

}  // namespace

// ------------------------------------------------------------------------------------------------ values of a deck
std::vector<DeckValue> deck_values(const std::string& text) {
    std::vector<DeckValue> out;
    for (const ParameterText& p : parameter_texts(text)) {
        DeckValue v;
        v.name = p.name;
        v.value = p.value;
        v.line = p.line;
        std::string c = p.comment;
        const size_t e = c.find(']');
        if (!c.empty() && c[0] == '[' && e != std::string::npos) {
            v.unit = trimmed(c.substr(1, e - 1));
            c = trimmed(c.substr(e + 1));
        }
        const std::pair<const char*, DeckValue::Kind> kinds[] = {
            {"USER", DeckValue::USER}, {"ASSUMED", DeckValue::ASSUMED}, {"SETTING", DeckValue::SETTING}};
        for (const auto& k : kinds) {
            const std::string word = k.first;
            if (!starts_with(c, word) || (c.size() > word.size() && c[word.size()] != ':' && c[word.size()] != ' '))
                continue;
            v.kind = k.second;
            c = trimmed(c.substr(std::min(c.size(), word.size() + 1)));
            break;
        }
        const size_t semicolon = c.find(';');
        v.label = trimmed(c.substr(0, semicolon));
        if (semicolon != std::string::npos) v.reason = trimmed(c.substr(semicolon + 1));
        for (size_t k = 0; k < p.value.size(); ++k) {  // names in the expression, without the e of 2e7
            if (is_digit(p.value[k]) || p.value[k] == '.') {
                while (k + 1 < p.value.size() && (std::isalnum(static_cast<unsigned char>(p.value[k + 1])) ||
                       p.value[k + 1] == '.')) ++k;
            } else if (is_letter(p.value[k])) {
                const size_t a = k;
                while (k < p.value.size() && (is_letter(p.value[k]) || is_digit(p.value[k]))) ++k;
                const std::string name = p.value.substr(a, k - a);
                if (name != "PI" && name != "DEG" && name != "RPM" && (k >= p.value.size() || p.value[k] != '('))
                    v.plain = false;
                --k;
            }
        }
        out.push_back(v);
    }
    return out;
}

namespace {

// a is b up to a power of ten and the rounding of a
bool same_digits(const TextNumber& a, double b) {
    const double x = std::fabs(a.value), y = std::fabs(b);
    if (x == 0.0 || y == 0.0) return x == y;
    const double k = std::round(std::log10(x / y));
    return std::fabs(x - y * std::pow(10.0, k)) <= std::max(1e-9 * x, 1e-6 * a.step);
}

bool holds(const std::vector<TextNumber>& numbers, double value) {
    for (const TextNumber& n : numbers)
        if (same_digits(n, value)) return true;
    return false;
}

bool whole(double v) { return v == std::floor(v); }
bool small_whole(double v) { return v <= 12.0 && whole(v); }  // a count, or a part of a formula

// a factor of a formula or of a unit, which is no datum of a machine
bool known_factor(double v) {
    // as they are, or with thousands of another unit: 60, 48 E I / L^3, 2000 for a half and mm
    static const double numbers[] = {1,  2,  3,  4,  5,   6,   7,   8,   9,   10,  11,  12,   16,    24,  30,  32,  48,
                                     60, 64, 96, 120, 128, 180, 192, 360, 384, 550, 3600, 33000, 3.6, 1.8, 0.63, 0.21};
    // in any decimal unit: inch, foot, pound, ounce, slug, and what they give for forces, moments, pressures and
    // inertias; knot and mile; horsepower; 30 / pi, 180 / pi and their inverses; pi and its parts; weights and 0 degC
    static const double units[] = {25.4,       30.48,      3.2808399,  3.28,       0.45359237, 2.2046226,  4.4482216,
                                   28.349523,  14.593903,  175.12684,  112.98483,  6.8947573,  47.880259,  1.3558179,
                                   2.9263965,  7.2007789,  42.140110,  0.44704,    0.51444444, 1.852,      1.609344,
                                   745.69987,  735.49875,  7120.9142,  7023.5136,  5252.1131,  9.5492966,  57.295780,
                                   0.10471976, 0.017453293, 6.2831853, 6.28,       3.1415927,  3.14,       1.5707963,
                                   0.78539816, 0.09817477, 0.04908739, 9.81,       9.80665,    273.15,     1.01325};
    v = std::fabs(v);
    if (!(v > 0.0)) return true;
    const auto is_power = [](double x, double step) {  // of 10^step
        const double p = std::log10(x) / step;
        return std::fabs(p - std::round(p)) < 1e-4 / step;
    };
    for (double f : numbers)
        if (v > 0.999 * f && is_power(v / f, 3.0)) return true;
    for (double f : units)
        if (is_power(v / f, 1.0)) return true;
    return is_power(v, 1.0);
}
// a half, three quarters, and 20 % more if the message gives 20
bool known_part(double v, const std::vector<TextNumber>& given) {
    for (double f : {0.0625, 0.125, 0.25, 0.5, 0.75, 1.5})
        if (v == f) return true;
    return v < 3.0 && v != 1.0 && holds(given, 100.0 * std::fabs(v - 1.0));
}

// whether a message has a small whole number as a word: four bearings
bool number_word(const std::string& words, double v) {
    static const char* const names[][12] = {
        {"one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve"},
        {"ein", "zwei", "drei", "vier", "f\xC3\xBCnf", "sechs", "sieben", "acht", "neun", "zehn", "elf",
         "zw\xC3\xB6lf"},
        {"\xED\x95\x9C", "\xEB\x91\x90", "\xEC\x84\xB8", "\xEB\x84\xA4", "\xEB\x8B\xA4\xEC\x84\xAF",
         "\xEC\x97\xAC\xEC\x84\xAF", "\xEC\x9D\xBC\xEA\xB3\xB1", "\xEC\x97\xAC\xEB\x8D\x9F",
         "\xEC\x95\x84\xED\x99\x89", "\xEC\x97\xB4", "\xEC\x97\xB4\xED\x95\x9C",
         "\xEC\x97\xB4\xEB\x91\x90"}};
    if (!small_whole(v) || v < 1.0) return false;
    std::string word;
    for (const char c : words + " ") {
        if (is_letter(c) || (c & 0x80)) {
            word += c >= 'A' && c <= 'Z' ? char(c - 'A' + 'a') : c;
            continue;
        }
        for (const auto& list : names)
            if (word == list[int(v) - 1]) return true;
        word.clear();
    }
    return false;
}

bool same_ratio(double a, double b) { return std::fabs(a - b) <= 1e-6 * std::fabs(b); }

// whether a number of a text is the ratio r of two values: 2.5 times, 80 %, 20 % more or less
bool names_ratio(double number, double r) {
    for (const double x : {r, std::max(r, 1.0 / r), 100.0 * r, 100.0 * std::fabs(r - 1.0)})
        if (same_ratio(number, x)) return true;
    return false;
}

// whether a message gives this ratio of two values, as a number or in words: twice, a half
bool ratio_given(double r, const std::vector<TextNumber>& given, const std::string& words) {
    for (const TextNumber& n : given)
        if (names_ratio(n.value, r)) return true;
    const double f = std::max(r, 1.0 / r);
    if (same_ratio(std::round(f), f) && number_word(words, std::round(f))) return true;
    static const std::pair<double, std::vector<const char*>> names[] = {
        {2.0, {"twice", "doubl", "half", "halv", "doppel", "halb", "h\xC3\xA4lfte", "\xEB\x91\x90\xEB\xB0\xB0",
               "\xEC\xA0\x88\xEB\xB0\x98", "\xEB\xB0\x98\xEC\x9C\xBC\xEB\xA1\x9C"}},
        {3.0, {"tripl", "third", "dreifach", "drittel", "\xEC\x84\xB8\xEB\xB0\xB0"}},
        {4.0, {"quadrupl", "quarter", "vierfach", "viertel", "\xEB\x84\xA4\xEB\xB0\xB0"}}};
    std::string lower = words;
    for (char& c : lower)
        if (c >= 'A' && c <= 'Z') c = char(c - 'A' + 'a');
    for (const auto& n : names)
        for (const char* word : n.second)
            if (same_ratio(f, n.first) && lower.find(word) != std::string::npos) return true;
    return false;
}

// a constant of a unit, such as IN {0.0254}
bool unit_constant(const DeckValue& v) {
    static const std::set<std::string> names = {"IN",  "INCH", "FT", "FOOT", "LB", "LBM", "LBF", "OZ",
                                                "SLUG", "PSI",  "KSI", "MM", "CM", "UM",  "KM",  "GPA",
                                                "MPA", "KPA",  "KN", "KG",   "G",  "GRAM"};
    if (v.kind != DeckValue::NONE || !names.count(upper(v.name))) return false;
    const std::vector<TextNumber> n = numbers_of(v.value);
    return n.size() == 1 && known_factor(n[0].value) && !(whole(n[0].value) && n[0].value > 1.0 && n[0].value < 1e3);
}

}  // namespace

void compute_values(std::vector<DeckValue>& values) {
    std::map<std::string, double> numbers;
    for (DeckValue& v : values) {
        try {
            numbers[v.name] = deck::eval_number(v.value, numbers, v.name);
        } catch (const std::exception&) {  // the check of the deck reports it
            continue;
        }
        if (v.plain || v.label.empty()) continue;
        if (v.kind == DeckValue::NONE) {
            v.kind = DeckValue::COMPUTED;
            v.reason = v.value + (v.reason.empty() ? "" : "; " + v.reason);
            for (const std::string word : {"COMPUTED:", "CALCULATED:", "DERIVED:"})
                if (starts_with(v.label, word)) v.label = trimmed(v.label.substr(word.size()));
            const size_t bracket = v.label.rfind('[');  // a unit at the end of the comment
            if (v.unit.empty() && bracket != std::string::npos && v.label.back() == ']') {
                v.unit = trimmed(v.label.substr(bracket + 1, v.label.size() - bracket - 2));
                v.label = trimmed(v.label.substr(0, bracket));
            }
            if (v.label.empty()) v.label = v.name;
        }
        char text[32];
        std::snprintf(text, sizeof text, "%.6g", numbers[v.name]);
        v.value = text;
        v.plain = true;
    }
}

std::vector<double> value_ratios(const std::vector<DeckValue>& values, const EarlierValues& earlier) {
    std::vector<double> o;
    const std::map<std::string, double> none;
    for (const DeckValue& v : values) {
        const auto range = earlier.equal_range(v.name);
        for (auto e = range.first; e != range.second; ++e) {
            try {
                const double before = deck::eval_number(e->second, none, v.name),
                             r = before != 0.0 ? deck::eval_number(v.value, none, v.name) / before : 0.0;
                if (r > 0.0 && std::isfinite(r) && !same_ratio(r, 1.0)) o.push_back(r);
            } catch (const std::exception&) {  // it uses other parameters
            }
        }
    }
    return o;
}

std::string check_marks(const std::vector<DeckValue>& values, const std::string& words, const EarlierValues& earlier) {
    const std::vector<TextNumber> given = given_numbers(words);
    std::vector<std::string> bare, wrong;
    for (const DeckValue& v : values) {
        if (!v.plain || unit_constant(v)) continue;
        if (v.kind == DeckValue::NONE || v.label.empty()) bare.push_back(v.name + " (line " + std::to_string(v.line) +
            ")");
        if (v.kind != DeckValue::USER) continue;
        const std::vector<TextNumber> own = numbers_of(v.value);
        const bool count = v.unit.empty() || v.unit == "-" || v.unit == "1";
        bool found = false, all = true;
        for (const TextNumber& n : own) {  // a small whole number may be a word in the request
            if (n.value == 0.0 || holds(given, n.value) ||
                (small_whole(n.value) && (count || number_word(words, n.value))))
                found = true;
            else
                all = all && own.size() > 1 && (known_factor(n.value) || known_part(n.value, given));
        }
        if (!found || !all) {
            bool relative = false;
            for (const double r : value_ratios({v}, earlier)) relative = relative || ratio_given(r, given, words);
            if (!relative) wrong.push_back(v.name + " {" + v.value + "}");
        }
    }
    std::string o;
    if (!bare.empty())
        o += "These parameters have no mark: " + joined(bare) + ". Write behind each one on its line: "
             "! [unit] USER: label, or ! [unit] ASSUMED: label; reason, or ! [unit] SETTING: label.\n";
    if (!wrong.empty())
        o += "These parameters are marked USER, but no message of the user holds their numbers: " + joined(wrong) +
             ". Write the numbers of the user in the unit of the user and compute with them in the braces, for example "
             "{4 * 1.5e7} for four times 1.5e7 or {1200 - 100} for 100 mm from the end, or mark the value ASSUMED with "
             "a reason.\n";
    return o;
}

namespace {

// calls f(name, value, position of the value) for each innermost group @NAME {value} of a text with decks
template <class F>
void each_place(const std::string& deck, const F& f) {
    std::string s = deck;  // without comments
    for (size_t k = 0; k < s.size(); ++k)
        if (s[k] == '!')
            while (k < s.size() && s[k] != '\n') s[k++] = ' ';
    for (size_t k = 0; (k = s.find('@', k)) != std::string::npos;) {
        const size_t a = ++k;
        while (k < s.size() && (is_letter(s[k]) || is_digit(s[k]))) ++k;
        const std::string name = s.substr(a, k - a);
        while (k < s.size() && std::isspace(static_cast<unsigned char>(s[k]))) ++k;
        if (k >= s.size() || s[k] != '{') continue;
        const size_t e = s.find_first_of("{}@", k + 1);
        if (e == std::string::npos || s[e] != '}') continue;
        f(name, s.substr(k + 1, e - k - 1), k + 1);
    }
}

}  // namespace

std::string place_of(const std::string& name, const std::string& value) {
    std::string o = "@" + upper(name) + " {";
    for (const char c : value)
        if (!std::isspace(static_cast<unsigned char>(c))) o += c;
    return o + "}";
}

void add_places(Places& places, const std::string& text, const std::string& name) {
    each_place(text, [&](const std::string& key, const std::string& value, size_t) {
        places.emplace(place_of(key, value), name);
    });
}

std::string check_data(const std::string& deck, const std::string& words, const Places& known,
                       std::vector<std::string>* taken) {
    // numerical settings; a parameter that is used for them alone holds no data
    static const std::set<std::string> settings = {
        "ELEMENT_LENGTH", "NUMBER_OF_ELEMENTS", "NUMBER_OF_STATIONS", "TIME_STEP",   "OUTPUT_EVERY",    "FINAL_TIME",
        "SAMPLE_EVERY",   "STEPS",              "NUMBER_OF_MODES",    "SPEED_RANGE", "FREQUENCY_RANGE", "END_TIME"};
    const std::vector<TextNumber> given = given_numbers(words);
    std::vector<std::string> loose, others;
    if (!taken) taken = &others;
    const auto look = [&](const std::string& name, const std::string& value) {
        const std::string text = "@" + name + " {" + trimmed(value) + "}";
        for (const auto* list : {&loose, taken})
            if (std::find(list->begin(), list->end(), text) != list->end()) return;
        const bool formula = value.find_first_of("*/^") != std::string::npos,
                   list = value.find(',') != std::string::npos;
        for (const TextNumber& n : numbers_of(value)) {
            if (n.value == 0.0 || holds(given, n.value) || (small_whole(n.value) && number_word(words, n.value)))
                continue;
            if (value.compare(n.end, 6, " * DEG") == 0) {
                // right angles and their parts, and the pressure angle of common gears
                if (std::fmod(n.value, 45.0) == 0.0 || std::fmod(n.value, 30.0) == 0.0 ||
                    value.find("cos(20 * DEG)") != std::string::npos)
                    continue;
            } else if ((formula && (known_factor(n.value) || known_part(n.value, given))) || (list && n.value == 1.0)) {
                continue;
            }
            (known.count(place_of(name, value)) ? *taken : loose).push_back(text);
            return;
        }
    };
    std::set<size_t> own;  // positions of the values of the parameters
    for (const ParameterText& p : parameter_texts(deck)) own.insert(p.begin);
    std::set<std::string> setting, other;  // names in the values of the settings and of the other keywords
    std::vector<std::pair<std::string, std::string>> blocks;  // with data
    each_place(deck, [&](const std::string& name, const std::string& value, size_t at) {
        for (size_t i = 0; i < value.size(); ++i) {
            const size_t first = i;
            while (i < value.size() && (is_letter(value[i]) || is_digit(value[i]))) ++i;
            if (i > first) (settings.count(upper(name)) ? setting : other).insert(value.substr(first, i - first));
        }
        if (!own.count(at) && keywords_of_data().count(upper(name))) blocks.emplace_back(name, value);
    });
    for (const DeckValue& v : deck_values(deck)) {
        const bool shown = !v.label.empty() && (v.kind == DeckValue::ASSUMED || v.kind == DeckValue::SETTING);
        if (!v.plain && !shown && (other.count(v.name) || !setting.count(v.name))) look(v.name, v.value);
    }
    for (const auto& b : blocks) look(b.first, b.second);
    if (loose.empty()) return "";
    if (loose.size() > 10) loose.resize(10);
    return "These data stand in the deck without a mark, and no message of the user holds their numbers: " +
           joined(loose) + ". The page does not show them to the user. Write each one as a parameter with the mark "
           "ASSUMED, a label and a reason, or compute it from the parameters, and use the name in the blocks.\n";
}

std::string check_files(const std::string& deck, const std::string& words, const std::string& original) {
    static const std::set<std::string> keys = {"INCLUDE", "ENGINE_FILE", "FILES"};
    const auto plain = [](std::string s) {  // as paths are compared
        for (char& c : s) c = c == '\\' ? '/' : c >= 'A' && c <= 'Z' ? char(c - 'A' + 'a') : c;
        return s;
    };
    const std::string named = plain(words), before = plain(original);
    std::vector<std::string> bad;
    each_place(deck, [&](const std::string& name, const std::string& value, size_t) {
        if (!keys.count(upper(name))) return;
        for (size_t k = 0, e; k < value.size(); k = e + 1) {
            const bool quoted = value[k] == '"';
            e = std::min(quoted ? value.find('"', k + 1) : value.find_first_of(", \t\r\n", k), value.size());
            const std::string file = value.substr(k + quoted, e - k - quoted), path = plain(file);
            const bool absolute = !path.empty() && (path[0] == '/' || (path.size() > 1 && path[1] == ':'));
            if (!absolute && path.find("..") == std::string::npos) continue;
            if (named.find(path) == std::string::npos && before.find(path) == std::string::npos) bad.push_back(file);
        }
    });
    if (bad.empty()) return "";
    return "The deck names files that the user has not named: " + joined(bad) + ". A deck can use the files of the "
           "library and of the examples by their names, and other files only as the user writes them.\n";
}

std::string without_information(const std::string& deck) {
    std::string o;
    for (size_t k = 0; k < deck.size();) {
        const size_t e = std::min(deck.find('\n', k), deck.size() - 1) + 1;  // a line with its end
        if (deck.compare(k, 12, "@INFORMATION") != 0 && deck.compare(k, 17, "@GRAPH_DEFINITION") != 0) {
            o += deck.substr(k, e - k);
            k = e;
            continue;
        }
        int depth = 0;
        for (bool begun = false; k < deck.size() && (!begun || depth > 0); ++k) {
            if (deck[k] == '"') k = std::min(deck.find('"', k + 1), deck.size() - 1);
            else if (deck[k] == '!') k = std::min(deck.find('\n', k), deck.size() - 1);
            else if (deck[k] == '{') ++depth, begun = true;
            else if (deck[k] == '}') --depth;
        }
        k = std::min(deck.find('\n', k), deck.size() - 1) + 1;
    }
    return o;
}

std::string with_information(const std::string& deck, const std::string& title) {
    for (size_t k = 0; (k = deck.find("@INFORMATION", k)) != std::string::npos; ++k) {
        const size_t line = deck.rfind('\n', k) == std::string::npos ? 0 : deck.rfind('\n', k) + 1;
        if (deck.substr(line, k - line).find('!') == std::string::npos) return deck;
    }
    const auto quoted = [](std::string s) {
        std::replace(s.begin(), s.end(), '"', '\'');
        std::replace(s.begin(), s.end(), '\n', ' ');
        return "\"" + s + "\"";
    };
    std::string o =
        "@INFORMATION {\n    @TITLE {" + quoted(title.empty() ? "Analysis" : title) + "}\n    @THREADS {8}\n";
    for (const DeckValue& v : deck_values(deck)) {
        if (!v.plain || v.kind == DeckValue::NONE || v.label.empty()) continue;
        o += "    @INPUT {" + v.name + "} { @LABEL {" + quoted(v.label) + "}";
        if (!v.unit.empty() && v.unit != "-" && v.unit != "1") o += " @UNIT {" + quoted(v.unit) + "}";
        o += " }\n";
    }
    o += "}\n";
    // behind the comment lines at the head of the deck
    size_t k = 0;
    while (k < deck.size() && deck[k] == '!') k = std::min(deck.find('\n', k), deck.size() - 1) + 1;
    return deck.substr(0, k) + o + deck.substr(k);
}

// ------------------------------------------------------------------------------------------------ numbers in texts
namespace {

struct NumberReader {
    const std::string& s;
    size_t k = 0;
    bool at(const char* t) const { return s.compare(k, std::char_traits<char>::length(t), t) == 0; }
    bool take(const char* t) {
        if (!at(t)) return false;
        k += std::char_traits<char>::length(t);
        return true;
    }
    void spaces() {
        while (k < s.size() && s[k] == ' ') ++k;
    }
    bool digit(size_t i = 0) const { return k + i < s.size() && is_digit(s[k + i]); }

    size_t digits_at(size_t i) const {  // number of digits from a position on
        size_t e = i;
        while (e < s.size() && is_digit(s[e])) ++e;
        return e - i;
    }
    // digits with thousands separators, decimals and an exponent
    TextNumber mantissa() {
        TextNumber n;
        const size_t a = k;
        std::string d;
        while (digit()) d += s[k++];
        const bool begin = d.size() <= 3 && d != "0";  // of a number with thousands separators
        // the commas between digits: 10,000 or 1,200,000 has groups of three, 37,5 a decimal sign, and 1,2,3 is a list
        size_t commas = 0, e = k;
        bool groups = begin;
        for (size_t m; e < s.size() && s[e] == ',' && (m = digits_at(e + 1)) > 0; e += m + 1) {
            ++commas;
            groups = groups && m == 3;
        }
        const bool point = e + 1 < s.size() && s[e] == '.' && is_digit(s[e + 1]);
        char sign = '.';
        if (commas == 1 && !groups && !point) {
            sign = ',';
        } else if (begin && (commas == 0 || groups)) {
            for (size_t m = 1; m > 0;) {  // bytes of the separator: a comma or a space that does not break the line
                m = at(",") ? 1 : at("\xC2\xA0") ? 2 : at("\xE2\x80\xAF") || at("\xE2\x80\x89") ? 3 : 0;
                if (m == 0 || digits_at(k + m) != 3) break;
                d += s.substr(k + m, 3);
                k += m + 3;
            }
        }
        if (begin && commas == 0) {  // 1.234,5 and 1.234.567
            size_t g = k;
            while (g < s.size() && s[g] == '.' && digits_at(g + 1) == 3) g += 4;
            const size_t m = g > k && g < s.size() && s[g] == ',' ? digits_at(g + 1) : 0;
            const bool comma = m > 0 && !(g + m + 2 < s.size() && s[g + m + 1] == '.' && is_digit(s[g + m + 2])) &&
                               !(g + m + 2 < s.size() && s[g + m + 1] == ',' && is_digit(s[g + m + 2]));
            if (comma || g > k + 4) {
                for (; k < g; ++k)
                    if (is_digit(s[k])) d += s[k];
                if (comma) sign = ',';
            }
        }
        n.step = 1.0;
        if (k + 1 < s.size() && s[k] == sign && digit(1)) {
            d += '.';
            ++k;
            while (digit()) {
                d += s[k++];
                n.step *= 0.1;
            }
        }
        if (k + 1 < s.size() && (s[k] == 'e' || s[k] == 'E') &&
            (digit(1) || ((s[k + 1] == '-' || s[k + 1] == '+') && digit(2)))) {
            std::string e(1, s[k++]);
            do e += s[k++];
            while (digit());
            d += e;
            n.step *= std::pow(10.0, std::atof(e.c_str() + 1));
        }
        n.value = std::atof(d.c_str());
        n.text = s.substr(a, k - a);
        return n;
    }
    // "x 10^6" and "× 10⁶" behind a number: its power of ten
    bool power(int& p) {
        const size_t a = k;
        spaces();
        if (!(take("x") || take("X") || take("*") || take("\xC3\x97") || take("\xC2\xB7") || take("\xE2\x8B\x85") ||
              take("\\times"))) {
            k = a;
            return false;
        }
        spaces();
        if (take("10")) {
            std::string e;
            if (take("^") || take("**")) {
                const bool brace = take("{");
                if (take("-") || take("\xE2\x88\x92")) e = "-";
                while (digit()) e += s[k++];
                if (brace) take("}");
            } else {
                static const char* const up[] = {"\xE2\x81\xB0", "\xC2\xB9", "\xC2\xB2", "\xC2\xB3", "\xE2\x81\xB4",
                                                 "\xE2\x81\xB5", "\xE2\x81\xB6", "\xE2\x81\xB7", "\xE2\x81\xB8",
                                                 "\xE2\x81\xB9"};
                if (take("\xE2\x81\xBB")) e = "-";
                for (bool more = true; more;) {
                    more = false;
                    for (int i = 0; i < 10 && !more; ++i)
                        if (take(up[i])) e += char('0' + i), more = true;
                }
            }
            if (!e.empty() && e != "-") {
                p = std::atoi(e.c_str());
                return true;
            }
        }
        k = a;
        return false;
    }
    // Korean units of thousands: 3만 6천
    bool korean(TextNumber& n) {
        const size_t a = k;
        spaces();
        const std::pair<const char*, double> units[] = {
            {"\xEB\xB0\xB1\xEB\xA7\x8C", 1e6}, {"\xEC\x96\xB5", 1e8}, {"\xEB\xA7\x8C", 1e4}, {"\xEC\xB2\x9C", 1e3}};
        for (const auto& u : units)
            if (take(u.first)) {
                n.value *= u.second;
                n.step *= u.second;
                return true;
            }
        k = a;
        return false;
    }
};

}  // namespace

std::vector<TextNumber> numbers_of(const std::string& text) {
    std::vector<TextNumber> out;
    NumberReader r{text};
    while (r.k < text.size()) {
        const char c = text[r.k];
        if ((c == 'x' || c == 'X') && r.k > 0 && is_digit(text[r.k - 1]) && r.digit(1)) {  // 60x20
            ++r.k;
            continue;
        }
        if (is_letter(c)) {  // a name takes its digits with it
            while (r.k < text.size() && (is_letter(text[r.k]) || is_digit(text[r.k]))) ++r.k;
            continue;
        }
        if (!is_digit(c)) {
            ++r.k;
            continue;
        }
        const size_t a = r.k;
        TextNumber n = r.mantissa();
        int p = 0;
        if (r.power(p)) {
            n.value *= std::pow(10.0, p);
            n.step *= std::pow(10.0, p);
        } else {
            while (r.korean(n)) {
                const size_t b = r.k;
                r.spaces();
                if (!r.digit()) {
                    r.k = b;
                    break;
                }
                TextNumber m = r.mantissa();
                if (!r.korean(m) || m.value >= n.step) {
                    r.k = b;
                    break;
                }
                n.value += m.value;
                n.step = m.step;
                break;
            }
        }
        n.text = text.substr(a, r.k - a);
        n.end = r.k;
        out.push_back(n);
    }
    return out;
}

std::vector<TextNumber> given_numbers(const std::string& words) {
    std::vector<TextNumber> out = numbers_of(words);
    const auto digit = [&](size_t k) { return k < words.size() && is_digit(words[k]); };
    std::string s = words;  // with spaces in the place of the letters and of the commas between digits
    for (size_t k = 0; k < s.size(); ++k) {
        const bool sign = k + 1 < s.size() && (s[k + 1] == '-' || s[k + 1] == '+');
        const bool exponent = (s[k] == 'e' || s[k] == 'E') && k > 0 && digit(k - 1) && digit(k + (sign ? 2 : 1));
        if ((is_letter(s[k]) && !exponent) || (s[k] == ',' && digit(k + 1))) s[k] = ' ';
    }
    for (const TextNumber& n : numbers_of(s)) out.push_back(n);
    // fractions, alone and behind a whole number: 3/8, 1 1/2, 2-1/4, and those that are one character
    const auto add = [&](size_t at, size_t end, double part) {  // at: of the first character of the fraction
        TextNumber n;
        for (int k = 0; k < 2; ++k) {
            n.value = part;
            n.step = 1e-6;
            size_t e = at;
            while (e > 0 && (words[e - 1] == ' ' || words[e - 1] == '-')) --e;
            size_t b = e;
            while (b > 0 && digit(b - 1)) --b;
            if (k == 1 && (b == e || e - b > 3)) return;
            if (k == 1) n.value += std::atof(words.substr(b, e - b).c_str());
            n.text = words.substr(k == 1 ? b : at, end - (k == 1 ? b : at));
            n.end = end;
            out.push_back(n);
        }
    };
    for (size_t k = 0; k < words.size(); ++k) {
        for (const auto& sign : {std::make_pair("\xC2\xBD", 0.5), {"\xC2\xBC", 0.25}, {"\xC2\xBE", 0.75}})
            if (words.compare(k, 2, sign.first) == 0) add(k, k + 2, sign.second);
        if (words[k] != '/' || !digit(k + 1)) continue;
        size_t a = k, e = k + 1;
        while (a > 0 && digit(a - 1)) --a;
        while (digit(e)) ++e;
        const double over = std::atof(words.substr(a, k - a).c_str()), under = std::atof(words.substr(k + 1).c_str());
        if (a < k && over > 0.0 && over < under && under <= 64.0) add(a, e, over / under);
    }
    return out;
}

namespace {

// text in which "16 500" is "16500" where known(number) holds for the whole number
template <class F>
std::string join_groups(const std::string& s, const F& known) {
    std::string out;
    const auto digit = [&](size_t i) { return i < s.size() && is_digit(s[i]); };
    for (size_t k = 0; k < s.size();) {
        size_t n = 0;
        while (digit(k + n)) ++n;
        const char before = k == 0 ? ' ' : s[k - 1];
        if (n == 0 || s[k] == '0' || is_letter(before) || before == '.' || before == ',') {
            out += s.substr(k, std::max<size_t>(n, 1));
            k += std::max<size_t>(n, 1);
            continue;
        }
        std::vector<size_t> ends;  // behind each further group of three digits
        for (size_t e = k + n; n <= 3 && e < s.size() && s[e] == ' ' && digit(e + 1) && digit(e + 2) &&
                               digit(e + 3) && !digit(e + 4); e += 4)
            ends.push_back(e + 4);
        size_t end = 0;
        std::string whole;
        while (end == 0 && !ends.empty()) {
            size_t e = ends.back();
            if (e < s.size() && s[e] == '.' && digit(e + 1))
                for (++e; digit(e);) ++e;
            whole = s.substr(k, e - k);
            whole.erase(std::remove(whole.begin(), whole.end(), ' '), whole.end());
            if (known(numbers_of(whole).front())) end = e;
            ends.pop_back();
        }
        out += end > 0 ? whole : s.substr(k, n);
        k = end > 0 ? end : k + n;
    }
    return out;
}

}  // namespace

std::string join_digits(const std::string& text, const std::string& sources) {
    const std::vector<TextNumber> numbers = numbers_of(sources);
    return join_groups(text, [&](const TextNumber& n) { return holds(numbers, n.value); });
}

std::vector<std::string> unused_numbers(const std::string& words, const std::string& deck,
                                        const std::vector<double>& ratios) {
    // an assumed value does not stand for a number of the user: Poisson's ratio 0.3 and 300 mm
    std::string text;
    for (size_t k = 0, e; k < deck.size(); k = e + 1) {
        e = std::min(deck.find('\n', k), deck.size());
        const std::string line = deck.substr(k, e - k);
        if (line.find("ASSUMED:") == std::string::npos) text += line + "\n";
    }
    std::vector<std::string> out;
    const std::vector<TextNumber> used = numbers_of(text);
    for (const TextNumber& n : numbers_of(words)) {
        if (n.value <= 12.0 && n.value == std::floor(n.value)) continue;  // counts and orders
        bool found = false;
        for (const TextNumber& u : used) found = found || same_digits(n, u.value);
        for (const double r : ratios) found = found || names_ratio(n.value, r);
        if (!found && std::find(out.begin(), out.end(), n.text) == out.end()) out.push_back(n.text);
    }
    return out;
}

namespace {

// factors from the units of the deck to those that a text names behind a number or in the heading of a table; celsius
// is true if it gives temperatures in °C
std::vector<double> named_units(const std::string& text, bool& celsius) {
    static const std::vector<std::pair<const char*, double>> units = {
        {"rpm", 30.0 / PI},      {"Hz", 0.5 / PI},        {"\xC2\xB0", 180.0 / PI},  {"deg", 180.0 / PI},
        {"degrees", 180.0 / PI}, {"kg/h", 3600.0},        {"km/h", 3.6},             {"kt", 3600.0 / 1852.0},
        {"knots", 3600.0 / 1852.0}, {"in", 1.0 / 0.0254}, {"inch", 1.0 / 0.0254},    {"inches", 1.0 / 0.0254},
        {"mil", 1.0 / 2.54e-5},  {"mils", 1.0 / 2.54e-5}, {"ft", 1.0 / 0.3048},      {"lb", 1.0 / 0.45359237},
        {"lbf", 1.0 / 4.4482216152605}, {"psi", 1.0 / 6894.757293168}, {"hp", 1.0 / 745.6998715822702},
        {"PS", 1.0 / 735.49875}, {"mph", 1.0 / 0.44704},  {"kgf", 1.0 / 9.80665},    {"ksi", 1.0 / 6894.757293168},
        {"lbf/in", 1.0 / 175.12683524}, {"lb/in", 1.0 / 175.12683524}, {"lbf in", 1.0 / 0.11298482903},
        {"lb in", 1.0 / 0.11298482903}, {"lbf s/in", 1.0 / 175.12683524}, {"ft lbf", 1.0 / 1.3558179483}};
    std::vector<double> out;
    for (const auto& u : units) {
        const std::string name = u.first;
        for (size_t k = text.find(name); k != std::string::npos; k = text.find(name, k + 1)) {
            const size_t e = k + name.size(), b = k == 0 ? std::string::npos : text.find_last_not_of(' ', k - 1);
            if ((e < text.size() && is_letter(text[e])) || b == std::string::npos) continue;
            if (!is_digit(text[b]) && std::string("[(,|").find(text[b]) == std::string::npos) continue;
            out.push_back(u.second);
            break;
        }
    }
    celsius = text.find("\xC2\xB0" "C") != std::string::npos || text.find("\xE2\x84\x83") != std::string::npos;
    return out;
}

struct Rounded {
    double value, half;  // half: half a unit of the last digit
};

// whether v is a sum, difference, product, ratio, mean or resultant of two of the numbers, the sum or the resultant of
// three of them or, for a percentage, the change from one to another
bool computed_from(const std::vector<Rounded>& numbers, const Rounded& v, bool percentage) {
    const auto is = [&](double value, double half) { return std::fabs(value - v.value) <= 1.002 * (v.half + half); };
    for (size_t i = 0; i < numbers.size(); ++i)
        for (size_t j = 0; j < numbers.size(); ++j) {
            const Rounded &a = numbers[i], &b = numbers[j];
            if (i == j || !(b.value > 0.0)) continue;
            const double ratio = a.value / b.value, half = (a.half + ratio * b.half) / b.value;
            if (is(ratio, half) || (percentage && is(100.0 * std::fabs(ratio - 1.0), 100.0 * half))) return true;
            if (j < i) continue;
            const double r2 = a.value * a.value + b.value * b.value, d2 = a.value * a.half + b.value * b.half;
            if (is(a.value + b.value, a.half + b.half) || is(std::fabs(a.value - b.value), a.half + b.half) ||
                is(0.5 * (a.value + b.value), 0.5 * (a.half + b.half)) ||
                is(a.value * b.value, a.value * b.half + b.value * a.half) || is(std::sqrt(r2), d2 / std::sqrt(r2)))
                return true;
            for (size_t k = j + 1; k < numbers.size(); ++k) {
                const Rounded& c = numbers[k];
                const double r3 = std::sqrt(r2 + c.value * c.value);
                if (is(r3, (d2 + c.value * c.half) / r3) || is(a.value + b.value + c.value, a.half + b.half + c.half))
                    return true;
            }
        }
    return false;
}

}  // namespace

std::vector<std::string> unknown_numbers(const std::string& answer, const std::string& sources, bool percent,
                                         const std::string& texts) {
    const auto sorted_numbers = [](const std::string& s) {
        std::vector<double> v;
        for (const TextNumber& n : numbers_of(s))
            if (n.value > 0.0) v.push_back(n.value);
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        return v;
    };
    const std::vector<double> known = sorted_numbers(sources), written = sorted_numbers(texts);
    bool celsius = false;
    const std::vector<double> named = named_units(answer, celsius);
    const auto between = [&](double low, double high) {  // a number of the sources
        const auto it = std::lower_bound(known.begin(), known.end(), low);
        return it != known.end() && *it <= high;
    };
    const auto known_number = [&](const TextNumber& n) {
        // the zeros at the end of a whole number may come from rounding
        double zeros = 1.0;
        if (n.step >= 1.0)
            while (zeros < 1e12 && std::fmod(n.value, 10.0 * zeros) == 0.0) zeros *= 10.0;
        const double tolerance = std::max(0.501 * n.step, std::min(0.5 * zeros, 0.02 * n.value)) + 1e-9 * n.value;
        bool found = celsius && (between(273.15 + n.value - tolerance, 273.15 + n.value + tolerance) ||
                                 between(273.15 - n.value - tolerance, 273.15 - n.value + tolerance));
        for (double unit : {1.0, 60.0, 1.0 / 60.0, 2.0, 0.5})  // Hz and rpm, radius and diameter
            for (int p = -9; p <= 9 && !found; ++p) {
                const double f = unit * std::pow(10.0, p);
                found = between((n.value - tolerance) / f, (n.value + tolerance) / f);
            }
        for (double f : named) found = found || between((n.value - tolerance) / f, (n.value + tolerance) / f);
        const auto same = std::lower_bound(written.begin(), written.end(), n.value * (1.0 - 1e-9));
        return found || (same != written.end() && *same <= n.value * (1.0 + 1e-9));
    };
    const std::string text = join_groups(answer, known_number);
    struct Place {
        TextNumber n;
        bool known, percentage;
        int line, table, column;  // table: 0 outside a table
    };
    std::vector<Place> all;
    size_t k = 0;
    int line = 0, table = 0, tables = 0, column = 0;
    const auto row = [&](size_t at) {  // whether the line that begins here belongs to a table
        const size_t first = text.find_first_not_of(" \t", at);
        const bool is = first != std::string::npos && text[first] == '|';
        table = is ? (table > 0 ? table : ++tables) : 0;
        column = 0;
    };
    row(0);
    for (const TextNumber& n : numbers_of(text)) {
        for (; k < n.end; ++k) {
            if (text[k] == '\n') ++line, row(k + 1);
            else if (text[k] == '|') ++column;
        }
        const size_t after = text.find_first_not_of(' ', n.end);
        const bool percentage = after != std::string::npos && text[after] == '%';
        all.push_back({n, known_number(n), percentage, line, table, column});
    }
    std::vector<std::string> out;
    for (size_t i = 0; i < all.size(); ++i) {
        const Place& p = all[i];
        if (p.known || (p.n.value <= 12.0 && p.n.value == std::floor(p.n.value))) continue;
        if (!percent && p.percentage) continue;
        // the numbers in the line, those in the column of the table, and the nearest ones before and behind
        std::vector<Rounded> near[3];
        const auto add = [&](int list, const Place& q) {
            if (!q.known || q.n.value <= 0.0) return;
            for (const Rounded& r : near[list])
                if (r.value == q.n.value) return;
            if (near[list].size() < 40) near[list].push_back({q.n.value, 0.5 * q.n.step});
        };
        for (const Place& q : all) {
            if (q.line == p.line) add(0, q);
            if (p.table > 0 && q.table == p.table && q.column == p.column) add(1, q);
        }
        for (size_t j = i; j-- > 0 && near[2].size() < 6;) add(2, all[j]);
        const size_t before = near[2].size();
        for (size_t j = i + 1; j < all.size() && near[2].size() < before + 3; ++j) add(2, all[j]);
        const Rounded v = {p.n.value, 0.5 * p.n.step};
        bool computed = false;
        for (const auto& list : near) computed = computed || computed_from(list, v, p.percentage);
        if (!computed && std::find(out.begin(), out.end(), p.n.text) == out.end()) out.push_back(p.n.text);
    }
    return out;
}

// ------------------------------------------------------------------------------------------------ results of a run
namespace {

// script of a letter: Latin with its letters for western Europe, Greek, digits and signs are 0, because every language
// uses them in technical texts
int script_of(unsigned long c) {
    const struct { unsigned long first, last; int script; } ranges[] = {
        {0x0100, 0x024F, 1}, {0x1E00, 0x1EFF, 1},                                              // further Latin letters
        {0x0400, 0x052F, 2}, {0x0590, 0x05FF, 3}, {0x0600, 0x077F, 4}, {0x0900, 0x0DFF, 5},    // Cyrillic to India
        {0x0E00, 0x0E7F, 6}, {0x1100, 0x11FF, 7}, {0x3130, 0x318F, 7}, {0xAC00, 0xD7AF, 7},    // Thai, Korean
        {0x3041, 0x30FA, 8}, {0x3400, 0x4DBF, 9}, {0x4E00, 0x9FFF, 9}, {0xF900, 0xFAFF, 9}};   // Japanese, Chinese
    for (const auto& r : ranges)
        if (c >= r.first && c <= r.last) return r.script;
    return 0;
}

// calls f(character, first byte, byte after it) for each character of a text in UTF-8
template <class F>
void each_character(const std::string& s, const F& f) {
    for (size_t i = 0, n; i < s.size(); i += n) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        n = c < 0xC0 ? 1 : c < 0xE0 ? 2 : c < 0xF0 ? 3 : 4;
        unsigned long v = n == 1 ? c : c & (0xFF >> (n + 1));
        for (size_t j = 1; j < n; ++j)
            v = v << 6 | (i + j < s.size() ? static_cast<unsigned char>(s[i + j]) & 0x3F : 0);
        f(v, i, std::min(i + n, s.size()));
    }
}

}  // namespace

namespace {

struct Language {
    const char* name;
    std::set<std::string> words;  // frequent short words, which a text of a few lines contains
};

const std::vector<Language>& languages() {
    static const std::vector<Language> all = {
        {"English", {"the", "of", "and", "with", "is", "are", "at", "from", "to", "this", "that", "what", "which",
                     "how", "for", "by", "does", "it"}},
        {"German", {"der", "die", "das", "und", "ist", "mit", "bei", "von", "den", "dem", "ein", "eine", "auf", "zu",
                    "im", "nicht", "wird", "am", "f\xC3\xBCr"}},
        {"French", {"le", "la", "les", "des", "et", "est", "avec", "pour", "du", "une", "dans", "sur", "au", "aux",
                    "par", "qui"}},
        {"Spanish", {"el", "la", "los", "las", "es", "con", "para", "del", "una", "por", "al", "que", "en"}},
        {"Italian", {"il", "lo", "la", "gli", "che", "della", "di", "sono", "nel", "alla", "del", "una", "con", "per"}},
        {"Portuguese", {"os", "as", "com", "para", "da", "do", "uma", "em", "n\xC3\xA3o", "que"}},
        {"Dutch", {"de", "het", "een", "van", "en", "met", "op", "voor", "bij", "zijn", "is"}}};
    return all;
}

// how many different words of these of each language a text has; a letter beside a digit belongs to a number
std::vector<int> function_words(const std::string& text) {
    std::vector<int> n(languages().size(), 0);
    std::set<std::string> seen;
    std::string word;
    bool number = false;
    for (const char c : text + " ") {
        if (is_letter(c) || (c & 0x80) || is_digit(c)) {
            word += c >= 'A' && c <= 'Z' ? char(c - 'A' + 'a') : c;
            number = number || is_digit(c);
            continue;
        }
        if (!number && seen.insert(word).second)
            for (size_t i = 0; i < n.size(); ++i) n[i] += int(languages()[i].words.count(word));
        word.clear();
        number = false;
    }
    return n;
}

// the language with the most of its words in a text, if they are two or more and more than those of the others; else -1
int language_of(const std::vector<int>& n) {
    const int k = int(std::max_element(n.begin(), n.end()) - n.begin());
    return n[k] >= 2 && std::count(n.begin(), n.end(), n[k]) == 1 ? k : -1;
}

// whether a message names a language: "in English", but not "in English units"
bool names_language(const std::string& words) {
    static const char* const names[] = {
        "english", "korean", "german", "french", "spanish", "italian", "portuguese", "dutch", "chinese", "japanese",
        "russian", "polish", "turkish", "englisch", "deutsch", "koreanisch", "anglais", "fran\xC3\xA7" "ais",
        "ingl\xC3\xA9s", "espa\xC3\xB1ol", "inglese", "italiano",
        // Korean names of English, Korean, German, French, Spanish, Italian, Japanese, Chinese and Russian
        "\xEC\x98\x81\xEC\x96\xB4", "\xEC\x98\x81\xEB\xAC\xB8", "\xED\x95\x9C\xEA\xB5\xAD\xEC\x96\xB4",
        "\xED\x95\x9C\xEA\xB8\x80", "\xEA\xB5\xAD\xEB\xAC\xB8", "\xEB\x8F\x85\xEC\x9D\xBC\xEC\x96\xB4",
        "\xED\x94\x84\xEB\x9E\x91\xEC\x8A\xA4\xEC\x96\xB4", "\xEB\xB6\x88\xEC\x96\xB4",
        "\xEC\x8A\xA4\xED\x8E\x98\xEC\x9D\xB8\xEC\x96\xB4",
        "\xEC\x9D\xB4\xED\x83\x88\xEB\xA6\xAC\xEC\x95\x84\xEC\x96\xB4", "\xEC\x9D\xBC\xEB\xB3\xB8\xEC\x96\xB4",
        "\xEC\x9D\xBC\xEC\x96\xB4", "\xEC\xA4\x91\xEA\xB5\xAD\xEC\x96\xB4",
        "\xEB\x9F\xAC\xEC\x8B\x9C\xEC\x95\x84\xEC\x96\xB4",
        // Japanese and Chinese ones
        "\xE8\x8B\xB1\xE8\xAA\x9E", "\xE8\x8B\xB1\xE6\x96\x87", "\xE6\x97\xA5\xE6\x9C\xAC\xE8\xAA\x9E",
        "\xE4\xB8\xAD\xE6\x96\x87", "\xE9\x9F\x93\xE5\x9B\xBD\xE8\xAA\x9E"};
    std::string s = words;
    for (char& c : s) c = c >= 'A' && c <= 'Z' ? char(c - 'A' + 'a') : c;
    for (const char* name : names)
        for (size_t k = 0, n = std::strlen(name); (k = s.find(name, k)) != std::string::npos; k += n) {
            const size_t behind = s.find_first_not_of(" -", k + n);
            if (behind == std::string::npos || s.compare(behind, 4, "unit") != 0) return true;
        }
    return false;
}

// how a text is written: script 0 for Latin letters, then with the language if its words show it, else -1
struct Writing {
    int script = 0, language = -1;
    bool seen() const { return script > 0 || language >= 0; }
};
Writing writing_of(const std::string& s) {
    int letters[10] = {0}, latin = 0;
    each_character(s, [&](unsigned long c, size_t, size_t) {
        ++letters[script_of(c)];
        latin += c < 0x80 && is_letter(char(c));
    });
    Writing w;
    w.language = language_of(function_words(s));
    int main = 2;  // the further Latin letters show no other script
    for (int k = 3; k < 10; ++k)
        if (letters[k] > letters[main]) main = k;
    // a sentence with Latin letters can hold a name in another script
    if (letters[main] > (latin > 0 ? 5 : 1) && !(w.language >= 0 && latin > 2 * letters[main])) {
        w.script = main;
        w.language = -1;
    }
    return w;
}
// whether a text has words, and not only numbers, units and symbols
bool has_words(const std::string& s) {
    int n = 0;
    std::string word;
    for (const char c : s + " ") {
        if (is_letter(c) || is_digit(c) || (c & 0x80)) {
            word += c;
            continue;
        }
        n += word.size() > 2 && word != "rpm" && word != "deg" && word != "rad" && word != "GPa" && word != "MPa" &&
             word != "kPa" && word.find_first_of("0123456789") == std::string::npos;
        word.clear();
    }
    return n > 1;
}

}  // namespace

std::string check_language(const std::string& answer, const std::string& words, const std::string& last) {
    if (names_language(words)) return "";
    int own[10] = {0}, used[10] = {0};
    each_character(words, [&](unsigned long c, size_t, size_t) { ++own[script_of(c)]; });
    own[9] += own[8];  // Japanese is written with both
    Writing user = writing_of(last);
    bool latin_too = false;  // the last message has Latin words of which the language cannot be seen
    if (!user.seen()) {
        user = writing_of(words);
        latin_too = has_words(last);
    }
    if (user.script == 0 && user.language < 0) ++own[1];  // a language that is not known here can have such letters
    std::vector<std::string> foreign;
    std::string word;
    bool bad = false;
    int latin = 0;  // letters of a Latin word that stands behind a Korean letter without a space
    bool small = false;
    const auto end = [&] {
        if (bad && std::find(foreign.begin(), foreign.end(), word) == foreign.end()) foreign.push_back(word);
        word.clear();
        bad = false;
        latin = 0;
    };
    each_character(answer, [&](unsigned long c, size_t a, size_t b) {
        const int s = script_of(c);
        ++used[s];
        if (s == 0 && !(c < 0x80 ? is_letter(char(c)) : c >= 0xC0 && c < 0x400 && c != 0xD7 && c != 0xF7)) return end();
        const bool letter = c < 0x80;
        small = letter && latin > 1 ? small || (c >= 'a' && c <= 'z') : letter && c >= 'a' && c <= 'z';
        latin = s == 7 ? 1 : letter && latin > 0 ? latin + 1 : 0;
        word.append(answer, a, b - a);
        const bool name = s == 1 && word[0] >= 'A' && word[0] <= 'Z';  // of a person
        bad = bad || (s != 0 && own[s] == 0 && !name) || (latin > 4 && small);
    });
    end();
    const bool japanese = user.script == 8 || user.script == 9;
    if (user.script != 0 && (japanese ? used[8] + used[9] : used[user.script]) == 0)
        return has_words(answer) && !latin_too ? "is not in the language of the user" : "";
    if (user.language >= 0) {
        const std::vector<int> n = function_words(answer);
        const Writing here = writing_of(answer);
        const char* const own_name = languages()[size_t(user.language)].name;
        if (here.script != 0) return std::string("is not in ") + own_name + ", the language of the user";
        if (here.language >= 0 && here.language != user.language &&
            4 * n[size_t(user.language)] <= n[size_t(here.language)])
            return std::string("is in ") + languages()[size_t(here.language)].name + ", and the user writes " +
                   own_name;
    }
    if (foreign.empty()) return "";
    if (foreign.size() > 8) foreign.resize(8);
    return "has words of another language: " + joined(foreign);
}

std::string check_labels(const std::string& labels, const std::string& words) {
    const std::string remark = check_language(labels, words);
    if (!remark.empty() || names_language(words)) return remark;
    static const std::set<std::string> english = {"of", "the", "at", "and", "with", "from", "for"};
    std::vector<std::string> foreign;
    for (size_t k = 0, e; k < labels.size(); k = e + 1) {
        e = std::min(labels.find('\n', k), labels.size());
        const std::string line = labels.substr(k, e - k);
        bool other = false;  // letters that are not Latin
        each_character(line, [&](unsigned long c, size_t, size_t) { other = other || script_of(c) != 0; });
        if (!other) continue;
        int depth = 0;  // a translation in parentheses is right
        std::string word;
        for (const char c : line + " ") {
            if (is_letter(c) || (c & 0x80)) {
                word += c;
                continue;
            }
            if (depth == 0 && english.count(word) && std::find(foreign.begin(), foreign.end(), word) == foreign.end())
                foreign.push_back(word);
            depth += c == '(' ? 1 : c == ')' ? -1 : 0;
            word.clear();
        }
    }
    return foreign.empty() ? "" : "has words of another language: " + joined(foreign);
}

std::string check_title(const std::string& title, const std::string& words) {
    const std::string remark = check_language(title, words);
    if (!remark.empty() || names_language(words)) return remark;
    static const std::map<std::string, const char*> marked = {
        {"und", "German"},  {"mit", "German"},  {"bei", "German"},  {"auf", "German"}, {"f\xC3\xBCr", "German"},
        {"fuer", "German"}, {"avec", "French"}, {"pour", "French"}, {"dans", "French"}, {"para", "Spanish"},
        {"della", "Italian"}, {"het", "Dutch"}, {"voor", "Dutch"}};
    const int user = language_of(function_words(words));
    if (user < 0 || function_words(title)[size_t(user)] > 0) return "";
    std::string word;
    for (const char c : title + " ") {
        if (is_letter(c) || (c & 0x80)) {
            word += c >= 'A' && c <= 'Z' ? char(c - 'A' + 'a') : c;
            continue;
        }
        const auto m = marked.find(word);
        if (m != marked.end() && std::string(m->second) != languages()[size_t(user)].name)
            return std::string("is in ") + m->second + ", and the user writes " + languages()[size_t(user)].name;
        word.clear();
    }
    return "";
}

std::string without_foreign_comments(const std::string& deck, const std::string& words) {
    std::string o;
    for (size_t k = 0, e; k < deck.size(); k = e) {
        e = std::min(deck.find('\n', k), deck.size() - 1) + 1;
        std::string line = deck.substr(k, e - k);
        size_t c = 0;  // position of the comment
        for (bool quoted = false; c < line.size() && (quoted || line[c] != '!'); ++c) quoted ^= line[c] == '"';
        bool mark = false;  // the texts of the marks are checked with the title
        for (const char* m : {"USER", "ASSUMED", "SETTING"}) mark = mark || line.find(m, c) != std::string::npos;
        if (c < line.size() && !mark && starts_with(check_language(line.substr(c), words), "has words")) {
            const std::string before = line.substr(0, c);
            const bool alone = before.find_first_not_of(" \t") == std::string::npos;
            line = alone ? before + "!\n" : before.substr(0, before.find_last_not_of(" \t") + 1) + "\n";
        }
        o += line;
    }
    return o;
}

namespace {

struct Unit {
    std::string name;
    double factor = 1.0;
};

// unit of a sensor or of a column of an engine analysis, with its factor: speeds of spools in rpm, the others as in the
// file
Unit unit_of_quantity(const std::string& c) {
    static const std::map<std::string, const char*> names = {
        {"altitude", "m"},           {"temperature_offset", "K"},  {"fuel_flow", "kg/s"},
        {"air_flow", "kg/s"},        {"flight_speed", "m/s"},      {"true_airspeed", "m/s"},
        {"equivalent_airspeed", "m/s"}, {"speed_of_sound", "m/s"}, {"induced_velocity", "m/s"},
        {"inflow", "m/s"},           {"net_thrust", "N"},          {"gross_thrust", "N"},
        {"thrust", "N"},             {"torque", "N m"},            {"power", "W"},
        {"ambient_pressure", "Pa"},  {"ambient_temperature", "K"}, {"inlet_total_pressure", "Pa"},
        {"inlet_total_temperature", "K"}, {"total_pressure", "Pa"}, {"total_temperature", "K"},
        {"inlet_temperature", "K"},  {"dynamic_pressure", "Pa"},   {"density", "kg/m^3"},
        {"pressure", "Pa"},          {"temperature", "K"},         {"pitch", "rad"},
        {"corrected_flow", "kg/s"},
        {"kinetic", "J"},            {"strain", "J"},              {"gravity", "J"}};
    static const std::vector<std::pair<const char*, const char*>> of_spools = {
        {"rpm_", "rpm"}, {"torque_", "N m"}, {"coupling_", "N m"}, {"power_", "W"},
        {"total_pressure_", "Pa"}, {"total_temperature_", "K"}};
    static const std::map<std::string, const char*> vectors = {
        {"u", "m"}, {"x", "m"}, {"d", "m"}, {"v", "m/s"}, {"r", "rad"}, {"phi", "rad"},
        {"F", "N"}, {"f", "N"}, {"M", "N m"}, {"m", "N m"}, {"L", "kg m/s"}, {"H", "kg m^2/s"},
        {"p", "kg m/s"}, {"h", "kg m^2/s"}};
    static const std::map<std::string, const char*> of_sensors = {
        {"force", "N"}, {"axial_force", "N"}, {"normal", "N"}, {"friction", "N"}, {"dT", "N"}, {"dQ", "N m"},
        {"delta_t", "m"}, {"delta_n", "m"}, {"delta_n_back", "m"}, {"r", "m"}, {"angle", "rad"}, {"theta_m", "rad"},
        {"alpha", "rad"}, {"va", "m/s"}, {"vt", "m/s"}, {"circulation", "m^2/s"}};
    const size_t dot = c.find('.');
    const std::string q = dot == std::string::npos ? c : c.substr(dot + 1);
    const bool sensor = dot != std::string::npos;
    const auto numbered = [&](size_t at) {
        return at < q.size() && q.find_first_not_of("0123456789", at) == std::string::npos;
    };
    if (!sensor && starts_with(q, "speed_") && numbered(6)) return {"rpm", 30.0 / PI};
    if (sensor && q == "corrected_speed") return {"rpm", 30.0 / PI};
    const auto name = names.find(q);
    if (name != names.end()) return {name->second, 1.0};
    for (const auto& s : of_spools)
        if (starts_with(q, s.first) && (sensor || numbered(std::strlen(s.first)))) return {s.second, 1.0};
    if (!sensor) return {"", 1.0};
    if (starts_with(q, "speed_")) return {"rad/s", 1.0};
    const auto component = of_sensors.find(q);
    if (component != of_sensors.end()) return {component->second, 1.0};
    const auto vector = q.empty() || !numbered(q.size() - 1) ? vectors.end() : vectors.find(q.substr(0, q.size() - 1));
    return {vector != vectors.end() ? vector->second : "", 1.0};
}

// unit in which a column is given to the model
Unit unit_of(const std::string& c) {
    static const std::set<std::string> speeds = {"speed", "speed_from", "speed_to", "critical_speed", "lowest",
                                                 "highest", "refined_speed", "spin_speed"};
    static const std::set<std::string> lengths = {"clearance", "margin", "relative_max", "amplitude_max", "bow_peak",
                                                  "bow_low", "bow_high", "bow"};
    if (speeds.count(c) || ends_with(c, ".w1") || ends_with(c, ".w2") || ends_with(c, ".w3"))
        return {"rpm", 30.0 / PI};
    if (c == "frequency") return {"Hz", 0.5 / PI};
    if (c == "frequency_hz") return {"Hz", 1.0};
    if (c == "time") return {"s", 1.0};
    if (lengths.count(c) || starts_with(c, "amplitude.") || starts_with(c, "D:") || starts_with(c, "R:"))
        return {"um", 1e6};
    if (starts_with(c, "F:") || starts_with(c, "L:") || starts_with(c, "N:")) return {"N", 1.0};
    if (starts_with(c, "M:")) return {"N m", 1.0};
    if (c == "unbalance") return {"g mm", 1e6};
    return unit_of_quantity(c);
}
// unit of a quantity of an operating point, whose column begins with the name of the point: START_fuel_flow. These
// names are parameters of the deck, so all values are those of the file, also the speeds
Unit unit_of_point(const std::string& c) {
    for (size_t i = 0; i < c.size(); ++i) {
        const std::string q = c.substr(i);
        if (q == "speed" || q == "corrected_speed" ||
            (starts_with(q, "speed_") && q.find_first_not_of("0123456789", 6) == std::string::npos))
            return {"rad/s", 1.0};
        const Unit u = unit_of_quantity(q);
        if (!u.name.empty()) return u;
        i = std::min(c.find('_', i), c.size());
    }
    return {"", 1.0};
}
bool of_points(const Table& t) { return t.name == "points" || t.name == "trim"; }

// Unit of the speed, the torque or the power of a spool. An engine model gives its spools any names, and the three
// quantities stand in the same table: speed_HP, torque_HP and power_HP in an engine analysis, GO_speed_HP, GO_torque_HP
// and GO_power_HP at the operating point GO
Unit unit_of_spool(const Table& t, const std::string& c, const Unit& speed) {
    for (const char* q : {"speed_", "torque_", "power_"})
        for (size_t at = c.find(q); at != std::string::npos; at = c.find(q, at + 1)) {
            const std::string point = c.substr(0, at), spool = c.substr(at + std::strlen(q));
            if ((at == 0 || (of_points(t) && c[at - 1] == '_')) && t.find(point + "speed_" + spool) >= 0 &&
                t.find(point + "torque_" + spool) >= 0 && t.find(point + "power_" + spool) >= 0)
                return *q == 's' ? speed : Unit{*q == 't' ? "N m" : "W", 1.0};
        }
    return {"", 1.0};
}

// Unit of a column of a table. The speed of a rotary load or a governor and the air speed of a wing station have the
// same name, and the other columns of the sensor tell them apart
Unit unit_in(const Table& t, const std::string& c) {
    const Unit of_spool = unit_of_spool(t, c, of_points(t) ? Unit{"rad/s", 1.0} : Unit{"rpm", 30.0 / PI});
    if (!of_spool.name.empty()) return of_spool;
    if (of_points(t)) return unit_of_point(c);
    const bool speed = ends_with(c, ".speed"), error = ends_with(c, ".error");
    if (!speed && !error) return unit_of(c);
    const std::string sensor = c.substr(0, c.size() - 5);
    const auto has = [&](const char* component) { return t.find(sensor + component) >= 0; };
    if (speed && has("mach")) return {"m/s", 1.0};
    if ((speed && has("torque")) || has("command") || has("integral") || has(speed ? "error" : "speed"))
        return {"rpm", 30.0 / PI};
    return {"", 1.0};
}
// factor of a unit as an expression of a deck, the values of the column being in the unit from
std::string factor_text(double factor, const std::string& from) {
    const auto equal = [&](double f) { return std::fabs(factor / f - 1.0) < 1e-9; };
    if (from == "rad/s" && equal(30.0 / PI)) return "1 / RPM";
    if (from == "rad" && equal(180.0 / PI)) return "1 / DEG";
    if (from == "rad/s" && equal(0.5 / PI)) return "1 / (2 * PI)";
    const int k = int(std::lround(std::log10(factor)));
    return std::abs(k) > 2 && equal(std::pow(10.0, k)) ? "1e" + std::to_string(k) : number(factor);
}
std::string heading(const Table& t, size_t column) {
    const Table::Column& c = t.columns[column];
    const Unit u = unit_in(t, c.name);
    return !c.numeric || u.name.empty() ? c.name : c.name + " [" + u.name + "]";
}
std::string value_text(double v, const Unit& u) {
    return std::isfinite(v) ? number(v * u.factor) + (u.name.empty() ? "" : " " + u.name) : "none";
}

std::string cell(const Table& t, size_t row, size_t column) {
    const Table::Column& c = t.columns[column];
    if (!c.numeric) return c.text[row];
    if (!std::isfinite(c.values[row])) return "";
    if (c.name == "amplitude" || c.name == "refined_amplitude" || c.name == "maximum") {  // of the output of the row
        const int o = t.find("output");
        if (o >= 0 && !t.columns[size_t(o)].numeric) return value_text(c.values[row], unit_of(t.columns[size_t(
            o)].text[row]));
    }
    return number(c.values[row] * unit_in(t, c.name).factor);
}

std::string rows_text(const Table& t, const std::vector<size_t>& columns, const std::vector<size_t>& rows) {
    std::string o;
    for (size_t c : columns) o += (o.empty() ? "" : " | ") + heading(t, c);
    o += "\n";
    for (size_t r : rows) {
        std::string line;
        for (size_t i = 0; i < columns.size(); ++i) line += (i ? " | " : "") + cell(t, r, columns[i]);
        o += line + "\n";
    }
    return o;
}
std::vector<size_t> counted(size_t n) {
    std::vector<size_t> v(n);
    for (size_t i = 0; i < n; ++i) v[i] = i;
    return v;
}
// the quantities of one row by their names, with rpm beside rad/s and degrees beside rad
std::string quantities_text(const Table& t, size_t row) {
    std::string o;
    for (size_t j = 0; j < t.columns.size(); ++j) {
        const Table::Column& c = t.columns[j];
        const Unit u = unit_in(t, c.name);
        o += (j ? ", " : "") + c.name + " = " + (c.numeric ? value_text(c.values[row], u) : c.text[row]);
        if (!c.numeric || !std::isfinite(c.values[row])) continue;
        if (u.name == "rad/s") o += " (" + number(c.values[row] * 30.0 / PI) + " rpm)";
        if (u.name == "rad") o += " (" + number(c.values[row] * 180.0 / PI) + " deg)";
    }
    return o + "\n";
}
// at most n of the rows, equally spaced, with the first and the last one
std::vector<size_t> thinned(const std::vector<size_t>& rows, size_t n) {
    if (rows.size() <= n) return rows;
    std::vector<size_t> o;
    for (size_t i = 0; i < n; ++i) o.push_back(rows[i * (rows.size() - 1) / (n - 1)]);
    return o;
}

// indices of the smallest and of the largest value of c in the rows; both are t.rows without a finite value
std::pair<size_t, size_t> range_of(const Table& t, const Table::Column& c, size_t begin, size_t end) {
    size_t lo = t.rows, hi = t.rows;
    for (size_t i = begin; i < end; ++i) {
        if (!std::isfinite(c.values[i])) continue;
        if (lo == t.rows || c.values[i] < c.values[lo]) lo = i;
        if (hi == t.rows || c.values[i] > c.values[hi]) hi = i;
    }
    return {lo, hi};
}
// Rows of a time history, begin to end, as the ranges of the values in n parts of the time. Single rows at equal
// distances would show an oscillation with a wrong period.
std::string parts_text(const Table& t, const std::vector<size_t>& columns, size_t begin, size_t end, size_t n) {
    std::string o = "smallest and largest values in " + std::to_string(n) + " parts of the time:\n";
    for (size_t c : columns) o += (o.back() == '\n' ? "" : " | ") + heading(t, c);
    o += "\n";
    for (size_t k = 0; k < n; ++k) {
        const size_t a = begin + k * (end - begin) / n, b = begin + (k + 1) * (end - begin) / n;
        std::string line = cell(t, a, columns[0]) + " to " + cell(t, b - 1, columns[0]);
        for (size_t j = 1; j < columns.size(); ++j) {
            const auto r = range_of(t, t.columns[columns[j]], a, b);
            line += r.first == t.rows ? std::string(" | -")
                                      : " | " + cell(t, r.first, columns[j]) + " to " + cell(t, r.second, columns[j]);
        }
        o += line + "\n";
    }
    return o;
}

// name of the parameter that a parameter study varies: the first column of the result files; empty without a study
std::string study_of(const std::string& folder) {
    std::string s;
    try {
        s = file_text(folder + "/log.txt");
    } catch (const std::exception&) {
        return "";
    }
    const std::string mark = "== parameter study: ";
    const size_t a = s.find(mark), e = a == std::string::npos ? a : s.find(" = ", a);
    return e == std::string::npos ? "" : s.substr(a + mark.size(), e - a - mark.size());
}
// a text for each value of a parameter study, for fewer values if it becomes longer than limit. text(table, room) has
// approximately room bytes for one value
template <class F>
std::string for_each_value(const std::vector<StudyPart>& parts, const std::string& parameter, size_t limit, F text) {
    for (size_t n = std::min<size_t>(parts.size(), 12);; --n) {
        const std::vector<size_t> shown = thinned(counted(parts.size()), std::max<size_t>(n, 2));
        std::string o;
        for (size_t k : shown)
            o += parameter + " = " + number(parts[k].value) + ":\n" + text(parts[k].table, limit / shown.size());
        if (n > 2 && o.size() > limit) continue;
        if (shown.size() < parts.size())
            o += std::to_string(shown.size()) + " of the " + std::to_string(parts.size()) + " values of " + parameter +
                 " are shown; read_results with from and to gives the rows of the others\n";
        return o;
    }
}

// frequencies of the branches of a Campbell diagram at a few speeds
const char* const CAMPBELL_HEAD =
    "whirl frequencies of the modes [Hz], F forward, B backward, U unstable, (damping ratio), without the modes that "
    "do not oscillate:\n";
std::string campbell_text(const Table& t, size_t speeds) {
    const auto *w = t.numbers("speed"), *hz = t.numbers("frequency_hz"), *branch = t.numbers("branch"),
               *whirl = t.numbers("whirl"), *damping = t.numbers("damping_ratio");
    if (!w || !hz || !branch || !whirl || !damping) return "";
    std::vector<size_t> starts;  // first row of each speed
    for (size_t i = 0; i < t.rows; ++i)
        if (i == 0 || (*w)[i] != (*w)[i - 1]) starts.push_back(i);
    std::string o;
    for (size_t s : thinned(starts, speeds)) {
        o += number((*w)[s] * 30.0 / PI) + " rpm:";
        int n = 0;
        for (size_t i = s; i < t.rows && (*w)[i] == (*w)[s] && n < 8; ++i) {
            if ((*damping)[i] > 0.95) continue;
            ++n;
            // the eigenvalues have errors of this size, of either sign, in a model without damping
            const double ratio = std::fabs((*damping)[i]) < 1e-6 ? 0.0 : (*damping)[i];
            o += " " + number((*hz)[i], 5) + ((*whirl)[i] > 0.0 ? "F" : "B") + (ratio < 0.0 ? "U" : "") + " (" +
                 number(ratio, 2) + ")";
        }
        o += "\n";
    }
    return o;
}

// largest and smallest values of the columns against the first one, in approximately limit bytes
std::string extremes_text(const Table& t, size_t limit = 2600) {
    if (!t.columns[0].numeric || t.rows < 2) return "";
    // a frequency response has one speed: it is read against its second column, the frequency
    const std::vector<double>& first = t.columns[0].values;
    const bool constant = std::all_of(first.begin(), first.end(), [&](double v) { return v == first[0]; });
    const int f = constant ? t.find("frequency") : -1;
    const Table::Column& x = t.columns[f > 0 && t.columns[size_t(f)].numeric ? size_t(f) : 0];
    const Unit ux = unit_in(t, x.name);
    const bool time = x.name == "time", history = time && t.find("speed") > 0;
    const Table::Column* at = history ? &t.columns[size_t(t.find("speed"))] : &x;  // a run-up is read against speed
    const Unit ua = unit_in(t, at->name);
    std::string o = std::to_string(t.rows) + " rows, ";
    if (&x != &t.columns[0]) o += t.columns[0].name + " " + value_text(first[0], unit_of(t.columns[0].name)) + ", ";
    o += x.name + " " + value_text(x.values.front(), ux) + " to " + value_text(x.values.back(), ux) + "\n";
    const auto place = [&](const Table::Column& c) {  // of the largest value
        size_t hi = t.rows;
        for (size_t i = 0; i < t.rows; ++i)
            if (std::isfinite(c.values[i]) && (hi == t.rows || c.values[i] > c.values[hi])) hi = i;
        return hi;
    };
    bool orbits = false;
    for (const Table::Column& c : t.columns)
        orbits = orbits || ends_with(c.name, ".major") || ends_with(c.name, ".max");
    int left = 0;
    for (size_t j = 1; j < t.columns.size(); ++j) {
        const Table::Column& c = t.columns[j];
        if (!c.numeric || c.name == "frequency" || c.name == "angle" || starts_with(c.name, "speed") ||
            starts_with(c.name, "angle.")) continue;
        if (orbits && !ends_with(c.name, ".major") && !ends_with(c.name, ".max") && !ends_with(c.name, ".min") &&
            !ends_with(c.name, ".contact")) continue;
        if (o.size() > limit) {
            ++left;
            continue;
        }
        const size_t hi = place(c);
        if (hi == t.rows) continue;
        size_t lo = hi;
        for (size_t i = 0; i < t.rows; ++i)
            if (std::isfinite(c.values[i]) && c.values[i] < c.values[lo]) lo = i;
        const Unit u = unit_in(t, c.name);
        o += c.name + ": largest " + value_text(c.values[hi], u) + " at " + value_text(at->values[hi], ua);
        if (!orbits) {
            o += ", smallest " + value_text(c.values[lo], u) + " at " + value_text(at->values[lo], ua);
            if (time) o += ", at the end " + value_text(c.values.back(), u);
            const auto last = range_of(t, c, t.rows - t.rows / 4, t.rows);
            if (time && !history && t.rows >= 40 && last.first < t.rows)
                o += ", in the last quarter of the time " + number(c.values[last.first] * u.factor) + " to " +
                     value_text(c.values[last.second], u);
        }
        if (ends_with(c.name, ".major")) {  // amplitudes in the two directions, if the orbit is not a circle
            const std::string name = c.name.substr(0, c.name.size() - 6);
            const int y = t.find(name + ".y_amplitude"), z = t.find(name + ".z_amplitude");
            if (y > 0 && z > 0) {
                const Table::Column &cy = t.columns[size_t(y)], &cz = t.columns[size_t(z)];
                const size_t iy = place(cy), iz = place(cz);
                const double top = c.values[hi];
                if (iy < t.rows && iz < t.rows &&
                    std::max(std::fabs(cy.values[iy] - top), std::fabs(cz.values[iz] - top)) > 0.01 * top)
                    o += "; along y " + value_text(cy.values[iy], u) + " at " + value_text(at->values[iy], ua) +
                         ", along z " + value_text(cz.values[iz], u) + " at " + value_text(at->values[iz], ua);
            }
        }
        o += "\n";
    }
    if (left > 0) o += "and " + std::to_string(left) + " more columns\n";
    return o;
}

// the ranges of the speed in which the rotor is unstable, one line for each value of a parameter study
std::string stability_text(const Table& t) {
    const auto *w = t.numbers("speed"), *hz = t.numbers("frequency_hz"), *whirl = t.numbers("whirl"),
               *change = t.numbers("change"), *zeta = t.numbers("lowest_damping_ratio"),
               *weak = t.numbers("almost_undamped");
    if (!w || !hz || !whirl || !change) return "";
    const auto mode = [&](size_t i) {
        return number((*hz)[i], 5) + " Hz " + ((*whirl)[i] > 0.0 ? "forward" : "backward");
    };
    const auto ratio = [&](size_t i) { return zeta ? "lowest damping ratio " + number((*zeta)[i], 2) : ""; };
    const size_t values = size_t(t.find("speed"));  // the columns before it hold the values of the study
    const auto rpm = [&](size_t i) { return number((*w)[i] * 30.0 / PI) + " rpm"; };
    std::string o;
    for (size_t i = 0, end; i < t.rows; i = end) {
        std::string head;
        for (size_t j = 0; j < values; ++j) head += (j ? ", " : "") + t.columns[j].name + " = " + t.cell(i, j);
        std::vector<size_t> rows;
        for (end = i; end < t.rows; ++end) {
            bool same = true;
            for (size_t j = 0; j < values; ++j) same = same && t.cell(end, j) == t.cell(i, j);
            if (!same) break;
            rows.push_back(end);
        }
        std::stable_sort(rows.begin(), rows.end(), [&](size_t a, size_t b) {
            return (*w)[a] != (*w)[b] ? (*w)[a] < (*w)[b] : (*change)[a] >= 0.0 && (*change)[b] < 0.0;
        });
        std::string ranges, modes, almost;  // almost: the modes with a very weak instability
        int unstable = 0;    // modes at the present speed
        bool stable = false;  // at some speed
        bool enters = false;  // a mode that the list does not have at lower speeds
        for (size_t r : rows) {
            if (weak && (*weak)[r] > 0.0) {
                if ((*change)[r] >= 0.0)
                    almost += (almost.empty() ? "" : ", ") + mode(r) + " from " + rpm(r) + " (" + ratio(r) + ")";
                continue;
            }
            stable = stable || (unstable == 0 && (*change)[r] > 0.0);
            if ((*change)[r] < 0.0) {
                if (unstable > 0 && --unstable == 0) ranges += " to " + rpm(r), stable = true;
                continue;
            }
            if (unstable++ == 0)
                ranges += (ranges.empty() ? " from " : " and from ") + rpm(r) +
                          ((*change)[r] == 0.0   ? " (the first speed)"
                           : (*change)[r] == 2.0 ? " (the first speed at which the list has this mode)"
                                                 : "");
            enters = enters || (*change)[r] == 2.0;
            modes += (modes.empty() ? "" : ", ") + mode(r) + (zeta ? " (" + ratio(r) + ")" : "");
        }
        if (unstable > 0) ranges += " up to the last speed of the analysis";
        o += head.empty() ? "The rotor" : head + ": the rotor";
        if (modes.empty()) o += " is stable at all speeds of the analysis";
        else
            o += " is unstable" + (enters   ? ranges + ". At lower speeds the list does not have this mode, so nothing "
                                                       "is known about its stability there (increase "
                                                       "@MAXIMUM_FREQUENCY)"
                                   : stable ? ranges + ", stable at the other speeds"
                                            : std::string(" at all speeds of the analysis")) +
                 ". Unstable modes: " + modes;
        if (!almost.empty())
            o += ". Not counted: " + almost + ". This instability is very weak: the damping of the shaft material, "
                 "which the model leaves out, can be of this size and stabilizes a mode with a frequency above the "
                 "speeds of the shafts";
        o += "\n";
    }
    if (values > 0) o += "A value of the study without a line has no unstable mode at any speed of the analysis.\n";
    return o;
}

// The quantities of the operating points or of the last iteration of a trim. In a parameter study the points can
// depend on the parameter: then also the quantities that change, against it
std::string points_text(const Table& t, const std::vector<StudyPart>& parts, const std::string& parameter) {
    if (t.rows == 0) return "no rows\n";
    if (parts.size() < 2 || t.name != "points") return quantities_text(t, t.rows - 1);
    std::vector<size_t> changing = {0};
    for (size_t j = 1; j < t.columns.size(); ++j) {
        const Table::Column& c = t.columns[j];
        bool same = true;
        for (size_t i = 1; i < t.rows; ++i) same = same && t.cell(i, j, 12) == t.cell(0, j, 12);
        if (!same && c.numeric) changing.push_back(j);
    }
    if (changing.size() < 2) return "for all values of " + parameter + ": " + quantities_text(parts[0].table, 0);
    std::string o = "for the last value of " + parameter + ": " + quantities_text(t, t.rows - 1);
    const size_t n = changing.size() - 1;
    if (n > 12) changing.resize(13);
    o += std::to_string(n) + " quantities change with " + parameter +
         (n > 12 ? "; the first 12, and the others with read_results and their names:\n" : ":\n");
    return o + rows_text(t, changing, thinned(counted(t.rows), 12));
}

// order in which the files of a run are shown
int rank_of(const std::string& name) {
    static const std::vector<std::string> order = {
        "_critical_speeds", "_crossings", "_shaft_crossings", "_stability", "_peaks", "_eigenvalues", "_modes",
        "_summary", "_margins", "_restart", "_run", "_campbell", "_total", "_curves", "_runup"};
    if (name == "results") return -4;
    if (name == "points") return -3;
    if (name == "trim") return -2;
    for (size_t i = 0; i < order.size(); ++i)
        if (ends_with(name, order[i])) return int(i);
    for (const char* tail : {"_history", "_shapes", "_nodes", "_maxima", "_segments", "_disks", "_links", "_bodies",
                             "_elements", "_bow", "_field", "_wake", "_samples", "_percentiles", "_static", "_band",
                             "_runs", "_ranges", "_sensitivity", "_statistics"})
        if (ends_with(name, tail)) return 200;
    return 100;
}

}  // namespace

// amplitudes of the outputs that a file gives by real and imaginary parts, as further columns: D:DISK.z_amplitude
static Table with_amplitudes(Table t) {
    for (size_t j = 0, n = t.columns.size(); j < n; ++j) {
        const std::string name = t.columns[j].name;
        if (!ends_with(name, "_re")) continue;
        const std::string base = name.substr(0, name.size() - 3);
        const std::vector<double>*re = t.numbers(name), *im = t.numbers(base + "_im");
        if (!re || !im) continue;
        Table::Column c;
        c.name = base + "_amplitude";
        for (size_t i = 0; i < t.rows; ++i) c.values.push_back(std::hypot((*re)[i], (*im)[i]));
        t.columns.push_back(c);
    }
    return t;
}

// the named results: one line for each, and for those of a parameter study a table with a row for each value
static std::string named_results(const Table& t, const std::string& study) {
    const int n = t.find("name"), v = t.find("value"), u = t.find("unit"), l = t.find("label");
    const std::vector<double>* p = study.empty() || t.columns[0].name != study ? nullptr : t.numbers(study);
    if (n < 0 || v < 0 || u < 0 || l < 0) return "";
    std::string o, labels;
    std::vector<std::string> names;               // of the results with a value for each value of the parameter
    std::vector<double> at;                       // values of the parameter
    std::map<std::string, std::string> cells;     // by the name and the number of the value of the parameter
    const auto several = [&](const std::string& name) {
        int rows = 0;
        for (size_t i = 0; i < t.rows; ++i) rows += t.cell(i, size_t(n)) == name ? 1 : 0;
        return rows > 1;
    };
    for (size_t i = 0; i < t.rows; ++i) {
        const std::string name = t.cell(i, size_t(n)), unit = t.cell(i, size_t(u));
        const std::string label = t.cell(i, size_t(l)), value = t.cell(i, size_t(v));
        if (!p || !several(name)) {
            o += name + " = " + (value.empty() ? "none" : value) + " " + unit + " (" + label +
                 (p && std::isfinite((*p)[i]) ? ", " + study + " = " + number((*p)[i]) : "") + ")\n";
            continue;
        }
        if (std::find(names.begin(), names.end(), name) == names.end()) {
            names.push_back(name);
            labels += " | " + name + (unit.empty() ? "" : " [" + unit + "]");
        }
        if (std::find(at.begin(), at.end(), (*p)[i]) == at.end()) at.push_back((*p)[i]);
        cells[name + " " + number((*p)[i], 15)] = value;
    }
    if (names.empty()) return o;
    o += study + labels + "\n";
    for (double x : at) {
        o += number(x);
        for (const std::string& name : names) o += " | " + cells[name + " " + number(x, 15)];
        o += "\n";
    }
    return o;
}

std::string wrong_scale(const deck::ResultInfo& r, const Table* t) {
    if (r.reaching || r.unit.empty()) return "";
    const Unit u = t ? unit_in(*t, r.column) : unit_of(r.column);
    const double needed = u.name.empty() ? 0.0 : u.factor * factor_between(u.name, r.unit), given = std::fabs(r.scale);
    if (!(needed > 0.0) || !(given > 0.0)) return "";
    const auto equal = [](double a, double b) { return std::fabs(a / b - 1.0) < 2e-3; };
    // no conversion, or a factor that differs from the right one by the factor of a unit. Another one, such as a gear
    // ratio or a number of blades, can be meant
    bool wrong = equal(given, 1.0) && !equal(needed, 1.0);
    for (double f : {1e3, 1e6, 2.0 * PI, 180.0 / PI, 30.0 / PI})
        for (double g : {f, f * f}) wrong = wrong || equal(given, needed * g) || equal(needed, given * g);
    if (!wrong) return "";
    const std::string from = u.factor == 1.0 ? u.name : u.name == "um" ? "m" : u.name == "g mm" ? "kg m" : "rad/s";
    return "the column " + r.column + " is in " + from + ": @SCALE {" + (r.scale < 0.0 ? "-" : "") +
           factor_text(needed, from) + "} gives it in " + r.unit + ", not {" + number(r.scale) + "}";
}

std::string results_overview(const std::string& folder, size_t limit) {
    const std::string study = study_of(folder);
    std::vector<std::string> files = files_of(folder, ".csv");
    std::stable_sort(files.begin(), files.end(), [](const std::string& a, const std::string& b) {
        return rank_of(stem(a)) < rank_of(stem(b));
    });
    std::string o;
    std::vector<std::string> others;
    for (const std::string& f : files) {
        const Table t = read_table(f);
        const int rank = rank_of(t.name);
        const std::vector<StudyPart> parts = rank < 200 ? study_parts(t, study) : std::vector<StudyPart>();
        size_t most = 0;  // rows of one value of a parameter study
        for (const StudyPart& p : parts) most = std::max(most, p.table.rows);
        std::string part;
        if (t.name == "results") {
            part = named_results(t, study);
        } else if (of_points(t)) {
            part = points_text(t, parts, study);
        } else if (rank >= 200) {
            others.push_back(t.name + ".csv (" + std::to_string(t.rows) + " rows)");
            continue;
        } else if (t.rows == 0) {
            part = ends_with(t.name, "_stability") ? "no rows: no mode is unstable in the range of the speeds\n"
                                                   : "no rows\n";
        } else if (ends_with(t.name, "_campbell")) {
            part = CAMPBELL_HEAD + (parts.empty() ? campbell_text(t, 6)
                                                  : for_each_value(parts, study, 2400, [](const Table& p, size_t) {
                                                        return campbell_text(p, 3);
                                                    }));
        } else if (ends_with(t.name, "_stability")) {
            part = stability_text(t);
        } else if (t.rows <= 24 && t.columns.size() <= 14) {
            part = rows_text(t, counted(t.columns.size()), counted(t.rows));
        } else if (most > 1 && most <= 24 && t.columns.size() <= 14) {
            part = for_each_value(parts, study, 2400, [](const Table& p, size_t) {
                return rows_text(p, counted(p.columns.size()), counted(p.rows));
            });
        } else if (most > 24) {
            part = for_each_value(parts, study, 2800, [](const Table& p, size_t room) {
                return extremes_text(with_amplitudes(p), std::max<size_t>(room, 700) - 200);
            });
        } else {
            part = extremes_text(with_amplitudes(t));
        }
        part = t.name + ".csv\n" + part + "\n";
        if (part.empty() || o.size() + part.size() > limit)
            others.push_back(t.name + ".csv (" + std::to_string(t.rows) + " rows)");
        else o += part;
    }
    if (!others.empty()) o += "Further files, for read_results: " + joined(others) + "\n";
    return o;
}

static std::string rows_of(const Table& t, const ResultQuery& q);

std::string result_rows(const std::string& folder, const ResultQuery& q) {
    const std::vector<std::string> files = files_of(folder, ".csv");
    std::vector<std::string> names;
    std::string path;
    for (const std::string& f : files) {
        names.push_back(stem(f));
        if (upper(stem(f)) == upper(stem(q.file)) || upper(stem(f)) == upper(q.file)) path = f;
    }
    if (path.empty()) throw std::runtime_error("no result file '" + q.file + "'; the run has " + joined(names));
    Table t = with_amplitudes(read_table(path));
    // In a parameter study at, from and to are values of the parameter. If the parameter has no such value, they are
    // values of the next column, such as the speed, for each value of the parameter
    const std::string study = study_of(folder);
    if ((q.has_at || q.has_range) && t.rows > 0 && t.columns.size() > 2 && t.columns[0].numeric &&
        t.columns[1].numeric && t.columns[0].name == study) {
        const double f = unit_of(study).factor;
        bool found = false;
        for (double v : t.columns[0].values)
            found = found || (q.has_at ? std::fabs(v * f - q.at) <= 1e-9 * std::fabs(q.at)
                                       : v * f >= q.from * (1.0 - 1e-9) && v * f <= q.to * (1.0 + 1e-9));
        if (!found) {
            std::string o = t.name + ".csv, " + (q.has_at ? number(q.at) : number(q.from) + " to " + number(q.to)) +
                            " taken for the column " + heading(t, 1) + ", since it is no value of " + study +
                            "\n";
            ResultQuery each = q;
            size_t left = 0;
            for (const StudyPart& p : study_parts(t, study)) {
                const std::string s = o.size() < 5000 ? rows_of(p.table, each) : "";
                if (s.empty()) ++left;
                else o += study + " = " + number(p.value) + ": " + s;
            }
            if (left > 0) o += std::to_string(left) + " more values of " + study + " are left out\n";
            return o;
        }
    }
    return rows_of(t, q);
}

static std::string rows_of(const Table& t, const ResultQuery& q) {
    if (t.rows == 0)
        return t.name + ".csv has no rows" +
               (ends_with(t.name, "_stability") ? ": no mode is unstable in the range of the speeds\n" : "\n");
    if (ends_with(t.name, "_stability") && !stability_text(t).empty()) return t.name + ".csv\n" + stability_text(t);
    if (of_points(t) && t.rows == 1 && q.columns.empty()) return t.name + ".csv\n" + quantities_text(t, 0);
    std::vector<size_t> columns;
    for (size_t j = 0; j < t.columns.size(); ++j) {
        bool take = j == 0 || q.columns.empty();
        for (const std::string& c : q.columns) {
            const std::string name = trimmed(c.substr(0, c.find('[')));  // without the unit that the overview shows
            take = take || (!name.empty() && upper(t.columns[j].name).find(upper(name)) != std::string::npos);
        }
        if (take) columns.push_back(j);
    }
    std::vector<std::string> all;
    for (const Table::Column& c : t.columns) all.push_back(c.name);
    if (columns.size() < 2 && !q.columns.empty() && t.columns.size() > 1 &&
        upper(q.columns[0]).find(upper(t.columns[0].name)) == std::string::npos)
        throw std::runtime_error(t.name + ".csv has no column '" + joined(q.columns) + "'; its columns are " +
                                 joined(all));
    std::string note;
    if (columns.size() > 16) {
        note = "The columns after the first 16 are left out; name the columns that you need. All columns: " +
               joined(all) + "\n";
        columns.resize(16);
    }
    const Table::Column& x = t.columns[0];
    const Unit u = unit_in(t, x.name);
    if (q.has_at && x.numeric) {
        const double at = q.at / u.factor;
        size_t above = 0;
        bool increasing = true;
        for (size_t i = 1; i < t.rows; ++i) increasing = increasing && x.values[i] > x.values[i - 1];
        while (above < t.rows && x.values[above] < at) ++above;
        if (increasing && above > 0 && above < t.rows) {  // between two rows
            Table s = t;
            const double f = (at - x.values[above - 1]) / (x.values[above] - x.values[above - 1]);
            s.rows = 1;
            for (Table::Column& c : s.columns) {
                if (c.numeric) c.values = {c.values[above - 1] + f * (c.values[above] - c.values[above - 1])};
                else c.text = {c.text[above]};
            }
            return note + t.name + ".csv, interpolated\n" + rows_text(s, columns, {0});
        }
        double best = x.values[0];
        for (double v : x.values)
            if (std::fabs(v - at) < std::fabs(best - at)) best = v;
        std::vector<size_t> rows;
        for (size_t i = 0; i < t.rows; ++i)
            if (x.values[i] == best) rows.push_back(i);
        return note + t.name + ".csv, the rows nearest to " + number(q.at) + " " + u.name + "\n" +
               rows_text(t, columns, thinned(rows, 60));
    }
    std::vector<size_t> rows;
    for (size_t i = 0; i < t.rows; ++i)
        if (!q.has_range || !x.numeric || (x.values[i] * u.factor >= q.from * (1.0 - 1e-9) &&
                                           x.values[i] * u.factor <= q.to * (1.0 + 1e-9)))
            rows.push_back(i);
    bool numbers = x.name == "time" && columns.size() >= 2 && columns.size() <= 9 && rows.size() > 60;
    for (size_t c : columns) numbers = numbers && t.columns[c].numeric;
    if (numbers)
        return note + t.name + ".csv, " + std::to_string(rows.size()) + " of " + std::to_string(t.rows) + " rows, " +
               parts_text(t, columns, rows.front(), rows.back() + 1, 20);
    const std::vector<size_t> shown = thinned(rows, 40);
    return note + t.name + ".csv, " + std::to_string(shown.size()) + " of " + std::to_string(t.rows) + " rows\n" +
           rows_text(t, columns, shown);
}

// ------------------------------------------------------------------------------------------------ manual
Manual::Manual(const std::string& s) {
    bool code = false;
    sections_.push_back({0, "", ""});
    for (size_t k = 0; k < s.size();) {
        const size_t e = std::min(s.find('\n', k), s.size());
        std::string line = s.substr(k, e - k);
        if (!line.empty() && line.back() == '\r') line.pop_back();
        k = e + 1;
        if (line.compare(0, 3, "```") == 0) code = !code;
        int level = 0;
        while (!code && level < int(line.size()) && line[size_t(level)] == '#') ++level;
        if (level > 0 && level < int(line.size()) && line[size_t(level)] == ' ') {
            sections_.push_back({level, trimmed(line.substr(size_t(level))), ""});
        } else if (!code && line.size() > 4 && line.compare(0, 2, "**") == 0 && ends_with(line, "**") &&
                   line.find("**", 2) == line.size() - 2) {  // a line in bold letters is a heading too
            sections_.push_back({6, line.substr(2, line.size() - 4), ""});
        } else {
            sections_.back().text += line + "\n";
        }
    }
}

namespace {

// letters and digits in upper case with one space between the words; keep: a name with '_' is one word
std::string plain(const std::string& s, bool keep) {
    std::string o;
    for (char c : s)
        if (std::isalnum(static_cast<unsigned char>(c)) || (keep && c == '_'))
            o += char(std::toupper(static_cast<unsigned char>(c)));
        else if (!o.empty() && o.back() != ' ') o += ' ';
    return trimmed(o);
}
bool has_word(const std::string& text, const std::string& word) {
    for (size_t k = 0; (k = text.find(word, k)) != std::string::npos; ++k) {
        const size_t e = k + word.size();
        if ((k == 0 || text[k - 1] == ' ') && (e == text.size() || text[e] == ' ')) return true;
    }
    return false;
}

}  // namespace

std::string Manual::headings() const {
    std::string o;
    for (const Section& s : sections_)
        if (s.level > 1 && s.level < 5) o += s.heading + "\n";
    return o;
}

std::string Manual::section(const std::string& heading, int part, size_t limit) const {
    const std::string h = plain(heading, false);
    std::string key = h;
    std::replace(key.begin(), key.end(), ' ', '_');
    size_t found = sections_.size();
    for (int pass = 0; pass < 4 && found == sections_.size() && !h.empty(); ++pass)
        for (size_t i = 0; i < sections_.size() && found == sections_.size(); ++i) {
            const Section& s = sections_[i];
            const std::string name = plain(s.heading, false);
            if (pass == 0 ? name == h
                : pass == 1 ? has_word(name, h) || has_word(name, h + " DEFINITION")
                : pass == 2 ? name.find(h) != std::string::npos
                            : s.text.find("`@" + key + "`") != std::string::npos ||
                                  s.text.find("`" + key + "`") != std::string::npos)
                found = i;
        }
    if (found == sections_.size())
        return "The manual has no section '" + heading + "'. Its sections are:\n" + headings();
    const Section& s = sections_[found];
    std::string text = s.text;
    std::vector<std::string> below;  // short sections below this one follow it, long ones are named
    for (size_t i = found + 1; i < sections_.size() && sections_[i].level > s.level; ++i) {
        if (text.size() + sections_[i].text.size() < limit && below.empty())
            text += (sections_[i].level == 6 ? "**" + sections_[i].heading + "**" : "### " + sections_[i].heading) +
                    "\n" + sections_[i].text;
        else below.push_back(sections_[i].heading);
    }
    if (!below.empty()) text += "Further sections below this one: " + joined(below, "; ") + "\n";
    size_t from = 0;
    int parts = 0;
    std::string chosen;
    while (from < text.size()) {
        const size_t e = cut_at(text, from, limit);
        if (++parts == std::max(part, 1)) chosen = text.substr(from, e - from);
        from = e;
    }
    if (chosen.empty()) return "The section '" + s.heading + "' has " + std::to_string(parts) + " parts.\n";
    return s.heading + (parts > 1 ? " (part " + std::to_string(std::max(part, 1)) + " of " + std::to_string(parts) + ")"
                                  : "") + "\n" + chosen;
}

std::string Manual::search(const std::string& words, size_t limit) const {
    const size_t PART = 1500;  // bytes of one paragraph or table
    std::vector<std::string> wanted;
    const std::string w = plain(words, true);
    for (size_t k = 0; k < w.size();) {
        const size_t e = std::min(w.find(' ', k), w.size());
        std::string one = w.substr(k, e - k);
        if (one.size() > 4 && one.back() == 'S') one.pop_back();  // singular and plural
        if (one.size() > 2) wanted.push_back(one);
        k = e + 1;
    }
    struct Hit {
        double score;
        size_t section;
        std::string text;
    };
    std::vector<Hit> all;
    std::vector<double> count(wanted.size(), 0.0);
    for (size_t i = 0; i < sections_.size(); ++i) {
        const std::string& s = sections_[i].text;
        for (size_t k = 0; k < s.size();) {  // paragraphs and tables
            const size_t e = std::min(s.find("\n\n", k), s.size());
            const std::string p = trimmed(s.substr(k, e - k));
            k = e + 1;
            if (p.size() >= 8) all.push_back({0.0, i, p});
        }
    }
    std::vector<std::vector<bool>> has(all.size(), std::vector<bool>(wanted.size(), false));
    for (size_t i = 0; i < all.size(); ++i) {
        const std::string t = upper(sections_[all[i].section].heading + " " + all[i].text);
        for (size_t j = 0; j < wanted.size(); ++j)
            if (t.find(wanted[j]) != std::string::npos) has[i][j] = true, count[j] += 1.0;
    }
    const auto weight = [&](size_t j) { return std::log(1.0 + double(all.size()) / count[j]); };
    const auto shown = [&](const std::string& p) {  // at most PART bytes; of a table the rows with the words first
        if (p.size() <= PART || p[0] != '|') return p.substr(0, cut_at(p, 0, PART));
        struct Row {
            double score;
            size_t place;
            std::string text;
        };
        std::vector<Row> rows;
        for (size_t k = 0; k < p.size();) {
            const size_t e = std::min(p.find('\n', k), p.size());
            rows.push_back({rows.size() < 2 ? HUGE_VAL : 0.0, rows.size(), p.substr(k, e - k + 1)});  // the head stays
            const std::string t = upper(rows.back().text);
            for (size_t j = 0; j < wanted.size(); ++j)
                if (t.find(wanted[j]) != std::string::npos) rows.back().score += weight(j);
            k = e + 1;
        }
        std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.score > b.score; });
        size_t n = 0, size = 0;
        while (n < rows.size() && (n < 3 || size + rows[n].text.size() <= PART)) size += rows[n++].text.size();
        const bool less = n < rows.size();
        rows.resize(n);
        std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.place < b.place; });
        std::string o;
        for (const Row& r : rows) o += r.text;
        return trimmed(o) + (less ? "\n(some rows of this table are left out)" : "");
    };
    for (size_t i = 0; i < all.size(); ++i) {
        for (size_t j = 0; j < wanted.size(); ++j)
            if (has[i][j]) all[i].score += weight(j);
        all[i].score /= 1.0 + 0.0004 * double(std::min(all[i].text.size(), PART));
    }
    std::stable_sort(all.begin(), all.end(), [](const Hit& a, const Hit& b) { return a.score > b.score; });
    std::string o;
    for (const Hit& h : all) {
        if (h.score <= 0.0 || h.score < 0.4 * all[0].score) break;
        const std::string p = "[" + sections_[h.section].heading + "]\n" + shown(h.text) + "\n\n";
        if (o.size() + p.size() > limit) break;
        o += p;
    }
    return o.empty() ? "The manual holds none of these words.\n" : o;
}

}  // namespace ui
}  // namespace rd
