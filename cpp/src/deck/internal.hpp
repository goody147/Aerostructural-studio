/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * internal.hpp - helpers shared by the sources of the deck layer: values and properties of blocks, named definitions,
 * parameters, and the result and log files. Not part of the interface of the deck layer.
 */
#pragma once

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "deck/deck.hpp"

namespace rd {
namespace deck {
namespace detail {

typedef std::map<std::string, double> Params;

inline std::string upper(std::string s) {
    for (char& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

// The messages of the model start with the name of a function, such as "add_beam: "; the user of a deck does not need
// it.
[[noreturn]] inline void fail(const Block& b, const std::string& msg) {
    const size_t k = msg.compare(0, 4, "add_") == 0 ? msg.find(": ") : std::string::npos;
    throw Error(b.where() + ": @" + b.key + ": " + (k == std::string::npos ? msg : msg.substr(k + 2)));
}

// ------------------------------------------------------------------------------------------------- block values
// message on a parameter that stands with '@' in a value (key: its name, empty if it is not known)
inline std::string no_at(const std::string& key) {
    return "the name of a parameter is written without '@' in a value" +
           (key.empty() ? std::string() : ": " + key + ", not @" + key);
}
inline const std::vector<std::string>& values(const Block& b) {
    if (b.groups.size() == 1 && b.groups[0].children.size() == 1 && b.groups[0].children[0].groups.empty())
        fail(b, no_at(b.groups[0].children[0].key));
    if (b.groups.size() != 1 || b.groups[0].has_blocks) fail(b, "expected one list of values in braces");
    return b.groups[0].values;
}

inline std::string word(const Block& b) {
    const auto& v = values(b);
    if (v.size() != 1) fail(b, "expected one value");
    return v[0];
}

inline double num(const Block& b, const Params& p) {
    return eval_number(word(b), p, b.where() + ": @" + b.key);
}

inline std::vector<double> nums(const Block& b, const Params& p, size_t nmin, size_t nmax) {
    const auto& v = values(b);
    if (v.size() < nmin || v.size() > nmax) {
        if (nmin == nmax) fail(b, "expected " + std::to_string(nmin) + " values, found " + std::to_string(v.size()));
        if (nmax >= (1u << 20))
            fail(b, "expected " + std::to_string(nmin) + " or more values, found " + std::to_string(v.size()));
        fail(b, "expected " + std::to_string(nmin) + " to " + std::to_string(nmax) + " values, found " +
                    std::to_string(v.size()));
    }
    std::vector<double> out;
    for (const std::string& s : v) out.push_back(eval_number(s, p, b.where() + ": @" + b.key));
    return out;
}

// table of pairs x, value: the values follow each other in one list
inline std::vector<double> pairs(const Block& b, const Params& p, const std::string& x, const std::string& value) {
    if (values(b).size() % 2 || values(b).empty())
        fail(b, "expected pairs of " + x + " and " + value + ", found " + std::to_string(values(b).size()) +
                    (values(b).size() == 1 ? " value; a constant " + value + " takes the same value at both ends: @" +
                                                 b.key + " {first " + x + ", " + value + ", last " + x + ", " + value +
                                                 "}"
                                           : " values"));
    return nums(b, p, 2, 1u << 20);
}

inline int integer(const Block& b, const Params& p) {
    const double v = num(b, p);
    if (v != std::floor(v) || std::fabs(v) > 1e9) fail(b, "expected an integer");
    return int(v);
}

inline bool yes(const Block& b) {
    const std::string w = upper(word(b));
    if (w == "YES" || w == "TRUE" || w == "ON" || w == "1") return true;
    if (w == "NO" || w == "FALSE" || w == "OFF" || w == "0") return false;
    fail(b, "expected YES or NO, found '" + word(b) + "'");
}

inline std::string option(const Block& b, std::initializer_list<const char*> allowed) {
    const std::string w = upper(word(b));
    for (const char* a : allowed)
        if (w == a) return a;
    std::string list;
    for (const char* a : allowed) list += std::string(list.empty() ? "" : ", ") + a;
    fail(b, "expected one of " + list + ", found '" + word(b) + "'");
}

inline bool valid_name(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s)
        if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == '.')) return false;
    return true;
}

// properties of a named definition: the blocks of its second group
class Props {
public:
    Props(const Block& owner, const Group* g, std::set<std::string> repeatable = {})
        : owner_(owner), rep_(std::move(repeatable)) {
        if (!g) return;
        for (const Block& b : g->children) {
            if (map_.count(b.key) && !rep_.count(b.key))
                throw Error(b.where() + ": @" + b.key + " is given twice in '" + owner_.key + "'");
            map_[b.key].push_back(&b);
        }
    }
    const Block* get(const std::string& key) {
        used_.insert(key);
        const auto it = map_.find(key);
        return it == map_.end() ? nullptr : it->second[0];
    }
    const Block& need(const std::string& key) {
        const Block* b = get(key);
        if (!b) throw Error(owner_.where() + ": @" + key + " is required here");
        return *b;
    }
    std::vector<const Block*> all(const std::string& key) {
        used_.insert(key);
        const auto it = map_.find(key);
        return it == map_.end() ? std::vector<const Block*>() : it->second;
    }
    void done() const {
        for (const auto& kv : map_)
            if (!used_.count(kv.first))
                throw Error(kv.second[0]->where() + ": unknown keyword @" + kv.first + " in this block");
    }

private:
    const Block& owner_;
    std::set<std::string> rep_, used_;
    std::map<std::string, std::vector<const Block*>> map_;
};

// named definitions: @X_DEFINITION { @X_NAME {name} { properties } ... }
struct Named {
    std::string name;
    const Block* block;  // the @X_NAME block
    const Group* props;  // may be null
};
inline std::vector<Named> named_items(const Block& def, const std::string& name_key) {
    if (def.groups.size() != 1 || !def.groups[0].has_blocks) {
        if (def.groups.size() == 1 && def.groups[0].values.empty()) return {};  // empty definition
        fail(def, "expected { @" + name_key + " {name} { ... } ... }");
    }
    std::vector<Named> out;
    for (const Block& b : def.groups[0].children) {
        if (b.key != name_key) throw Error(b.where() + ": expected @" + name_key + ", found @" + b.key);
        if (b.groups.empty() || b.groups[0].has_blocks || b.groups[0].values.size() != 1)
            fail(b, "expected a name in braces");
        if (b.groups.size() > 2 || (b.groups.size() == 2 && !b.groups[1].has_blocks && !b.groups[1].values.empty()))
            fail(b, "expected {name} { properties }");
        Named n;
        n.name = b.groups[0].values[0];
        if (!valid_name(n.name)) fail(b, "invalid name '" + n.name + "' (letters, digits, _ - . only)");
        n.block = &b;
        n.props = b.groups.size() == 2 && b.groups[1].has_blocks ? &b.groups[1] : nullptr;
        out.push_back(n);
    }
    return out;
}

// parameters of a @PARAMETERS block, in order: each may use those above it. A value in overrides replaces the value of
// the deck and an expression in expressions replaces its expression, with the same parameters available to it (a
// parameter named in both takes the value); the name is then added to overrides_used. out receives the names and
// values in the order of definition.
inline void read_parameters(const Block& blk, Params& P, const std::map<std::string, double>& overrides,
                            const std::map<std::string, std::string>& expressions,
                            std::set<std::string>& overrides_used,
                            std::vector<std::pair<std::string, double>>& out) {
    if (blk.groups.size() != 1 || (!blk.groups[0].has_blocks && !blk.groups[0].values.empty()))
        fail(blk, "expected { @NAME {expression} ... }");
    for (const Block& b : blk.groups[0].children) {
        if (!valid_name(b.key) || std::isdigit(static_cast<unsigned char>(b.key[0])))
            fail(b, "invalid parameter name");
        static const std::set<std::string> reserved = {"t", "PI", "DEG", "RPM"};
        if (reserved.count(b.key)) fail(b, "'" + b.key + "' is a reserved name");
        if (P.count(b.key))
            fail(b, "parameter defined twice (another value for a parameter of an included file is given with "
                    "@SET_PARAMETERS)");
        double v;
        const auto ov = overrides.find(b.key);
        const auto ex = expressions.find(b.key);
        if (ov != overrides.end()) {
            v = ov->second;
        } else if (ex != expressions.end()) {
            try {
                v = eval_number(ex->second, P, "-p " + b.key);
            } catch (const Error& e) {
                const std::string msg = e.what();
                if (msg.find("unknown name") == std::string::npos) throw;
                throw Error(msg + " (an expression of the command line may use the parameters that the deck defines "
                                  "above " + b.key + ")");
            }
        } else {
            v = num(b, P);
        }
        if (ov != overrides.end() || ex != expressions.end()) overrides_used.insert(b.key);
        P[b.key] = v;
        out.emplace_back(b.key, v);
    }
}

inline double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// The name of an analysis starts the names of its result files. Two names that differ only in the case of their letters
// give one file on a file system that does not tell them apart, and so does an analysis with the name of a file that
// the program writes itself.
template <class A>
void check_file_names(const std::vector<A>& analyses, const char* file) {
    for (const A& a : analyses)
        if (upper(a.name) == upper(file))
            throw Error(a.where + ": an analysis may not have the name '" + a.name + "' in this deck: " + file +
                        ".csv is a result file of its own");
}

// ------------------------------------------------------------------------------------------------- output files
class Csv {
public:
    Csv(const std::string& path, const std::vector<std::string>& cols) {
        f_ = std::fopen(path.c_str(), "w");
        if (!f_) throw Error("cannot write '" + path + "'");
        for (size_t i = 0; i < cols.size(); ++i) std::fprintf(f_, "%s%s", i ? "," : "", cols[i].c_str());
        std::fprintf(f_, "\n");
    }
    ~Csv() {
        if (f_) std::fclose(f_);
    }
    Csv(const Csv&) = delete;
    Csv& operator=(const Csv&) = delete;
    // values in order, with the text column inserted before value text_at (text_at < 0: none)
    void row(const std::vector<double>& v, const std::string& text = std::string(), int text_at = -1) {
        bool first = true;
        for (size_t i = 0; i <= v.size(); ++i) {
            if (text_at >= 0 && i == size_t(text_at)) {
                std::fprintf(f_, "%s%s", first ? "" : ",", text.c_str());
                first = false;
            }
            if (i < v.size()) {
                std::fprintf(f_, "%s%.17g", first ? "" : ",", v[i]);
                first = false;
            }
        }
        std::fprintf(f_, "\n");
    }
    // cells as given
    void line(const std::vector<std::string>& cells) {
        for (size_t i = 0; i < cells.size(); ++i) std::fprintf(f_, "%s%s", i ? "," : "", cells[i].c_str());
        std::fprintf(f_, "\n");
    }
    void flush() { std::fflush(f_); }

private:
    FILE* f_ = nullptr;
};

class Log {
public:
    Log(const std::string& path, bool verbose) : verbose_(verbose) {
        if (!path.empty()) {
            f_ = std::fopen(path.c_str(), "w");
            if (!f_) throw Error("cannot write '" + path + "'");
        }
    }
    // log of a run that goes on at the same time as others: it holds its text until release passes the text on to the
    // log of the program, which then receives the rest directly
    explicit Log(Log* to) : verbose_(to->verbose_), to_(to), held_(true) {}
    void release() {
        std::lock_guard<std::mutex> lk(mu_);
        for (const auto& t : text_) to_->write(t.first, t.second);
        text_.clear();
        held_ = false;
    }
    ~Log() {
        if (f_) std::fclose(f_);
    }
    Log(const Log&) = delete;
    Log& operator=(const Log&) = delete;
    void operator()(const char* fmt, ...) {
        va_list ap;
        va_start(ap, fmt);
        write(text(fmt, ap), FILE_TEXT | CONSOLE_TEXT);
        va_end(ap);
    }
    void file_only(const char* fmt, ...) {
        va_list ap;
        va_start(ap, fmt);
        write(text(fmt, ap), FILE_TEXT);
        va_end(ap);
    }
    // progress on standard output only
    void console(const char* fmt, ...) {
        if (!verbose_) return;
        va_list ap;
        va_start(ap, fmt);
        write(text(fmt, ap), CONSOLE_TEXT);
        va_end(ap);
    }

private:
    enum { FILE_TEXT = 1, CONSOLE_TEXT = 2 };
    static std::string text(const char* fmt, va_list ap) {
        va_list again;
        va_copy(again, ap);
        std::string s(size_t(std::max(0, std::vsnprintf(nullptr, 0, fmt, ap))), '\0');
        std::vsnprintf(&s[0], s.size() + 1, fmt, again);
        va_end(again);
        return s;
    }
    void write(const std::string& s, int where) {
        if (to_) {
            std::lock_guard<std::mutex> lk(mu_);
            if (!held_) to_->write(s, where);
            else if (where & FILE_TEXT) text_.emplace_back(s, where);  // progress has a meaning only at its time
            return;
        }
        if (f_ && (where & FILE_TEXT)) {
            std::fputs(s.c_str(), f_);
            std::fflush(f_);
        }
        if (verbose_ && (where & CONSOLE_TEXT)) {
            std::fputs(s.c_str(), stdout);
            std::fflush(stdout);
        }
    }

    FILE* f_ = nullptr;
    bool verbose_;
    Log* to_ = nullptr;  // log of the program (of a run at the same time as others)
    std::mutex mu_;      // of the members below
    bool held_ = false;
    std::vector<std::pair<std::string, int>> text_;
};

inline std::string fmt_g(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.10g", v);
    return b;
}

// log lines of the parameters set from outside the deck: the values, and the expressions with the values they gave
// (params: names and values of the built deck)
inline void log_overrides(Log& log, const std::map<std::string, double>& overrides,
                          const std::map<std::string, std::string>& expressions,
                          const std::vector<std::pair<std::string, double>>& params) {
    for (const auto& kv : overrides)
        log("parameter %s set to %s on the command line\n", kv.first.c_str(), fmt_g(kv.second).c_str());
    for (const auto& kv : expressions) {
        if (overrides.count(kv.first)) continue;
        std::string value;
        for (const auto& p : params)
            if (p.first == kv.first) value = fmt_g(p.second);
        const std::string text = kv.second == value ? std::string() : " (" + kv.second + ")";
        log("parameter %s set to %s on the command line%s\n", kv.first.c_str(), value.c_str(), text.c_str());
    }
}

// the analyses selected for a run must be analyses of the deck (names: those of the deck, in its order)
inline void check_selected(const std::vector<std::string>& selected, const std::vector<std::string>& names) {
    for (const std::string& s : selected) {
        if (std::find(names.begin(), names.end(), s) != names.end()) continue;
        std::string list;
        for (const std::string& n : names) list += (list.empty() ? "" : ", ") + n;
        throw Error("analysis '" + s + "' is not defined in the deck" +
                    (names.empty() ? std::string() : ", which defines " + list));
    }
}

// list of names for the log
inline std::string name_list(const std::vector<std::string>& names) {
    std::string list;
    for (const std::string& n : names) list += (list.empty() ? "" : ", ") + n;
    return list;
}

}  // namespace detail
}  // namespace deck
}  // namespace rd
