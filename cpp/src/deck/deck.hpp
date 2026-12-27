/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * deck.hpp - input deck syntax: keyword blocks, numeric expressions and time functions.
 *
 * A deck is a text file of keyword blocks in the style of DYMORE:
 *   @KEYWORD {group} {group} ...
 * A group holds either further keyword blocks or a list of values separated by commas. A value is a name, a file
 * name or a numeric expression; spaces inside a value are part of it, so expressions may contain them. A value may be
 * put in double quotes to protect commas. '!' starts a comment that runs to the end of the line. The block
 *   @INCLUDE {file}
 * is replaced by the blocks of that file (find_file: beside the including file or in the library of the program). The
 * expressions of a block @SET_PARAMETERS replace those of the parameters with the same names, also of included files.
 *
 * Numeric expressions: numbers, parameters, + - * / ^ (power, right-associative), unary minus, parentheses, and the
 * functions sin cos tan asin acos atan atan2 sinh cosh tanh exp log log10 sqrt abs sign floor ceil min max, together
 * with the schedule functions
 *   step(t, t0)        1 for t > t0, else 0
 *   ramp(t, t0, w)     min(max((t - t0) / w, 0), 1)
 *   rampint(t, t0, w)  integral of ramp from -infinity to t
 *   clip(x, lo, hi)    min(max(x, lo), hi)
 *   if(c, a, b)        a if c is not zero, else b (both are evaluated)
 * and the comparisons < <= > >= == <> (value 1 or 0; lowest precedence, not chained; '!' starts a comment).
 * Predefined constants: PI, DEG = PI / 180 (degrees to radians), RPM = PI / 30 (rpm to rad/s). Time functions may use
 * the variable t (time in s). Expressions are evaluated left to right with the usual precedence, so an expression
 * written in the order of a C++ expression gives the same floating-point result.
 */
#pragma once

#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace rd {
namespace deck {

// error with its location in the deck ("file:line: message")
struct Error : std::runtime_error {
    explicit Error(const std::string& msg) : std::runtime_error(msg) {}
};

struct Block;

struct Group {
    bool has_blocks = false;          // true: children; false: values
    std::vector<std::string> values;  // trimmed values (quotes removed)
    std::vector<Block> children;
};

struct Block {
    std::string key;  // keyword without '@'
    std::vector<Group> groups;
    std::string file;
    int line = 0;
    std::string where() const { return file + ":" + std::to_string(line); }
};

// top-level blocks of a deck file or text, with the @INCLUDE and @SET_PARAMETERS blocks carried out
std::vector<Block> parse_file(const std::string& path);
std::vector<Block> parse_text(const std::string& text, const std::string& name, const std::string& dir = ".");

// remark on the parameters of the deck 'name', not of the files that it includes, that nothing in the deck uses: their
// values have no effect. "" if there are none
std::string unused_parameters(const std::vector<Block>& blocks, const std::string& name);

// directory part of a path ("." if none) and path joining (absolute paths are returned unchanged)
std::string dir_of(const std::string& path);
std::string join_path(const std::string& dir, const std::string& rel);

// The library: folders with the files that come with the program (engine files, airfoil tables, parts of decks). A
// file that a deck names with a relative path is that beside the deck, or, if there is none, the first one with this
// path in the folders of the library.
void set_library(const std::vector<std::string>& folders);
const std::vector<std::string>& library();
std::string find_file(const std::string& dir, const std::string& rel);

// compiled numeric expression; may use the variable t
class Expr {
public:
    Expr() = default;
    // parse s with the parameter values params; allow_t permits the variable t. Throws Error (prefixed with where).
    static Expr parse(const std::string& s, const std::map<std::string, double>& params, bool allow_t,
                      const std::string& where);
    double eval(double t = 0.0) const;
    bool uses_t() const { return uses_t_; }
    const std::string& text() const { return text_; }

    struct Op {
        int code = 0;
        double value = 0.0;
        int nargs = 0;
    };

private:
    std::vector<Op> code_;  // postfix program
    bool uses_t_ = false;
    std::string text_;
};

// value of a constant expression
double eval_number(const std::string& s, const std::map<std::string, double>& params, const std::string& where);

// function of time: constant, piecewise-linear table (held constant outside its range), integral of such a table,
// or expression in t
class TimeFunction {
public:
    enum Type { CONSTANT, TABLE, TABLE_INTEGRAL, EXPRESSION };
    Type type = CONSTANT;
    double c = 0.0;
    std::vector<double> T, V;  // table: increasing times and values
    Expr e;
    double operator()(double t) const;
};

}  // namespace deck
}  // namespace rd
