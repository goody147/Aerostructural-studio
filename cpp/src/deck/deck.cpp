/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * deck.cpp - keyword-block parser, expressions and time functions (deck.hpp).
 */
#include "deck/deck.hpp"

#include "deck/internal.hpp"
#include "thermal/correlations.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>

namespace rd {
namespace deck {

static const double kPI = 3.14159265358979323846;

// ------------------------------------------------------------------------------------------------- paths
std::string dir_of(const std::string& path) {
    const size_t p = path.find_last_of("/\\");
    if (p == std::string::npos) return ".";
    if (p == 0) return path.substr(0, 1);
    return path.substr(0, p);
}

static bool is_absolute(const std::string& p) {
    if (p.empty()) return false;
    if (p[0] == '/' || p[0] == '\\') return true;
    return p.size() > 1 && p[1] == ':';  // drive letter
}

std::string join_path(const std::string& dir, const std::string& rel) {
    if (is_absolute(rel) || dir.empty() || dir == ".") return rel;
    const char last = dir.back();
    return (last == '/' || last == '\\') ? dir + rel : dir + "/" + rel;
}

static std::vector<std::string>& library_folders() {
    static std::vector<std::string> folders;
    return folders;
}
void set_library(const std::vector<std::string>& folders) { library_folders() = folders; }
const std::vector<std::string>& library() { return library_folders(); }

std::string find_file(const std::string& dir, const std::string& rel) {
    const std::string beside = join_path(dir, rel);
    if (is_absolute(rel) || std::ifstream(beside, std::ios::binary)) return beside;
    for (const std::string& folder : library()) {
        const std::string p = join_path(folder, rel);
        if (std::ifstream(p, std::ios::binary)) return p;
    }
    return beside;  // the message of the caller names the place beside the deck
}

// ------------------------------------------------------------------------------------------------- parser
namespace {

// text of a file, without the byte-order mark that some editors put before UTF-8 texts; false if it cannot be opened
bool read_text(const std::string& path, std::string& text) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::stringstream ss;
    ss << f.rdbuf();
    text = ss.str();
    if (text.compare(0, 3, "\xEF\xBB\xBF") == 0) text.erase(0, 3);
    if (text.compare(0, 2, "\xFF\xFE") == 0 || text.compare(0, 2, "\xFE\xFF") == 0)
        throw Error(path + ": this text is in UTF-16; save it in UTF-8");
    return true;
}

struct Parser {
    std::string s;     // text with comments blanked
    std::string name;  // file name for messages
    std::string dir;   // directory for @INCLUDE
    size_t pos = 0;
    int depth = 0;     // include depth

    int line_at(size_t p) const { return 1 + int(std::count(s.begin(), s.begin() + std::min(p, s.size()), '\n')); }
    [[noreturn]] void fail(size_t p, const std::string& msg) const {
        throw Error(name + ":" + std::to_string(line_at(p)) + ": " + msg);
    }
    void skip_ws() {
        while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    }

    // blanks the comments ('!' to the end of the line, outside double quotes)
    static std::string strip_comments(const std::string& in) {
        std::string out = in;
        bool quote = false, comment = false;
        for (char& c : out) {
            if (c == '\n') {
                comment = false;
                quote = false;
                continue;
            }
            if (comment) {
                c = ' ';
                continue;
            }
            if (c == '"') quote = !quote;
            else if (c == '!' && !quote) {
                comment = true;
                c = ' ';
            }
        }
        return out;
    }

    std::vector<Block> blocks_until(char end) {  // end: '}' inside a group, 0 at the top level
        std::vector<Block> out;
        for (;;) {
            skip_ws();
            if (pos >= s.size()) {
                if (end) fail(pos, "'}' expected before the end");
                return out;
            }
            if (end && s[pos] == end) return out;
            if (!out.empty() && out.back().groups.empty() && std::string("+-*/^,)").find(s[pos]) != std::string::npos)
                fail(pos, detail::no_at(out.back().key));
            if (s[pos] != '@') fail(pos, std::string("expected a keyword starting with '@', found '") + s[pos] + "'");
            Block b = block();
            if (b.key == "INCLUDE") {
                if (b.groups.size() != 1 || b.groups[0].has_blocks || b.groups[0].values.size() != 1)
                    fail(pos, "@INCLUDE takes one file name");
                if (depth > 20) fail(pos, "@INCLUDE nested too deeply");
                const std::string path = find_file(dir, b.groups[0].values[0]);
                std::string text;
                if (!read_text(path, text)) throw Error(b.where() + ": cannot open included file '" + path + "'");
                Parser p;
                p.s = strip_comments(text);
                p.name = path;
                p.dir = dir_of(path);
                p.depth = depth + 1;
                std::vector<Block> inc = p.blocks_until(0);
                for (Block& x : inc) out.push_back(std::move(x));
                continue;
            }
            out.push_back(std::move(b));
        }
    }

    Block block() {
        Block b;
        b.file = name;
        b.line = line_at(pos);
        ++pos;  // '@'
        const size_t k0 = pos;
        while (pos < s.size() && (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) ++pos;
        if (pos == k0) fail(pos, "empty keyword after '@'");
        b.key = s.substr(k0, pos - k0);
        for (;;) {
            const size_t save = pos;
            skip_ws();
            if (pos < s.size() && s[pos] == '{') {
                ++pos;
                b.groups.push_back(group());
            } else {
                pos = save;
                return b;
            }
        }
    }

    Group group() {  // after '{'
        Group g;
        skip_ws();
        if (pos < s.size() && s[pos] == '@') {
            g.has_blocks = true;
            g.children = blocks_until('}');
            ++pos;  // '}'
            return g;
        }
        const size_t start = pos;
        bool quote = false;
        while (pos < s.size()) {
            const char c = s[pos];
            if (c == '"') quote = !quote;
            else if (!quote && c == '}') break;
            else if (!quote && c == '@') fail(pos, "unexpected '@': " + detail::no_at(""));
            else if (!quote && c == '{') fail(pos, "unexpected '{' in a value list");
            ++pos;
        }
        if (pos >= s.size()) fail(start, "no '}' at the end of this value list");
        const std::string raw = s.substr(start, pos - start);
        ++pos;  // '}'
        // split at commas outside parentheses and quotes
        std::string cur;
        int par = 0;
        quote = false;
        bool any = false;
        auto store = [&](size_t at) {
            size_t a = 0, e = cur.size();
            while (a < e && std::isspace(static_cast<unsigned char>(cur[a]))) ++a;
            while (e > a && std::isspace(static_cast<unsigned char>(cur[e - 1]))) --e;
            std::string v = cur.substr(a, e - a);
            if (v.size() >= 2 && v.front() == '"' && v.back() == '"') v = v.substr(1, v.size() - 2);
            else if (v.empty()) fail(at, "empty value in a list");
            g.values.push_back(v);
            cur.clear();
        };
        for (size_t i = 0; i < raw.size(); ++i) {
            const char c = raw[i];
            if (c == '"') quote = !quote;
            if (!quote) {
                if (c == '(') ++par;
                if (c == ')') --par;
                if (c == ',' && par == 0) {
                    store(start + i);
                    continue;
                }
            }
            if (!std::isspace(static_cast<unsigned char>(c))) any = true;
            cur += c;
        }
        if (any || !g.values.empty()) store(pos);
        return g;
    }
};

// The expressions of the @SET_PARAMETERS blocks take the place of those with which the @PARAMETERS blocks define the
// same parameters, mostly in an included file; of several expressions for one parameter the last one counts
std::vector<Block> with_set_parameters(std::vector<Block> all) {
    std::vector<Block> set, out;
    for (Block& b : all) (b.key == "SET_PARAMETERS" ? set : out).push_back(std::move(b));
    if (set.empty()) return out;
    std::map<std::string, Block*> defined;
    for (Block& b : out)
        if (b.key == "PARAMETERS")
            for (Group& g : b.groups)
                for (Block& p : g.children) defined.emplace(p.key, &p);
    for (const Block& b : set) {
        if (b.groups.size() != 1 || (!b.groups[0].has_blocks && !b.groups[0].values.empty()))
            throw Error(b.where() + ": @SET_PARAMETERS: expected { @NAME {expression} ... }");
        for (const Block& p : b.groups[0].children) {
            const auto it = defined.find(p.key);
            if (it == defined.end())
                throw Error(p.where() + ": @" + p.key + ": the deck and its included files define no parameter of "
                            "this name (@SET_PARAMETERS changes parameters that @PARAMETERS defines)");
            *it->second = p;
        }
    }
    return out;
}

// the names in the values of a block and of the blocks inside it, without those of labels and other texts
void names_in(const Block& b, std::set<std::string>& names) {
    static const std::set<std::string> texts = {"LABEL",     "LABEL_KO",   "TITLE",   "TITLE_KO",   "SOURCE",
                                                "SOURCE_KO", "UNIT",       "X_LABEL", "X_LABEL_KO", "Y_LABEL",
                                                "Y_LABEL_KO"};
    if (texts.count(b.key)) return;
    for (const Group& g : b.groups) {
        for (const Block& c : g.children) names_in(c, names);
        for (const std::string& v : g.values)
            for (size_t k = 0, e; k < v.size(); k = e) {
                const auto part = [&](size_t i) {
                    return i < v.size() && (std::isalnum(static_cast<unsigned char>(v[i])) || v[i] == '_');
                };
                for (e = k; part(e); ++e) {
                }
                if (e > k) names.insert(v.substr(k, e - k));
                else ++e;
            }
    }
}

}  // namespace

std::string unused_parameters(const std::vector<Block>& blocks, const std::string& name) {
    std::set<std::string> used;
    for (const Block& b : blocks) {
        if (b.key == "INFORMATION") continue;  // texts and input fields of the page
        if (b.key != "PARAMETER_STUDY") {
            names_in(b, used);
            continue;
        }
        for (const Group& g : b.groups)  // a study varies its parameter, which something else must use
            for (const Block& c : g.children)
                if (c.key != "PARAMETER") names_in(c, used);
    }
    std::string list;
    int n = 0;
    for (const Block& b : blocks)
        if (b.key == "PARAMETERS")
            for (const Group& g : b.groups)
                for (const Block& p : g.children)
                    if (p.file == name && !used.count(p.key)) {
                        list += (n > 0 ? ", " : "") + p.key;
                        ++n;
                    }
    if (n == 0) return "";
    return "warning: nothing in the deck uses the parameter" + std::string(n > 1 ? "s " : " ") + list + "; " +
           (n > 1 ? "their values have" : "its value has") + " no effect on the results";
}

std::vector<Block> parse_text(const std::string& text, const std::string& name, const std::string& dir) {
    Parser p;
    p.s = Parser::strip_comments(text);
    p.name = name;
    p.dir = dir;
    return with_set_parameters(p.blocks_until(0));
}

std::vector<Block> parse_file(const std::string& path) {
    std::string text;
    if (!read_text(path, text)) throw Error("cannot open deck '" + path + "'");
    return parse_text(text, path, dir_of(path));
}

// ------------------------------------------------------------------------------------------------- expressions
namespace {

enum OpCode {
    OP_NUM, OP_T, OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_POW, OP_NEG,
    F_SIN, F_COS, F_TAN, F_ASIN, F_ACOS, F_ATAN, F_ATAN2, F_SINH, F_COSH, F_TANH, F_EXP, F_LOG, F_LOG10, F_SQRT,
    F_ABS, F_SIGN, F_FLOOR, F_CEIL, F_MIN, F_MAX, F_STEP, F_RAMP, F_RAMPINT, F_CLIP, F_IF,
    F_HDISK, F_HCYL, F_HRIM,
    OP_LT, OP_LE, OP_GT, OP_GE, OP_EQ, OP_NE
};

struct FuncDef {
    const char* name;
    int code, nmin, nmax;
};
const FuncDef kFuncs[] = {
    {"sin", F_SIN, 1, 1},     {"cos", F_COS, 1, 1},     {"tan", F_TAN, 1, 1},       {"asin", F_ASIN, 1, 1},
    {"acos", F_ACOS, 1, 1},   {"atan", F_ATAN, 1, 1},   {"atan2", F_ATAN2, 2, 2},   {"sinh", F_SINH, 1, 1},
    {"cosh", F_COSH, 1, 1},   {"tanh", F_TANH, 1, 1},   {"exp", F_EXP, 1, 1},       {"log", F_LOG, 1, 1},
    {"log10", F_LOG10, 1, 1}, {"sqrt", F_SQRT, 1, 1},   {"abs", F_ABS, 1, 1},       {"sign", F_SIGN, 1, 1},
    {"floor", F_FLOOR, 1, 1}, {"ceil", F_CEIL, 1, 1},   {"min", F_MIN, 1, 64},      {"max", F_MAX, 1, 64},
    {"step", F_STEP, 2, 2},   {"ramp", F_RAMP, 3, 3},   {"rampint", F_RAMPINT, 3, 3}, {"clip", F_CLIP, 3, 3},
    {"if", F_IF, 3, 3},
    // film coefficients of a rotor that turns (thermal/correlations.hpp)
    {"h_free_disk", F_HDISK, 4, 5}, {"h_rotating_cylinder", F_HCYL, 4, 4}, {"h_rim", F_HRIM, 5, 5},
};

double ramp_value(double t, double t0, double w) { return std::min(std::max((t - t0) / w, 0.0), 1.0); }
double ramp_integral(double t, double t0, double w) {
    if (t <= t0) return 0.0;
    if (t <= t0 + w) return (t - t0) * (t - t0) / (2.0 * w);
    return w / 2.0 + (t - t0 - w);
}

struct ExprParser {
    const std::string& s;
    const std::map<std::string, double>& params;
    bool allow_t;
    std::string where;
    size_t pos = 0;
    std::vector<Expr::Op> code;
    bool uses_t = false;

    [[noreturn]] void fail(const std::string& msg) const {
        throw Error(where + ": in expression '" + s + "': " + msg);
    }
    void ws() {
        while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    }
    void emit(int c, double v = 0.0, int n = 0) {
        Expr::Op o;
        o.code = c;
        o.value = v;
        o.nargs = n;
        code.push_back(o);
    }
    void expr() {  // comparison: sum [op sum], 1 or 0
        sum();
        ws();
        if (pos >= s.size()) return;
        int op = -1;
        const char c = s[pos], d = pos + 1 < s.size() ? s[pos + 1] : '\0';
        if (c == '<' && d == '=') op = OP_LE;
        else if (c == '>' && d == '=') op = OP_GE;
        else if (c == '=' && d == '=') op = OP_EQ;
        else if (c == '<' && d == '>') op = OP_NE;  // '!' starts a comment
        else if (c == '<') op = OP_LT;
        else if (c == '>') op = OP_GT;
        if (op < 0) return;
        pos += (op == OP_LT || op == OP_GT) ? 1 : 2;
        sum();
        emit(op);
    }
    void sum() {
        term();
        for (;;) {
            ws();
            if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) {
                const char c = s[pos++];
                term();
                emit(c == '+' ? OP_ADD : OP_SUB);
            } else return;
        }
    }
    void term() {
        unary();
        for (;;) {
            ws();
            if (pos < s.size() && (s[pos] == '*' || s[pos] == '/')) {
                const char c = s[pos++];
                unary();
                emit(c == '*' ? OP_MUL : OP_DIV);
            } else return;
        }
    }
    void unary() {
        ws();
        if (pos < s.size() && s[pos] == '-') {
            ++pos;
            unary();
            emit(OP_NEG);
            return;
        }
        if (pos < s.size() && s[pos] == '+') {
            ++pos;
            unary();
            return;
        }
        power();
    }
    void power() {
        primary();
        ws();
        if (pos < s.size() && s[pos] == '^') {
            ++pos;
            unary();
            emit(OP_POW);
        }
    }
    void primary() {
        ws();
        if (pos >= s.size()) fail("unexpected end");
        const char c = s[pos];
        if (c == '(') {
            ++pos;
            expr();
            ws();
            if (pos >= s.size() || s[pos] != ')') fail("')' expected");
            ++pos;
            return;
        }
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
            // correctly rounded and independent of the locale, as the literals of a compiler
            const char* b = s.c_str() + pos;
            double v = 0.0;
            const std::from_chars_result r = std::from_chars(b, s.c_str() + s.size(), v);
            if (r.ec != std::errc() || r.ptr == b) fail("invalid number");
            pos += size_t(r.ptr - b);
            emit(OP_NUM, v);
            return;
        }
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            const size_t a = pos;
            while (pos < s.size() && (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) ++pos;
            const std::string id = s.substr(a, pos - a);
            ws();
            if (pos < s.size() && s[pos] == '(') {
                const FuncDef* f = nullptr;
                for (const FuncDef& d : kFuncs)
                    if (id == d.name) f = &d;
                if (!f) fail("unknown function '" + id + "'");
                ++pos;
                int n = 0;
                ws();
                if (pos < s.size() && s[pos] == ')') fail("function '" + id + "' needs arguments");
                for (;;) {
                    expr();
                    ++n;
                    ws();
                    if (pos < s.size() && s[pos] == ',') {
                        ++pos;
                        continue;
                    }
                    if (pos < s.size() && s[pos] == ')') {
                        ++pos;
                        break;
                    }
                    fail("')' expected after the arguments of '" + id + "'");
                }
                if (n < f->nmin || n > f->nmax) fail("wrong number of arguments for '" + id + "'");
                emit(f->code, 0.0, n);
                return;
            }
            if (id == "t") {
                if (!allow_t) fail("the time t is not allowed here");
                uses_t = true;
                emit(OP_T);
                return;
            }
            if (id == "PI") return emit(OP_NUM, kPI);
            if (id == "DEG") return emit(OP_NUM, kPI / 180.0);
            if (id == "RPM") return emit(OP_NUM, kPI / 30.0);
            const auto it = params.find(id);
            if (it == params.end()) fail("unknown name '" + id + "'");
            emit(OP_NUM, it->second);
            return;
        }
        fail(std::string("unexpected '") + c + "'");
    }
};

}  // namespace

Expr Expr::parse(const std::string& s, const std::map<std::string, double>& params, bool allow_t,
                 const std::string& where) {
    ExprParser p{s, params, allow_t, where, 0, {}, false};
    p.expr();
    p.ws();
    if (p.pos != s.size()) p.fail(std::string("unexpected '") + s[p.pos] + "'");
    // stack depth of the program (Expr::eval holds 64 values)
    int depth = 0, top = 0;
    for (const Op& o : p.code) {
        if (o.code == OP_NUM || o.code == OP_T) ++top;
        else if (o.nargs > 0) top -= o.nargs - 1;  // functions
        else if (o.code != OP_NEG) --top;          // binary operators
        depth = std::max(depth, top);
    }
    if (depth > 60) p.fail("too deeply nested");
    Expr e;
    e.code_ = std::move(p.code);
    e.uses_t_ = p.uses_t;
    e.text_ = s;
    return e;
}

double Expr::eval(double t) const {
    double st[64];
    int n = 0;
    for (const Op& o : code_) {
        switch (o.code) {
        case OP_NUM: st[n++] = o.value; break;
        case OP_T: st[n++] = t; break;
        case OP_ADD: --n; st[n - 1] = st[n - 1] + st[n]; break;
        case OP_SUB: --n; st[n - 1] = st[n - 1] - st[n]; break;
        case OP_MUL: --n; st[n - 1] = st[n - 1] * st[n]; break;
        case OP_DIV: --n; st[n - 1] = st[n - 1] / st[n]; break;
        case OP_POW: --n; st[n - 1] = std::pow(st[n - 1], st[n]); break;
        case OP_NEG: st[n - 1] = -st[n - 1]; break;
        case F_SIN: st[n - 1] = std::sin(st[n - 1]); break;
        case F_COS: st[n - 1] = std::cos(st[n - 1]); break;
        case F_TAN: st[n - 1] = std::tan(st[n - 1]); break;
        case F_ASIN: st[n - 1] = std::asin(st[n - 1]); break;
        case F_ACOS: st[n - 1] = std::acos(st[n - 1]); break;
        case F_ATAN: st[n - 1] = std::atan(st[n - 1]); break;
        case F_ATAN2: --n; st[n - 1] = std::atan2(st[n - 1], st[n]); break;
        case F_SINH: st[n - 1] = std::sinh(st[n - 1]); break;
        case F_COSH: st[n - 1] = std::cosh(st[n - 1]); break;
        case F_TANH: st[n - 1] = std::tanh(st[n - 1]); break;
        case F_EXP: st[n - 1] = std::exp(st[n - 1]); break;
        case F_LOG: st[n - 1] = std::log(st[n - 1]); break;
        case F_LOG10: st[n - 1] = std::log10(st[n - 1]); break;
        case F_SQRT: st[n - 1] = std::sqrt(st[n - 1]); break;
        case F_ABS: st[n - 1] = std::fabs(st[n - 1]); break;
        case F_SIGN: st[n - 1] = st[n - 1] > 0.0 ? 1.0 : (st[n - 1] < 0.0 ? -1.0 : 0.0); break;
        case F_FLOOR: st[n - 1] = std::floor(st[n - 1]); break;
        case F_CEIL: st[n - 1] = std::ceil(st[n - 1]); break;
        case F_MIN:
        case F_MAX: {
            double v = st[n - o.nargs];
            for (int i = n - o.nargs + 1; i < n; ++i) v = o.code == F_MIN ? std::min(v, st[i]) : std::max(v, st[i]);
            n -= o.nargs - 1;
            st[n - 1] = v;
            break;
        }
        case F_STEP: --n; st[n - 1] = st[n - 1] > st[n] ? 1.0 : 0.0; break;
        case F_RAMP: n -= 2; st[n - 1] = ramp_value(st[n - 1], st[n], st[n + 1]); break;
        case F_RAMPINT: n -= 2; st[n - 1] = ramp_integral(st[n - 1], st[n], st[n + 1]); break;
        case F_CLIP: n -= 2; st[n - 1] = std::min(std::max(st[n - 1], st[n]), st[n + 1]); break;
        case F_IF: n -= 2; st[n - 1] = st[n - 1] != 0.0 ? st[n] : st[n + 1]; break;
        case F_HDISK:
            n -= o.nargs - 1;
            st[n - 1] = thermal::cor::free_disk_h(st[n - 1], st[n], st[n + 1], st[n + 2],
                                                  o.nargs == 5 ? st[n + 3] : 1.0);
            break;
        case F_HCYL:
            n -= 3;
            st[n - 1] = thermal::cor::rotating_cylinder_h(st[n - 1], st[n], st[n + 1], st[n + 2]);
            break;
        case F_HRIM:
            n -= 4;
            st[n - 1] = thermal::cor::rim_h(st[n - 1], st[n], st[n + 1], st[n + 2], st[n + 3]);
            break;
        case OP_LT: --n; st[n - 1] = st[n - 1] < st[n] ? 1.0 : 0.0; break;
        case OP_LE: --n; st[n - 1] = st[n - 1] <= st[n] ? 1.0 : 0.0; break;
        case OP_GT: --n; st[n - 1] = st[n - 1] > st[n] ? 1.0 : 0.0; break;
        case OP_GE: --n; st[n - 1] = st[n - 1] >= st[n] ? 1.0 : 0.0; break;
        case OP_EQ: --n; st[n - 1] = st[n - 1] == st[n] ? 1.0 : 0.0; break;
        case OP_NE: --n; st[n - 1] = st[n - 1] != st[n] ? 1.0 : 0.0; break;
        default: break;
        }
    }
    return n > 0 ? st[n - 1] : 0.0;
}

double eval_number(const std::string& s, const std::map<std::string, double>& params, const std::string& where) {
    return Expr::parse(s, params, false, where).eval();
}

// ------------------------------------------------------------------------------------------------- time functions
double TimeFunction::operator()(double t) const {
    switch (type) {
    case CONSTANT: return c;
    case EXPRESSION: return e.eval(t);
    case TABLE: {
        if (t <= T.front()) return V.front();
        if (t >= T.back()) return V.back();
        const size_t i = size_t(std::upper_bound(T.begin(), T.end(), t) - T.begin()) - 1;
        return V[i] + (V[i + 1] - V[i]) * (t - T[i]) / (T[i + 1] - T[i]);
    }
    case TABLE_INTEGRAL: {
        if (t <= T.front()) return V.front() * (t - T.front());
        double s = 0.0;
        size_t i = 0;
        for (; i + 1 < T.size() && T[i + 1] <= t; ++i) s += 0.5 * (V[i] + V[i + 1]) * (T[i + 1] - T[i]);
        if (i + 1 >= T.size()) return s + V.back() * (t - T.back());
        const double v = V[i] + (V[i + 1] - V[i]) * (t - T[i]) / (T[i + 1] - T[i]);
        return s + 0.5 * (V[i] + v) * (t - T[i]);
    }
    }
    return 0.0;
}

}  // namespace deck
}  // namespace rd
