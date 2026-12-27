/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * units.cpp - units of the values in a deck (units.hpp).
 */
#include "ui/units.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "deck/deck.hpp"
#include "ui/catalog.hpp"
#include "ui/reading.hpp"

namespace rd {
namespace ui {

namespace {

bool is_letter(char c) { return std::isalpha(static_cast<unsigned char>(c)) != 0; }
bool is_digit(char c) { return c >= '0' && c <= '9'; }
bool is_name(char c) { return is_letter(c) || is_digit(c) || c == '_'; }
std::string upper(std::string s) {
    for (char& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
std::string trimmed(const std::string& s) {
    const char* const space = " \t\r\n";
    const size_t a = s.find_first_not_of(space);
    return a == std::string::npos ? "" : s.substr(a, s.find_last_not_of(space) - a + 1);
}

// ------------------------------------------------------------------------------------------------ units of the marks
// what the numbers of a unit need to become numbers in m, kg, s, N, Pa and rad
struct Unit {
    bool known = false;
    int ten = 0;         // power of ten: -3 for mm, 9 for GPa
    int turn = 0;        // 1: the factor from rpm, degrees or Hz to rad/s and rad; -1: its inverse
    bool other = false;  // another factor: inch, pound, hour
    int kgf = 0;         // power of kgf; a weight in kgf is a mass of as many kg
    bool weight = false;  // the other factor is that of kgf alone
};
// kind of a quantity: the powers of m, kg, s and K
typedef std::array<int, 4> Powers;
struct Kind {
    bool known = false;
    Powers p{{0, 0, 0, 0}};
};

// the words of a unit with their powers: "N s/m" gives N 1, s 1, m -1
typedef std::vector<std::pair<std::string, int>> Words;
Words words_of(const std::string& mark) {
    std::string s;  // the micro sign as u, the degree sign as deg, raised digits as digits, other signs as spaces
    for (size_t k = 0; k < mark.size();) {
        static const std::pair<const char*, const char*> signs[] = {
            {"\xC2\xB5", "u"}, {"\xCE\xBC", "u"}, {"\xC2\xB0", " deg "}, {"\xC2\xB2", "2"}, {"\xC2\xB3", "3"},
            {"\xE2\x81\xB4", "4"}, {"\xE2\x81\xBB", "-"}, {"\xC2\xB9", "1"}};
        const unsigned char c = static_cast<unsigned char>(mark[k]);
        if (c < 0x80) {
            s += mark[k++];
            continue;
        }
        const size_t n = c < 0xE0 ? 2 : c < 0xF0 ? 3 : 4;
        std::string sign = " ";
        for (const auto& x : signs)
            if (mark.compare(k, n, x.first) == 0) sign = x.second;
        s += sign;
        k += n;
    }
    Words words;
    int side = 1, outer = 1;
    for (size_t k = 0; k < s.size();) {
        if (s[k] == '/') side = -1;
        if (!is_letter(s[k])) {
            ++k;
            continue;
        }
        const size_t a = k;
        while (k < s.size() && is_letter(s[k])) ++k;
        std::string word = s.substr(a, k - a);
        if (word == "per") {  // kg/s per rad/s
            outer = -1;
            side = 1;
            continue;
        }
        size_t e = k;
        if (e < s.size() && s[e] == '^') ++e;
        const bool minus = e < s.size() && s[e] == '-';
        if (minus) ++e;
        int power = side * outer;
        for (const char* q : {"m", "kg", "g"})  // W/mK and J/kgK
            if (word == std::string(q) + "K") {
                words.emplace_back(q, power);
                word = "K";
            }
        if (e < s.size() && is_digit(s[e])) {
            power *= (s[e] - '0') * (minus ? -1 : 1);
            k = e + 1;
        }
        words.emplace_back(word, power);
    }
    // the degree of a temperature
    for (size_t i = 0; i + 1 < words.size(); ++i)
        if (words[i].first == "deg" && words[i + 1].first == "C") words.erase(words.begin() + std::ptrdiff_t(i));
    return words;
}
bool among(const char* names, const std::string& word) {
    return std::string(names).find(" " + word + " ") != std::string::npos;
}
// a speed of rotation: revolutions per minute in several notations
bool is_rpm(const std::string& mark) {
    return among(" rev/min r/min 1/min U/min tr/min obr/min min^-1 min-1 min\xE2\x81\xBB\xC2\xB9 ", mark);
}

Unit unit_of(const std::string& mark) {
    static const struct { const char* names; int ten, turn; bool other; } units[] = {
        {" m kg s N Ns Nm Nms kNmm Pa W J K C degC rad ", 0, 0, false},
        {" cm Ncm ", -2, 0, false},
        {" mm g ms mN Nmm mPa cP mrad ", -3, 0, false},
        {" um micron microns micrometer micrometers mg us cSt ", -6, 0, false},
        {" mbar hPa ", 2, 0, false},
        {" km kN KN kNs kNm kPa kW kJ t tonne tonnes ", 3, 0, false},
        {" bar ", 5, 0, false},
        {" MN MPa Mpa MW ", 6, 0, false},
        {" GPa Gpa ", 9, 0, false},
        {" rpm RPM rev rps Hz hz deg degree degrees ", 0, 1, false},
        {" krpm kHz ", 3, 1, false},
        {" in inch inches ft foot feet mil mils thou lb lbs lbm lbf kgf oz slug psi ksi atm hp PS min h hr kt kts knot "
         "knots mph ", 0, 0, true}};
    // units of the same quantity: m/in is a factor
    static const char* const same[] = {" km m mm cm um in inch ft mil mils ", " kg g mg lb lbs lbm oz slug ",
                                       " N kN MN lbf kgf ", " Pa kPa MPa GPa bar psi ksi ", " s ms min h hr ",
                                       " W kW MW hp "};
    Unit u;
    if (mark == "-" || mark == "1" || mark == "%") {
        u.known = true;
        u.ten = mark == "%" ? -2 : 0;
        return u;
    }
    if (is_rpm(mark)) return unit_of("rpm");
    if (mark == "km/h" || mark == "kph") {  // one factor, 1 / 3.6, not 1000 and 1 / 3600
        u.known = u.other = true;
        return u;
    }
    const Words words = words_of(mark);
    u.weight = true;
    for (const auto& w : words) {
        bool found = false;
        for (const auto& x : units)
            if (among(x.names, w.first)) {
                found = true;
                u.ten += w.second * x.ten;
                u.turn += w.second * x.turn;
                u.other = u.other || x.other;
                if (w.first == "kgf") u.kgf += w.second;
                else if (x.other) u.weight = false;
            }
        if (!found) return Unit();
        u.known = true;
    }
    u.weight = u.weight && u.kgf != 0;
    for (const char* q : same)
        if (words.size() == 2 && words[1].second < 0 && among(q, words[0].first) && among(q, words[1].first))
            u.other = false;
    return u;
}

Kind kind_of(const std::string& mark) {
    static const struct { const char* names; Powers p; } kinds[] = {
        {" km m mm cm um micron microns micrometer micrometers in inch inches ft foot feet mil mils thou ",
         {{1, 0, 0, 0}}},
        {" kt kts knot knots mph ", {{1, 0, -1, 0}}},
        {" cSt ", {{2, 0, -1, 0}}},
        {" kg g mg t tonne tonnes lbm slug ", {{0, 1, 0, 0}}},
        {" s ms us min h hr ", {{0, 0, 1, 0}}},
        {" N kN KN MN mN lbf kgf ", {{1, 1, -2, 0}}},
        {" Ns kNs ", {{1, 1, -1, 0}}},
        {" Nm kNm Nmm Ncm kNmm J kJ ", {{2, 1, -2, 0}}},
        {" Nms ", {{2, 1, -1, 0}}},
        {" Pa mPa hPa mbar kPa MPa Mpa GPa Gpa bar atm psi ksi ", {{-1, 1, -2, 0}}},
        {" cP ", {{-1, 1, -1, 0}}},
        {" W kW MW hp PS ", {{2, 1, -3, 0}}},
        {" K C degC ", {{0, 0, 0, 1}}},
        {" rad mrad deg degree degrees rev ", {{0, 0, 0, 0}}},
        {" rpm RPM krpm rps Hz hz kHz ", {{0, 0, -1, 0}}}};
    Kind k;
    if (mark == "-" || mark == "1" || mark == "%") {
        k.known = true;
        return k;
    }
    if (is_rpm(mark)) return kind_of("rpm");
    for (const auto& w : words_of(mark)) {
        bool found = false;
        for (const auto& x : kinds)
            if (among(x.names, w.first)) {
                found = true;
                for (size_t i = 0; i < k.p.size(); ++i) k.p[i] += w.second * x.p[i];
            }
        if (!found) return Kind();
        k.known = true;
    }
    return k;
}
// factor of a unit to m, kg, s, N, Pa and rad, 0 if one of its words is not known. A turn has 2 pi
double factor_of(const std::string& mark) {
    static const double turn = 6.28318530717958647693;
    static const struct { const char* names; double f; } factors[] = {
        {" m kg s N Ns Nm Nms kNmm J Pa W K rad ", 1.0}, {" km kN KN kNs kNm kJ kPa kW t tonne tonnes ", 1e3},
        {" MN MPa Mpa MW ", 1e6}, {" GPa Gpa ", 1e9}, {" mbar hPa ", 1e2}, {" cm Ncm ", 1e-2},
        {" mm g ms mN Nmm mPa cP mrad ", 1e-3},
        {" um micron microns micrometer micrometers mg us cSt ", 1e-6}, {" in inch inches ", 0.0254},
        {" ft foot feet ", 0.3048}, {" mil mils thou ", 25.4e-6}, {" lb lbs lbm ", 0.45359237},
        {" oz ", 0.028349523125}, {" slug ", 14.59390294}, {" min ", 60.0}, {" h hr ", 3600.0}, {" lbf ", 4.4482216153},
        {" kgf ", 9.80665}, {" bar ", 1e5}, {" atm ", 101325.0}, {" psi ", 6894.757293}, {" ksi ", 6894757.293},
        {" hp ", 745.6998716}, {" PS ", 735.49875},
        {" deg degree degrees ", turn / 360.0}, {" rev rps Hz hz ", turn}, {" kHz ", 1e3 * turn},
        {" rpm RPM ", turn / 60.0}, {" krpm ", 1e3 * turn / 60.0}, {" kt kts knot knots ", 1852.0 / 3600.0},
        {" mph ", 0.44704}};
    if (is_rpm(mark)) return turn / 60.0;
    if (mark == "kph") return 1.0 / 3.6;
    double f = 1.0;
    const Words words = words_of(mark);
    for (const auto& w : words) {
        double one = 0.0;
        for (const auto& x : factors)
            if (among(x.names, w.first)) one = x.f;
        if (one == 0.0) return 0.0;
        f *= std::pow(one, w.second);
    }
    return words.empty() ? 0.0 : f;
}

// unit behind a number of a text, at the position k: "N s/m" for "2000 N s/m and"; "" if there is none. end: position
// behind the unit
std::string unit_behind(const std::string& text, size_t k, size_t* end = nullptr) {
    static const std::pair<const char*, const char*> signs[] = {
        {"\xC2\xB5", "u"}, {"\xCE\xBC", "u"}, {"\xC2\xB0", "deg"}, {"\xC2\xB2", "2"}, {"\xC2\xB3", "3"},
        {"\xE2\x81\xB4", "4"}, {"\xE2\x81\xBB", "-"}, {"\xC2\xB9", "1"}, {"\xC2\xB7", "*"},
        {"\xE2\x8B\x85", "*"}, {"\xE2\x88\x99", "*"}, {"\xC2\xA0", " "}, {"\xE2\x80\x89", " "},
        {"\xE2\x80\xAF", " "}};
    std::string s;
    std::vector<size_t> from;  // position in the text of each character of s
    while (k < text.size() && s.size() < 40 && text[k] != '\n') {
        from.resize(s.size(), from.empty() ? k : from.back());
        from.push_back(k);
        if (static_cast<unsigned char>(text[k]) < 0x80) {
            s += text[k++];
            continue;
        }
        bool found = false;
        for (const auto& x : signs) {
            const size_t n = std::string(x.first).size();
            if (found || text.compare(k, n, x.first) != 0) continue;
            s += x.second;
            k += n;
            found = true;
        }
        if (!found) break;  // a letter of another script
    }
    from.resize(s.size(), from.empty() ? k : from.back());
    from.push_back(k);
    if (end) *end = from.front();
    const auto skip = [&](size_t& p) {
        while (p < s.size() && s[p] == ' ') ++p;
    };
    const auto word_at = [&](size_t p) {
        size_t e = p;
        while (e < s.size() && is_letter(s[e])) ++e;
        return s.substr(p, e - p);
    };
    std::string unit, last;
    bool group = false;  // W/(m K)
    for (size_t p = 0;;) {
        size_t q = p;
        skip(q);
        const bool space = q > p;
        bool joint = false;
        if (!unit.empty() && q < s.size() && (s[q] == '/' || s[q] == '*' || (s[q] == '-' && !space))) {
            joint = true;
            group = s[q] == '/' && q + 1 < s.size() && s[q + 1] == '(';
            q += group ? 2 : 1;
            skip(q);
        }
        const std::string word = word_at(q);
        if (joint && !word.empty() && factor_of(word) == 0.0) return "";  // W/mK
        if (word.empty() || factor_of(word) == 0.0) break;
        size_t e = q + word.size(), next = e;
        skip(next);
        const std::string behind = word_at(next);
        if (word == "deg" && (behind == "C" || behind == "F" || behind == "K")) return "";
        if (word == "in" && !joint && unit.empty() && space &&
            among(" the a an each both all its total series parallel this that steps one two order ", behind))
            break;  // 10 in the middle
        if (word == "in" && !joint && !unit.empty() && !among(" lb lbs lbf lbm oz ", last)) break;  // 10 N in ...
        if (e < s.size() && s[e] == '^') ++e;
        if (e + 1 < s.size() && s[e] == '-' && is_digit(s[e + 1])) ++e;
        while (e < s.size() && is_digit(s[e])) ++e;
        if (group && e < s.size() && s[e] == ')') {
            ++e;
            group = false;
        }
        unit = trimmed(s.substr(0, e));
        last = word;
        p = e;
        if (end) *end = from[e];
    }
    std::replace(unit.begin(), unit.end(), '*', ' ');
    return unit;
}

std::string unit_text(const Powers& p) {
    static const char* const names[] = {"m", "kg", "s", "K"};
    static const std::map<Powers, const char*> derived = {
        {{{1, 1, -2, 0}}, "N"}, {{{0, 1, -2, 0}}, "N/m"}, {{{2, 1, -2, 0}}, "N m"}, {{{-1, 1, -2, 0}}, "Pa"},
        {{{0, 1, -1, 0}}, "N s/m"}, {{{2, 1, -1, 0}}, "N m s"}, {{{2, 1, -3, 0}}, "W"}, {{{1, 0, -2, 0}}, "m/s^2"}};
    const auto d = derived.find(p);
    if (d != derived.end()) return d->second;
    std::string o;
    for (size_t i : {size_t(1), size_t(0), size_t(2), size_t(3)})
        if (p[i] != 0)
            o += (o.empty() ? "" : " ") + std::string(names[i]) + (p[i] == 1 ? "" : "^" + std::to_string(p[i]));
    return o.empty() ? "-" : o;
}

// ------------------------------------------------------------------------------------------------ expressions
// What the value of an expression still needs to be in SI units. A number such as 1000 can be a conversion or a part of
// the data; the sets hold both answers.
struct Need {
    std::set<int> ten{0}, turn{0};
    bool other = false;    // holds a value in inches, pounds or hours without a factor
    bool number = false;   // made of numbers alone
    double value = 0.0;    // of a number
    bool pi = false;       // number that is computed from pi
    bool torque = false;   // number in a formula with a factor such as 9550, whose thousands belong to units
    bool unknown = false;  // nothing can be said
    bool mixed = false;    // adds values in different units
    std::vector<std::string> names;  // of the parameters that are not in SI units
    Kind kind{true, {{0, 0, 0, 0}}};
    int kgf = 0;            // power of a weight in kgf that has no factor to N yet: a mass of as many kg
    bool weight = false;    // other is true because of kgf alone
    bool constant = false;  // RPM or DEG: with a number, {100 * RPM}, the unit is not known
    bool data = false;      // holds a parameter
    bool open() const { return !unknown && !names.empty() && (mixed || other || !ten.count(0) || !turn.count(0)); }
};

bool small_whole(double v) { return v == std::floor(v) && std::fabs(v) <= 12.0 && v != 10.0; }
bool power_of_ten(double v, int& k) {
    if (!(v > 0.0)) return false;
    const double p = std::log10(v);
    k = int(std::lround(p));
    return std::fabs(p - k) < 1e-9;
}
// 30 / pi with thousands of another unit, such as 9550 of the torque 9550 P / N in N m with P in kW and N in rpm: their
// power of ten
const int* torque_factor(double v) {
    static const std::pair<double, int> all[] = {{9.5492966, 0}, {9549.2966, 3}, {9549296.6, 6}};
    for (const auto& x : all)
        if (std::fabs(std::fabs(v) / x.first - 1.0) < 2e-3) return &x.second;
    return nullptr;
}
// conversions for which a number can stand
std::set<int> tens(const Need& n) {
    if (!n.number) return n.ten;
    std::set<int> o{0};
    const double v = std::fabs(n.value);
    int k = 0;
    if (const int* t = torque_factor(v)) return {-*t};
    if (power_of_ten(v, k)) {
        if (n.torque) return {-k};
        o.insert(-k);
    } else if (v > 0.0 && (v < 0.1 || v >= 100.0)) {  // 2000: twice and thousand
        k = int(std::floor(std::log10(v)));
        for (int i = k - 1; i <= k + 1; ++i) o.insert(-i);
    }
    return o;
}
std::set<int> turns(const Need& n) {
    if (!n.number) return n.turn;
    const auto is = [&](double f) { return std::fabs(std::fabs(n.value) / f - 1.0) < 2e-3; };
    // these are nothing but conversions: 30 / pi, also with a power in kW, hp or PS, 180 / pi, and their inverses
    if (torque_factor(n.value) || is(57.295780) || is(7120.9142) || is(7023.5136) || is(5252.1131)) return {1};
    if (is(0.10471976) || is(0.017453293)) return {-1};
    bool can = n.pi;
    for (double f : {30.0, 60.0, 120.0, 180.0, 360.0, 3600.0, 6.2831853, 0.15915494}) can = can || is(f);
    return can ? std::set<int>{-1, 0, 1} : std::set<int>{0};
}
// a factor from inches, pounds or hours
bool closes(const Need& n) {
    int k = 0;
    return n.number ? !small_whole(n.value) && !power_of_ten(std::fabs(n.value), k) : !n.other;
}

// a number that has no unit of its own: 2, 0.5, 1000, pi / 4 or the factor of a unit, but not 9.81 or 7850 pi / 4
bool plain_factor(const Need& n) {
    static const double pi = 3.14159265358979323846;
    const auto plain = [](double v) {
        int k = 0;
        if (power_of_ten(v, k)) return true;
        for (double f : {30.0, 60.0, 120.0, 180.0, 360.0, 3600.0, 0.0254, 0.3048, 0.45359237, 4.4482216, 6894.7573})
            if (std::fabs(v / f - 1.0) < 1e-6 || std::fabs(v * f - 1.0) < 1e-6) return true;
        for (double f : {1.0, 32.0, 64.0, 180.0})  // 2, 0.75, 1 / 64 (of a second moment of area)
            if (v <= 12.0 && std::fabs(f * v - std::round(f * v)) < 1e-9 && std::round(f * v) >= 1.0) return true;
        return false;
    };
    const double v = std::fabs(n.value);
    if (!(v > 0.0)) return true;
    return plain(v) || (n.pi && (plain(v / pi) || plain(v * pi) || plain(v / pi / pi)));
}

// as soon as a conversion fits, further numbers are data
void fits(std::set<int>& x) {
    if (x.count(0)) x = {0};
}

const Powers ACCELERATION{{1, 0, -2, 0}};
// the kind of a number beside a value whose power of kgf is given; 9.81 is the factor from kgf to N, which takes away
// the kgf, or else the gravity
Kind kind_of_number(const Need& n, int power, int& kgf) {
    Kind k;
    const double v = std::fabs(n.value);
    int ten = 0;
    const bool gravity = std::fabs(v / 9.80665 - 1.0) < 1e-3;  // also 9.8 and 9.81
    bool factor = gravity;
    for (double g : {9.80665, 9.807, 9.81}) factor = factor || power_of_ten(v / g, ten);
    if (factor && kgf == power) {
        kgf = 0;
        k.known = true;
    } else if (gravity && kgf == 0) {
        k.known = true;
        for (size_t i = 0; i < k.p.size(); ++i) k.p[i] = ACCELERATION[i];
    } else {
        k.known = !gravity && plain_factor(n);
    }
    return k;
}

Need product(const Need& a, const Need& b, int sign) {
    Need r;
    if (a.number && b.number) {
        r.number = true;
        r.value = sign > 0 ? a.value * b.value : b.value != 0.0 ? a.value / b.value : 0.0;
        r.pi = a.pi || b.pi;
        r.torque = a.torque || b.torque;
        return r;
    }
    r.ten.clear();
    r.turn.clear();
    for (int x : tens(a))
        for (int y : tens(b)) r.ten.insert(x + sign * y);
    for (int x : turns(a))
        for (int y : turns(b)) r.turn.insert(x + sign * y);
    fits(r.ten);
    fits(r.turn);
    r.other = (a.other && !closes(b)) || (b.other && !closes(a));
    r.unknown = a.unknown || b.unknown;
    r.mixed = a.mixed || b.mixed;
    r.data = a.data || b.data;
    r.weight = r.other && (a.weight || !a.other) && (b.weight || !b.other);
    r.kgf = a.kgf + sign * b.kgf;
    const Kind x = a.number ? kind_of_number(a, 1, r.kgf) : a.kind;
    const Kind y = b.number ? kind_of_number(b, sign, r.kgf) : b.kind;
    r.kind.known = x.known && y.known && !(a.number && b.constant) && !(b.number && a.constant);
    for (size_t i = 0; i < r.kind.p.size(); ++i) r.kind.p[i] = x.p[i] + sign * y.p[i];
    r.names = a.names;
    r.names.insert(r.names.end(), b.names.begin(), b.names.end());
    if (!r.unknown && !r.open()) r.names.clear();
    return r;
}
Need sum(const Need& a, const Need& b, int sign) {
    if (a.number && b.number) {
        Need r = a;
        r.value += sign * b.value;
        r.pi = a.pi || b.pi;
        return r;
    }
    if (a.number) return b;  // the number has the unit of the other value
    if (b.number) return a;
    Need r = a;
    const auto common = [&](const std::set<int>& x, const std::set<int>& y) {
        std::set<int> o;
        for (int v : x)
            if (y.count(v)) o.insert(v);
        if (!o.empty()) return o;
        r.mixed = true;
        return x;
    };
    r.ten = common(a.ten, b.ten);
    r.turn = common(a.turn, b.turn);
    r.other = a.other || b.other;
    r.unknown = a.unknown || b.unknown;
    r.mixed = r.mixed || b.mixed;
    r.data = a.data || b.data;
    r.weight = r.other && (a.weight || !a.other) && (b.weight || !b.other);
    r.kind.known = a.kind.known && b.kind.known && a.kind.p == b.kind.p && a.kgf == b.kgf;
    r.names.insert(r.names.end(), b.names.begin(), b.names.end());
    return r;
}
Need raised(const Need& a, const Need& b) {
    Need r = a;
    if (a.number && b.number) {
        r.value = std::pow(a.value, b.value);
        return r;
    }
    if (!b.number) {
        r.unknown = true;
        r.kind.known = false;
        return r;
    }
    const auto power = [&](int& p) {
        const double q = p * b.value;
        r.kind.known = r.kind.known && q == std::floor(q);
        p = int(std::lround(q));
    };
    for (int& p : r.kind.p) power(p);
    power(r.kgf);
    const auto times = [&](const std::set<int>& x) {
        std::set<int> o;
        for (int v : x) {
            const double p = v * b.value;
            if (std::fabs(p - std::round(p)) < 1e-9) o.insert(int(std::lround(p)));
        }
        return o;
    };
    r.ten = times(a.ten);
    r.turn = times(a.turn);
    r.unknown = r.unknown || r.ten.empty() || r.turn.empty();
    return r;
}

struct Reader {
    const std::string& s;
    const std::map<std::string, Need>& parameters;
    size_t k = 0;
    bool bad = false, torque = false;

    bool take(char c) {
        while (k < s.size() && std::isspace(static_cast<unsigned char>(s[k]))) ++k;
        if (k >= s.size() || s[k] != c) return false;
        ++k;
        return true;
    }
    Need read() {
        for (const TextNumber& x : numbers_of(s)) torque = torque || torque_factor(x.value);
        Need n = terms();
        while (k < s.size() && std::isspace(static_cast<unsigned char>(s[k]))) ++k;
        n.unknown = n.unknown || bad || k < s.size();
        return n;
    }
    Need terms() {
        Need n = factors();
        while (!bad) {
            if (take('+')) n = sum(n, factors(), 1);
            else if (take('-')) n = sum(n, factors(), -1);
            else break;
        }
        return n;
    }
    Need factors() {
        Need n = power();
        while (!bad) {
            if (take('*')) n = product(n, power(), 1);
            else if (take('/')) n = product(n, power(), -1);
            else break;
        }
        return n;
    }
    Need power() {
        if (take('-')) {
            Need n = power();
            n.value = -n.value;
            return n;
        }
        if (take('+')) return power();
        const Need n = primary();
        return take('^') ? raised(n, power()) : n;
    }
    Need primary() {
        Need n;
        if (take('(')) {
            n = terms();
            bad = bad || !take(')');
            return n;
        }
        if (k >= s.size()) bad = true;
        if (bad) return n;
        if (is_digit(s[k]) || s[k] == '.') {
            char* end = nullptr;
            n.number = true;
            n.torque = torque;
            n.value = std::strtod(s.c_str() + k, &end);
            k = size_t(end - s.c_str());
            return n;
        }
        const size_t a = k;
        while (k < s.size() && is_name(s[k])) ++k;
        const std::string name = upper(s.substr(a, k - a));
        if (name.empty()) {
            bad = true;
            return n;
        }
        if (take('(')) return function(name);
        if (name == "PI") {
            n.number = n.pi = true;
            n.value = 3.14159265358979323846;
        } else if (name == "RPM" || name == "DEG") {
            n.turn = {-1};
            n.constant = true;
        } else {
            const auto it = parameters.find(name);
            if (it != parameters.end()) return it->second;
            n.unknown = true;
            n.kind.known = false;
        }
        return n;
    }
    Need function(const std::string& name) {
        Need n = terms();
        const bool same = name == "MIN" || name == "MAX" || name == "ABS";
        while (!bad && take(',')) {
            const Need m = terms();
            if (same) n = sum(n, m, 1);
            else n.unknown = n.unknown || m.unknown;
        }
        bad = bad || !take(')');
        if (same) return n;
        if (name == "SQRT") {
            Need half;
            half.number = true;
            half.value = 0.5;
            return raised(n, half);
        }
        // an angle in degrees stays open; every other function gives a number without a unit
        const bool angle = name == "SIN" || name == "COS" || name == "TAN";
        if (angle && n.open()) {
            n.kind = Need().kind;
            return n;
        }
        Need r;
        r.unknown = n.unknown;
        r.kind.known = angle;
        r.data = n.data;
        return r;
    }
};

// a value that is written with a conversion in its own braces, for example {1000 * RPM}
bool converts(const std::string& value) {
    if (value.find_first_of("*/") == std::string::npos) return false;
    const std::string v = upper(value);
    for (const char* name : {"RPM", "DEG", "PI"})
        if (v.find(name) != std::string::npos) return true;
    for (const TextNumber& n : numbers_of(value)) {
        int k = 0;
        if ((power_of_ten(n.value, k) && k != 0) || n.value != std::floor(n.value) || n.value >= 60.0) return true;
    }
    return false;
}

std::vector<std::string> parts(const std::string& list) {
    std::vector<std::string> o(1);
    int depth = 0;
    for (char c : list) {
        depth += c == '(' ? 1 : c == ')' ? -1 : 0;
        if (c == ',' && depth == 0) o.emplace_back();
        else o.back() += c;
    }
    return o;
}

// a value has this kind; one in kgf is a force or a mass
bool is_kind(const Need& n, const Powers& p) {
    if (n.kind.p == p) return true;
    Powers mass = n.kind.p;
    for (size_t i = 0; i < mass.size(); ++i) mass[i] -= n.kgf * ACCELERATION[i];
    return n.kgf != 0 && mass == p;
}

// parameters of a deck in their order, as far as their kinds are known; wrong: the ones whose formula has another unit
// than their mark and whose place is not among the known ones
std::map<std::string, Need> kinds_of(const std::string& deck, std::map<std::string, std::string>& units,
                                     std::string& wrong, const Places& known) {
    std::map<std::string, Need> state;
    for (const DeckValue& v : deck_values(deck)) {
        const Kind mark = kind_of(v.unit);
        Need n;
        if (!v.plain) n = Reader{v.value, state}.read();
        const bool given = v.plain || n.number || n.unknown || !n.kind.known;  // the formula does not tell the kind
        if (given) {
            n.kind = mark;
        } else if (mark.known && !is_kind(n, mark.p)) {
            n.kind.known = false;
            if (!known.count(place_of(v.name, v.value)))
                wrong += "line " + std::to_string(v.line) + ": @" + v.name + " {" + trimmed(v.value) +
                         "} has the mark [" + v.unit + "], but the unit of the formula is " + unit_text(n.kind.p) +
                         "\n";
        } else if (mark.known) {
            n.kind = mark;
        }
        if (mark.known) n.kgf = unit_of(v.unit).kgf;
        n.number = n.pi = n.unknown = n.constant = false;
        n.data = true;
        state[upper(v.name)] = n;
        if (given || mark.known) units[upper(v.name)] = v.unit;
    }
    return state;
}

// a value of a keyword: the kinds of its numbers in their order, or one for all
struct Place {
    const char *parent, *key;
    std::vector<Powers> kinds;
    const char* unit;
};
const std::vector<Place>& places() {
    static const Powers length{{1, 0, 0, 0}}, mass{{0, 1, 0, 0}}, inertia{{2, 1, 0, 0}}, force{{1, 1, -2, 0}},
        moment{{2, 1, -2, 0}}, stiffness{{0, 1, -2, 0}}, damping{{0, 1, -1, 0}}, turn_damping{{2, 1, -1, 0}},
        rate{{0, 0, -1, 0}}, time{{0, 0, 1, 0}}, none{{0, 0, 0, 0}};
    static const std::vector<Place> all = {
        {"LINK_NAME", "STIFFNESS", {stiffness}, "N/m"},
        {"LINK_NAME", "DAMPING", {damping}, "N s/m"},
        {"LINK_NAME", "TILT_STIFFNESS", {moment}, "N m/rad"},
        {"LINK_NAME", "TILT_DAMPING", {turn_damping}, "N m s/rad"},
        {"DISK_NAME", "MASS", {mass}, "kg"},
        {"DISK_NAME", "POLAR_INERTIA", {inertia}, "kg m^2"},
        {"DISK_NAME", "TRANSVERSE_INERTIA", {inertia}, "kg m^2"},
        {"DISK_NAME", "OUTER_DIAMETER", {length}, "m"},
        {"DISK_NAME", "INNER_DIAMETER", {length}, "m"},
        {"DISK_NAME", "WIDTH", {length}, "m"},
        {"SEGMENT", "X", {length}, "m"},
        {"SEGMENT", "OUTER_DIAMETER", {length}, "m"},
        {"SEGMENT", "INNER_DIAMETER", {length}, "m"},
        {"MATERIAL_NAME", "YOUNG_MODULUS", {{{-1, 1, -2, 0}}}, "Pa"},
        {"MATERIAL_NAME", "DENSITY", {{{-3, 1, 0, 0}}}, "kg/m^3"},
        {"UNBALANCE_NAME", "UNBALANCE", {{{1, 1, 0, 0}}}, "kg m"},
        {"NONLINEAR_LAW", "RADIUS", {length}, "m"},
        {"NONLINEAR_LAW", "LENGTH", {length}, "m"},
        {"NONLINEAR_LAW", "CLEARANCE", {length}, "m"},
        {"NONLINEAR_LAW", "VISCOSITY", {{{-1, 1, -1, 0}}}, "Pa s"},
        {"SPRING_NAME", "STIFFNESS", {stiffness, stiffness, stiffness, moment, moment, moment},
         "N/m along x, y, z and N m/rad about x, y, z"},
        {"SPRING_NAME", "DAMPING", {damping, damping, damping, turn_damping, turn_damping, turn_damping},
         "N s/m along x, y, z and N m s/rad about x, y, z"},
        {"RIGID_BODY_NAME", "MASS", {mass}, "kg"},
        {"RIGID_BODY_NAME", "INERTIA", {inertia}, "kg m^2"},
        {"NODE_NAME", "POSITION", {length}, "m"},
        {"SECTION_NAME", "OUTER_DIAMETER", {length}, "m"},
        {"SECTION_NAME", "INNER_DIAMETER", {length}, "m"},
        {"SECTION_NAME", "WIDTH", {length}, "m"},
        {"SECTION_NAME", "HEIGHT", {length}, "m"},
        {"GEAR_NAME", "BASE_RADII", {length}, "m"},
        {"GEAR_NAME", "MESH_STIFFNESS", {stiffness}, "N/m"},
        {"GEAR_NAME", "MESH_DAMPING", {damping}, "N s/m"},
        {"GEAR_NAME", "TRANSMISSION_ERROR", {length}, "m"},
        {"NODE_LOAD_NAME", "FORCE", {force}, "N"},
        {"NODE_LOAD_NAME", "MOMENT", {moment}, "N m"},
        {"ROTARY_LOAD_NAME", "TORQUE", {moment}, "N m"},
        {"ROTARY_LOAD_NAME", "LINEAR_COEFFICIENT", {turn_damping}, "N m s"},
        {"ROTARY_LOAD_NAME", "QUADRATIC_COEFFICIENT", {inertia}, "N m s^2"},
        {"ENVIRONMENT", "GRAVITY", {{{1, 0, -2, 0}}}, "m/s^2"},
        {"ANALYSIS_NAME", "SPEED_RANGE", {rate, rate, none}, "rad/s, rad/s and a number of speeds"},
        {"ANALYSIS_NAME", "FREQUENCY_RANGE", {rate, rate}, "rad/s"},
        {"ANALYSIS_NAME", "TIME_STEP", {time}, "s"},
        {"ANALYSIS_NAME", "FINAL_TIME", {time}, "s"},
        {"ANALYSIS_NAME", "END_TIME", {time}, "s"}};
    return all;
}

// SI units of further keywords that have one meaning
const std::map<std::string, const char*>& units_of_sections() {
    static const std::map<std::string, const char*> all = {
        {"AXIAL_STIFFNESS", "N"},         {"SHEAR_STIFFNESS", "N"},  {"TORSIONAL_STIFFNESS", "N m^2"},
        {"BENDING_STIFFNESS", "N m^2"},   {"MASS_PER_LENGTH", "kg/m"}, {"MASS_MOMENTS_OF_INERTIA", "kg m"}};
    return all;
}

// keyword of a link for a coefficient in N or N s
std::string matrix_for(const Powers& p) {
    return p == Powers{{1, 1, -2, 0}} ? "STIFFNESS_MATRIX" : p == Powers{{1, 1, -1, 0}} ? "DAMPING_MATRIX" : "";
}

}  // namespace

std::string unit_of_keyword(const std::string& key) {
    const auto section = units_of_sections().find(key);
    if (section != units_of_sections().end()) return section->second;
    std::string unit;
    for (const Place& p : places()) {
        if (key != p.key) continue;
        if (p.kinds.size() > 1 || (!unit.empty() && unit != p.unit)) return "";
        unit = p.unit;
    }
    return unit;
}

std::string check_given_units(const std::vector<DeckValue>& values, const std::string& words, std::string& deck,
                              bool copy) {
    const std::vector<TextNumber> given = numbers_of(words);
    std::string found;
    for (const DeckValue& v : values) {
        const double factor = factor_of(v.unit);
        const Kind kind = kind_of(v.unit);
        const std::vector<TextNumber> own = numbers_of(v.value);
        if (v.kind != DeckValue::USER || factor == 0.0 || !kind.known) continue;
        if (own.size() != 1 || !(own[0].value > 0.0)) continue;
        const std::string sign = trimmed(v.value.substr(0, v.value.find(own[0].text)));
        if (own[0].end != trimmed(v.value).size() || !(sign.empty() || sign == "-" || sign == "+")) continue;
        std::string other;
        bool right = false, open = false;
        for (const TextNumber& n : given) {
            if (!(n.value > 0.0)) continue;
            const std::string unit = unit_behind(words, n.end);
            const Kind k = kind_of(unit);
            const double f = factor_of(unit);
            const bool known = !unit.empty() && f > 0.0 && k.known;
            const bool same = std::fabs(n.value / own[0].value - 1.0) < 1e-9;
            right = right || (known && k.p == kind.p && std::fabs(n.value * f / (own[0].value * factor) - 1.0) < 1e-5);
            if (!same) continue;
            // 400 rpm per second; pounds also name forces, and a weight in kgf a mass
            const size_t a = n.end - n.text.size(), b = words.find(unit.substr(0, 1), n.end) + unit.size();
            const std::string before = words.substr(a < 24 ? 0 : a - 24, std::min<size_t>(a, 24)),
                              behind = known ? words.substr(std::min(b, words.size()), 12) : "";
            bool rate = before.find("\xEB\x8B\xB9") != std::string::npos;
            for (const char* w : {"per ", "every ", "each "})
                rate = rate || before.find(w) != std::string::npos || behind.find(w) != std::string::npos;
            const bool weight = (unit == "kg" && v.unit == "kgf") || (unit == "kgf" && v.unit == "kg");
            open = open || !known || rate || weight || unit.find("lb") != std::string::npos;
            if (other.empty() || k.p == kind.p) other = n.text + " " + unit;
        }
        if (right || open || other.empty()) continue;
        found += v.name + " {" + trimmed(v.value) + "} has the mark [" + v.unit + "], but the user gives " + other +
                 "\n";
        const std::string unit = other.substr(other.find(' ') + 1);
        size_t a = 0;  // the line of the value
        for (int line = 1; line < v.line && a != std::string::npos; ++line) {
            a = deck.find('\n', a);
            if (a != std::string::npos) ++a;
        }
        if (v.line < 1 || a == std::string::npos) continue;
        const size_t e = std::min(deck.find('\n', a), deck.size()), b = deck.find("[" + v.unit + "]", a);
        if (b < e) deck.replace(b + 1, v.unit.size(), unit);
    }
    if (found.empty()) return "";
    if (copy)
        return "Units that are not those of the user:\n" + found +
               "The inputs of an example keep their units: give each value in the unit of its mark, for example "
               "4500 / 0.3048 for 4500 m in ft.\n";
    return "Units that are not those of the user:\n" + found +
           "Write the number and the unit of the user in the parameter, and convert the value where it is used. A "
           "value that the user does not give is computed from those of the user, for example {L / 2} for the middle, "
           "or has the mark ASSUMED with a reason.\n";
}

std::string check_dimensions(const std::string& deck, const Places& known) {
    std::vector<deck::Block> blocks;
    try {
        blocks = deck::parse_text(deck, "deck");
    } catch (const std::exception&) {
        return "";  // the check of the deck reports the error
    }
    std::map<std::string, std::string> units;
    std::string marks;
    const std::map<std::string, Need> state = kinds_of(deck, units, marks, known);
    std::string found;
    int count = 0;
    const std::function<void(const std::vector<deck::Block>&, const std::string&)> walk =
        [&](const std::vector<deck::Block>& list, const std::string& parent) {
            for (const deck::Block& b : list) {
                for (const deck::Group& g : b.groups) {
                    if (g.has_blocks) {
                        walk(g.children, b.key);
                        continue;
                    }
                    for (const Place& place : places()) {
                        if (parent != place.parent || b.key != place.key) continue;
                        const size_t n = place.kinds.size();
                        if (n > 1 && g.values.size() != n) continue;
                        std::string wrong, values;
                        for (size_t i = 0; i < g.values.size(); ++i) {
                            values += (i ? ", " : "") + g.values[i];
                            const Need x = Reader{g.values[i], state}.read();
                            if (!x.data || x.unknown || !x.kind.known) continue;
                            bool right = false;  // one large number may stand for all stiffnesses of a list
                            for (size_t j = 0; j < g.values.size(); ++j)
                                right = right || (g.values[j] == g.values[i] &&
                                                  is_kind(x, place.kinds[n > 1 ? j : 0]));
                            if (right) continue;
                            std::string name = g.values[i];
                            if (!name.empty() && name[0] == '-') name = trimmed(name.substr(1));
                            const auto u = units.find(upper(name));
                            std::string one =
                                name + " has the unit " + (u != units.end() ? u->second : unit_text(x.kind.p));
                            const std::string matrix = parent == "LINK_NAME" ? matrix_for(x.kind.p) : "";
                            if (!matrix.empty())
                                one += " (a coefficient between displacement and slope: it stands in @" + matrix + ")";
                            if (wrong.find(one) == std::string::npos) wrong += (wrong.empty() ? "" : ", ") + one;
                        }
                        if (wrong.empty() || known.count(place_of(b.key, values)) || ++count > 10) continue;
                        found += "line " + std::to_string(b.line) + ": @" + b.key + " {" + values + "} needs " +
                                 place.unit + ", but " + wrong + "\n";
                    }
                }
            }
        };
    walk(blocks, "");
    std::string o;
    if (!marks.empty())
        o = "Parameters whose formula has another unit than their mark:\n" + marks +
            "Correct the formula or the mark.\n";
    if (!found.empty())
        o += "Values of another kind than the keyword takes:\n" + found +
             "Look in the manual for the keyword that takes such a value, or correct the formula or the mark.\n";
    if (o.find("9.8") != std::string::npos && deck.find("[kgf") != std::string::npos)
        o += "A weight of 25 kgf is a mass of 25 kg; only as a force is it multiplied by 9.80665.\n";
    return o;
}

const std::set<std::string>& keywords_of_data() {
    static const std::set<std::string> all = {
        // shafts, disks, links and films
        "YOUNG_MODULUS", "POISSON_RATIO", "DENSITY", "STIFFNESS", "DAMPING", "MASS", "POLAR_INERTIA",
        "TRANSVERSE_INERTIA", "INERTIA", "OUTER_DIAMETER", "INNER_DIAMETER", "OUTER_RADIUS", "INNER_RADIUS", "WIDTH",
        "HEIGHT", "X", "LOCATION", "POINT_A", "POINT_B", "UNBALANCE", "CLEARANCE", "RADIUS", "LENGTH", "VISCOSITY",
        "CONTACT_STIFFNESS", "CONTACT_DAMPING", "FRICTION", "SURFACE_RADIUS", "KYY", "KZZ", "KYZ", "KZY", "CYY", "CZZ",
        "CYZ", "CZY", "TILT_STIFFNESS", "TILT_DAMPING", "ROLL_STIFFNESS", "STIFFNESS_MATRIX", "DAMPING_MATRIX",
        // gears, sections, bodies and loads
        "BASE_RADII", "MESH_STIFFNESS", "MESH_DAMPING", "BACKLASH", "TRANSMISSION_ERROR", "AXIAL_STIFFNESS",
        "SHEAR_STIFFNESS", "TORSIONAL_STIFFNESS", "BENDING_STIFFNESS", "MASS_PER_LENGTH", "MASS_MOMENTS_OF_INERTIA",
        "MASS_CENTER", "MASS_MATRIX", "FORCE", "MOMENT", "TORQUE", "LINEAR_COEFFICIENT", "QUADRATIC_COEFFICIENT",
        "SHAFT_STIFFNESS", "SHAFT_DAMPING", "ACCESSORY_TORQUE", "OFFTAKE_TORQUE", "OFFTAKE_POWER",
        // blades and regions of a rotor
        "CHORD", "STATION_CHORDS", "ROOT_RADIUS", "AREA", "DIAMETER", "THICKNESS", "CASING_DIAMETER",
        "CASING_OUTER_DIAMETER", "CASING_WALL", "ROTOR_DIAMETER", "STATIONS", "PITCH", "TWIST",
        // speeds and conditions
        "SPEED", "SPIN", "SPIN_SPEED", "INITIAL_SPEED", "ANGULAR_VELOCITY", "VELOCITY", "FUEL_FLOW", "POWER", "THRUST",
        "ALTITUDE", "AIR_DENSITY", "AIR_VELOCITY", "GRAVITY"};
    return all;
}

std::string check_marked_units(const std::vector<DeckValue>& values) {
    std::string found;
    for (const DeckValue& v : values)
        if (v.plain && v.kind != DeckValue::NONE && !unit_of(v.unit).known)
            found += (found.empty() ? "" : ", ") + v.name + (v.unit.empty() ? " (no unit)" : " [" + v.unit + "]");
    if (found.empty()) return "";
    return "The program cannot check the conversion of these parameters, because it does not know the units of their "
           "marks: " + found + ". Write the unit of the number with common signs, for example [mm], [kN/mm], [kg/m3], "
           "[N s/m], [rpm], [deg], [in], [lbf], [%] or [-], and convert the value where it is used.\n";
}

std::string check_units(const std::string& deck, const Places& known) {
    static const std::set<std::string> times = {
        "TIME", "TIMES", "TIME_STEP", "END_TIME", "FINAL_TIME", "SPIN_UP_TIME", "START_TIME", "RELEASE_TIME",
        "RESTART_TIME", "AVERAGING_TIME", "FIELD_TIMES", "ACTUATOR_TIME_CONSTANT", "DERIVATIVE_FILTER_TIME"};
    static const std::set<std::string> keys = {  // further ones than those of the data
        // speeds and frequencies
        "SPEED", "SPEEDS", "SPEED_RANGE", "REFERENCE_SPEED", "SPIN_SPEED", "SPIN", "INITIAL_SPEED", "OFFTAKE_SPEED",
        "FREQUENCIES", "FREQUENCY_RANGE", "MINIMUM_FREQUENCY", "MAXIMUM_FREQUENCY", "CUTOFF_FREQUENCY", "CLUSTER_GAP",
        // angles, positions, lengths and motions
        "PHASE", "BOW_PHASE", "MESH_PHASE", "INITIAL_ANGLE", "PRESSURE_ANGLE", "BASE_HELIX_ANGLE", "ELEMENT_LENGTH",
        "TAPER_LENGTH", "POSITION", "ORIGIN", "SPAN", "RADII", "STATIC_POINT", "DISK_SPAN", "MATERIAL_SPAN",
        "STIFFNESS_AREA", "STIFFNESS_INERTIA", "DRIVE_STIFFNESS", "GRAVITY", "PRESCRIBED_ROTATION", "ANGULAR_VELOCITY",
        "ORBIT_ANGULAR_VELOCITY", "VELOCITY", "CENTER",
        // air, blades and engines
        "FRAME_ANGULAR_VELOCITY", "FRAME_VELOCITY", "AIR_VELOCITY", "AIR_DENSITY", "SPEED_OF_SOUND", "FLIGHT_SPEED",
        "TRUE_AIRSPEED", "EQUIVALENT_AIRSPEED", "ALTITUDE", "ALTITUDES", "TWIST", "STATION_TWISTS", "PITCH",
        "PITCH_RANGE", "STATIONS", "AERODYNAMIC_CENTER", "REFERENCE_POINT", "CORE_RADIUS", "WAKE_LENGTH", "THRUST",
        "POWER", "SPOOL_SPEEDS", "FUEL_FLOW", "FUEL_FLOWS"};
    static const std::set<std::string> masses = {  // a weight in kgf is a mass of as many kg
        "MASS", "DENSITY", "INERTIA", "POLAR_INERTIA", "TRANSVERSE_INERTIA", "UNBALANCE", "MASS_PER_LENGTH",
        "MASS_MOMENTS_OF_INERTIA", "MASS_MATRIX"};
    static const std::set<std::string> named = {"POINT_A", "POINT_B", "LOCATION", "STATIC_POINT"};  // name of an object
    std::map<std::string, Need> state;
    std::map<std::string, std::string> units, how;  // of the parameters that are not in SI units: their conversion
    std::map<std::string, std::vector<std::string>> origin;  // and the parameters whose marks have the other unit
    for (const DeckValue& v : deck_values(deck)) {
        const std::string name = upper(v.name);
        const Unit u = unit_of(v.unit);
        Need n;
        if (v.plain) {
            n.ten = {u.ten};
            n.turn = {u.turn};
            n.other = u.other;
            n.weight = u.weight;
            n.unknown = !u.known || converts(v.value);
        } else {
            n = Reader{v.value, state}.read();
            const bool lost = n.unknown || n.number;
            n.number = n.pi = false;
            const auto take = [&](std::set<int>& x, int unit) {  // the unit of the mark, if the expression allows it
                const bool si = x.count(0) > 0;
                if (u.known && (lost || x.count(unit))) x = {unit};
                else if (si) x = {0};
                if (si && !lost) x.insert(0);
            };
            take(n.ten, u.ten);
            take(n.turn, u.turn);
            if (lost) {
                n.other = u.other;
                n.unknown = !u.known;
            }
        }
        const std::vector<std::string> sources = n.names;
        n.names = {v.name};
        if (n.mixed || !n.open()) n.names.clear();
        if (n.mixed) n.unknown = true;
        state[name] = n;
        if (n.names.empty()) continue;
        const int ten = *n.ten.begin();
        const bool own = u.known && (u.ten != 0 || u.turn != 0 || u.other);
        if (!own) {
            std::string from, by;
            std::vector<std::string>& o = origin[v.name];
            for (const std::string& q : sources)
                for (const std::string& p : origin[q]) {
                    if (std::find(o.begin(), o.end(), p) != o.end()) continue;
                    o.push_back(p);
                    from += (from.empty() ? "" : " and ") + p + " in " + units[p];
                    by += (by.empty() ? "" : ", ") + how[p];
                }
            if (!o.empty()) {
                units[v.name] = "computed from " + from;
                how[v.name] = by;
                continue;
            }
        }
        origin[v.name] = {v.name};
        units[v.name] = own ? v.unit : "computed from values in another unit";
        const int turn = *n.turn.begin();
        const std::string angle = v.unit.find("deg") != std::string::npos || v.unit == "\xC2\xB0" ? "DEG" : "RPM";
        std::string c = v.name;
        if (turn == 1 && (v.unit == "Hz" || v.unit == "kHz")) c = "2 * PI * " + c;
        else if (turn != 0) c += (turn > 0 ? " * " : " / ") + angle;
        if (n.other) {
            static const std::map<std::string, const char*> factors = {
                {"in", "0.0254"}, {"inch", "0.0254"}, {"inches", "0.0254"}, {"ft", "0.3048"}, {"feet", "0.3048"},
                {"mil", "25.4e-6"}, {"hp", "745.69987"}, {"PS", "735.49875"}, {"lb", "0.45359237"},
                {"lbm", "0.45359237"}, {"lbf", "4.4482216"}, {"kgf", "9.80665"}, {"psi", "6894.7573"}, {"min", "60"},
                {"h", "3600"}, {"km/h", "(1 / 3.6)"}, {"kg/h", "(1 / 3600)"}, {"kt", "0.514444"},
                {"knots", "0.514444"}, {"mph", "0.44704"}};
            const auto f = factors.find(v.unit);
            c += f == factors.end() ? " * (its factor to SI units)" : std::string(" * ") + f->second;
        }
        if (ten != 0) c += " * 1e" + std::to_string(ten);
        how[v.name] = c;
    }
    std::set<size_t> own;  // positions of the values of the parameters
    for (const ParameterText& p : parameter_texts(deck)) own.insert(p.begin);
    std::string s = deck;
    for (size_t k = 0; k < s.size(); ++k)
        if (s[k] == '!')
            while (k < s.size() && s[k] != '\n') s[k++] = ' ';
    std::string found, conversions;
    std::set<std::string> said, shown;
    int count = 0;
    for (size_t k = 0; (k = s.find('@', k)) != std::string::npos;) {
        const size_t a = ++k;
        while (k < s.size() && is_name(s[k])) ++k;
        const std::string name = s.substr(a, k - a), key = upper(name);
        while (k < s.size() && std::isspace(static_cast<unsigned char>(s[k]))) ++k;
        if (k >= s.size() || s[k] != '{') continue;
        const size_t e = s.find_first_of("{}@", k + 1);
        if (e == std::string::npos || s[e] != '}' || own.count(k + 1)) continue;
        if (!keys.count(key) && !times.count(key) && !keywords_of_data().count(key)) continue;
        const std::string value = s.substr(k + 1, e - k - 1);
        if (known.count(place_of(name, value))) continue;
        const std::vector<std::string> list = parts(value);
        std::string open;
        for (size_t i = 0; i < list.size(); ++i) {
            if (i == 0 && named.count(key)) continue;
            Need n = Reader{list[i], state}.read();
            if (times.count(key)) n.turn.insert(0);  // 60 / N and 1 / F are times
            if (masses.count(key) && n.weight) n.other = false;
            if (!n.open()) continue;
            for (const std::string& p : n.names) {
                if (key == "GRAVITY" && units[p] == "g") continue;  // not gram, but a multiple of 9.81 m/s2
                const std::string word = p + " [" + units[p] + "]";
                if ((", " + open + ",").find(", " + word + ",") == std::string::npos)
                    open += (open.empty() ? "" : ", ") + word;
                if (shown.insert(units[p]).second) conversions += (conversions.empty() ? "" : ", ") + how[p];
            }
        }
        if (open.empty()) continue;
        const std::string place = "@" + name + " {" + trimmed(value) + "}: " + open;
        if (!said.insert(place).second || ++count > 10) continue;
        const long line = 1 + long(std::count(s.begin(), s.begin() + std::string::difference_type(a), '\n'));
        found += "line " + std::to_string(line) + ": " + place + "\n";
    }
    if (found.empty()) return "";
    return "The blocks need values in m, kg, s, N, Pa and rad, but these parameters are used in the unit of their mark "
           "or with a wrong factor:\n" + found + "Convert each one where it is used: " + conversions +
           ". If the unit of a mark is wrong, correct the mark.\n";
}

double factor_between(const std::string& a, const std::string& b) {
    const Words rate = {{"s", -1}};  // 1/s can stand for Hz and for rad/s
    if ((words_of(a) == rate) != (words_of(b) == rate)) return 0.0;
    const Kind p = kind_of(a), q = kind_of(b);
    const double f = factor_of(a), g = factor_of(b);
    return p.known && q.known && p.p == q.p && f > 0.0 && g > 0.0 ? f / g : 0.0;
}

std::vector<std::string> wrong_conversions(const std::string& answer) {
    std::string s;  // without the signs of bold text
    for (size_t k = 0; k < answer.size();)
        if (answer.compare(k, 2, "**") == 0) k += 2;
        else s += answer[k++];
    // the last group of a number with spaces between its digits, 83 238
    const auto is_group = [&](const TextNumber& n) {
        size_t k = n.end - n.text.size();
        if (n.text.find('.') < 3 || n.text.size() < 3) return false;
        for (const std::string space : {" ", "\xC2\xA0", "\xE2\x80\x89", "\xE2\x80\xAF"})
            if (k > space.size() && s.compare(k - space.size(), space.size(), space) == 0)
                return is_digit(s[k - space.size() - 1]);
        return false;
    };
    std::vector<std::string> out;
    const std::vector<TextNumber> numbers = numbers_of(s);
    for (size_t i = 0; i + 1 < numbers.size(); ++i) {
        const TextNumber &a = numbers[i], &b = numbers[i + 1];
        if (is_group(a)) continue;
        const size_t begin = b.end - b.text.size();
        size_t at = 0, end = 0;
        const std::string first = unit_behind(s, a.end, &at), second = unit_behind(s, b.end, &end);
        if (first.empty() || second.empty() || words_of(first) == words_of(second) || a.value <= 0.0 || b.value <= 0.0)
            continue;
        at = s.find_first_not_of(' ', at);
        if (at == std::string::npos || at >= begin) continue;
        const std::string about = "\xE2\x89\x88";  // the sign for approximately
        const bool open = s[at] == '(';
        if (!open && s[at] != '=' && s.compare(at, 3, about) != 0) continue;
        at += open || s[at] == '=' ? 1 : 3;
        static const std::set<std::string> words = {"", about, "=", "~", "about", "approx.", "approximately", "or",
                                                    "i.e.", "\xEC\x95\xBD", "\xEC\xA6\x89"};
        if (!words.count(trimmed(s.substr(at, begin - at)))) continue;
        // (40 Hz x 60 / 2) and (40 Hz mesh frequency) are other quantities
        end = std::min(s.find_first_not_of(' ', end), s.size());
        if (open && end < s.size() && std::string("),;.|\n").find(s[end]) == std::string::npos) continue;
        const Kind p = kind_of(first), q = kind_of(second);
        if (!p.known || !q.known || p.p != q.p) continue;
        const double x = a.value * factor_of(first), y = b.value * factor_of(second);
        const double rounding = 0.5 * (a.step / a.value + b.step / b.value);
        if (std::fabs(x - y) > (0.03 + rounding) * std::max(x, y))
            out.push_back(a.text + " " + first + " (" + b.text + " " + second + ")");
    }
    return out;
}

}  // namespace ui
}  // namespace rd
