/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * json.cpp - JSON texts (json.hpp).
 */
#include "ui/json.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace rd {
namespace ui {

std::string json_string(const std::string& s) {
    std::string o = "\"";
    for (char ch : s) {
        const unsigned char c = static_cast<unsigned char>(ch);
        if (c == '"' || c == '\\') {
            o += '\\';
            o += ch;
        } else if (c == '\n') {
            o += "\\n";
        } else if (c < 0x20 || c == '<') {
            char b[8];
            std::snprintf(b, sizeof b, "\\u%04x", unsigned(c));
            o += b;
        } else {
            o += ch;
        }
    }
    return o + "\"";
}

void JsonWriter::separate() {
    if (after_key_) {
        after_key_ = false;
        return;
    }
    if (first_.empty()) return;
    if (!first_.back()) s_ += ',';
    first_.back() = false;
}
JsonWriter& JsonWriter::begin_object() {
    separate();
    s_ += '{';
    first_.push_back(true);
    return *this;
}
JsonWriter& JsonWriter::end_object() {
    s_ += '}';
    first_.pop_back();
    return *this;
}
JsonWriter& JsonWriter::begin_array() {
    separate();
    s_ += '[';
    first_.push_back(true);
    return *this;
}
JsonWriter& JsonWriter::end_array() {
    s_ += ']';
    first_.pop_back();
    return *this;
}
JsonWriter& JsonWriter::key(const std::string& name) {
    separate();
    s_ += json_string(name) + ":";
    after_key_ = true;
    return *this;
}
JsonWriter& JsonWriter::value(const std::string& s) {
    separate();
    s_ += json_string(s);
    return *this;
}
JsonWriter& JsonWriter::value(double v, int digits) {
    separate();
    if (!std::isfinite(v)) {
        s_ += "null";
        return *this;
    }
    char b[40];
    std::snprintf(b, sizeof b, "%.*g", digits, v);
    s_ += b;
    return *this;
}
JsonWriter& JsonWriter::value(bool v) {
    separate();
    s_ += v ? "true" : "false";
    return *this;
}
JsonWriter& JsonWriter::values(const std::vector<double>& v, int digits) {
    begin_array();
    for (double x : v) value(x, digits);
    return end_array();
}
JsonWriter& JsonWriter::raw(const std::string& json) {
    separate();
    s_ += json;
    return *this;
}

// ------------------------------------------------------------------------------------------------- parser
const Json& Json::operator[](const std::string& name) const {
    static const Json none;
    const auto it = object.find(name);
    return it == object.end() ? none : it->second;
}

namespace {

struct Parser {
    const std::string& s;
    size_t k = 0;
    int depth = 0;

    [[noreturn]] void bad(const char* what) const {
        throw std::runtime_error("JSON text: " + std::string(what) + " at character " + std::to_string(k + 1));
    }
    void space() {
        while (k < s.size() && (s[k] == ' ' || s[k] == '\t' || s[k] == '\n' || s[k] == '\r')) ++k;
    }
    bool take(char c) {
        space();
        if (k >= s.size() || s[k] != c) return false;
        ++k;
        return true;
    }
    void word(const char* w) {
        for (; *w; ++w, ++k)
            if (k >= s.size() || s[k] != *w) bad("unknown word");
    }
    unsigned hex4() {
        unsigned v = 0;
        for (int i = 0; i < 4; ++i, ++k) {
            if (k >= s.size()) bad("incomplete character code");
            const char c = s[k];
            v = 16 * v + unsigned(c >= '0' && c <= '9'   ? c - '0'
                                  : c >= 'a' && c <= 'f' ? c - 'a' + 10
                                  : c >= 'A' && c <= 'F' ? c - 'A' + 10
                                                         : (bad("wrong character code"), 0));
        }
        return v;
    }
    std::string string() {
        std::string o;
        for (++k;; ++k) {
            if (k >= s.size()) bad("text without an end");
            if (s[k] == '"') break;
            if (s[k] != '\\') {
                o += s[k];
                continue;
            }
            if (++k >= s.size()) bad("text without an end");
            switch (s[k]) {
                case 'n': o += '\n'; break;
                case 't': o += '\t'; break;
                case 'r': o += '\r'; break;
                case 'b': o += '\b'; break;
                case 'f': o += '\f'; break;
                case 'u': {
                    ++k;
                    unsigned c = hex4();
                    if (c >= 0xD800 && c < 0xDC00 && s.compare(k, 2, "\\u") == 0) {  // two parts of one character
                        k += 2;
                        c = 0x10000 + ((c - 0xD800) << 10) + (hex4() - 0xDC00);
                    }
                    --k;
                    if (c < 0x80) {
                        o += char(c);
                    } else if (c < 0x800) {
                        o += char(0xC0 | (c >> 6));
                        o += char(0x80 | (c & 63));
                    } else if (c < 0x10000) {
                        o += char(0xE0 | (c >> 12));
                        o += char(0x80 | ((c >> 6) & 63));
                        o += char(0x80 | (c & 63));
                    } else {
                        o += char(0xF0 | (c >> 18));
                        o += char(0x80 | ((c >> 12) & 63));
                        o += char(0x80 | ((c >> 6) & 63));
                        o += char(0x80 | (c & 63));
                    }
                    break;
                }
                default: o += s[k];
            }
        }
        ++k;
        return o;
    }
    Json value() {
        if (++depth > 100) bad("too many levels");
        space();
        if (k >= s.size()) bad("value expected");
        Json v;
        const char c = s[k];
        if (c == '{') {
            ++k;
            v.type = Json::OBJECT;
            if (!take('}')) {
                do {
                    space();
                    if (k >= s.size() || s[k] != '"') bad("name expected");
                    const std::string name = string();
                    if (!take(':')) bad("':' expected");
                    v.object[name] = value();
                } while (take(','));
                if (!take('}')) bad("'}' expected");
            }
        } else if (c == '[') {
            ++k;
            v.type = Json::ARRAY;
            if (!take(']')) {
                do v.array.push_back(value());
                while (take(','));
                if (!take(']')) bad("']' expected");
            }
        } else if (c == '"') {
            v.type = Json::STRING;
            v.string = string();
        } else if (c == 't') {
            word("true");
            v.type = Json::BOOL;
            v.b = true;
        } else if (c == 'f') {
            word("false");
            v.type = Json::BOOL;
        } else if (c == 'n') {
            word("null");
        } else {
            char* end = nullptr;
            v.type = Json::NUMBER;
            v.number = std::strtod(s.c_str() + k, &end);
            if (end == s.c_str() + k) bad("value expected");
            k = size_t(end - s.c_str());
        }
        --depth;
        return v;
    }
};

}  // namespace

Json Json::parse(const std::string& text) {
    Parser p{text};
    const Json v = p.value();
    p.space();
    if (p.k != text.size()) p.bad("text after the value");
    return v;
}

namespace {

void write(JsonWriter& w, const Json& j) {
    switch (j.type) {
        case Json::NUL: w.raw("null"); break;
        case Json::BOOL: w.value(j.b); break;
        case Json::NUMBER: w.value(j.number, 15); break;
        case Json::STRING: w.value(j.string); break;
        case Json::ARRAY:
            w.begin_array();
            for (const Json& x : j.array) write(w, x);
            w.end_array();
            break;
        case Json::OBJECT:
            w.begin_object();
            for (const auto& kv : j.object) {
                w.key(kv.first);
                write(w, kv.second);
            }
            w.end_object();
    }
}

}  // namespace

std::string json_text(const Json& j) {
    JsonWriter w;
    write(w, j);
    return w.text();
}

}  // namespace ui
}  // namespace rd
