/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * json.hpp - JSON texts: a writer for the data of the report and of the page, and a parser for the requests of the
 * page.
 */
#pragma once

#include <map>
#include <string>
#include <vector>

namespace rd {
namespace ui {

// Writer: the calls follow the text from left to right, and the commas are set by the writer. Numbers have the given
// number of significant digits; a number that is not finite becomes null. Strings hold no '<', so that a text can
// stand inside a script element of an HTML page.
class JsonWriter {
public:
    JsonWriter& begin_object();
    JsonWriter& end_object();
    JsonWriter& begin_array();
    JsonWriter& end_array();
    JsonWriter& key(const std::string& name);
    JsonWriter& value(const std::string& s);
    JsonWriter& value(const char* s) { return value(std::string(s)); }
    JsonWriter& value(double v, int digits = 10);
    JsonWriter& value(int v) { return value(double(v)); }
    JsonWriter& value(size_t v) { return value(double(v), 17); }
    JsonWriter& value(bool v);
    JsonWriter& values(const std::vector<double>& v, int digits = 6);
    JsonWriter& raw(const std::string& json);  // a finished JSON text
    const std::string& text() const { return s_; }

private:
    void separate();
    std::string s_;
    std::vector<bool> first_;  // of each open object or array: no element yet
    bool after_key_ = false;
};
std::string json_string(const std::string& s);  // quoted and escaped

// value of a JSON text
struct Json {
    enum Type { NUL, BOOL, NUMBER, STRING, ARRAY, OBJECT };
    Type type = NUL;
    bool b = false;
    double number = 0.0;
    std::string string;
    std::vector<Json> array;
    std::map<std::string, Json> object;
    // member of an object; a value of type NUL if there is none
    const Json& operator[](const std::string& name) const;
    std::string text(const std::string& otherwise = "") const { return type == STRING ? string : otherwise; }
    // throws std::runtime_error with the position of the mistake
    static Json parse(const std::string& text);
};
std::string json_text(const Json& j);  // the text of a value, with the members of the objects in alphabetical order

}  // namespace ui
}  // namespace rd
