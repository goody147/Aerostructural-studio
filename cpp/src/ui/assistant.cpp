/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * assistant.cpp - requests in words (assistant.hpp).
 */
#include "ui/assistant.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <set>
#include <sstream>
#include <stdexcept>

#include "ui/assets.hpp"
#include "ui/catalog.hpp"
#include "ui/table.hpp"
#include "ui/units.hpp"

namespace fs = std::filesystem;

namespace rd {
namespace ui {

namespace {

typedef std::chrono::steady_clock Clock;
double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }
void wait(int milliseconds) { std::this_thread::sleep_for(std::chrono::milliseconds(milliseconds)); }

const int STEPS = 40;             // answers of the model to one message of the user
const int REPLY_TOKENS = 16000;   // of one answer with its reasoning
const double TEMPERATURE = 0.6;   // of the choice of the words
const int LONG_TALK = 46000;      // tokens of a conversation from which on old texts are taken out of it
// replies in a row that only read: how many are answered before the first run of a deck and after it, how many
// characters their reasoning may have together, and how many more end the work. The largest numbers in the
// conversations of the tests with a right answer are 8 and 4 replies and 44,000 characters
const int READS_BEFORE = 12, READS_AFTER = 6, READS_REFUSED = 4;
const size_t THOUGHTS = 60000;
// characters of a reasoning that does not go back to the model with the conversation. One that turns in circles until
// its limit makes the next ones do the same: at 14 places of the test conversations the next answer took 851 s with it
// and 289 s without it
const size_t CIRCLES = 16000;
const int RESTARTS = 2;  // starts of the program of the model after an unexpected end, for one message of the user
const size_t OVERVIEW = 8000, SECTION = 9000, HITS = 6000, EXAMPLE = 14000;  // bytes of the texts for the model

// a deck of the group "Basic functions" of the page
bool is_basic(const std::string& file) { return starts_with(stem(file), "basic_"); }
const char* const FINISHED = "The run is finished";  // begins the results of a run for the model
const char* const RESULTS = "Results:\n";           // begins the values among them
// in a shortened conversation: runs before the last one whose results stay, and the bytes of each of them
const size_t RUNS_LEFT = 8, RUN_LEFT = 1500;
const double LONGEST_RUN = 1800.0;  // [s]
const double REST = 900.0;          // the model is unloaded after this time without a request [s]
// behind the results, because a model observes best what it has read last
const char* const ANSWER_NOW =
    "\nIf these results hold the values that the user wants, write the answer now. Begin with these values and their "
    "units, in a table if there are several. Write nothing else, unless the user has asked for it: no summary of your "
    "work, no explanation, no further values.\n";

std::string trimmed(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

// text in which every byte that is no part of a character in UTF-8 is replaced
std::string utf8(const std::string& s) {
    std::string o;
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        const size_t n = c < 0x80                ? 1
                         : c >= 0xC2 && c < 0xE0 ? 2
                         : (c & 0xF0) == 0xE0    ? 3
                         : c >= 0xF0 && c < 0xF5 ? 4
                                                 : 0;
        bool good = n > 0 && i + n <= s.size();
        for (size_t j = 1; good && j < n; ++j) good = (static_cast<unsigned char>(s[i + j]) & 0xC0) == 0x80;
        if (good && c == 0xE0) good = static_cast<unsigned char>(s[i + 1]) >= 0xA0;
        if (good && c == 0xED) good = static_cast<unsigned char>(s[i + 1]) < 0xA0;
        if (good && c == 0xF0) good = static_cast<unsigned char>(s[i + 1]) >= 0x90;
        if (good && c == 0xF4) good = static_cast<unsigned char>(s[i + 1]) < 0x90;
        if (good) o.append(s, i, n);
        else o += '?';
        i += good ? n : 1;
    }
    return o;
}

// beginning of a text, at most n bytes, that ends with a line or at least with a whole character
std::string limited(const std::string& s, size_t n) {
    if (s.size() <= n) return s;
    size_t k = s.rfind('\n', n);
    if (k == std::string::npos || k < n / 2)
        for (k = n; k > 0 && (static_cast<unsigned char>(s[k]) & 0xC0) == 0x80;) --k;
    return s.substr(0, k) + "\n(the rest is left out)\n";
}

// what stays in a shortened conversation of the results of a run that is not the last one
std::string short_results(const std::string& s) {
    const size_t a = s.find(FINISHED), b = s.find(ANSWER_NOW, a);
    std::string o = s.substr(a, b == std::string::npos ? b : b - a);
    const size_t values = o.find(RESULTS);
    if (o.size() > RUN_LEFT && values != std::string::npos) o = std::string(FINISHED) + ".\n" + o.substr(values);
    return limited(o, RUN_LEFT);
}

// the line of a text that has the most words in common with the longest line of another one, if it has at least half of
// its words
std::string nearest_line(const std::string& text, const std::string& wanted) {
    const auto words = [](const std::string& line) {
        std::set<std::string> o;
        std::string w;
        for (const char c : line + " ") {
            if (std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '@' || c == '.') w += c;
            else if (!w.empty()) o.insert(w), w.clear();
        }
        return o;
    };
    std::string line, longest, best;
    for (std::istringstream in(wanted); std::getline(in, line);)
        if (trimmed(line).size() > trimmed(longest).size()) longest = line;
    const std::set<std::string> a = words(longest);
    size_t most = 0;
    for (std::istringstream in(text); std::getline(in, line);) {
        size_t n = 0;
        for (const std::string& w : words(line)) n += a.count(w);
        if (n > most) most = n, best = line;
    }
    return most > 0 && 2 * most >= a.size() ? best : "";
}

std::string file_name(const std::string& given) {  // letters, digits and '_' alone
    std::string s;
    for (char c : given) {
        const unsigned char u = static_cast<unsigned char>(c);
        if (u < 128 && std::isalnum(u)) s += c;
        else if (!s.empty() && s.back() != '_') s += '_';
    }
    if (ends_with(s, "_rdk")) s.resize(s.size() - 4);
    s = s.substr(0, 40);
    while (!s.empty() && s.back() == '_') s.pop_back();
    return s.empty() ? "model" : s;
}

int lines_of(const std::string& s) { return int(std::count(s.begin(), s.end(), '\n')); }
std::string line_of(const std::string& s, int line) {
    size_t k = 0;
    for (int i = 1; i < line && k != std::string::npos; ++i) {
        k = s.find('\n', k);
        if (k != std::string::npos) ++k;
    }
    return k == std::string::npos ? "" : trimmed(s.substr(k, s.find('\n', k) - k));
}

// places of a text in another one, any spaces and line ends being equal to each other if the text as it is does not
// occur; begin and end of the last place
int find_text(const std::string& s, const std::string& wanted, size_t& begin, size_t& end) {
    int n = 0;
    if (wanted.empty()) return 0;
    for (size_t k = 0; (k = s.find(wanted, k)) != std::string::npos; k += wanted.size()) {
        begin = k;
        end = k + wanted.size();
        ++n;
    }
    const std::string w = trimmed(wanted);
    if (n > 0 || w.empty()) return n;
    const auto space = [](char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; };
    for (size_t k = 0; k < s.size(); ++k) {
        size_t i = k, j = 0;
        while (i < s.size() && j < w.size()) {
            if (space(w[j]) && space(s[i])) {
                while (j < w.size() && space(w[j])) ++j;
                while (i < s.size() && space(s[i])) ++i;
            } else if (s[i] == w[j]) {
                ++i;
                ++j;
            } else {
                break;
            }
        }
        if (j < w.size()) continue;
        begin = k;
        end = i;
        ++n;
        k = i - 1;
    }
    return n;
}

// number of an argument, which some models write as a text
bool number_of(const Json& j, double& v) {
    if (j.type == Json::NUMBER) {
        v = j.number;
        return true;
    }
    const std::string s = trimmed(j.text());
    if (s.empty()) return false;
    char* e = nullptr;
    v = std::strtod(s.c_str(), &e);
    return e != s.c_str() && *e == '\0';
}
// value of a parameter in an argument
std::string value_of(const Json& j) {
    if (j.type != Json::NUMBER) return trimmed(j.text());
    char b[40];
    std::snprintf(b, sizeof b, "%.10g", j.number);
    return b;
}

const char* kind_name(DeckValue::Kind k) {
    return k == DeckValue::USER      ? "user"
           : k == DeckValue::ASSUMED ? "assumed"
           : k == DeckValue::SETTING ? "setting"
           : k == DeckValue::COMPUTED ? "computed"
                                      : "";
}
DeckValue::Kind kind_of(const std::string& s) {
    return starts_with(s, "USER") ? DeckValue::USER : starts_with(s, "ASSUMED") ? DeckValue::ASSUMED
           : starts_with(s, "SETTING") ? DeckValue::SETTING : DeckValue::NONE;
}

std::string joined(const std::vector<std::string>& v) {
    std::string o;
    for (const std::string& s : v) o += s + "\n";
    return o;
}
std::string names_of(const std::map<std::string, Json>& members) {
    std::string o;
    for (const auto& kv : members) o += (o.empty() ? "" : ", ") + kv.first;
    return o;
}
// what is wrong with an argument of a tool, "" if it has the form that the schema of the tool asks for. Models write
// numbers as texts, and one text in the place of a list of texts, and the tools take both
std::string wrong_argument(const Json& schema, const Json& value, const std::string& name) {
    const std::string type = schema["type"].text();
    const bool text = value.type == Json::STRING, number = value.type == Json::NUMBER;
    double v = 0.0;
    if (type == "string" && !text && !number) return "'" + name + "' must be a text";
    if ((type == "number" || type == "integer") && !number_of(value, v)) return "'" + name + "' must be a number";
    if (type == "boolean" && value.type != Json::BOOL) return "'" + name + "' must be true or false";
    if (type == "array") {
        const Json& items = schema["items"];
        if (items["type"].text() == "string" && text) return "";
        if (value.type != Json::ARRAY)
            return "'" + name + "' must be a list" +
                   (items["type"].text() == "object" ? " of objects with " + names_of(items["properties"].object) : "");
        for (const Json& x : value.array) {
            const std::string wrong = wrong_argument(items, x, "each element of " + name);
            if (!wrong.empty()) return wrong;
        }
    }
    if (type == "object") {
        const std::map<std::string, Json>& all = schema["properties"].object;
        if (value.type != Json::OBJECT) return "'" + name + "' must be an object with " + names_of(all);
        for (const auto& kv : value.object) {
            const auto it = all.find(kv.first);
            if (it == all.end())
                return "'" + kv.first + "' does not exist in " + name + ", which has " + names_of(all);
            if (kv.second.type == Json::NUL) continue;  // like an argument that is left out
            const std::string wrong = wrong_argument(it->second, kv.second, kv.first);
            if (!wrong.empty()) return wrong;
        }
        if (starts_with(name, "the arguments of ")) return "";  // the tool itself does without some of them
        for (const Json& x : schema["required"].array)
            if (value[x.text()].type == Json::NUL) return "'" + x.text() + "' is missing in " + name;
    }
    return "";
}

// arguments of a tool as a JSON text without mistakes, because the program of the model refuses a conversation with
// others: a line break inside of a text is written with its sign, and arguments that cannot be read are left out
std::string clean_arguments(const std::string& s) {
    if (trimmed(s).empty()) return "{}";
    try {
        const Json j = Json::parse(s);
        const bool raw = std::any_of(s.begin(), s.end(), [](char c) { return static_cast<unsigned char>(c) < 0x20; });
        return j.type != Json::OBJECT ? "{}" : raw ? json_text(j) : s;
    } catch (const std::exception&) {
        return "{}";
    }
}

// the lines of the output of a run that a user should know
std::string warnings_of(const std::string& output) {
    std::string o;
    for (size_t k = 0; k < output.size();) {
        const size_t e = std::min(output.find('\n', k), output.size());
        const std::string line = output.substr(k, e - k);
        if (line.find("warning") != std::string::npos || line.find("Warning") != std::string::npos ||
            line.find("eigenvalues at zero") != std::string::npos ||  // motions that the list of the modes leaves out
            line.find("' prescribes the rotation of the node '") != std::string::npos)
            o += trimmed(line) + "\n";
        k = e + 1;
    }
    return limited(o, 1200);
}

}  // namespace

// ------------------------------------------------------------------------------------------------ start and end
Assistant::Assistant(const Folders& folders, const Host& host)
    : folders_(folders), requests_(fs::path(folders.decks).parent_path().generic_string() + "/requests"), host_(host),
      server_(find_model(folders.root), requests_ + "/language_model.log"), last_use_(Clock::now()) {}

Assistant::~Assistant() {
    end_ = true;
    if (worker_.joinable()) worker_.join();
    if (loader_.joinable()) loader_.join();
}

void Assistant::load() {
    std::lock_guard<std::mutex> lock(mutex_);
    last_use_ = Clock::now();
    if (!installed() || loading_ || working_ || ready_) return;
    if (loader_.joinable()) loader_.join();
    loading_ = true;
    loader_ = std::thread([this] {
        try {
            prepare([this] { return !end_; });
        } catch (const std::exception&) {  // the state of the model tells it
        }
        loading_ = false;
    });
}

void Assistant::rest() {
    if (working_ || loading_) return;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (since(last_use_) < REST) return;
    }
    const std::string s = server_.state();
    if (s != "ready" && s != "loading") return;  // also a start that the user has stopped uses memory
    ready_ = false;
    server_.stop();
}

bool Assistant::prepare(const std::function<bool()>& go_on, bool other_way) {
    std::unique_lock<std::mutex> lock(preparing_, std::defer_lock);
    while (!lock.try_lock()) {  // the page loads the model at present
        if (!go_on()) return false;
        wait(50);
    }
    std::error_code ec;
    fs::create_directories(fs::path(requests_), ec);
    for (bool started = false;;) {
        const std::string s = server_.state();
        if (s == "ready") break;
        ready_ = false;
        if (s == "none") throw std::runtime_error("no language model is installed");
        if (s == "failed" && started) throw std::runtime_error("start\n" + server_.message());  // the page has a text
        if (s == "off" || s == "failed") {
            server_.start(go_on, other_way);
            started = true;
        }
        if (!go_on()) return false;
        wait(200);
    }
    if (ready_) return true;
    if (!manual_) {
        manual_.reset(new Manual(file_text(folders_.root + "/cpp/doc/INPUT.md")));
        instructions_ = asset("assistant.md");
        tools_ = asset("assistant_tools.json");
        tool_list_ = Json::parse(tools_);
        std::string examples, basic;
        for (const std::string& f : files_of(folders_.examples, ".rdk")) {
            const DeckCard c = read_card(file_text(f), base_name(f), fs::path(f).parent_path().generic_string());
            const auto en = c.title.find(""), about = c.description.find("");
            if (is_basic(f)) {  // a deck to read before a deck of the same kind is written
                basic += "- `" + stem(f) + "`: " + (en == c.title.end() ? "" : en->second + ". ") +
                         (about == c.description.end() ? "" : about->second) + "\n";
                continue;
            }
            examples += "- `" + stem(f) + "`: " + (en == c.title.end() ? stem(f) : en->second);
            std::string inputs;
            for (const DeckCard::Input& x : c.inputs)
                inputs +=
                    (inputs.empty() ? "" : ", ") + x.info.name + (x.info.unit.empty() ? "" : " [" + x.info.unit + "]");
            examples += (inputs.empty() ? "" : ". Inputs: " + inputs) + "\n";
        }
        for (const auto& mark : {std::make_pair(std::string("{{examples}}\n"), examples),
                                 std::make_pair(std::string("{{basic}}\n"), basic),
                                 std::make_pair(std::string("{{sections}}\n"), manual_->headings())}) {
            const size_t k = instructions_.find(mark.first);
            if (k != std::string::npos) instructions_.replace(k, mark.first.size(), mark.second);
        }
    }
    // the model reads its instructions now; the answers to the user then begin sooner
    Message m;
    m.role = "user";
    m.content = "-";
    server_.ask("POST", "/v1/chat/completions", body({m}, 1), go_on, nullptr);
    if (!go_on()) return false;
    ready_ = true;
    return true;
}

std::string Assistant::model_json() {
    std::string s = server_.state();
    if (s == "ready" && !ready_) s = "loading";
    JsonWriter w;
    w.begin_object().key("state").value(s).key("name").value(server_.name()).key("device").value(server_.device())
        .key("seconds").value(server_.seconds(), 5).key("gigabytes").value(server_.gigabytes(), 3).key("memory")
        .value(memory_gigabytes(false), 3).key("message").value(utf8(server_.message())).end_object();
    return w.text();
}

// ------------------------------------------------------------------------------------------------ conversations
std::string Assistant::say(const Json& q) {
    const std::string text = trimmed(utf8(q["text"].text()));
    if (text.empty()) throw std::runtime_error("the request has no text");
    if (!installed()) throw std::runtime_error("no language model is installed");
    if (working_.exchange(true)) throw std::runtime_error("the program is still working on another request");
    struct Release {  // if the work does not begin
        std::atomic<bool>* working;
        ~Release() {
            if (working) *working = false;
        }
    } release{&working_};
    TalkPtr t;
    if (!q["id"].text().empty()) {
        t = find(q["id"].text());
    } else {
        t = std::make_shared<Talk>();
        char stamp[40];
        std::time_t now = std::time(nullptr);
        std::lock_guard<std::mutex> lock(mutex_);
        do std::strftime(stamp, sizeof stamp, "%Y-%m-%d_%H%M%S", std::localtime(&now)), ++now;
        while (talks_.count(stamp) || exists(requests_ + "/" + stamp + ".json"));
        t->id = stamp;
        const std::string first = text.substr(0, text.find('\n'));
        t->heading = first.size() <= 90 ? first : trimmed(limited(first, 87)
            .substr(0, limited(first, 87).find("\n(the rest"))) + " ...";
    }
    Message m;
    m.role = "user";
    m.content = text;
    if (q["deck"].type == Json::OBJECT) {  // the request is about a deck that the user has opened
        std::map<std::string, std::string> values;
        for (const auto& kv : q["deck"]["params"].object) values[kv.first] = kv.second.text();
        const std::string deck = with_values(utf8(q["deck"]["text"].text()), values);
        t->base = parameters_of(deck);
        t->text = deck;
        t->original = expanded(deck);
        t->name = file_name(q["deck"]["name"].text());
        t->example = q["deck"]["name"].text();
        t->title = q["deck"]["title"].text();
        t->marks.clear();
        m.content += "\n\n[The user has opened this deck, " + t->example + ". It is the present deck.]\n" + t->text;
    }
    std::lock_guard<std::mutex> lock(mutex_);
    if (worker_.joinable()) worker_.join();
    talks_[t->id] = t;
    t->messages.push_back(m);
    t->words += text + "\n";
    t->last_words = text;
    t->state = "working";
    t->phase = "loading";
    t->detail.clear();
    t->partial.clear();
    t->stop = false;
    t->start = last_use_ = Clock::now();
    JsonWriter w;
    w.begin_object().key("type").value("user").key("text").value(text).end_object();
    t->events.push_back(w.text());
    worker_ = std::thread(&Assistant::work, this, t);
    release.working = nullptr;
    return "{\"id\":" + json_string(t->id) + "}";
}

Assistant::TalkPtr Assistant::find(const std::string& id) {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        const auto it = talks_.find(id);
        if (it != talks_.end()) return it->second;
    }
    const TalkPtr t = stored(id);
    std::lock_guard<std::mutex> lock(mutex_);
    return talks_.emplace(id, t).first->second;
}

std::string Assistant::talk_json(const std::string& id, size_t from) {
    const TalkPtr t = find(id);
    std::lock_guard<std::mutex> lock(mutex_);
    JsonWriter w;
    w.begin_object().key("id").value(t->id).key("heading").value(t->heading).key("state").value(t->state).key("phase")
        .value(t->phase).key("detail").value(t->detail).key("partial").value(utf8(t->partial)).key("seconds")
        .value(t->state == "working" ? since(t->start) : t->seconds, 5).key("count").value(t->events.size())
        .key("events").begin_array();
    for (size_t k = from; k < t->events.size(); ++k) w.raw(t->events[k]);
    w.end_array().end_object();
    return w.text();
}

std::string Assistant::list_json() {
    std::map<std::string, std::pair<std::string, std::string>> all;  // heading and state of each conversation
    for (const std::string& f : files_of(requests_, ".json")) all[stem(f)] = {"", "done"};
    std::lock_guard<std::mutex> lock(mutex_);
    for (const auto& kv : talks_) all[kv.first] = {kv.second->heading, kv.second->state};
    JsonWriter w;
    w.begin_array();
    int n = 0;
    for (auto it = all.rbegin(); it != all.rend() && n < 40; ++it, ++n) {
        std::string heading = it->second.first, state = it->second.second;
        if (heading.empty()) {
            const auto known = headings_.find(it->first);
            if (known == headings_.end()) {
                try {
                    const Json j = Json::parse(file_text(requests_ + "/" + it->first + ".json"));
                    headings_[it->first] = {j["heading"].text(it->first), j["state"].text("done")};
                } catch (const std::exception&) {
                    headings_[it->first] = {it->first, "failed"};
                }
            }
            heading = headings_[it->first].first;
            state = headings_[it->first].second;
        }
        w.begin_object().key("id").value(it->first).key("heading").value(heading).key("state").value(state)
            .end_object();
    }
    w.end_array();
    return w.text();
}

void Assistant::stop(const std::string& id) {
    std::lock_guard<std::mutex> lock(mutex_);
    const auto it = talks_.find(id);
    if (it != talks_.end()) it->second->stop = true;
}

void Assistant::stop_all() {
    std::lock_guard<std::mutex> lock(mutex_);
    for (const auto& kv : talks_)
        if (kv.second->state == "working") kv.second->stop = true;
}

void Assistant::event(Talk& t, const std::string& json) {
    std::lock_guard<std::mutex> lock(mutex_);
    t.events.push_back(json);
}

void Assistant::step(Talk& t, const std::string& name, const std::string& text, bool good) {
    JsonWriter w;
    w.begin_object().key("type").value("step").key("tool").value(name).key("text").value(utf8(text))
        .key("good").value(good)
        .end_object();
    event(t, w.text());
}

void Assistant::phase(Talk& t, const std::string& name, const std::string& detail) {
    std::lock_guard<std::mutex> lock(mutex_);
    t.phase = name;
    t.detail = detail;
}

void Assistant::finish(Talk& t, const std::string& state) {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        t.seconds = since(t.start);
    }
    try {
        store(t, state);  // before the page learns that the work has ended
    } catch (const std::exception&) {  // the conversation lives as long as the program
    }
    {
        std::lock_guard<std::mutex> lock(mutex_);
        t.state = state;
        t.phase.clear();
        t.detail.clear();
        t.partial.clear();
        last_use_ = Clock::now();
    }
    working_ = false;
}

void Assistant::store(const Talk& t, const std::string& state) const {
    JsonWriter w;
    w.begin_object();
    for (const auto& kv : std::vector<std::pair<const char*, const std::string*>>{
             {"heading", &t.heading}, {"state", &state}, {"words", &t.words}, {"name", &t.name}, {"title", &t.title},
             {"text", &t.text}, {"example", &t.example}, {"original", &t.original}, {"run", &t.run},
             {"results", &t.results}})
        w.key(kv.first).value(utf8(*kv.second));
    const auto write_marks = [&](const Marks& marks) {
        w.key("marks").begin_array();
        for (const auto& m : marks)
            w.begin_object().key("name").value(utf8(m.first)).key("mark").value(kind_name(m.second.first))
                .key("reason").value(utf8(m.second.second)).end_object();
        w.end_array();
    };
    write_marks(t.marks);
    w.key("earlier").begin_array();
    for (const auto& kv : t.earlier) {
        const Deck& d = kv.second;
        w.begin_object().key("name").value(kv.first).key("title").value(utf8(d.title)).key("text").value(utf8(d.text))
            .key("example").value(utf8(d.example)).key("original").value(utf8(d.original));
        write_marks(d.marks);
        w.end_object();
    }
    w.end_array();
    w.key("model").value(server_.name()).key("device").value(server_.device()).key("seconds").value(t.seconds, 5);
    w.key("tokens").value(t.tokens).key("prompt_tokens").value(t.prompt_tokens)
        .key("output_tokens").value(t.output_tokens)
        .key("prompt_seconds").value(t.prompt_seconds, 5).key("output_seconds").value(t.output_seconds, 5);
    w.key("events").begin_array();
    for (const std::string& e : t.events) w.raw(e);
    w.end_array().key("messages").begin_array();
    for (const Message& m : t.messages) {
        w.begin_object().key("role").value(m.role).key("content").value(m.content).key("reasoning").value(m.reasoning)
            .key("call").value(m.call).key("calls").begin_array();
        for (const Call& c : m.calls)
            w.begin_object().key("id").value(c.id).key("name").value(c.name).key("arguments").value(c.arguments)
                .end_object();
        w.end_array().end_object();
    }
    w.end_array().end_object();
    const std::string path = requests_ + "/" + t.id + ".json", part = path + ".part";
    FILE* f = std::fopen(part.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write '" + path + "'");
    const bool whole = std::fwrite(w.text().data(), 1, w.text().size(), f) == w.text().size();
    if (std::fclose(f) != 0 || !whole) {  // the drive is full: the last state of the conversation stays
        std::remove(part.c_str());
        throw std::runtime_error("cannot write '" + path + "'");
    }
    if (!replace_file(part, path)) throw std::runtime_error("cannot write '" + path + "'");
}

Assistant::TalkPtr Assistant::stored(const std::string& id) const {
    if (id.empty() || id.find_first_not_of("0123456789-_") != std::string::npos ||
        !exists(requests_ + "/" + id + ".json"))
        throw std::runtime_error("no request '" + id + "'");
    const std::string text = file_text(requests_ + "/" + id + ".json");
    const Json j = Json::parse(text);
    const TalkPtr t = std::make_shared<Talk>();
    t->id = id;
    for (const auto& kv : std::vector<std::pair<const char*, std::string*>>{
             {"heading", &t->heading}, {"state", &t->state}, {"words", &t->words}, {"name", &t->name},
             {"title", &t->title}, {"text", &t->text}, {"example", &t->example}, {"original", &t->original},
             {"run", &t->run}, {"results", &t->results}})
        *kv.second = j[kv.first].text();
    const auto read_marks = [](const Json& all) {
        Marks o;
        for (const Json& m : all.array)
            for (DeckValue::Kind k : {DeckValue::USER, DeckValue::ASSUMED, DeckValue::SETTING})
                if (m["mark"].text() == kind_name(k)) o[m["name"].text()] = {k, m["reason"].text()};
        return o;
    };
    t->marks = read_marks(j["marks"]);
    for (const Json& d : j["earlier"].array)
        t->earlier[d["name"].text()] = {d["title"].text(), d["text"].text(), d["example"].text(), d["original"].text(),
                                        read_marks(d["marks"])};
    t->seconds = j["seconds"].number;
    t->tokens = int(j["tokens"].number);
    t->prompt_tokens = int(j["prompt_tokens"].number);
    t->output_tokens = int(j["output_tokens"].number);
    t->prompt_seconds = j["prompt_seconds"].number;
    t->output_seconds = j["output_seconds"].number;
    for (const Json& e : j["events"].array) t->events.push_back(json_text(e));
    for (const Json& e : j["messages"].array) {
        Message m;
        m.role = e["role"].text();
        m.content = e["content"].text();
        m.reasoning = e["reasoning"].text();
        m.call = e["call"].text();
        for (const Json& c : e["calls"].array)
            m.calls.push_back({c["id"].text(), c["name"].text(), c["arguments"].text()});
        t->messages.push_back(m);
    }
    // the values of the example, not those of the present deck, tell what has been changed
    if (!t->example.empty() && t->original.empty()) t->original = expanded(t->text);
    if (!t->example.empty()) t->base = parameters_of(t->original);
    return t;
}

// ------------------------------------------------------------------------------------------------ work of the model
std::string Assistant::body(const std::vector<Message>& messages, int tokens) const {
    JsonWriter w;
    w.begin_object().key("messages").begin_array();
    w.begin_object().key("role").value("system").key("content").value(instructions_).end_object();
    for (const Message& m : messages) {
        w.begin_object().key("role").value(m.role).key("content").value(m.content);
        if (!m.call.empty()) w.key("tool_call_id").value(m.call);
        if (!m.reasoning.empty() && m.reasoning.size() < CIRCLES) w.key("reasoning_content").value(m.reasoning);
        if (!m.calls.empty()) {
            w.key("tool_calls").begin_array();
            for (const Call& c : m.calls)
                w.begin_object().key("id").value(c.id).key("type").value("function").key("function").begin_object()
                    .key("name").value(c.name).key("arguments").value(c.arguments).end_object().end_object();
            w.end_array();
        }
        w.end_object();
    }
    w.end_array().key("tools").raw(tools_).key("max_tokens").value(tokens).key("cache_prompt").value(true);
    w.key("temperature").value(TEMPERATURE).key("top_p").value(0.95).key("top_k").value(20).key("min_p").value(0.0);
    if (tokens > 1) {
        w.key("stream").value(true).key("return_progress").value(true);
        w.key("stream_options").begin_object().key("include_usage").value(true).end_object();
    }
    w.end_object();
    return w.text();
}

void Assistant::work(TalkPtr p) {
    Talk& t = *p;
    const auto go_on = [&] { return !t.stop && !end_; };
    std::string state = "failed", error;
    int language_corrected = 0;                               // times that the answer was sent back
    bool numbers_corrected = false, conversions_corrected = false, deck_corrected = false;  // of the answer
    const std::string earlier = t.run;
    int reads = 0, refused = 0;  // replies in a row that only read, and the ones among them that got no text
    size_t thoughts = 0;         // characters of their reasoning
    // the conversation as it is goes to its file, from which it can be continued if this program ends by itself
    const auto keep = [&] {
        try {
            store(t, "stopped");
        } catch (const std::exception&) {  // the conversation lives as long as the program
        }
    };
    keep();
    try {
        if (!prepare(go_on)) state = "stopped";
        for (int k = 0, cut = 0, restarts = 0; go_on() && k < STEPS; ++k) {
            if (t.tokens > LONG_TALK) shorten(t);
            phase(t, "reading");
            Reply r = ask(t);
            if (!go_on()) break;
            if (!r.error.empty()) {
                if (r.error.find("context") != std::string::npos && ++cut < 3) {  // the conversation is too long
                    shorten(t);
                    continue;
                }
                const bool ended = server_ended();
                if (ended && restarts < RESTARTS) {  // the request is sent again
                    ++restarts;
                    event(t, "{\"type\":\"restart\"}");
                    phase(t, "loading");
                    {
                        std::lock_guard<std::mutex> lock(mutex_);
                        t.partial.clear();
                    }
                    prepare(go_on, restarts == RESTARTS);  // the last time in another way
                    continue;
                }
                throw std::runtime_error(r.error + (ended ? "\n" + server_.message() : ""));
            }
            const std::string content = trimmed(r.message.content);
            if (r.finish == "length" || (r.message.calls.empty() && content.empty())) {
                if (++cut > 3) throw std::runtime_error("the model gave no answer");
                Message m;
                m.role = "user";
                m.content = "[Message of the program: your last reply was " +
                            std::string(r.finish == "length" ? "too long and was cut" : "empty") +
                            ". Decide and reply with the next tool call or with your answer.]";
                t.messages.push_back(m);
                continue;
            }
            r.message.content = content;
            t.messages.push_back(r.message);
            for (Call& c : t.messages.back().calls) c.arguments = clean_arguments(c.arguments);
            // of the numbers of an answer; those of the manual and of the examples count only as they are written
            std::string sources = t.words + t.text + "\n" + t.results, further = expanded(t.text);
            std::set<std::string> reads_of_texts;  // calls
            for (const Message& m : t.messages) {
                for (const Call& c : m.calls)
                    if (c.name == "read_manual" || c.name == "search_manual" || c.name == "read_example")
                        reads_of_texts.insert(c.id);
                if (m.role == "tool") (reads_of_texts.count(m.call) ? further : sources) += "\n" + m.content;
            }
            if (r.message.calls.empty()) {
                const std::string language = check_language(content, t.words, t.last_words);
                const std::vector<std::string> unknown =  // before a run they are proposals
                    t.results.empty() ? std::vector<std::string>() : unknown_numbers(content, sources, false, further);
                std::string fault;
                if (!deck_corrected && content.find("_DEFINITION {") != std::string::npos) {
                    deck_corrected = true;
                    Message m;
                    m.role = "user";
                    m.content = "[Message of the program: your answer was not shown, because it holds a deck, and the "
                                "user cannot run it from there. Work with your tools: look for a function that you do "
                                "not know with search_manual, write the deck with write_deck, which runs it, and "
                                "answer with the results.]";
                    t.messages.push_back(m);
                    std::lock_guard<std::mutex> lock(mutex_);
                    t.partial.clear();
                    continue;
                }
                if (!language.empty() && language_corrected < 2) {  // a single word is often left the first time
                    ++language_corrected;
                    fault = "it " + language + ". Write the same answer again, all of it in the language of the user";
                }
                if (!unknown.empty() && !numbers_corrected) {
                    numbers_corrected = true;
                    std::string list;
                    for (const std::string& n : unknown) list += (list.empty() ? "" : ", ") + n;
                    fault += (fault.empty() ? "" : ". Also, ") +
                             std::string(
                                 "these numbers are neither in a message of the "
                                 "user nor in the results: ") +
                             list +
                             ". Write the answer again without them. If the user needs such a value, read it with "
                             "read_results first. A value that you compute from results, such as a sum or a "
                             "resultant, is accepted if these results stand in the answer as well";
                }
                const std::vector<std::string> wrong = wrong_conversions(content);
                if (!wrong.empty() && !conversions_corrected) {
                    conversions_corrected = true;
                    std::string list;
                    for (const std::string& c : wrong) list += (list.empty() ? "" : ", ") + c;
                    fault += (fault.empty() ? "these" : ". Also, these") +
                             std::string(" conversions are wrong: ") + list +
                             ". Write the answer again without the value in parentheses, or with the right one. If it "
                             "is another quantity, name it";
                }
                if (!fault.empty()) {
                    Message m;
                    m.role = "user";
                    m.content = "[Message of the program: your answer was not shown, because " + fault + ".]";
                    t.messages.push_back(m);
                    std::lock_guard<std::mutex> lock(mutex_);
                    t.partial.clear();
                    continue;
                }
            }
            if (r.message.calls.empty()) {
                JsonWriter w;
                const bool computed = !t.results.empty();  // else the page calls these numbers proposals
                w.begin_object().key("type").value("answer").key("text").value(content).key("unknown").begin_array();
                for (const std::string& n : unknown_numbers(content, sources, computed, further)) w.value(n);
                w.end_array().key("conversions").begin_array();
                for (const std::string& c : wrong_conversions(content)) w.value(c);
                w.end_array().key("computed").value(computed).key("seconds").value(since(t.start), 5).key("tokens");
                w.value(t.output_tokens).end_object();
                {
                    std::lock_guard<std::mutex> lock(mutex_);
                    t.partial.clear();
                }
                event(t, w.text());
                finish(t, "done");
                return;
            }
            if (!content.empty() && check_language(content, t.words, t.last_words).empty()) {
                JsonWriter w;
                w.begin_object().key("type").value("note").key("text").value(content).end_object();
                event(t, w.text());
            }
            {
                std::lock_guard<std::mutex> lock(mutex_);
                t.partial.clear();
            }
            const bool ran = t.run != earlier;
            const bool reading = std::all_of(r.message.calls.begin(), r.message.calls.end(), [](const Call& c) {
                return c.name == "read_results" || c.name == "read_manual" || c.name == "search_manual" ||
                       c.name == "read_example";
            });
            reads = reading ? reads + 1 : 0;
            thoughts = reading ? thoughts + r.message.reasoning.size() : 0;
            const bool enough = reads > (ran ? READS_AFTER : READS_BEFORE) || thoughts > THOUGHTS;
            refused = enough ? refused + 1 : 0;
            for (const Call& c : r.message.calls) {
                Message m;
                m.role = "tool";
                m.call = c.id;
                m.content = !go_on() ? "The user has stopped the work." : utf8(enough ? decide(t, ran) : tool(t, c));
                t.messages.push_back(m);
            }
            keep();
            if (refused > READS_REFUSED) break;
        }
        if (!go_on()) state = "stopped";
        else error = "steps";  // the page has the text
    } catch (const std::exception& e) {
        error = e.what();
    }
    if (state == "failed") {
        JsonWriter w;
        w.begin_object().key("type").value("error").key("text").value(utf8(error)).end_object();
        event(t, w.text());
    }
    finish(t, state);
}

// the program of the model has ended by itself, for example because of a fault of the computer, or it was unloaded when
// the request came
bool Assistant::server_ended() {
    for (int k = 0; k < 20; ++k, wait(100)) {  // its end can take a moment longer than that of the connection
        const std::string s = server_.state();
        if (s == "failed" || s == "off") return true;
    }
    return false;
}

// the reply to a reading tool after many of them in a row
std::string Assistant::decide(const Talk& t, bool ran) const {
    if (!ran)
        return "Not read: you have read many texts without a deck. Write the deck now with write_deck, as well as you "
               "can. The program checks it and reports its errors, and you can read again after that.";
    return "Not read: you have read many texts since the last run, and more of them give no new result. Take one of "
           "these steps now. If the results below answer the request, write the answer. If they do not, run the deck "
           "with another value with run_deck, for example between a value that meets the condition and one that does "
           "not, or change the deck with change_deck. The results of the last run:\n" +
           results_overview(folders_.runs + "/" + t.run, OVERVIEW);
}

Assistant::Reply Assistant::ask(Talk& t) {
    Reply r;
    r.message.role = "assistant";
    int written = 0;
    const auto take = [&](const Json& j) {
        if (j["error"].type == Json::OBJECT) r.error = j["error"]["message"].text("the model gave no answer");
        const Json &p = j["prompt_progress"], &u = j["usage"], &g = j["timings"];
        if (p.type == Json::OBJECT && p["total"].number > 0.0)
            phase(t, "reading", std::to_string(int(100.0 * p["processed"].number / p["total"].number)));
        if (u.type == Json::OBJECT) t.tokens = int(u["total_tokens"].number);
        if (g.type == Json::OBJECT && u.type == Json::OBJECT) {
            t.prompt_tokens += int(g["prompt_n"].number);
            t.prompt_seconds += 1e-3 * g["prompt_ms"].number;
            t.output_tokens += int(g["predicted_n"].number);
            t.output_seconds += 1e-3 * g["predicted_ms"].number;
        }
        if (j["choices"].array.empty()) return;
        const Json& c = j["choices"].array[0];
        if (c["finish_reason"].type == Json::STRING) r.finish = c["finish_reason"].string;
        const Json& d = c["delta"];
        const std::string thought = d["reasoning_content"].text(), content = d["content"].text();
        if (thought.empty() && content.empty() && d["tool_calls"].array.empty()) return;
        ++written;  // one token, as a rule
        r.message.reasoning += thought;
        r.message.content += content;
        for (const Json& x : d["tool_calls"].array) {
            const size_t i = size_t(std::max(0.0, std::min(x["index"].number, 31.0)));
            if (r.message.calls.size() <= i) r.message.calls.resize(i + 1);
            Call& call = r.message.calls[i];
            if (!x["id"].text().empty()) call.id = x["id"].string;
            call.name += x["function"]["name"].text();
            call.arguments += x["function"]["arguments"].text();
        }
        if (!r.message.calls.empty()) phase(t, "writing", r.message.calls.back().name);
        else if (!content.empty() || !r.message.content.empty()) {
            std::lock_guard<std::mutex> lock(mutex_);
            t.phase = "answering";
            t.partial = r.message.content;
        } else {
            phase(t, "thinking", std::to_string(written));
        }
    };
    std::string in;
    const auto part = [&](const std::string& s) {
        in += s;
        for (size_t e; (e = in.find('\n')) != std::string::npos; in.erase(0, e + 1)) {
            const std::string line = trimmed(in.substr(0, e));
            if (line.compare(0, 5, "data:") != 0 || line == "data: [DONE]") continue;
            take(Json::parse(line.substr(5)));
        }
    };
    const LocalAnswer a = server_.ask("POST", "/v1/chat/completions", body(t.messages, REPLY_TOKENS),
                                      [&] { return !t.stop && !end_; }, part);
    if (a.ended || !r.error.empty()) return r;
    if (a.status != 200 && !a.body.empty()) {
        try {
            r.error = Json::parse(a.body)["error"]["message"].text();
        } catch (const std::exception&) {
        }
        if (r.error.empty()) r.error = "the language model answered with the status " + std::to_string(a.status);
    } else if (!a.message.empty()) {
        r.error = "the language model gave no complete answer: " + a.message;
    }
    return r;
}

// takes the results of old tool calls and old decks out of the messages. The last deck, with its changes, and the
// results of the last run stay, and the beginning of the results of some runs before it
void Assistant::shorten(Talk& t) {
    size_t last_deck = 0;
    std::vector<size_t> runs;
    for (size_t i = 0; i < t.messages.size(); ++i) {
        for (const Call& c : t.messages[i].calls)
            if (c.name == "write_deck" || c.name == "start_from_example") last_deck = i;
        if (t.messages[i].role == "tool" && t.messages[i].content.find(FINISHED) != std::string::npos)
            runs.push_back(i);
    }
    const size_t recent = t.messages.size() > 6 ? t.messages.size() - 6 : 0;
    for (size_t i = 0; i < recent; ++i) {
        Message& m = t.messages[i];
        m.reasoning.clear();
        const auto run = std::find(runs.begin(), runs.end(), i);
        if (run != runs.end() && size_t(runs.end() - run) <= RUNS_LEFT + 1) {
            if (i != runs.back()) m.content = short_results(m.content);
        } else if (m.role == "tool" && m.content.size() > 400) {
            m.content = "(taken out to save space; call the tool again if you need this text)";
        }
        if (i == last_deck) continue;
        for (Call& c : m.calls) {
            if (c.name != "write_deck" || c.arguments.size() <= 400) continue;
            std::string name = "deck";
            try {
                name = file_name(Json::parse(c.arguments)["name"].text());
            } catch (const std::exception&) {
            }
            c.arguments = "{\"name\":\"" + name + "\",\"title\":\"\",\"text\":\"(taken out to save space; "
                          "read_example gives the last text of this deck)\"}";
        }
    }
    t.tokens = 0;  // counted again with the next answer
}

// ------------------------------------------------------------------------------------------------ tools
std::string Assistant::example_path(const std::string& given) const {
    std::string name = given;
    if (ends_with(name, ".rdk")) name.resize(name.size() - 4);
    if (starts_with(name, "models/")) name = name.substr(7);
    if (!name.empty() && name.find_first_of("/\\:*?\"<>|") == std::string::npos && name[0] != '.')
        for (const std::string& folder : {folders_.examples, folders_.examples + "/models", folders_.decks})
            if (exists(folder + "/" + name + ".rdk")) return folder + "/" + name + ".rdk";
    std::string all;
    for (const std::string& folder : {folders_.examples, folders_.decks})
        for (const std::string& f : files_of(folder, ".rdk")) all += (all.empty() ? "" : ", ") + stem(f);
    throw std::runtime_error("there is no example '" + given + "'; there are " + all);
}

void Assistant::replace_deck(Talk& t, const std::string& name) const {
    if (!t.text.empty()) t.earlier[t.name] = {t.title, t.text, t.example, t.original, t.marks};
    t.earlier.erase(name);  // the present deck has this name now
    t.name = name;
}

const Assistant::Deck* Assistant::earlier_deck(const Talk& t, const std::string& name) const {
    const auto it = t.earlier.find(file_name(stem(name)));
    if (it == t.earlier.end()) return nullptr;
    try {
        example_path(name);
        return nullptr;
    } catch (const std::exception&) {
        return &it->second;
    }
}

std::map<std::string, std::string> Assistant::parameters_of(const std::string& text) const {
    const DeckCard c = read_card(text, "deck.rdk", folders_.examples);
    return std::map<std::string, std::string>(c.parameters.begin(), c.parameters.end());
}

std::string Assistant::expanded(const std::string& deck) const {
    try {
        return with_included_files(deck, folders_.examples);
    } catch (const std::exception&) {  // the check of the deck names the file
        return deck;
    }
}

Places Assistant::places_read(const Talk& t) const {
    Places places;
    for (const Message& m : t.messages)
        for (const Call& c : m.calls) {
            if (c.name != "read_example") continue;
            try {
                const std::string path = example_path(Json::parse(c.arguments)["name"].text());
                add_places(places, with_included_files(file_text(path), deck::dir_of(path)), stem(path));
            } catch (const std::exception&) {  // it was the present deck, or it does not exist
            }
        }
    add_places(places, instructions_, "");
    return places;
}

std::string Assistant::wrong_arguments(const std::string& name, const Json& q) const {
    for (const Json& x : tool_list_.array) {
        const Json& f = x["function"];
        if (f["name"].text() != name) continue;
        const std::string wrong = wrong_argument(f["parameters"], q, "the arguments of " + name);
        return wrong.empty() ? "" : wrong + ". Nothing was done; call " + name + " again with arguments of this form.";
    }
    return "";
}

std::string Assistant::tool(Talk& t, const Call& c) {
    Json q;
    try {
        if (!trimmed(c.arguments).empty()) q = Json::parse(c.arguments);
        else q.type = Json::OBJECT;
    } catch (const std::exception& e) {
        return std::string("Error: the arguments are no JSON text (") + e.what() + ").";
    }
    const bool go = q["run"].type != Json::BOOL || q["run"].b;
    // a deck with other values of its parameters; the marks of these values
    const auto take_values = [&](const std::string& text, Marks& marks) {
        std::map<std::string, std::string> values;
        const std::map<std::string, std::string> all = parameters_of(text);
        for (const Json& v : q["values"].array) {
            const std::string name = trimmed(v["name"].text());
            if (!all.count(name)) {
                std::string names;
                for (const auto& kv : all) names += (names.empty() ? "" : ", ") + kv.first;
                throw std::runtime_error("the deck has no parameter '" + name + "', and nothing was changed; it has " +
                                         limited(names, 3000));
            }
            values[name] = value_of(v["value"]);
            marks[name] = {kind_of(v["mark"].text()), v["reason"].text()};
        }
        return with_values(text, values);
    };
    // a deck of the model uses other files than those of the program only if the user has named them
    const auto check_names = [&](const std::string& text) {
        std::string known = t.original;
        for (const auto& x : places_read(t)) known += x.first + "\n";
        const std::string wrong = check_files(text, t.words, known);
        if (!wrong.empty()) throw std::runtime_error(trimmed(wrong) + " The deck was not taken.");
    };
    try {
        const std::string wrong = wrong_arguments(c.name, q);
        if (!wrong.empty()) throw std::runtime_error(wrong);
        if (c.name == "write_deck") {
            if (trimmed(q["text"].text()).empty()) throw std::runtime_error("the text of the deck is missing");
            std::string text = utf8(q["text"].text());
            if (text.back() != '\n') text += '\n';
            check_names(text);
            replace_deck(t, file_name(q["name"].text()));
            t.title = utf8(q["title"].text(t.name));
            t.text = text;
            t.example.clear();
            t.original.clear();
            t.base.clear();
            t.marks.clear();
            return use_deck(t, c.name, go);
        }
        if (c.name == "change_deck") {
            if (t.text.empty()) throw std::runtime_error("there is no deck yet; use write_deck or start_from_example");
            if (q["changes"].array.empty()) throw std::runtime_error("the changes are missing");
            std::string text = t.text;
            for (const Json& x : q["changes"].array) {
                size_t a = 0, b = 0;
                const std::string old = utf8(x["old"].text());
                int n = find_text(text, old, a, b);
                std::string nearest = n == 0 ? nearest_line(text, old) : "";
                if (n == 0 && text.find("@INCLUDE") != std::string::npos) {  // a part of the model of an example
                    const std::string all = with_included_files(text, folders_.examples);
                    n = find_text(all, old, a, b);
                    if (n == 0) nearest = nearest_line(all, old);
                    else text = all;
                }
                if (n != 1)
                    throw std::runtime_error(
                        "the deck was not changed, because it holds this text " +
                        std::string(n == 0 ? "nowhere" : std::to_string(n) + " times") + ":\n" + old +
                        (nearest.empty() ? "" : "\nThe nearest line of the present deck is:\n" + nearest) +
                        "\nGive a text that stands in the deck once.");
                text.replace(a, b - a, utf8(x["new"].text()));
            }
            check_names(text);
            // a mark that was given with a value ends with the line of this value
            const auto lines = [](const std::string& deck) {
                std::map<std::string, std::string> o;
                for (const DeckValue& v : deck_values(deck))
                    o[v.name] = joined({v.value, v.unit, kind_name(v.kind), v.label, v.reason});
                return o;
            };
            std::map<std::string, std::string> was = lines(t.text), is = lines(text);
            for (auto it = t.marks.begin(); it != t.marks.end();)
                it = was[it->first] == is[it->first] ? std::next(it) : t.marks.erase(it);
            t.text = text;
            if (!q["title"].text().empty()) t.title = utf8(q["title"].text());
            return use_deck(t, c.name, go);
        }
        if (c.name == "start_from_example") {
            const std::string given = q["example"].text();
            if (const Deck* old = earlier_deck(t, given)) {  // it becomes the present deck again
                Deck d = *old;
                d.text = take_values(d.text, d.marks);
                replace_deck(t, file_name(q["name"].text(stem(given))));
                t.title = utf8(q["title"].text(d.title));
                t.text = d.text;
                t.example = d.example;
                t.original = d.original;
                t.base.clear();
                if (!t.example.empty()) t.base = parameters_of(t.original);
                t.marks = d.marks;
                return use_deck(t, c.name, go);
            }
            const std::string path = example_path(given), text = file_text(path);
            Marks marks;
            const std::string changed = take_values(text, marks);
            replace_deck(t, file_name(q["name"].text(stem(path))));
            t.example = stem(path);
            t.text = changed;
            t.original = expanded(text);
            t.title = utf8(q["title"].text(t.name));
            t.base = parameters_of(text);
            t.marks = marks;
            return use_deck(t, c.name, go);
        }
        if (c.name == "run_deck") {
            if (t.text.empty()) throw std::runtime_error("there is no deck yet; use write_deck or start_from_example");
            Marks marks = t.marks;
            t.text = take_values(t.text, marks);
            t.marks = marks;
            return use_deck(t, c.name, true);
        }
        if (c.name == "read_results") {
            if (t.run.empty()) throw std::runtime_error("no deck has run yet");
            ResultQuery r;
            r.file = q["file"].text();
            for (const Json& x : q["columns"].array) r.columns.push_back(x.text());
            if (!q["columns"].text().empty()) r.columns.push_back(q["columns"].text());
            r.has_at = number_of(q["at"], r.at);
            const bool from = number_of(q["from"], r.from), to = number_of(q["to"], r.to);
            r.has_range = from || to;
            if (!to) r.to = 1e300;
            if (!from) r.from = -1e300;
            phase(t, "looking", r.file);
            const std::string o = result_rows(folders_.runs + "/" + t.run, r);
            step(t, c.name, r.file, true);
            t.results += o;
            return o + ANSWER_NOW;
        }
        if (c.name == "read_manual") {
            const std::string s = q["section"].text();
            double part = 1.0;
            number_of(q["part"], part);
            step(t, c.name, s, true);
            return manual_->section(s, int(part), SECTION);
        }
        if (c.name == "search_manual") {
            const std::string s = q["words"].text();
            step(t, c.name, s, true);
            return manual_->search(s, HITS);
        }
        if (c.name == "read_example") {
            if (!t.text.empty() && stem(q["name"].text()) == t.name) {
                step(t, c.name, t.name, true);
                return "Text of the present deck:\n" + without_information(t.text);
            }
            if (const Deck* old = earlier_deck(t, q["name"].text())) {
                const std::string name = file_name(stem(q["name"].text()));
                step(t, c.name, name, true);
                return "Text of the earlier deck " + name + ", which is not the present deck (start_from_example with "
                       "this name makes it the present deck again):\n" + without_information(old->text);
            }
            const std::string path = example_path(q["name"].text()), text = file_text(path);
            const DeckCard card = read_card(text, base_name(path), fs::path(path).parent_path().generic_string());
            std::string o;
            for (const auto& p : card.parameters) {
                o += p.first + " = " + p.second;
                for (const DeckCard::Input& x : card.inputs) {
                    const auto en = x.info.label.find("");
                    if (x.info.name == p.first)
                        o += " " + x.info.unit + (en == x.info.label.end() ? "" : ", " + en->second);
                }
                o += "\n";
            }
            step(t, c.name, stem(path), true);
            const std::string body = "Text:\n" + limited(without_information(text), EXAMPLE);
            if (is_basic(path)) return body;  // its text has the labels of the parameters
            return "Parameters of " + stem(path) + ", also of the files that it includes:\n" + limited(o, 4000) +
                   "\n" + body;
        }
        return "Error: there is no tool '" + c.name + "'.";
    } catch (const std::exception& e) {
        step(t, c.name, e.what(), false);
        return std::string("Error: ") + e.what();
    }
}

// checks the present deck and runs it
std::string Assistant::use_deck(Talk& t, const std::string& call, bool go) {
    phase(t, "checking");
    std::vector<DeckValue> values = deck_values(t.text), changed;
    t.labels.clear();
    if (!t.example.empty()) {  // a copy: the input fields, and the changed parameters of the files that it includes
        const DeckCard card = read_card(t.text, t.name + ".rdk", folders_.examples);
        const std::map<std::string, std::string> all(card.parameters.begin(), card.parameters.end());
        const auto value = [&](const std::string& name) -> DeckValue* {
            for (DeckValue& v : values)
                if (v.name == name) return &v;
            const auto it = all.find(name);
            if (it == all.end()) return nullptr;
            values.emplace_back();
            values.back().name = name;
            values.back().value = it->second;
            return &values.back();
        };
        for (const DeckCard::Input& x : card.inputs) {
            t.labels[x.info.name] = x.info.label;
            if (DeckValue* v = value(x.info.name)) v->unit = x.info.unit;
        }
        for (const auto& m : t.marks) value(m.first);
    }
    for (DeckValue& v : values) {
        const auto m = t.marks.find(v.name);
        if (m != t.marks.end()) {
            v.kind = m->second.first;
            v.reason = m->second.second;
            if (v.label.empty()) v.label = v.name;
        }
        const auto b = t.base.find(v.name);
        if (b == t.base.end() || b->second != v.value) changed.push_back(v);
        else if (m == t.marks.end() && is_basic(t.example)) v.kind = DeckValue::NONE;  // its marks are a pattern
    }
    // of a copy only the places are checked that its example does not have
    Places before;
    if (!t.original.empty()) add_places(before, t.original, t.example);
    const std::string whole = t.example.empty() ? t.text : expanded(t.text);
    const auto without_lines = [&](const std::string& remark) {  // numbers of the lines that the model does not see
        std::string o;
        for (size_t k = 0, e; k < remark.size(); k = e) {
            e = std::min(remark.find('\n', k), remark.size() - 1) + 1;
            const std::string line = remark.substr(k, e - k);
            const size_t colon = whole != t.text && starts_with(line, "line ") ? line.find(": ") : std::string::npos;
            o += colon == std::string::npos ? line : line.substr(colon + 2);
        }
        return o;
    };
    std::string units = without_lines(check_units(whole, before));
    std::string text = whole;  // with the units of the user, if the marks have others
    std::string all_values = t.text;  // the deck and its values
    for (const DeckValue& v : changed) all_values += "\n" + v.value;
    const std::string given = join_digits(t.words, all_values);
    std::string kinds = check_given_units(changed, given, text, !t.example.empty());
    const bool other = !kinds.empty();
    kinds += without_lines(check_dimensions(text, before));
    if (other && units.empty()) kinds += without_lines(check_units(text, before));
    if (!t.units_told && units.empty()) {  // once in a conversation, since a unit may have no other name
        units = check_marked_units(changed);
        t.units_told = !units.empty();
    }
    // the data of an example that the model has read are shown to the user as such; those of a copy are its inputs
    const Places known = t.example.empty() ? places_read(t) : before;
    std::vector<std::string> taken;
    EarlierValues earlier(t.base.begin(), t.base.end());  // of the example and of the last run
    for (const DeckValue& v : t.values) earlier.emplace(v.name, v.value);
    const std::string marks = check_marks(changed, given, earlier) + check_data(whole, given, known, &taken);
    t.taken.clear();
    if (t.example.empty())
        for (const std::string& place : taken) {
            const size_t a = place.find(" {"), e = place.rfind('}');
            DeckValue v;
            v.name = v.label = place.substr(0, a);
            v.value = place.substr(a + 2, e - a - 2);
            // the analysis MULTIBODY_DECK has another keyword AXIAL_STIFFNESS, in N/m
            if (v.name != "@AXIAL_STIFFNESS" || whole.find("MULTIBODY_DECK") == std::string::npos)
                v.unit = unit_of_keyword(v.name.substr(1));
            v.plain = true;
            const auto it = known.find(place_of(v.name.substr(1), v.value));
            if (it != known.end()) v.reason = it->second;
            t.taken.push_back(v);
        }
    std::string texts = t.title + "\n";  // that the user reads
    for (const DeckValue& v : changed) texts += v.label + "\n" + v.reason + "\n";
    std::string language = t.example.empty() && t.remarks < 2 ? check_labels(texts, t.words) : "";
    if (language.empty() && t.remarks < 2) language = check_title(t.title, t.words);
    if (!language.empty() && check_title(t.title, t.last_words).empty() &&
        (!t.example.empty() || check_labels(texts, t.last_words).empty()))
        language.clear();  // it is the language of the last message
    if (!language.empty()) {
        ++t.remarks;
        units += "The text that the user reads in the deck (the title, the labels of the results, the labels and "
                 "reasons behind the parameters) " + language +
                 ". Write it in the language of the user.\n";
    }
    // the deck of the run names the request, and has the title and the input fields of the page
    std::string head = "! Written by the language model " + server_.name() +
                       (t.example.empty() ? "" : " from the deck " + t.example) + " for this request:\n",
                words = t.words;
    for (size_t k = 0, e; k < words.size(); k = e + 1) {
        e = std::min(words.find('\n', k), words.size());
        head += "!   " + trimmed(words.substr(k, e - k)) + "\n";
    }
    const std::string deck =
        with_information(t.example.empty() ? without_foreign_comments(t.text, t.words) : t.text, t.title);
    int comments = 0;  // lines of the deck before the block with the title
    while (starts_with(line_of(t.text, comments + 1), "!")) ++comments;
    const int above = lines_of(head), block = lines_of(deck) - lines_of(t.text);
    std::string out;
    if (!host_.check(t.name, head + deck, [&] { return !t.stop && !end_; }, out)) {
        if (t.stop || end_) return "The user has stopped the work.";
        // the line numbers are those of the text that the model has written
        std::string message = trimmed(out), line;
        const std::string file = t.name + ".rdk:";
        for (size_t k = 0; (k = message.find(file, k)) != std::string::npos;) {
            const bool other_file = k > 0 && (std::isalnum(static_cast<unsigned char>(message[k - 1])) ||
                                              message[k - 1] == '_' || message[k - 1] == '-');
            k += file.size();
            if (other_file) continue;
            size_t e = k;
            while (e < message.size() && std::isdigit(static_cast<unsigned char>(message[e]))) ++e;
            if (e == k) continue;
            int n = std::atoi(message.substr(k, e - k).c_str()) - above;
            if (n > comments) n = std::max(n - block, comments + 1);
            message.replace(k, e - k, std::to_string(n));
            if (line.empty()) line = "Line " + std::to_string(n) + ": " + line_of(t.text, n) + "\n";
        }
        step(t, call, message, false);
        return std::string(call == "change_deck" ? "The changes are made, but the deck has an error:\n"
                                                 : "The deck has an error:\n") +
               limited(message, 3000) + "\n" + line + marks + units + kinds + "Correct the deck with change_deck.";
    }
    std::string o = "The deck has no error. " + limited(trimmed(out), 2500) + "\n";
    if (!marks.empty() || !units.empty()) {
        step(t, call, marks + units + kinds, false);
        return o +
               (marks.empty() ? "It was not run.\n"
                              : "It was not run, because the user would not see all of its data.\n") +
               marks + units + kinds + "Correct the deck with change_deck.";
    }
    const std::string warnings = kinds + (t.example.empty() ? warnings_of(out) : "");
    if (!warnings.empty() && warnings != t.warnings) {
        t.warnings = warnings;
        step(t, call, warnings, false);
        const bool unused = warnings.find("nothing in the deck uses the parameter") != std::string::npos;
        return o + kinds + "It was not run because of the warning. Correct the deck with change_deck, or use run_deck "
                           "if the deck is as the user wants it." +
               (unused ? " A value that is only compared with the results, such as the speed of an excitation, needs "
                         "no analysis of its own: use run_deck."
                       : "");
    }
    std::string left_out;
    for (const std::string& n : unused_numbers(join_digits(t.last_words, all_values), t.text,
                                               value_ratios(changed, earlier)))
        left_out += (left_out.empty() ? "" : "; ") + n;
    if (!left_out.empty()) {
        const std::string remark = "Numbers in the message of the user that do not stand in the deck: " + left_out;
        if (t.example.empty() && left_out != t.left_out) {
            t.left_out = left_out;
            step(t, call, remark, false);
            return o + "It was not run. " + remark + ". If they contradict other data of the user, do not choose one "
                       "yourself: ask the user which value is right. If the deck leaves something out, correct it with "
                       "change_deck. If the deck does not need these numbers, for example a speed that is only "
                       "compared with the results, use run_deck and add no parameter.";
        }
        o += remark + "; check that nothing is left out.\n";
    }
    step(t, call, t.title, true);
    if (!go) return o + "It has not run yet.";
    if (t.example.empty()) compute_values(values);
    t.values = values;
    return o + run(t, head + deck);
}

std::string Assistant::run(Talk& t, const std::string& deck) {
    phase(t, "running", "0");
    const std::string r = host_.start(t.name, deck, {});
    double s = 0.0;
    std::string state;
    bool late = false;
    while ((state = host_.state(r, s)) == "running") {
        late = s > LONGEST_RUN;
        if (t.stop || end_ || late) host_.stop(r);
        phase(t, "running", std::to_string(int(s)));
        wait(100);
    }
    const std::string output = host_.output(r);
    JsonWriter w;
    w.begin_object().key("type").value("run").key("run").value(r).key("name").value(t.name).key("title").value(t.title)
        .key("example").value(t.example).key("state").value(state).key("seconds").value(s, 4).key("values")
        .begin_array();
    std::vector<DeckValue> shown = t.values;
    shown.insert(shown.end(), t.taken.begin(), t.taken.end());
    for (const DeckValue& v : shown) {
        const auto labels = t.labels.find(v.name);
        if (!v.plain || (v.kind == DeckValue::NONE && labels == t.labels.end() && v.name[0] != '@')) continue;
        w.begin_object().key("name").value(v.name).key("value").value(utf8(v.value)).key("unit").value(utf8(v.unit))
            .key("kind").value(kind_name(v.kind)).key("reason").value(utf8(v.reason)).key("label").begin_object();
        if (labels == t.labels.end()) w.key("en").value(utf8(v.label));
        else for (const auto& kv : labels->second) w.key(kv.first.empty() ? "en" : kv.first).value(kv.second);
        w.end_object().end_object();
    }
    w.end_array().end_object();
    event(t, w.text());
    if (t.stop || end_) return "The user has stopped the run.";
    if (state != "done")
        return (late ? "The run was ended because it took longer than " + std::to_string(int(LONGEST_RUN / 60.0)) +
                           " minutes.\n" : std::string("The run ended with an error.\n")) +
               output.substr(output.size() > 2500 ? output.size() - 2500 : 0);
    if (t.run.empty() && !t.title.empty()) {
        // the title of the first run tells more than the first words of the request
        std::lock_guard<std::mutex> lock(mutex_);
        t.heading = t.title;
    }
    t.run = r;
    phase(t, "looking");
    const std::string results = results_overview(folders_.runs + "/" + r, OVERVIEW), warnings = warnings_of(output);
    t.results += warnings + results;
    char seconds[40];
    std::snprintf(seconds, sizeof seconds, "%.1f", s);
    const auto has = [&](const char* text) { return t.text.find(text) != std::string::npos; };
    const bool bare = (has("{STATIC}") || has("{TIME}")) && !has("@SENSOR_NAME") && !has("@INCLUDE") &&
                      !has("@SHAFT_DEFINITION");
    return std::string(FINISHED) + " (" + seconds + " s).\n" + (warnings.empty() ? "" : warnings) +
           RESULTS + results +
           (bare ? "The deck has no sensors; forces, reactions, angles and speeds are in the results only with "
                   "@SENSOR_DEFINITION.\n" : "") + ANSWER_NOW;
}

}  // namespace ui
}  // namespace rd
