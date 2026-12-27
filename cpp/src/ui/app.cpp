/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * app.cpp - page of the program (app.hpp).
 */
#include "ui/app.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <random>
#include <stdexcept>
#include <thread>

#include "core/process.hpp"
#include "core/version.hpp"
#include "ui/assets.hpp"
#include "ui/catalog.hpp"

namespace fs = std::filesystem;

namespace rd {
namespace ui {

namespace {

typedef std::chrono::steady_clock Clock;

double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

void write_file(const std::string& path, const std::string& text) {
    FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write '" + path + "'");
    const bool ok = std::fwrite(text.data(), 1, text.size(), f) == text.size();
    if (std::fclose(f) != 0 || !ok) throw std::runtime_error("cannot write '" + path + "'");
}

void make_folder(const std::string& path) {
    std::error_code ec;
    fs::create_directories(path, ec);
    if (ec) throw std::runtime_error("cannot create the folder '" + path + "': " + ec.message());
}

// a file name without a folder that every system accepts
bool plain_name(const std::string& s) {
    if (s.empty() || s.size() > 200 || s[0] == '.' || s.back() == ' ' || s.back() == '.') return false;
    for (char c : s)
        if (static_cast<unsigned char>(c) < 32 || std::string("<>:\"/\\|?*").find(c) != std::string::npos) return false;
    return true;
}

// name of a deck without its extension
std::string deck_name(const std::string& given) {
    std::string s = given;
    if (s.size() > 4 && s.compare(s.size() - 4, 4, ".rdk") == 0) s.resize(s.size() - 4);
    if (!plain_name(s)) throw std::runtime_error("'" + given + "' cannot be the name of a file");
    return s;
}

std::string tail(const std::string& path, size_t bytes) {  // last lines of a text file
    if (!exists(path)) return "";
    std::string s = file_text(path);
    if (s.size() <= bytes) return s;
    s = s.substr(s.size() - bytes);
    const size_t k = s.find('\n');
    return k == std::string::npos ? s : s.substr(k + 1);
}

void texts(JsonWriter& w, const deck::Texts& t) {
    w.begin_object();
    for (const auto& kv : t) w.key(kv.first.empty() ? "en" : kv.first).value(kv.second);
    w.end_object();
}

void card(JsonWriter& w, const DeckCard& c, bool inputs) {
    w.key("title");
    texts(w, c.title);
    w.key("run_time").value(c.run_time).key("threads").value(c.threads).key("error").value(c.error);
    if (!inputs) return;
    w.key("description");
    texts(w, c.description);
    w.key("inputs").begin_array();
    for (const DeckCard::Input& x : c.inputs) {
        w.begin_object().key("name").value(x.info.name).key("unit").value(x.info.unit).key("value").value(x.value);
        w.key("label");
        texts(w, x.info.label);
        w.end_object();
    }
    w.end_array().key("parameters").begin_array();
    for (const auto& p : c.parameters) w.begin_array().value(p.first).value(p.second).end_array();
    w.end_array();
}

std::string error_json(const std::string& message) { return "{\"error\":" + json_string(message) + "}"; }

std::string content_type(const std::string& name) {
    const std::string e = fs::path(name).extension().string();
    return e == ".html" ? "text/html; charset=utf-8" : "text/plain; charset=utf-8";
}

}  // namespace

std::string report_data(const std::string& page) {
    const std::string begin = "showReport(document.getElementById(\"report\"), ", end = ");</script>";
    const size_t a = page.rfind(begin), b = a == std::string::npos ? a : page.find(end, a);
    return b == std::string::npos ? "" : page.substr(a + begin.size(), b - a - begin.size());
}

App::App(const Folders& folders, const std::string& program)
    : folders_(folders), program_(program), assistant_(folders, host()) {
    deck::set_library(folders.library);
}

std::string App::output(const std::string& folder, size_t bytes) const {
    std::vector<std::string> f = folders_.library;
    f.insert(f.begin(), folder);
    return without_folders(tail(folder + "/output.txt", bytes), f);
}

std::string App::run_folder(const std::string& run) const {
    if (!plain_name(run) || !is_folder(folders_.runs + "/" + run)) throw std::runtime_error("no run '" + run + "'");
    return folders_.runs + "/" + run;
}

std::string App::deck_path(const std::string& id) const {
    const size_t k = id.find('/');
    const std::string kind = id.substr(0, k), name = k == std::string::npos ? "" : id.substr(k + 1);
    std::string path;
    if (kind == "runs") {
        const std::vector<std::string> f = files_of(run_folder(name), ".rdk");
        if (!f.empty()) path = f[0];
    } else if (plain_name(name) && (kind == "examples" || kind == "decks")) {
        path = (kind == "examples" ? folders_.examples : folders_.decks) + "/" + name;
    }
    if (path.empty() || !exists(path)) throw std::runtime_error("no deck '" + id + "'");
    return path;
}

bool App::busy() {
    if (assistant_.working()) return true;
    std::lock_guard<std::mutex> lock(mutex_);
    if (check_ && check_->running()) return true;
    for (auto& kv : runs_)
        if (kv.second->child.running()) return true;
    return false;
}

// running, done, stopped or failed
std::string App::state(const std::string& run, double& seconds) {
    std::lock_guard<std::mutex> lock(mutex_);
    const auto it = runs_.find(run);
    seconds = 0.0;
    if (it != runs_.end()) {
        Run& r = *it->second;
        const bool active = r.child.running();
        if (!active && r.seconds < 0.0) r.seconds = since(r.start);
        seconds = active ? since(r.start) : r.seconds;
        if (active) return "running";
        if (r.child.stopped()) return "stopped";
        return r.child.exit_code() == 0 ? "done" : "failed";
    }
    // a run of an earlier program: without a report and without an error it was stopped
    const std::string folder = folders_.runs + "/" + run;
    if (exists(folder + "/report.html")) return "done";
    return tail(folder + "/output.txt", 4000).find("error:") == std::string::npos ? "stopped" : "failed";
}

std::string App::list() {
    JsonWriter w;
    w.begin_object().key("version").value(RD_VERSION);
    for (const char* kind : {"examples", "decks"}) {
        const bool own = kind[0] == 'd';
        w.key(kind).begin_array();
        for (const std::string& f : files_of(own ? folders_.decks : folders_.examples, ".rdk")) {
            const DeckCard c = read_card(file_text(f), base_name(f), deck::dir_of(f));
            w.begin_object().key("id").value(std::string(kind) + "/" + base_name(f)).key("name").value(stem(f));
            card(w, c, false);
            w.end_object();
        }
        w.end_array();
    }
    w.key("runs").begin_array();
    std::vector<std::pair<std::string, std::string>> found;  // time and name of each run
    std::error_code ec;
    for (fs::directory_iterator it(fs::path(folders_.runs), ec), end; !ec && it != end; it.increment(ec)) {
        const std::string name = it->path().filename().string();
        if (exists(folders_.runs + "/" + name + "/run.json") && name.size() > 18)
            found.emplace_back(name.substr(name.size() - 17), name);
    }
    std::sort(found.rbegin(), found.rend());
    if (found.size() > 60) found.resize(60);
    for (const auto& r : found) {
        double seconds = 0.0;
        const std::string s = state(r.second, seconds);
        std::string data = file_text(folders_.runs + "/" + r.second + "/run.json");
        try {
            Json::parse(data);
        } catch (const std::exception&) {
            data = "{}";
        }
        w.begin_object().key("run").value(r.second).key("state").value(s).key("info").raw(data).end_object();
    }
    w.end_array();
    w.key("assistant").value(assistant_.installed()).key("talks").raw(assistant_.list_json());
    w.key("folder").value(folders_.decks).key("settings").raw(settings()).end_object();
    return w.text();
}

// choices of the user on the page, beside the folder of the decks
std::string App::settings(const Json* change) const {
    const std::string path = deck::dir_of(folders_.decks) + "/studio_settings.json";
    std::map<std::string, std::string> s;
    try {
        for (const auto& kv : Json::parse(file_text(path)).object) s[kv.first] = kv.second.text();
    } catch (const std::exception&) {  // none yet
    }
    if (change)
        for (const auto& kv : change->object) s[kv.first] = kv.second.text();
    JsonWriter w;
    w.begin_object();
    for (const auto& kv : s) w.key(kv.first).value(kv.second);
    w.end_object();
    if (change) write_file(path, w.text());
    return w.text();
}

std::string App::deck(const std::string& id) const {
    const std::string path = deck_path(id), text = file_text(path);
    JsonWriter w;
    w.begin_object().key("id").value(id).key("name").value(stem(path)).key("text").value(text);
    card(w, read_card(text, base_name(path), deck::dir_of(path)), true);
    w.end_object();
    return w.text();
}

// writes the deck of a request to a folder and adds its parameters to the arguments of the program
std::string App::prepare(const std::string& folder, const Json& q, std::vector<std::string>& arguments) const {
    const std::string path = folder + "/" + deck_name(q["name"].text("deck")) + ".rdk";
    std::string text = q["text"].text();
    if (text.empty()) throw std::runtime_error("the deck is empty");
    arguments = {path, "-o", folder};
    for (const auto& kv : q["params"].object) {
        for (char c : kv.first)
            if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_')
                throw std::runtime_error("'" + kv.first + "' is no name of a parameter");
        arguments.push_back("-p");
        arguments.push_back(kv.first + "=" + kv.second.text());
    }
    make_folder(folder);  // after the checks, so that a wrong request leaves no folder
    write_file(path, text);
    return path;
}

App::Checked App::read_model(const Json& q, const std::shared_ptr<Child>& child, const std::function<bool()>& go_on) {
    Checked c;
    std::string folder;
    {
        std::lock_guard<std::mutex> lock(mutex_);
#ifdef _WIN32
        const char* temp = std::getenv("TEMP");
#else
        const char* temp = "/tmp";
#endif
        folder = std::string(temp ? temp : folders_.runs.c_str()) + "/rotordyn_check_" +
                 std::to_string(Clock::now().time_since_epoch().count()) + "_" + std::to_string(++checks_);
        std::replace(folder.begin(), folder.end(), '\\', '/');
        std::vector<std::string> arguments;
        prepare(folder, q, arguments);
        arguments.push_back("--check");
        child->start(program_, arguments, folder + "/output.txt");
    }
    const Clock::time_point t0 = Clock::now();
    for (bool active = true; active;) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
        const bool end = since(t0) > 120.0 || !go_on();
        std::lock_guard<std::mutex> lock(mutex_);
        active = child->running();
        if (active && end) child->stop();
    }
    if (child->stopped()) {
        c.error = since(t0) > 120.0 ? "the model was not finished within 2 minutes" : "stopped";
    } else if (child->exit_code() == 0) {
        c.data = report_data(file_text(folder + "/report.html"));
        if (c.data.empty()) c.error = "the program wrote no report";
    } else {
        c.error = output(folder, 4000);
        if (c.error.empty()) c.error = "the program ended without a message";
    }
    std::error_code ec;  // the files of this check alone
    for (const char* f : {"output.txt", "report.html"}) fs::remove(folder + "/" + f, ec);
    for (const std::string& f : files_of(folder, ".rdk")) fs::remove(f, ec);
    fs::remove(folder, ec);
    return c;
}

std::string App::check(const Json& q) {
    auto child = std::make_shared<Child>();
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (check_) check_->stop();  // the page has changed the deck in the meantime
        check_ = child;
    }
    const Checked c = read_model(q, child, [&] {
        std::lock_guard<std::mutex> lock(mutex_);
        return check_ == child;
    });
    if (c.error == "stopped") return "{\"replaced\":true}";
    return c.error.empty() ? "{\"report\":" + c.data + "}" : error_json(c.error);
}

// what the language model asks of the program
Assistant::Host App::host() {
    const auto text = [](const std::string& s) {
        Json j;
        j.type = Json::STRING;
        j.string = s;
        return j;
    };
    const auto request = [text](const std::string& name, const std::string& deck) {
        Json q;
        q.type = q.object["params"].type = Json::OBJECT;
        q.object["name"] = text(name);
        q.object["text"] = text(deck);
        return q;
    };
    Assistant::Host h;
    h.check = [this, request](const std::string& name, const std::string& deck, const std::function<bool()>& go_on,
                              std::string& out) {
        const Checked c = read_model(request(name, deck), std::make_shared<Child>(), go_on);
        if (!c.error.empty()) {
            out = c.error;
            return false;
        }
        const Json r = Json::parse(c.data);
        out = r["summary"].text();
        for (const Json& n : r["notes"].array) out += "\n" + n.text();
        return true;
    };
    h.start = [this, request, text](const std::string& name, const std::string& deck,
                                    const std::map<std::string, std::string>& params) {
        Json q = request(name, deck);
        for (const auto& kv : params) q.object["params"].object[kv.first] = text(kv.second);
        return Json::parse(start(q))["run"].text();
    };
    h.state = [this](const std::string& run, double& seconds) { return state(run, seconds); };
    h.output = [this](const std::string& run) { return output(run_folder(run), 6000); };
    h.stop = [this](const std::string& run) {
        std::lock_guard<std::mutex> lock(mutex_);
        const auto it = runs_.find(run);
        if (it != runs_.end()) it->second->child.stop();
    };
    return h;
}

std::string App::save(const Json& q) const {
    const std::string name = deck_name(q["name"].text()), path = folders_.decks + "/" + name + ".rdk";
    if (exists(path) && !q["replace"].b) return "{\"exists\":true}";
    std::map<std::string, std::string> values;
    for (const auto& kv : q["params"].object) values[kv.first] = kv.second.text();
    make_folder(folders_.decks);
    write_file(path, with_values(q["text"].text(), values));
    return "{\"id\":" + json_string("decks/" + name + ".rdk") + "}";
}

std::string App::start(const Json& q) {
    const std::string name = deck_name(q["name"].text("deck"));
    std::lock_guard<std::mutex> lock(mutex_);
    char stamp[40];
    const std::time_t now = std::time(nullptr);
    std::string run;
    for (std::time_t t = now; run.empty() || exists(folders_.runs + "/" + run); ++t) {
        std::strftime(stamp, sizeof stamp, "%Y-%m-%d_%H%M%S", std::localtime(&t));
        run = name + "_" + stamp;
    }
    const std::string folder = folders_.runs + "/" + run;
    std::vector<std::string> arguments;
    const std::string path = prepare(folder, q, arguments);
    const DeckCard c = read_card(q["text"].text(), base_name(path), folder);
    JsonWriter w;
    w.begin_object().key("deck").value(name).key("title");
    texts(w, c.title);
    std::strftime(stamp, sizeof stamp, "%Y-%m-%d %H:%M", std::localtime(&now));
    w.key("time").value(stamp).key("run_time").value(c.run_time).key("params").begin_object();
    for (const auto& kv : q["params"].object) w.key(kv.first).value(kv.second.text());
    w.end_object().end_object();
    write_file(folder + "/run.json", w.text());
    const int cores = int(std::thread::hardware_concurrency());
    arguments.push_back("-j");
    arguments.push_back(std::to_string(std::max(1, std::min(c.threads, cores > 2 ? cores - 1 : 1))));
    auto r = std::make_unique<Run>();
    r->start = Clock::now();
    r->child.start(program_, arguments, folder + "/output.txt");
    runs_[run] = std::move(r);
    return "{\"run\":" + json_string(run) + "}";
}

std::string App::status(const std::string& run) {
    const std::string folder = run_folder(run);
    double seconds = 0.0;
    const std::string s = state(run, seconds);
    JsonWriter w;
    w.begin_object().key("run").value(run).key("state").value(s).key("seconds").value(seconds, 5).key("output").value(
        output(folder, 6000));
    if (exists(folder + "/run.json")) w.key("info").raw(file_text(folder + "/run.json"));
    w.end_object();
    return w.text();
}

Response App::handle(const Request& q) {
    Response r;
    const bool post = q.method == "POST";
    auto query = [&](const char* k) {
        const auto it = q.query.find(k);
        return it == q.query.end() ? std::string() : it->second;
    };
    try {
        const std::string& p = q.path;
        if (p.empty() || p == "/") {
            r.type = "text/html; charset=utf-8";
            r.body = asset("app.html");
            for (const char* a : {"style.css", "app.css", "viewer.js", "app.js"}) {
                const std::string mark = std::string("/*") + a + "*/";
                const size_t k = r.body.find(mark);
                if (k != std::string::npos) r.body.replace(k, mark.size(), asset(a));
            }
        } else if (p.compare(0, 6, "/runs/") == 0) {
            const size_t k = p.find('/', 6);
            const std::string file = k == std::string::npos ? "" : p.substr(k + 1);
            if (!plain_name(file)) throw std::runtime_error("no such file");
            r.file = run_folder(p.substr(6, k - 6)) + "/" + file;
            r.type = content_type(file);
        } else if (p == "/api/alive") {
            r.type = "text/event-stream";
            r.hold = true;
        } else if (p == "/api/list") {
            r.body = list();
        } else if (p == "/api/deck") {
            r.body = deck(query("id"));
        } else if (p == "/api/model") {
            if (post) assistant_.load();
            r.body = assistant_.model_json();
        } else if (p == "/api/talk" && !post) {
            r.body = assistant_.talk_json(query("id"), size_t(std::strtoul(query("after").c_str(), nullptr, 10)));
        } else if (p == "/api/status") {
            r.body = status(query("run"));
        } else if (p == "/api/report") {
            const std::string page = run_folder(query("run")) + "/report.html";
            r.body = exists(page) ? report_data(file_text(page)) : "";
            if (r.body.empty()) throw std::runtime_error("the run has no report");
        } else if (p.compare(0, 5, "/api/") == 0 && post) {
            const Json in = Json::parse(q.body);
            if (p == "/api/check") {
                r.body = check(in);
            } else if (p == "/api/save") {
                r.body = save(in);
            } else if (p == "/api/run") {
                r.body = start(in);
            } else if (p == "/api/stop") {
                std::lock_guard<std::mutex> lock(mutex_);
                const auto it = runs_.find(in["run"].text());
                if (it != runs_.end()) it->second->child.stop();
                r.body = "{}";
            } else if (p == "/api/talk") {
                r.body = assistant_.say(in);
            } else if (p == "/api/talk/stop") {
                assistant_.stop(in["id"].text());
                r.body = "{}";
            } else if (p == "/api/settings") {
                r.body = settings(&in);
            } else if (p == "/api/open") {
                const std::string f = in["run"].text().empty() ? folders_.decks : run_folder(in["run"].text());
                make_folder(f);
                r.body = open_folder(f) ? "{}" : error_json("cannot open the folder '" + f + "'");
            } else {
                r.status = 404;
            }
        } else {
            r.status = 404;
        }
    } catch (const std::exception& e) {
        r = Response();
        r.status = 400;
        r.body = error_json(e.what());
    }
    return r;
}

int run_app(const std::string& program, bool window) {
    App app(program_folders(), program);
    std::random_device random;  // key of the page: other programs and pages of the browser cannot guess the address
    char key[36];
    std::snprintf(key, sizeof key, "%08x%08x%08x%08x", unsigned(random()), unsigned(random()), unsigned(random()),
                  unsigned(random()));
    const std::string root = std::string("/") + key;
    int port = 0;
    HttpServer server([&](const Request& q) {
        Response r;
        const auto host = q.headers.find("host"), origin = q.headers.find("origin");
        const std::string here = "127.0.0.1:" + std::to_string(port);
        if (host == q.headers.end() || host->second != here || q.path.compare(0, root.size(), root) != 0 ||
            (origin != q.headers.end() && origin->second != "http://" + here)) {
            r.status = 403;
            r.type = "text/plain; charset=utf-8";
            return r;
        }
        Request inner = q;
        inner.path = q.path.substr(root.size());
        return app.handle(inner);
    });
    port = server.port();
    const std::string address = "http://127.0.0.1:" + std::to_string(port) + root + "/";
    std::printf("RotorDyn Studio %s\npage: %s\n", RD_VERSION, address.c_str());
    if (window && !open_window(address)) std::printf("Open this address in a browser.\n");
    std::printf("The program ends when the page is closed.\n");
    std::fflush(stdout);
    bool seen = false;
    Clock::time_point last = Clock::now(), open = last;  // open: when a page was last open
    server.serve([&] {
        app.rest();
        if (server.held() > 0) {
            if (!seen) leave_console();
            seen = true;
            last = open = Clock::now();
        } else if (app.busy()) {  // a run of the user goes on to its end; a conversation can be continued later
            if (seen && since(open) > 30.0) app.stop_requests();
            last = Clock::now();
        }
        return since(last) < (seen ? 6.0 : 600.0);  // a page that is loaded again comes back within a second
    });
    return 0;
}

}  // namespace ui
}  // namespace rd
