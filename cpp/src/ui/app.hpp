/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * app.hpp - page of the program (rotordyn --gui): the examples and the decks of the user, their input fields, a picture
 * of the model, the runs and their results. The page is shown by a browser window; the program answers its requests on
 * the address 127.0.0.1 of this computer, starts one rotordyn process for each run and ends when the page is closed.
 *
 * Every run has a folder <runs>/<deck>_<date>_<time> with a copy of the deck, the results and the report.
 *
 * Requests of the page (JSON), below a path that begins with a random key:
 *   GET  api/list                      examples, decks, runs and conversations
 *   GET  api/deck?id=                  text and card of a deck (examples/<name>.rdk, decks/<name>.rdk, runs/<run>)
 *   POST api/check {name,text,params}  reads the deck and returns the report of the model, or the message of the error
 *   POST api/save  {name,text,replace} writes a deck of the user
 *   POST api/run   {name,text,params}  starts a run
 *   GET  api/status?run=               state of a run, time and the end of its output
 *   POST api/stop  {run}               ends a run
 *   GET  api/report?run=               data of the report
 *   POST api/open  {run}               opens the folder of a run, or that of the decks
 *   POST api/settings {name: value}    stores a choice of the user, such as the language
 *   GET  api/alive                     stays open while the page is open
 *   GET  api/model                     state of the language model; POST loads it
 *   POST api/talk  {id,text,deck}      message of the user to the language model (ui/assistant.hpp)
 *   GET  api/talk?id=&after=           state of the conversation and its events from this number on
 *   POST api/talk/stop {id}            ends the work on a request
 *   GET  runs/<run>/<file>             result file
 */
#pragma once

#include <chrono>
#include <map>
#include <memory>
#include <mutex>
#include <string>

#include "ui/assistant.hpp"
#include "ui/child.hpp"
#include "ui/folders.hpp"
#include "ui/http.hpp"
#include "ui/json.hpp"

namespace rd {
namespace ui {

class App {
public:
    App(const Folders& folders, const std::string& program);
    Response handle(const Request& q);  // q.path without the key of the page
    bool busy();                        // a run is active, or the language model works on a request
    void stop_requests() { assistant_.stop_all(); }  // no page is open that shows their answers
    void rest() { assistant_.rest(); }  // called several times in a second

private:
    struct Run {
        Child child;
        std::chrono::steady_clock::time_point start;
        double seconds = -1.0;  // of the finished run
    };
    std::string deck_path(const std::string& id) const;  // throws for an unknown deck
    std::string run_folder(const std::string& run) const;
    std::string state(const std::string& run, double& seconds);
    std::string output(const std::string& folder, size_t bytes) const;  // end of the output of a run
    std::string prepare(const std::string& folder, const Json& q, std::vector<std::string>& arguments) const;
    std::string list();
    std::string settings(const Json* change = nullptr) const;
    std::string deck(const std::string& id) const;
    std::string check(const Json& q);
    // reads a deck in a process of its own: the data of its report, or the message of the error
    struct Checked {
        std::string data, error;
    };
    Checked read_model(const Json& q, const std::shared_ptr<Child>& child, const std::function<bool()>& go_on);
    Assistant::Host host();
    std::string save(const Json& q) const;
    std::string start(const Json& q);
    std::string status(const std::string& run);

    const Folders folders_;
    const std::string program_;
    std::mutex mutex_;  // of the runs and of the check
    std::map<std::string, std::unique_ptr<Run>> runs_;
    std::shared_ptr<Child> check_;
    int checks_ = 0;
    Assistant assistant_;  // the last member: its work ends before the others do
};

// data of a report file; "" if the file holds none
std::string report_data(const std::string& page);

// shows the page and answers it until it is closed; returns the exit code of the program. window: open a browser window
int run_app(const std::string& program, bool window);

}  // namespace ui
}  // namespace rd
