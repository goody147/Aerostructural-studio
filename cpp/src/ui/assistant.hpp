/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * assistant.hpp - requests in words: a language model on this computer writes the deck that a user describes, runs it
 * and explains the results.
 *
 * The model is a file of the package folder (llm/model/<name>.gguf), and the program llama-server of llama.cpp beside
 * it (llm/bin) computes its answers. This program starts it when the first request is written, asks it over the address
 * 127.0.0.1 and ends it with itself, or after some time without a request. Nothing is taken from or sent to a network.
 * Without these files the page has no field for requests, and everything else works as before.
 *
 * The model gets the instructions assets/assistant.md and the tools assets/assistant_tools.json: it reads the manual
 * and the examples, writes and changes the deck, runs it, and reads the result files. The numbers come from the runs of
 * the program. A deck that the model writes marks every value of its parameters as given by the user, as assumed, or
 * as a setting of the analysis; a value that is marked as given must stand in the messages of the user.
 *
 * A conversation is kept in the folder of the requests as <date>_<time>.json, so that it can be read and continued
 * later.
 */
#pragma once

#include <atomic>
#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "deck/info.hpp"
#include "ui/folders.hpp"
#include "ui/json.hpp"
#include "ui/language_model.hpp"
#include "ui/reading.hpp"

namespace rd {
namespace ui {

class Assistant {
public:
    // what the program does for the model
    struct Host {
        typedef std::function<bool()> GoOn;  // asked several times in a second; false ends the work
        // reads a deck and builds its model: true and the summary, or false and the message of the error
        std::function<bool(const std::string& name, const std::string& text, const GoOn& go_on, std::string& output)>
            check;
        // starts a run and returns its name
        std::function<std::string(const std::string& name, const std::string& text,
                                  const std::map<std::string, std::string>& params)> start;
        std::function<std::string(const std::string& run, double& seconds)> state;  // running, done, stopped or failed
        std::function<std::string(const std::string& run)> output;                  // of the program
        std::function<void(const std::string& run)> stop;
    };
    Assistant(const Folders& folders, const Host& host);
    ~Assistant();
    bool installed() const { return server_.installed(); }
    std::string model_json();                       // state of the model, for the page
    void load();                                    // starts the model, so that it is ready for the first request
    // message of the user {id, text, deck}: starts the work and returns the number of the conversation. Without id a
    // new conversation begins, about the deck {name, text} if there is one
    std::string say(const Json& q);
    std::string talk_json(const std::string& id,
                          size_t from);             // state of a conversation and its events from a number on
    std::string list_json();                        // the conversations, the latest first
    void stop(const std::string& id);
    void stop_all();                                // the work, because no page is open any more
    bool working() const { return working_; }
    void rest();                                    // ends the program of the model after some time without a request

private:
    struct Call {
        std::string id, name, arguments;
    };
    struct Message {
        std::string role, content, reasoning;
        std::string call;         // role tool: the call that this is the result of
        std::vector<Call> calls;  // role assistant
    };
    struct Reply {
        Message message;
        std::string finish, error;
    };
    // marks and reasons that were given with a value and do not stand in the text of a deck
    typedef std::map<std::string, std::pair<DeckValue::Kind, std::string>> Marks;
    struct Deck {  // that another one has replaced
        std::string title, text, example, original;  // as in Talk
        Marks marks;
    };
    struct Talk {
        std::string id, heading, state = "done", phase, detail, partial;
        std::string words, last_words;     // all messages of the user, and the last one
        std::vector<Message> messages;     // for the model
        std::vector<std::string> events;   // for the page, JSON
        std::string name, title, text;     // present deck
        std::string example;               // that it is a copy of
        std::string original;              // text of that example, with the files that it includes
        std::map<std::string, std::string> base;  // values of that example
        Marks marks;
        std::map<std::string, Deck> earlier;  // the decks before the present one, by their names
        std::vector<DeckValue> values;     // of the last run, with their marks
        std::vector<DeckValue> taken;      // data in its blocks that come from an example that the model has read
        std::map<std::string, deck::Texts> labels;  // of the input fields of that example
        std::string run;                   // the last one
        std::string results;               // what the model has read of the results, with the warnings
        std::string warnings;              // of the check of a deck, that the model has got
        std::string left_out;              // numbers of the user that are not in the deck, that the model has got
        int remarks = 0;                   // on the language of the texts of its decks
        bool units_told = false;           // that the units of some marks are not known
        int tokens = 0;                    // size of the conversation
        // tokens read and written for all answers, and the times
        int prompt_tokens = 0, output_tokens = 0;
        double prompt_seconds = 0.0, output_seconds = 0.0;
        std::chrono::steady_clock::time_point start;
        double seconds = 0.0;              // of the last piece of work
        std::atomic<bool> stop{false};
    };
    typedef std::shared_ptr<Talk> TalkPtr;
    // waits until the model is loaded and has read its instructions; other_way: of ModelServer::start
    bool prepare(const std::function<bool()>& go_on, bool other_way = false);
    std::string body(const std::vector<Message>& messages, int tokens) const;
    void work(TalkPtr t);
    Reply ask(Talk& t);
    bool server_ended();
    std::string decide(const Talk& t, bool ran) const;
    std::string tool(Talk& t, const Call& c);
    std::string wrong_arguments(const std::string& name, const Json& q) const;  // "" if they are those of the tool
    Places places_read(const Talk& t) const;  // of the examples that the model has read, and of its instructions
    std::string expanded(const std::string& deck) const;  // with the files that it includes, if they can be read
    std::string use_deck(Talk& t, const std::string& call, bool run);
    std::string run(Talk& t, const std::string& deck);
    std::string example_path(const std::string& name) const;
    void replace_deck(Talk& t, const std::string& name) const;  // another deck, of this name, becomes the present one
    const Deck* earlier_deck(const Talk& t, const std::string& name) const;  // nullptr: none, or it is an example
    std::map<std::string, std::string> parameters_of(const std::string& text) const;  // also of included files
    void shorten(Talk& t);
    void event(Talk& t, const std::string& json);
    void step(Talk& t, const std::string& name, const std::string& text, bool good);  // event of a tool
    void phase(Talk& t, const std::string& name, const std::string& detail = "");
    void finish(Talk& t, const std::string& state);
    void store(const Talk& t, const std::string& state) const;
    TalkPtr stored(const std::string& id) const;
    TalkPtr find(const std::string& id);

    const Folders folders_;
    const std::string requests_;  // folder of the conversations
    const Host host_;
    ModelServer server_;
    std::unique_ptr<Manual> manual_;
    std::string instructions_, tools_;
    Json tool_list_;              // the same tools as a value
    mutable std::mutex mutex_;    // of the conversations
    std::mutex preparing_;
    std::map<std::string, TalkPtr> talks_;
    std::map<std::string, std::pair<std::string, std::string>> headings_;  // of stored conversations, with their state
    std::thread worker_, loader_;
    std::atomic<bool> working_{false}, loading_{false}, end_{false}, ready_{false};
    std::chrono::steady_clock::time_point last_use_;
};

}  // namespace ui
}  // namespace rd
