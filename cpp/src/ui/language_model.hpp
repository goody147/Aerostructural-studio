/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * language_model.hpp - the language model of the package folder: its file and the program that computes its answers.
 *
 * The program is llama-server of llama.cpp. It is started when it is needed, listens on the address 127.0.0.1 with a
 * random key, has its network functions switched off, and ends with this program.
 *
 * The graphics card computes the answers if the computer has a suitable one: with CUDA, or else with Vulkan. The
 * processor computes them if there is none, or if the start with the card fails. A file llm/options.txt can hold
 * further options of llama-server; one that names a device (--device) replaces the choice of this program.
 */
#pragma once

#include <chrono>
#include <functional>
#include <mutex>
#include <string>
#include <vector>

#include "ui/child.hpp"
#include "ui/http.hpp"

namespace rd {
namespace ui {

struct ModelFiles {
    std::string server, model;         // program and model file; empty if they are not in the package folder
    std::vector<std::string> options;  // of llm/options.txt
    double gigabytes = 0.0;            // size of the model
};
ModelFiles find_model(const std::string& root);

// options of llama-server for the devices of a computer, in the order in which they are tried. list: output of
// llama-server --list-devices; free_memory: of the computer [GB]
struct ModelStart {
    std::string device;  // "CUDA", "Vulkan", another name of a device, or "" for the processor
    std::vector<std::string> options;
};
std::vector<ModelStart> model_starts(const std::string& list, double free_memory, const ModelFiles& files);

double memory_gigabytes(bool free);  // of the computer, all of it or the part that is free; 0 if it is not known

class ModelServer {
public:
    ModelServer(const ModelFiles& files, const std::string& output);  // output: file for the messages of the program
    bool installed() const { return !files_.model.empty(); }
    std::string name() const;     // of the model
    double gigabytes() const { return files_.gigabytes; }
    // lists the devices and starts the program; no effect while it runs. Ends early if go_on returns false. With
    // other_way the last way of starting it is not used again, if there is one after it
    void start(const std::function<bool()>& go_on, bool other_way = false);
    std::string state();          // none (not installed), off, loading, ready or failed
    std::string device() const;   // on which the model runs, "" for the processor
    double seconds();             // since the start
    std::string message();        // of a failure
    // sends a request; part receives the events of a streamed answer
    LocalAnswer ask(const std::string& method, const std::string& path, const std::string& body,
                    const std::function<bool()>& go_on, const std::function<void(const std::string&)>& part);
    void stop();

private:
    void launch();                // starts the program with the next options
    std::string end_of_output() const;
    const ModelFiles files_;
    const std::string output_;
    mutable std::mutex mutex_;
    Child child_;
    std::vector<ModelStart> starts_;
    size_t first_ = 0;            // of the options that are used
    size_t next_ = 0;             // of the options that are not tried yet
    int port_taken_ = 0;          // number of starts at which another program had taken the port
    int port_ = 0;
    std::string key_, message_;
    bool listing_ = false, started_ = false, ready_ = false;
    std::chrono::steady_clock::time_point start_;
};

}  // namespace ui
}  // namespace rd
