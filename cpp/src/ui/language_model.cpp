/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * language_model.cpp - the language model of the package folder (language_model.hpp).
 */
#include "ui/language_model.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <unistd.h>
#endif

#include "ui/folders.hpp"
#include "ui/table.hpp"

namespace rd {
namespace ui {

namespace {

const int CONTEXT = 65536;  // tokens of one conversation
// MiB of the graphics memory that the model leaves free. Windows moves the part of a model that is above its limit into
// the main memory, and the model becomes several times slower
const char* const MARGIN = "2048";
const char* const STORED = "2048";  // MiB of the main memory for the state of earlier conversations
// tokens of the reasoning in one reply, and the words that end it. A model that has to put a deck together from the
// manual alone can reason until its reply is cut; with a deck, even a wrong one, it gets the message of the program
const char* const THOUGHT = "6000";
const char* const THOUGHT_END =
    " I have thought long enough. If the results are there, I answer now, or I run the next value now with run_deck. "
    "If there is no deck yet, I write it now with write_deck, as well as I can, and read no more before it: the "
    "program checks the deck and reports its errors.";
const char* const PORT_TAKEN = "couldn't bind";  // in the message of llama-server if its port is in use

std::string random_key() {
    std::random_device random;
    char key[36];
    std::snprintf(key, sizeof key, "%08x%08x%08x%08x", unsigned(random()), unsigned(random()), unsigned(random()),
                  unsigned(random()));
    return key;
}

// name of a model without the number of its part: x-00001-of-00002 -> x
std::string without_part(const std::string& name) {
    const size_t k = name.find("-of-");
    return k != std::string::npos && k >= 6 ? name.substr(0, k - 6) : name;
}

}  // namespace

double memory_gigabytes(bool free) {
#ifdef _WIN32
    MEMORYSTATUSEX m;
    m.dwLength = sizeof m;
    if (!GlobalMemoryStatusEx(&m)) return 0.0;
    return double(free ? m.ullAvailPhys : m.ullTotalPhys) / 1e9;
#elif defined(_SC_AVPHYS_PAGES)
    return double(sysconf(free ? _SC_AVPHYS_PAGES : _SC_PHYS_PAGES)) * double(sysconf(_SC_PAGESIZE)) / 1e9;
#else
    return double(sysconf(_SC_PHYS_PAGES)) * double(sysconf(_SC_PAGESIZE)) / 1e9;
#endif
}

ModelFiles find_model(const std::string& root) {
    ModelFiles f;
    if (root.empty()) return f;
#ifdef _WIN32
    const std::string server = root + "/llm/bin/llama-server.exe";
#else
    const std::string server = root + "/llm/bin/llama-server";
#endif
    if (!exists(server)) return f;
    const std::vector<std::string> files = files_of(root + "/llm/model", ".gguf");
    for (const std::string& m : files) {  // the first file of a model in parts
        const std::string name = stem(m);
        const size_t part = name.find("-of-");
        if (part != std::string::npos && part >= 5 && name.compare(part - 5, 5, "00001") != 0) continue;
        f.server = server;
        f.model = m;
        break;
    }
    for (const std::string& m : files) {
        std::error_code ec;
        if (without_part(stem(m)) == without_part(stem(f.model)))
            f.gigabytes += double(std::filesystem::file_size(std::filesystem::path(m), ec)) / 1e9;
    }
    if (exists(root + "/llm/options.txt")) {
        std::istringstream text(file_text(root + "/llm/options.txt"));
        for (std::string line, word; std::getline(text, line);) {
            std::istringstream words(line.substr(0, line.find('#')));  // the text after # is a comment
            while (words >> word) f.options.push_back(word);
        }
    }
    return f;
}

std::vector<ModelStart> model_starts(const std::string& list, double free_memory, const ModelFiles& files) {
    std::vector<ModelStart> out;
    std::string cuda, other;  // names such as CUDA0 and Vulkan0
    std::istringstream text(list);
    for (std::string line; std::getline(text, line);) {
        const size_t a = line.find_first_not_of(' '), b = line.find(": ");
        if (a == 0 || a == std::string::npos || b == std::string::npos || line.find("MiB") == std::string::npos)
            continue;
        const std::string name = line.substr(a, b - a);
        std::string& names = starts_with(name, "CUDA") ? cuda : other;
        if (&names == &other && !other.empty()) continue;  // one device: some computers list a card twice
        names += (names.empty() ? "" : ",") + name;
    }
    const auto add = [&](const std::string& device, std::vector<std::string> options) {
        options.insert(options.end(), files.options.begin(), files.options.end());
        out.push_back({device, options});
    };
    for (const std::string& o : files.options)
        if (o == "--device" || o == "-dev") {
            add("llm/options.txt", {});
            return out;
        }
    if (!cuda.empty()) {
        // the experts in use lie in the memory of the card
        add("CUDA", {"--device", cuda, "--fit-target", MARGIN, "--moe-cache-fit"});
        add("CUDA", {"--device", cuda, "--fit-target", MARGIN});
    }
    // a copy in the memory is faster than reading the file while the card waits; the part of the model in the memory of
    // the card and the table of the n-grams, which stays in the file, need no copy
    if (!other.empty())
        add(other.substr(0, other.find_last_not_of("0123456789") + 1),
            {"--device", other, "--fit-target", MARGIN, "--load-mode",
             free_memory > 0.65 * files.gigabytes ? "none" : "mmap"});
    add("", {"--device", "none"});
    return out;
}

ModelServer::ModelServer(const ModelFiles& files, const std::string& output) : files_(files), output_(output) {}

std::string ModelServer::name() const { return without_part(stem(files_.model)); }

void ModelServer::launch() {
    const ModelStart& s = starts_[next_++];
    port_ = free_port();
    key_ = random_key();
    std::vector<std::string> arguments = {
        "--model",     files_.model, "--host",  "127.0.0.1",  "--port", std::to_string(port_), "--api-key",
        key_,          "--offline",  "--no-ui", "--parallel", "1",      "--ctx-size",          std::to_string(CONTEXT),
        "--cache-ram", STORED, "--reasoning-budget", THOUGHT, "--reasoning-budget-message", THOUGHT_END};
    arguments.insert(arguments.end(), s.options.begin(), s.options.end());
    child_.start(files_.server, arguments, output_);
}

void ModelServer::start(const std::function<bool()>& go_on, bool other_way) {
    std::unique_lock<std::mutex> lock(mutex_);
    if (!installed() || listing_ || (started_ && child_.running())) return;
    if (other_way) first_ = next_;
    started_ = ready_ = false;
    message_.clear();
    start_ = std::chrono::steady_clock::now();
    listing_ = true;
    lock.unlock();  // the libraries of the devices have 0.8 GB, and a slow drive needs its time
    std::string list, error;
    try {
        const std::string file = output_ + ".devices";
        {
            Child c;
            c.start(files_.server, {"--list-devices"}, file);
            for (int k = 0; k < 3600 && c.running() && go_on(); ++k)
                std::this_thread::sleep_for(std::chrono::milliseconds(50));
        }
        list = file_text(file);
        std::remove(file.c_str());
    } catch (const std::exception& e) {
        error = e.what();
    }
    const bool end = !go_on();
    lock.lock();
    listing_ = false;
    if (end) return;
    try {
        if (!error.empty()) throw std::runtime_error(error);
        starts_ = model_starts(list, memory_gigabytes(true), files_);
        first_ = std::min(first_, starts_.size() - 1);
        next_ = first_;
        launch();
        started_ = true;
    } catch (const std::exception& e) {
        message_ = e.what();
    }
}

std::string ModelServer::end_of_output() const {  // the last lines that name an error
    std::string text, o;
    try {
        text = file_text(output_);
    } catch (const std::exception&) {
    }
    std::vector<std::string> lines;
    std::istringstream in(text);
    for (std::string line; std::getline(in, line);)
        if (line.find("rror") != std::string::npos || line.find("ailed") != std::string::npos ||
            line.find(PORT_TAKEN) != std::string::npos)
            lines.push_back(line);
    for (size_t k = lines.size() > 3 ? lines.size() - 3 : 0; k < lines.size(); ++k) o += "\n" + lines[k];
    return o;
}

std::string ModelServer::state() {
    std::unique_lock<std::mutex> lock(mutex_);
    if (!installed()) return "none";
    if (listing_) return "loading";
    if (!message_.empty()) return "failed";
    if (!started_) return "off";
    if (!child_.running()) {
        const std::string m = "the program of the language model ended (code " + std::to_string(child_.exit_code()) +
                              ")" + end_of_output();
        const bool taken = !ready_ && m.find(PORT_TAKEN) != std::string::npos && port_taken_ < 3;
        if (taken) {  // between its choice and the start another program has taken the port: the same device again
            --next_;
            ++port_taken_;
        }
        if (!ready_ && next_ < starts_.size()) {  // otherwise the next device
            try {
                launch();
                return "loading";
            } catch (const std::exception&) {
            }
        }
        message_ = m;
        return "failed";
    }
    if (ready_) return "ready";
    LocalRequest q;
    q.port = port_;
    q.path = "/health";
    q.timeout = 2.0;
    const std::string key = key_;
    lock.unlock();
    const bool ready = ask_local(q).status == 200;
    lock.lock();
    // the answer is that of an earlier start, or of another program that has taken the port
    if (!started_ || key != key_ || !child_.running()) return "loading";
    ready_ = ready;
    return ready ? "ready" : "loading";
}

std::string ModelServer::device() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return started_ && next_ > 0 ? starts_[next_ - 1].device : "";
}

double ModelServer::seconds() {
    std::lock_guard<std::mutex> lock(mutex_);
    return started_ ? std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count() : 0.0;
}

std::string ModelServer::message() {
    std::lock_guard<std::mutex> lock(mutex_);
    return message_;
}

LocalAnswer ModelServer::ask(const std::string& method, const std::string& path, const std::string& body,
                             const std::function<bool()>& go_on, const std::function<void(const std::string&)>& part) {
    LocalRequest q;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        q.port = port_;
        q.key = key_;
    }
    q.method = method;
    q.path = path;
    q.body = body;
    q.timeout = 900.0;  // a processor may read a long text for minutes
    q.go_on = go_on;
    q.part = part;
    return ask_local(q);
}

void ModelServer::stop() {
    std::lock_guard<std::mutex> lock(mutex_);
    child_.stop();
    started_ = ready_ = false;
    message_.clear();
}

}  // namespace ui
}  // namespace rd
