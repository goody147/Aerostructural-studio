/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * http.hpp - small HTTP server for the page of the program, and requests to other programs of this computer. Both use
 * the address 127.0.0.1 alone, which other computers cannot reach.
 */
#pragma once

#include <atomic>
#include <cstdint>
#include <functional>
#include <map>
#include <string>

namespace rd {
namespace ui {

struct Request {
    std::string method, path;                     // path without its query, decoded
    std::map<std::string, std::string> query;     // decoded
    std::map<std::string, std::string> headers;   // names in lower case
    std::string body;
};

struct Response {
    int status = 200;
    std::string type = "application/json; charset=utf-8";
    std::string body;
    std::string file;   // if not empty: the content is that of this file
    bool hold = false;  // the connection stays open until the page is closed (event stream)
};

class HttpServer {
public:
    // port 0: one that is free; throws std::runtime_error
    explicit HttpServer(std::function<Response(const Request&)> handler, int port = 0);
    ~HttpServer();
    int port() const { return port_; }
    int held() const { return held_; }  // connections that a page holds open at present
    // answers requests, each in a thread of its own, until go_on, which is asked several times in a second, is false
    void serve(const std::function<bool()>& go_on);

private:
    void answer(std::uintptr_t connection);
    std::function<Response(const Request&)> handler_;
    std::uintptr_t listener_;
    int port_ = 0;
    std::atomic<int> held_{0}, active_{0};
    std::atomic<bool> end_{false};
};

std::string url_decoded(const std::string& s);

// request to a program that listens on this computer
struct LocalRequest {
    int port = 0;
    std::string method = "GET", path = "/", body;  // the body is a JSON text
    std::string key;                               // sent as "Authorization: Bearer <key>" if not empty
    double timeout = 30.0;                         // largest time without data [s]
    std::function<bool()> go_on;                   // asked several times in a second; false ends the request
    std::function<void(const std::string&)> part;  // receives the content of a successful answer as it arrives
};
struct LocalAnswer {
    int status = 0;        // 0: no answer
    std::string body;      // empty if the parts were given to LocalRequest::part
    bool ended = false;    // by go_on
    std::string message;   // why there is no complete answer
};
LocalAnswer ask_local(const LocalRequest& q);
int free_port();  // a port of 127.0.0.1 that no program uses at present; 0 if there is none

}  // namespace ui
}  // namespace rd
