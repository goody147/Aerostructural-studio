/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * http.cpp - small HTTP server and requests to programs of this computer (http.hpp).
 */
#include "ui/http.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <thread>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <winsock2.h>
#include <ws2tcpip.h>
typedef SOCKET Socket;
#else
#include <arpa/inet.h>
#include <csignal>
#include <netinet/in.h>
#include <sys/select.h>
#include <sys/socket.h>
#include <sys/time.h>
#include <unistd.h>
typedef int Socket;
static const Socket INVALID_SOCKET = -1;
static int closesocket(Socket s) { return close(s); }
#endif

namespace rd {
namespace ui {

namespace {

const size_t LARGEST_HEAD = 1 << 16, LARGEST_BODY = 1 << 24;

// waits up to ms milliseconds for data or for a new connection
bool readable(Socket s, int ms) {
    fd_set f;
    FD_ZERO(&f);
    FD_SET(s, &f);
    timeval t;
    t.tv_sec = ms / 1000;
    t.tv_usec = (ms % 1000) * 1000;
    return select(int(s) + 1, &f, nullptr, nullptr, &t) > 0;
}

bool send_all(Socket s, const char* p, size_t n) {
    while (n > 0) {
        const int k = send(s, p, int(std::min<size_t>(n, 1 << 20)), 0);
        if (k <= 0) return false;
        p += k;
        n -= size_t(k);
    }
    return true;
}

std::string lower(std::string s) {
    for (char& c : s) c = char(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string trimmed(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

const char* reason(int status) {
    switch (status) {
        case 200: return "OK";
        case 400: return "Bad Request";
        case 403: return "Forbidden";
        case 404: return "Not Found";
        case 405: return "Method Not Allowed";
        case 413: return "Content Too Large";
        default: return "Internal Server Error";
    }
}

// reads a request; false if the connection ends or the text is no request
bool read_request(Socket s, Request& r, int& status) {
    std::string in;
    char buffer[1 << 14];
    size_t head;
    while ((head = in.find("\r\n\r\n")) == std::string::npos) {
        if (in.size() > LARGEST_HEAD) return status = 413, true;
        if (!readable(s, 10000)) return false;
        const int k = recv(s, buffer, sizeof buffer, 0);
        if (k <= 0) return false;
        in.append(buffer, size_t(k));
    }
    size_t line = in.find("\r\n");
    const std::string first = in.substr(0, line);
    const size_t a = first.find(' '), b = first.find(' ', a + 1);
    if (a == std::string::npos || b == std::string::npos) return status = 400, true;
    r.method = first.substr(0, a);
    std::string target = first.substr(a + 1, b - a - 1);
    while (line < head) {
        const size_t next = in.find("\r\n", line + 2);
        const std::string h = in.substr(line + 2, next - line - 2);
        const size_t c = h.find(':');
        if (c != std::string::npos) r.headers[lower(trimmed(h.substr(0, c)))] = trimmed(h.substr(c + 1));
        line = next;
    }
    const size_t q = target.find('?');
    if (q != std::string::npos) {
        std::string rest = target.substr(q + 1);
        target.resize(q);
        while (!rest.empty()) {
            const size_t e = rest.find('&');
            const std::string part = rest.substr(0, e);
            const size_t c = part.find('=');
            r.query[url_decoded(part.substr(0, c))] = c == std::string::npos ? "" : url_decoded(part.substr(c + 1));
            rest = e == std::string::npos ? "" : rest.substr(e + 1);
        }
    }
    r.path = url_decoded(target);
    size_t length = 0;
    if (r.headers.count("content-length")) length = size_t(std::strtoull(r.headers["content-length"].c_str(), nullptr,
        10));
    if (length > LARGEST_BODY) return status = 413, true;
    r.body = in.substr(head + 4);
    while (r.body.size() < length) {
        if (!readable(s, 10000)) return false;
        const int k = recv(s, buffer, sizeof buffer, 0);
        if (k <= 0) return false;
        r.body.append(buffer, size_t(k));
    }
    r.body.resize(length);
    return true;
}

}  // namespace

std::string url_decoded(const std::string& s) {
    std::string out;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '%' && i + 2 < s.size() && std::isxdigit(static_cast<unsigned char>(s[i + 1])) &&
            std::isxdigit(static_cast<unsigned char>(s[i + 2]))) {
            out += char(std::strtol(s.substr(i + 1, 2).c_str(), nullptr, 16));
            i += 2;
        } else {
            out += s[i] == '+' ? ' ' : s[i];
        }
    }
    return out;
}

namespace {

void start_network() {
#ifdef _WIN32
    WSADATA d;
    if (WSAStartup(MAKEWORD(2, 2), &d) != 0) throw std::runtime_error("the network functions of Windows do not start");
#else
    std::signal(SIGPIPE, SIG_IGN);
#endif
}

sockaddr_in local_address(int port) {
    sockaddr_in a = {};
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    a.sin_port = htons(static_cast<unsigned short>(port));
    return a;
}

Socket open_port(int& port) {  // listens on this port, or on a free one if it is 0
    const Socket s = socket(AF_INET, SOCK_STREAM, 0);
    sockaddr_in a = local_address(port);
    socklen_t n = sizeof a;
    if (s == INVALID_SOCKET || bind(s, reinterpret_cast<sockaddr*>(&a), sizeof a) != 0 || listen(s, 32) != 0 ||
        getsockname(s, reinterpret_cast<sockaddr*>(&a), &n) != 0) {
        if (s != INVALID_SOCKET) closesocket(s);
        return INVALID_SOCKET;
    }
    port = ntohs(a.sin_port);
    return s;
}

// takes the content out of the chunks in which a server sends an answer of unknown length
struct Chunks {
    std::string in;
    size_t left = 0;  // of the present chunk, with the line end after it
    bool end = false, bad = false;
    std::string take(const std::string& data) {
        std::string out;
        in += data;
        while (!end && !bad) {
            if (left == 0) {
                const size_t k = in.find("\r\n");
                if (k == std::string::npos) break;
                char* e = nullptr;
                const unsigned long long n = std::strtoull(in.c_str(), &e, 16);
                bad = e == in.c_str() || n > (1ull << 30);
                in.erase(0, k + 2);
                end = !bad && n == 0;
                left = size_t(n) + 2;
            }
            if (end || bad) break;
            const size_t n = std::min(left, in.size());
            if (n == 0) break;
            const size_t content = left > 2 ? std::min(n, left - 2) : 0;
            out.append(in, 0, content);
            in.erase(0, n);
            left -= n;
        }
        return out;
    }
};

}  // namespace

int free_port() {
    start_network();
    int port = 0;
    const Socket s = open_port(port);
    if (s != INVALID_SOCKET) closesocket(s);
    return port;
}

LocalAnswer ask_local(const LocalRequest& q) {
    LocalAnswer r;
    start_network();
    struct Connection {  // is closed at the end, also if a receiver of the answer throws
        Socket s;
        ~Connection() {
            if (s != INVALID_SOCKET) closesocket(s);
        }
    } const connection{socket(AF_INET, SOCK_STREAM, 0)};
    const Socket s = connection.s;
    const sockaddr_in a = local_address(q.port);
    if (s == INVALID_SOCKET || connect(s, reinterpret_cast<const sockaddr*>(&a), sizeof a) != 0) {
        r.message = "no program answers on port " + std::to_string(q.port);
        return r;
    }
    std::string text = q.method + " " + q.path + " HTTP/1.1\r\nHost: 127.0.0.1:" + std::to_string(q.port) +
                       "\r\nConnection: close\r\nContent-Type: application/json\r\nContent-Length: " +
                       std::to_string(q.body.size()) + "\r\n";
    if (!q.key.empty()) text += "Authorization: Bearer " + q.key + "\r\n";
    text += "\r\n" + q.body;
    if (!send_all(s, text.data(), text.size())) r.message = "the connection ended before the request was sent";
    typedef std::chrono::steady_clock Clock;
    Clock::time_point last = Clock::now();
    std::string head;
    Chunks chunks;
    bool body = false, chunked = false, sized = false;
    unsigned long long left = 0;
    std::vector<char> buffer(1 << 16);
    auto content = [&](const std::string& data) {
        const std::string part = chunked ? chunks.take(data) : data;
        if (sized) left -= std::min<unsigned long long>(left, part.size());
        if (part.empty()) return;
        if (q.part && r.status == 200) q.part(part);
        else r.body += part;
    };
    while (r.message.empty() && !(body && ((chunked && chunks.end) || (sized && left == 0)))) {
        if (q.go_on && !q.go_on()) {
            r.ended = true;
            r.message = "the request was ended";
            break;
        }
        if (!readable(s, 100)) {
            if (std::chrono::duration<double>(Clock::now() - last).count() > q.timeout)
                r.message = "no answer within " + std::to_string(int(q.timeout)) + " s";
            continue;
        }
        const int k = recv(s, buffer.data(), int(buffer.size()), 0);
        if (k <= 0) {  // an answer without a length ends with the connection
            if (!body || chunked || sized) r.message = "the connection ended before the answer was complete";
            break;
        }
        last = Clock::now();
        const std::string data(buffer.data(), size_t(k));
        if (body) {
            content(data);
            if (chunks.bad) r.message = "the answer cannot be read";
            continue;
        }
        head += data;
        const size_t e = head.find("\r\n\r\n");
        if (e == std::string::npos) {
            if (head.size() > LARGEST_HEAD) r.message = "the answer cannot be read";
            continue;
        }
        const std::string h = lower(head.substr(0, e + 2)), rest = head.substr(e + 4);
        const size_t code = h.find(' ');
        r.status = code == std::string::npos ? 0 : std::atoi(h.c_str() + code);
        chunked = h.find("\r\ntransfer-encoding: chunked") != std::string::npos;
        const size_t length = h.find("\r\ncontent-length:");
        sized = !chunked && length != std::string::npos;
        if (sized) left = std::strtoull(h.c_str() + length + 17, nullptr, 10);
        body = true;
        content(rest);
        if (chunks.bad) r.message = "the answer cannot be read";
    }
    return r;
}

HttpServer::HttpServer(std::function<Response(const Request&)> handler, int port)
    : handler_(std::move(handler)), port_(port) {
    start_network();
    const Socket s = open_port(port_);
    if (s == INVALID_SOCKET)
        throw std::runtime_error("cannot open a connection on this computer for the page of the program");
    listener_ = std::uintptr_t(s);
}

HttpServer::~HttpServer() {
    end_ = true;
    closesocket(Socket(listener_));
    for (int k = 0; k < 200 && active_ > 0; ++k) std::this_thread::sleep_for(std::chrono::milliseconds(20));
}

void HttpServer::serve(const std::function<bool()>& go_on) {
    while (go_on()) {
        if (!readable(Socket(listener_), 200)) continue;
        const Socket c = accept(Socket(listener_), nullptr, nullptr);
        if (c == INVALID_SOCKET) continue;
        if (active_ > 100) {
            closesocket(c);
            continue;
        }
        ++active_;
        std::thread([this, c] {
            try {
                answer(std::uintptr_t(c));
            } catch (const std::exception&) {  // no memory for the answer: the connection ends
            }
            closesocket(c);
            --active_;
        }).detach();
    }
    end_ = true;
}

void HttpServer::answer(std::uintptr_t connection) {
    const Socket s = Socket(connection);
    Request q;
    Response r;
    int status = 200;
    if (!read_request(s, q, status)) return;
    if (status != 200) {
        r.status = status;
    } else {
        try {
            r = handler_(q);
        } catch (const std::exception& e) {
            r = Response();
            r.status = 500;
            r.type = "text/plain; charset=utf-8";
            r.body = e.what();
        }
    }
    FILE* f = nullptr;
    unsigned long long length = r.body.size();
    if (!r.file.empty()) {
        f = std::fopen(r.file.c_str(), "rb");
        if (!f) {
            r.status = 404;
            length = 0;
        } else {
#ifdef _WIN32
            _fseeki64(f, 0, SEEK_END);
            length = (unsigned long long)_ftelli64(f);
#else
            fseeko(f, 0, SEEK_END);
            length = (unsigned long long)ftello(f);
#endif
            std::rewind(f);
        }
    }
    std::string head = "HTTP/1.1 " + std::to_string(r.status) + " " + reason(r.status) + "\r\nContent-Type: " + r.type +
                       "\r\nCache-Control: no-store\r\nX-Content-Type-Options: nosniff\r\nReferrer-Policy: no-referrer"
                       "\r\nContent-Security-Policy: default-src 'none'; script-src 'unsafe-inline'; style-src "
                       "'unsafe-inline'; img-src data: blob:; connect-src 'self'; frame-ancestors 'none'\r\n";
    if (r.hold) {
        head += "\r\nretry: 1000\n\n";
        if (!send_all(s, head.data(), head.size())) return;
        ++held_;
        for (int k = 1; !end_; ++k) {  // the end of the connection tells that the page is closed
            char c;
            if (readable(s, 500) && recv(s, &c, 1, 0) <= 0) break;
            if (k % 10 == 0 && !send_all(s, ":\n\n", 3)) break;
        }
        --held_;
        return;
    }
    head += "Content-Length: " + std::to_string(length) + "\r\nConnection: close\r\n\r\n";
    bool ok = send_all(s, head.data(), head.size());
    if (f) {
        std::vector<char> b(1 << 18);
        for (size_t n; ok && q.method != "HEAD" && (n = std::fread(b.data(), 1, b.size(), f)) > 0;)
            ok = send_all(s, b.data(), n);
        std::fclose(f);
    } else if (ok && q.method != "HEAD") {
        ok = send_all(s, r.body.data(), r.body.size());
    }
    if (!ok) return;
#ifdef _WIN32
    shutdown(s, SD_SEND);
#else
    shutdown(s, SHUT_WR);
#endif
    char c[256];  // the browser reads the answer to its end before the connection closes
    for (int k = 0; k < 20 && readable(s, 100); ++k)
        if (recv(s, c, sizeof c, 0) <= 0) break;
}

}  // namespace ui
}  // namespace rd
