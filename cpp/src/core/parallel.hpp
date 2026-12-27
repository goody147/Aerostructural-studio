/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * parallel.hpp - a fixed pool of worker threads for loops with independent iterations. parallel_for(n, nthreads, f)
 * calls f(i) for i = 0 .. n-1 on the calling thread and up to nthreads - 1 workers, which are created on first use
 * and then wait for the next loop. The iterations must write disjoint data; the caller combines their results in
 * iteration order, so the floating-point operations do not depend on the number of threads. An exception thrown by
 * f is rethrown in the caller after the loop (that of the smallest i, which a serial loop would have met first).
 * Loops started from different threads at the same time run one after the other, unless a thread has a pool of its own
 * (OwnPool); f must not start a loop itself. The workers take the floating-point modes of the caller (MXCSR: rounding,
 * flush-to-zero; fpmode.hpp) for each loop.
 */
#pragma once

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

#include "core/fpmode.hpp"

namespace rd {

class WorkerPool {
public:
    WorkerPool() = default;
    WorkerPool(const WorkerPool&) = delete;
    WorkerPool& operator=(const WorkerPool&) = delete;
    ~WorkerPool() {  // no loop may be running
        {
            std::lock_guard<std::mutex> lk(mu_);
            end_ = true;
        }
        cv_.notify_all();
        for (std::thread& t : th_) t.join();
    }
    void run(int n, int nthreads, const std::function<void(int)>& f) {
        const int nw = std::min(nthreads, n) - 1;  // workers besides the calling thread
        if (nw <= 0) {
            for (int i = 0; i < n; ++i) f(i);
            return;
        }
        std::lock_guard<std::mutex> one(run_mu_);  // one loop at a time
        std::unique_lock<std::mutex> lk(mu_);
        while (int(th_.size()) < nw) {
            const int k = int(th_.size());
            th_.emplace_back([this, k] { loop(k); });
        }
        job_ = &f;
#ifdef RD_HAVE_MXCSR
        csr_ = _mm_getcsr();
#endif
        n_ = n;
        next_.store(0);
        want_ = active_ = nw;
        err_ = nullptr;
        err_i_ = n;
        ++gen_;
        lk.unlock();
        cv_.notify_all();
        work();
        lk.lock();
        done_.wait(lk, [this] { return active_ == 0; });
        job_ = nullptr;
        if (err_) {
            std::exception_ptr e = err_;
            err_ = nullptr;
            std::rethrow_exception(e);
        }
    }

private:
    void work() {
        for (;;) {
            const int i = next_.fetch_add(1);
            if (i >= n_) return;
            try {
                (*job_)(i);
            } catch (...) {
                std::lock_guard<std::mutex> g(mu_);
                if (i < err_i_) {
                    err_i_ = i;
                    err_ = std::current_exception();
                }
            }
        }
    }
    void loop(int k) {
        unsigned seen = 0;
        std::unique_lock<std::mutex> lk(mu_);
        for (;;) {
            cv_.wait(lk, [&] { return end_ || gen_ != seen; });
            if (end_) return;
            seen = gen_;
            if (k >= want_) continue;
#ifdef RD_HAVE_MXCSR
            _mm_setcsr(csr_);
#endif
            lk.unlock();
            work();
            lk.lock();
            if (--active_ == 0) done_.notify_one();
        }
    }

    std::mutex run_mu_, mu_;
    std::condition_variable cv_, done_;
    std::vector<std::thread> th_;
    const std::function<void(int)>* job_ = nullptr;
    int n_ = 0, want_ = 0, active_ = 0, err_i_ = 0;
    unsigned gen_ = 0, csr_ = 0;
    bool end_ = false;
    std::atomic<int> next_{0};
    std::exception_ptr err_;
};

// the pool of the calling thread, if it has one (OwnPool)
inline WorkerPool*& own_pool() {
    static thread_local WorkerPool* p = nullptr;
    return p;
}

// Gives the calling thread a pool of its own for its lifetime: the loops of the thread then do not wait for those of
// the other threads.
class OwnPool {
public:
    OwnPool() : before_(own_pool()) { own_pool() = &pool_; }
    ~OwnPool() { own_pool() = before_; }
    OwnPool(const OwnPool&) = delete;
    OwnPool& operator=(const OwnPool&) = delete;

private:
    WorkerPool pool_;
    WorkerPool* before_;
};

// the pool for the loops of the calling thread: its own, or that of the program (never destroyed: the workers wait
// until the process ends)
inline WorkerPool& worker_pool() {
    if (WorkerPool* own = own_pool()) return *own;
    static WorkerPool* p = new WorkerPool;
    return *p;
}

inline void parallel_for(int n, int nthreads, const std::function<void(int)>& f) {
    worker_pool().run(n, nthreads, f);
}

}  // namespace rd
