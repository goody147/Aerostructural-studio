/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * fpmode.hpp - flush-to-zero. Arithmetic with subnormal numbers (magnitude below 2.2e-308) takes many times longer
 * than with normal numbers on most processors. FlushSubnormals sets the flush-to-zero and denormals-are-zero modes of
 * the SSE unit (MXCSR) on the calling thread for its lifetime, so that subnormal results and operands are taken as
 * zero, and restores the previous modes at its end. The worker threads of parallel_for take the modes of the caller
 * for each loop (parallel.hpp).
 */
#pragma once

#if defined(__SSE__) || defined(_M_X64)
#include <xmmintrin.h>
#define RD_HAVE_MXCSR 1
#endif

namespace rd {

class FlushSubnormals {
public:
    explicit FlushSubnormals(bool on) {
#ifdef RD_HAVE_MXCSR
        if (on) {
            csr_ = _mm_getcsr();
            set_ = true;
            _mm_setcsr(csr_ | 0x8040u);  // flush-to-zero (bit 15) and denormals-are-zero (bit 6)
        }
#else
        (void)on;
#endif
    }
    ~FlushSubnormals() {
#ifdef RD_HAVE_MXCSR
        if (set_) _mm_setcsr(csr_);
#endif
    }
    FlushSubnormals(const FlushSubnormals&) = delete;
    FlushSubnormals& operator=(const FlushSubnormals&) = delete;

    static bool supported() {
#ifdef RD_HAVE_MXCSR
        return true;
#else
        return false;
#endif
    }

private:
    unsigned csr_ = 0;
    bool set_ = false;
};

}  // namespace rd
