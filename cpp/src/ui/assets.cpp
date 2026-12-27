/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * assets.cpp - files of src/ui/assets in the program (assets.hpp). The assembler reads them while this file is
 * compiled (.incbin), with paths from the folder cpp, in which build.sh runs the compiler.
 */
#include "ui/assets.hpp"

#include <stdexcept>

#if defined(_WIN32)
#define RD_SECTION ".section .rdata,\"dr\"\n"
#elif defined(__APPLE__)
#define RD_SECTION ".section __TEXT,__const\n"
#else
#define RD_SECTION ".section .rodata\n"
#endif
#define RD_STR2(x) #x
#define RD_STR(x) RD_STR2(x)
#define RD_SYMBOL(name) RD_STR(__USER_LABEL_PREFIX__) #name

#define RD_ASSET(name, path)                                                                                          \
    __asm__(RD_SECTION ".globl " RD_SYMBOL(name) "\n.globl " RD_SYMBOL(name##_end) "\n.balign 16\n" RD_SYMBOL(name)   \
            ":\n.incbin \"src/ui/assets/" path "\"\n" RD_SYMBOL(name##_end) ":\n.byte 0\n.text\n");                   \
    extern "C" const char name[], name##_end[];

RD_ASSET(rd_asset_report, "report.html")
RD_ASSET(rd_asset_style, "style.css")
RD_ASSET(rd_asset_viewer, "viewer.js")
RD_ASSET(rd_asset_app_page, "app.html")
RD_ASSET(rd_asset_app_style, "app.css")
RD_ASSET(rd_asset_app, "app.js")
RD_ASSET(rd_asset_assistant, "assistant.md")
RD_ASSET(rd_asset_tools, "assistant_tools.json")

namespace rd {
namespace ui {

std::string asset(const std::string& name) {
    struct Entry {
        const char *name, *begin, *end;
    };
    static const Entry all[] = {{"report.html", rd_asset_report, rd_asset_report_end},
                                {"style.css", rd_asset_style, rd_asset_style_end},
                                {"viewer.js", rd_asset_viewer, rd_asset_viewer_end},
                                {"app.html", rd_asset_app_page, rd_asset_app_page_end},
                                {"app.css", rd_asset_app_style, rd_asset_app_style_end},
                                {"app.js", rd_asset_app, rd_asset_app_end},
                                {"assistant.md", rd_asset_assistant, rd_asset_assistant_end},
                                {"assistant_tools.json", rd_asset_tools, rd_asset_tools_end}};
    for (const Entry& e : all)
        if (name == e.name) return std::string(e.begin, e.end);
    throw std::runtime_error("the program holds no file '" + name + "'");
}

}  // namespace ui
}  // namespace rd
