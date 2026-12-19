// SPDX-License-Identifier: GPL-3.0-only
#include "records.h"
#include <cstring>

namespace {
bool space(char c) {
    return c == ' ' || c == '\n' || c == '\t' || c == '\r' || c == '\f' || c == '\v';
}
}

extern "C" int pcbphys_kicad_records(const char* input, size_t length, size_t* offsets,
                                     size_t capacity, size_t* pairs) {
    if (!input || !pairs || (!offsets && capacity)) return 1;
    std::size_t pos = 0, used = 0;
    auto skip = [&] { while (pos < length && space(input[pos])) ++pos; };
    skip();
    if (pos == length || input[pos++] != '(') return 1;
    skip();
    constexpr auto bytes = sizeof("kicad_pcb") - 1;
    if (length - pos < bytes || std::memcmp(input + pos, "kicad_pcb", bytes)) return 1;
    pos += bytes;
    for (;;) {
        skip();
        if (pos >= length) return 1;
        if (input[pos] == ')') {
            ++pos;
            skip();
            if (pos != length) return 1;
            *pairs = used;
            return 0;
        }
        if (input[pos] != '(') return 1;
        const auto begin = pos++;
        std::size_t depth = 1;
        bool quoted = false;
        while (depth && pos < length) {
            const auto c = input[pos++];
            if (c == '"') quoted = !quoted;
            else if (quoted) {
                if (c == '\\') {
                    if (pos == length) return 1;
                    ++pos;
                }
            } else if (c == '(') ++depth;
            else if (c == ')') --depth;
            // Comments, atom escapes and alternative forms are left to
            // the full parser. Never ignore unrecognized board content.
            else if (c == ';' || c == '\\' || c == '\'' || c == '[' || c == ']') return 1;
        }
        if (depth || quoted || used >= 262144) return 1;
        if (offsets) {
            if (used >= capacity) return 1;
            offsets[2*used] = begin;
            offsets[2*used+1] = pos;
        }
        ++used;
    }
}
