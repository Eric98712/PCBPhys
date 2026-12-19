// SPDX-License-Identifier: GPL-3.0-only
// Per-host LRU for the costly material-independent parts of the field solve.
#include "field_detail.hpp"
#include <atomic>
#include <iterator>
#include <list>
#include <new>

using pcbphys::field::Vec;

struct pcbphys_field_cache {
    struct Entry {
        Vec key, data, extra;
        uint64_t bytes() const { return sizeof(double) * (key.size() + data.size() + extra.size()); }
    };
    const pcbphys_field_lapack table;
    pcbphys_field_cache_stats stats{};
    const uint64_t limit;
    uint64_t generation = 0;
    std::list<Entry> entries;
    std::atomic_flag guard = ATOMIC_FLAG_INIT;

    // MinGW's Win32 thread model does not provide std::mutex. Critical
    // sections are restricted to bounded LRU access and copies. Never call
    // BLAS/LAPACK, run a field solve, or wait for another lock while held.
    struct Lock {
        pcbphys_field_cache &owner;
        explicit Lock(pcbphys_field_cache &cache) : owner(cache) {
            while (owner.guard.test_and_set(std::memory_order_acquire)) {}
        }
        ~Lock() { owner.guard.clear(std::memory_order_release); }
        Lock(const Lock &) = delete;
        Lock &operator=(const Lock &) = delete;
    };
    pcbphys_field_cache(const pcbphys_field_lapack &lib, uint64_t bytes) : table(lib), limit(bytes) {
        reset();
    }
    void reset() {
        ++generation;
        stats = {};
        stats.max_bytes = limit;
        stats.maxsize = 256;
    }
};

namespace pcbphys::field {
bool Lapack::find(const Vec &key, Vec &v, Vec *extra) const {
    if (!cache) return false;
    pcbphys_field_cache::Lock lock(*cache);
    if (generation != cache->generation) return false;
    auto &s = cache->stats;
    auto &entries = cache->entries;
    for (auto it = entries.begin(); it != entries.end(); ++it) {
        if (it->key != key) continue;
        check(it->data.size() == v.size() && it->extra.size() == (extra ? extra->size() : 0));
        std::copy(it->data.begin(), it->data.end(), v.begin());
        if (extra) std::copy(it->extra.begin(), it->extra.end(), extra->begin());
        entries.splice(entries.begin(), entries, it);
        ++s.hits;
        if (key.front() == MODES) ++s.mode_hits;
        if (key.front() == FACE) ++s.face_hits;
        if (key.front() == VACUUM) ++s.vacuum_hits;
        return true;
    }
    ++s.misses;
    return false;
}

void Lapack::put(const Vec &key, const Vec &v, const Vec &extra) const {
    if (!cache || (key.size() + v.size() + extra.size()) * sizeof(double) > cache->limit) return;
    std::list<pcbphys_field_cache::Entry> pending, expired;
    pending.push_back({key, v, extra});
    pcbphys_field_cache::Lock lock(*cache);
    if (generation != cache->generation) return;
    auto &s = cache->stats;
    auto &entries = cache->entries;
    for (const auto &it : entries)
        if (it.key == key) return; // A concurrent solve finished first.
    uint64_t bytes = pending.front().bytes();
    while (entries.size() >= s.maxsize || s.bytes + bytes > cache->limit) {
        s.bytes -= entries.back().bytes();
        expired.splice(expired.end(), entries, std::prev(entries.end()));
        ++s.evictions;
    }
    entries.splice(entries.begin(), pending);
    s.currsize = entries.size();
    s.bytes += bytes;
}
} // namespace pcbphys::field

extern "C" int pcbphys_field_cache_create(const pcbphys_field_lapack *lib, uint64_t bytes,
                                           pcbphys_field_cache **out) {
    if (!out || !pcbphys::field::valid(lib) || !bytes || bytes > (256ull << 20))
        return PCBPHYS_FIELD_INVALID;
    try {
        *out = new pcbphys_field_cache(*lib, bytes);
        return PCBPHYS_FIELD_OK;
    } catch (...) {
        return PCBPHYS_FIELD_RESOURCE;
    }
}

extern "C" void pcbphys_field_cache_destroy(pcbphys_field_cache *cache) { delete cache; }

extern "C" int pcbphys_field_cache_info(pcbphys_field_cache *cache, pcbphys_field_cache_stats *out) {
    if (!cache || !out) return PCBPHYS_FIELD_INVALID;
    pcbphys_field_cache::Lock lock(*cache);
    *out = cache->stats;
    return PCBPHYS_FIELD_OK;
}

extern "C" int pcbphys_field_cache_clear(pcbphys_field_cache *cache) {
    if (!cache) return PCBPHYS_FIELD_INVALID;
    try {
        // Some standard libraries allocate a sentinel for an empty list.
        std::list<pcbphys_field_cache::Entry> old;
        pcbphys_field_cache::Lock lock(*cache);
        old.swap(cache->entries);
        cache->reset();
        return PCBPHYS_FIELD_OK;
    } catch (...) {
        return PCBPHYS_FIELD_RESOURCE;
    }
}

extern "C" int pcbphys_field_solve_cached(const pcbphys_field_spec *s, pcbphys_field_cache *cache,
                                           pcbphys_field_result *out) {
    if (!s || !cache || !out) return PCBPHYS_FIELD_INVALID;
    uint64_t token;
    {
        pcbphys_field_cache::Lock lock(*cache);
        token = cache->generation;
    }
    return pcbphys::field::evaluate(*s, {cache->table, cache, token}, *out);
}
