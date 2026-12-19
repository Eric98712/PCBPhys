// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pcbphys::core {
struct Reuse {
    std::uint64_t calculated = 0, reused = 0, joined = 0, rebuilds = 0, bypasses = 0;
};

// A session represents one numerical lane (e.g. nominal or coarse).
// Leaves are physical sections. Each interior vertex holds the scattering
// response of a contiguous run. Edits touch only their ancestors. The grid
// and all non-geometric conditions are part of the key, with exact equality.
// One writer per session. Users may own multiple independent sessions.
template<class Section, class Response> class Cascade {
    using Spectrum = std::vector<Response>;
    using Chain = std::vector<Section>;
    std::vector<Spectrum> tree_;
    std::vector<double> grid_, medium_;
    Chain active_;
    Spectrum direct_;

    template<class Equal, class Leaf, class Join>
    bool update(std::size_t v, std::size_t a, std::size_t b, const Chain& next,
                const Equal& equal, const Leaf& leaf, const Join& join) {
        if (b - a == 1) {
            if (!tree_[v].empty() && equal(active_[a], next[a])) {
                ++stats.reused;
                return false;
            }
            tree_[v] = leaf(next[a]);
            ++stats.calculated;
            return true;
        }
        const std::size_t middle = (a + b) / 2;
        const bool left = update(2*v, a, middle, next, equal, leaf, join);
        const bool right = update(2*v+1, middle, b, next, equal, leaf, join);
        if (!left && !right) return false;
        auto& target = tree_[v];
        target.resize(grid_.size());
        for (std::size_t i = 0; i < grid_.size(); ++i)
            target[i] = join(tree_[2*v][i], tree_[2*v+1][i]);
        ++stats.joined;
        return true;
    }

public:
    Reuse stats;
    template<class Equal, class Leaf, class Join, class Direct>
    const Spectrum& evaluate(const Chain& sections, const std::vector<double>& grid,
                             const std::vector<double>& material, const Equal& equal,
                             const Leaf& leaf, const Join& join, const Direct& direct) {
        if (sections.empty() || grid.empty())
            throw std::invalid_argument("Empty cascade");
        // Keep at most 6 MiB of reusable spectra per lane. For larger
        // sweeps fall back to a one-pass cascade.
        constexpr std::size_t budget = 6u << 20;
        if ((2*sections.size()-1) > budget / sizeof(Response) / grid.size()) {
            ++stats.bypasses;
            stats.calculated += sections.size();
            direct_ = direct();
            return direct_;
        }
        direct_.clear();
        try {
            if (sections.size() != active_.size() || grid != grid_ || material != medium_) {
                tree_.clear();
                tree_.resize(4 * sections.size());
                active_ = sections;
                grid_ = grid;
                medium_ = material;
                ++stats.rebuilds;
            }
            update(1, 0, sections.size(), sections, equal, leaf, join);
            active_ = sections;
            return tree_[1];
        } catch (...) {
            // A partially refreshed run must never be reused.
            active_.clear();
            tree_.clear();
            throw;
        }
    }
};
} // namespace pcbphys::core
