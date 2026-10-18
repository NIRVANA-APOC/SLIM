#include <slim/dominance_index.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace slim {
namespace {

std::uint32_t ell_of_value(double value, double tau) {
    if (!(tau > 0.0)) {
        return 0;
    }
    const double scaled = std::floor(value / tau);
    if (!(scaled > 0.0)) {
        return 0;
    }
    if (scaled >= static_cast<double>(std::numeric_limits<std::uint32_t>::max())) {
        return std::numeric_limits<std::uint32_t>::max();
    }
    return static_cast<std::uint32_t>(scaled);
}

bool pair_after(const RankPair& lhs, const RankPair& rhs) {
    if (lhs.ell != rhs.ell) {
        return lhs.ell > rhs.ell;
    }
    return lhs.id < rhs.id;
}

}

DominanceIndex::DominanceIndex(std::vector<std::uint32_t> selected_ranks,
                               std::vector<RankLengthEntry> lengths)
    : selected_ranks_(std::move(selected_ranks)),
      lengths_(std::move(lengths)) {
    build_slots();
}

void DominanceIndex::build_slots() {
    rank_slot_.clear();
    if (selected_ranks_.empty()) {
        return;
    }
    const std::uint32_t largest = selected_ranks_.back();
    rank_slot_.assign(static_cast<std::size_t>(largest) + 1, kNoRank);
    for (std::size_t slot = 0; slot < selected_ranks_.size(); ++slot) {
        rank_slot_[selected_ranks_[slot]] = static_cast<std::uint32_t>(slot);
    }
}

DominanceIndex DominanceIndex::build(
    const SpectralSignatureStore& signatures,
    double tau,
    const std::vector<std::uint32_t>& selected_ranks) {
    std::vector<std::uint32_t> ranks = selected_ranks;
    std::sort(ranks.begin(), ranks.end());
    ranks.erase(std::unique(ranks.begin(), ranks.end()), ranks.end());
    ranks.erase(std::remove(ranks.begin(), ranks.end(), 0u), ranks.end());

    const std::size_t num_vertices = signatures.num_vertices();
    std::vector<std::uint32_t> lengths;
    lengths.reserve(num_vertices);
    for (std::size_t i = 0; i < num_vertices; ++i) {
        const std::uint32_t dimension = static_cast<std::uint32_t>(
            signatures.dimension(static_cast<VertexId>(i)));
        if (dimension > 0) {
            lengths.push_back(dimension);
        }
    }
    std::sort(lengths.begin(), lengths.end());
    lengths.erase(std::unique(lengths.begin(), lengths.end()), lengths.end());
    if (!ranks.empty()) {
        const std::uint32_t largest_dimension = lengths.empty() ? 0u : lengths.back();
        ranks.erase(
            std::remove_if(ranks.begin(), ranks.end(),
                           [largest_dimension](std::uint32_t rank) {
                               return rank > largest_dimension;
                           }),
            ranks.end());
    }

    std::vector<RankLengthEntry> entries;
    entries.reserve(lengths.size());
    for (const std::uint32_t length : lengths) {
        RankLengthEntry entry;
        entry.length = length;
        entry.ranks.resize(ranks.size());
        entries.push_back(std::move(entry));
    }

    for (std::size_t i = 0; i < num_vertices; ++i) {
        const VertexId vertex = static_cast<VertexId>(i);
        const std::uint32_t dimension =
            static_cast<std::uint32_t>(signatures.dimension(vertex));
        if (dimension == 0) {
            continue;
        }
        const auto entry_it = std::lower_bound(
            entries.begin(), entries.end(), dimension,
            [](const RankLengthEntry& entry, std::uint32_t value) {
                return entry.length < value;
            });
        if (entry_it == entries.end() || entry_it->length != dimension) {
            continue;
        }
        for (std::size_t slot = 0; slot < ranks.size(); ++slot) {
            const std::uint32_t rank = ranks[slot];
            if (rank > dimension) {
                continue;
            }
            entry_it->ranks[slot].push_back(
                {ell_of_value(signatures.r_j(vertex, rank), tau), vertex});
        }
    }

    for (RankLengthEntry& entry : entries) {
        for (std::vector<RankPair>& rank_array : entry.ranks) {
            std::sort(rank_array.begin(), rank_array.end(), pair_after);
        }
    }
    return DominanceIndex(std::move(ranks), std::move(entries));
}

void DominanceIndex::locate(std::uint32_t rank, std::uint32_t m, std::uint32_t ell,
                            RankLookup& out) const {
    out.rank = rank;
    out.ell_u = ell;
    out.K_m = 0;
    out.s_j = 0;
    out.lookup_steps = 0.0;
    out.ranges.clear();
    if (rank == 0 || m == 0 || lengths_.empty() || rank_slot_.empty() ||
        rank >= rank_slot_.size()) {
        return;
    }
    const std::uint32_t slot = rank_slot_[rank];
    if (slot == kNoRank) {
        return;
    }
    const auto first = std::lower_bound(
        lengths_.begin(), lengths_.end(), m,
        [](const RankLengthEntry& entry, std::uint32_t value) {
            return entry.length < value;
        });
    out.lookup_steps = std::log2(static_cast<double>(lengths_.size()) + 1.0);
    for (auto it = first; it != lengths_.end(); ++it) {
        const std::vector<RankPair>& pairs = it->ranks[slot];
        const std::size_t size = pairs.size();
        ++out.K_m;
        out.lookup_steps += std::log2(static_cast<double>(size) + 1.0);
        if (size == 0) {
            continue;
        }
        std::size_t low = 0;
        std::size_t high = size;
        while (low < high) {
            const std::size_t mid = low + (high - low) / 2;
            if (pairs[mid].ell >= ell) {
                low = mid + 1;
            } else {
                high = mid;
            }
        }
        if (low > 0) {
            RankRange range;
            range.pairs = pairs.data();
            range.count = static_cast<std::uint32_t>(low);
            out.ranges.push_back(range);
            out.s_j += static_cast<std::uint32_t>(low);
        }
    }
}

}
