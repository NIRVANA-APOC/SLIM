#include <slim/dominance_index.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace slim {
namespace {

std::uint32_t discretized_rank_value(double value, double tau) {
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

}

DominanceIndex::DominanceIndex(std::vector<std::uint32_t> selected_ranks,
                               std::vector<std::vector<RankLengthEntry>> rank_indexes)
    : selected_ranks_(std::move(selected_ranks)),
      rank_indexes_(std::move(rank_indexes)) {
    build_slots();
}

void DominanceIndex::build_slots() {
    rank_slot_.clear();
    if (selected_ranks_.empty()) {
        return;
    }
    std::uint32_t max_rank = 0;
    for (const std::uint32_t rank : selected_ranks_) {
        if (rank > max_rank) {
            max_rank = rank;
        }
    }
    rank_slot_.assign(static_cast<std::size_t>(max_rank) + 1, kNoRank);
    for (std::size_t slot = 0; slot < selected_ranks_.size(); ++slot) {
        const std::uint32_t rank = selected_ranks_[slot];
        if (rank < rank_slot_.size()) {
            rank_slot_[rank] = static_cast<std::uint32_t>(slot);
        }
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
    std::uint32_t max_dimension = 0;
    std::vector<std::uint32_t> lengths;
    lengths.reserve(num_vertices);
    for (std::size_t i = 0; i < num_vertices; ++i) {
        const std::uint32_t dimension = static_cast<std::uint32_t>(
            signatures.dimension(static_cast<VertexId>(i)));
        if (dimension > max_dimension) {
            max_dimension = dimension;
        }
        if (dimension > 0) {
            lengths.push_back(dimension);
        }
    }
    std::sort(lengths.begin(), lengths.end());
    lengths.erase(std::unique(lengths.begin(), lengths.end()), lengths.end());
    ranks.erase(
        std::remove_if(ranks.begin(), ranks.end(),
                       [max_dimension](std::uint32_t rank) {
                           return rank > max_dimension;
                       }),
        ranks.end());

    std::vector<std::vector<RankLengthEntry>> rank_indexes;
    rank_indexes.reserve(ranks.size());
    for (std::size_t slot = 0; slot < ranks.size(); ++slot) {
        std::vector<RankLengthEntry> entries;
        entries.reserve(lengths.size());
        for (const std::uint32_t length : lengths) {
            RankLengthEntry entry;
            entry.length = length;
            entries.push_back(std::move(entry));
        }
        rank_indexes.push_back(std::move(entries));
    }

    if (!ranks.empty() && !lengths.empty()) {
        std::unordered_map<std::uint32_t, std::size_t> length_slot;
        length_slot.reserve(lengths.size() * 2);
        for (std::size_t i = 0; i < lengths.size(); ++i) {
            length_slot.emplace(lengths[i], i);
        }
        for (std::size_t i = 0; i < num_vertices; ++i) {
            const VertexId vertex = static_cast<VertexId>(i);
            const std::uint32_t dimension =
                static_cast<std::uint32_t>(signatures.dimension(vertex));
            if (dimension == 0) {
                continue;
            }
            const auto length_it = length_slot.find(dimension);
            if (length_it == length_slot.end()) {
                continue;
            }
            const std::size_t entry_index = length_it->second;
            for (std::size_t slot = 0; slot < ranks.size(); ++slot) {
                const std::uint32_t rank = ranks[slot];
                if (rank > dimension) {
                    continue;
                }
                RankPair pair;
                pair.ell = discretized_rank_value(
                    signatures.upper_tail(vertex, rank), tau);
                pair.id = vertex;
                rank_indexes[slot][entry_index].pairs.push_back(pair);
            }
        }
    }

    for (std::vector<RankLengthEntry>& entries : rank_indexes) {
        for (RankLengthEntry& entry : entries) {
            std::sort(entry.pairs.begin(), entry.pairs.end(),
                      [](const RankPair& a, const RankPair& b) {
                          if (a.ell != b.ell) {
                              return a.ell > b.ell;
                          }
                          return a.id < b.id;
                      });
        }
    }
    return DominanceIndex(std::move(ranks), std::move(rank_indexes));
}

void DominanceIndex::locate(std::uint32_t rank,
                            std::uint32_t m,
                            std::uint32_t ell,
                            RankLookup& out) const {
    out.rank = rank;
    out.threshold = ell;
    out.qualifying_lengths = 0;
    out.count = 0;
    out.lookup_steps = 0.0;
    out.ranges.clear();
    const std::uint32_t slot = rank_slot(rank);
    if (slot == kNoRank || slot >= rank_indexes_.size()) {
        return;
    }
    const std::vector<RankLengthEntry>& entries = rank_indexes_[slot];
    if (entries.empty()) {
        return;
    }
    const auto first = std::lower_bound(
        entries.begin(), entries.end(), m,
        [](const RankLengthEntry& entry, std::uint32_t length) {
            return entry.length < length;
        });
    out.lookup_steps = std::log2(static_cast<double>(entries.size()) + 1.0);
    for (auto it = first; it != entries.end(); ++it) {
        const std::vector<RankPair>& pairs = it->pairs;
        const std::size_t size = pairs.size();
        ++out.qualifying_lengths;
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
            out.count += static_cast<std::uint32_t>(low);
        }
    }
}

}
