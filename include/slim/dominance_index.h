#pragma once

#include <slim/spectral_signature.h>
#include <slim/types.h>

#include <cstdint>
#include <vector>

namespace slim {

struct RankPair {
    std::uint32_t ell = 0;
    VertexId id = 0;
};

struct RankLengthEntry {
    std::uint32_t length = 0;
    std::vector<RankPair> pairs;
};

struct RankRange {
    const RankPair* pairs = nullptr;
    std::uint32_t count = 0;
};

struct RankLookup {
    std::uint32_t rank = 0;
    std::uint32_t threshold = 0;
    std::uint32_t qualifying_lengths = 0;
    std::uint32_t count = 0;
    double lookup_steps = 0.0;
    std::vector<RankRange> ranges;
};

class DominanceIndex {
public:
    DominanceIndex() = default;

    DominanceIndex(std::vector<std::uint32_t> selected_ranks,
                   std::vector<std::vector<RankLengthEntry>> rank_indexes);

    static DominanceIndex build(const SpectralSignatureStore& signatures,
                                double tau,
                                const std::vector<std::uint32_t>& selected_ranks);

    void locate(std::uint32_t rank,
                std::uint32_t m,
                std::uint32_t ell,
                RankLookup& out) const;

    const std::vector<std::uint32_t>& selected_ranks() const { return selected_ranks_; }

    const std::vector<std::vector<RankLengthEntry>>& rank_indexes() const {
        return rank_indexes_;
    }

    std::uint32_t rank_slot(std::uint32_t rank) const {
        return rank < rank_slot_.size() ? rank_slot_[rank] : kNoRank;
    }

    static constexpr std::uint32_t kNoRank = 0xFFFFFFFFu;

private:
    void build_slots();

    std::vector<std::uint32_t> selected_ranks_;
    std::vector<std::vector<RankLengthEntry>> rank_indexes_;
    std::vector<std::uint32_t> rank_slot_;
};

}
