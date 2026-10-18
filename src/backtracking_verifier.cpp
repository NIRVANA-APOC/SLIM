#include <slim/backtracking_verifier.h>

#include "verify_engine/ive_engine.h"
#include "verify_engine/veq_engine.h"
#include "verify_engine/lftj_engine.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace slim {
namespace {

using Clock = std::chrono::high_resolution_clock;

constexpr int kMaxRefineRounds = 3;

std::uint64_t micros_between(Clock::time_point start, Clock::time_point end) {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::microseconds>(end - start).count());
}

}

BacktrackingVerification::BacktrackingVerification(
    const LabeledGraph& data_graph, VerifierBackend backend)
    : data_graph_(data_graph) {
    switch (backend) {
        case VerifierBackend::Ive:
            engine_.reset(new IveEngine(data_graph));
            break;
        case VerifierBackend::Lftj:
            engine_.reset(new LftjEngine(data_graph));
            break;
        case VerifierBackend::Veq:
            engine_.reset(new VeqEngine(data_graph));
            break;
    }
}

BacktrackingVerification::~BacktrackingVerification() = default;

void BacktrackingVerification::refine(const LabeledGraph& query_graph,
                                      std::vector<std::vector<VertexId>>& C) {
    const std::size_t query_size = query_graph.num_vertices();
    const std::size_t data_size = data_graph_.num_vertices();
    const std::size_t words = (data_size + 63) / 64;
    if (words == 0) {
        return;
    }
    const std::size_t needed_support = query_size * words;
    if (support_.size() < needed_support) {
        support_.resize(needed_support);
    }
    if (candidate_bits_.size() < words) {
        candidate_bits_.resize(words);
    }
    if (support_dirty_.size() < query_size) {
        support_dirty_.resize(query_size);
    }
    std::uint64_t* const support = support_.data();
    std::uint64_t* const candidate_bits = candidate_bits_.data();
    std::fill(support_dirty_.begin(), support_dirty_.begin() + query_size,
              std::uint8_t{1});

    auto rebuild = [&](VertexId u) {
        std::uint64_t* const row = support + static_cast<std::size_t>(u) * words;
        std::fill(row, row + words, std::uint64_t{0});
        for (const VertexId v : C[u]) {
            std::size_t degree = 0;
            const VertexId* neighbors = data_graph_.neighbors(v, degree);
            for (std::size_t i = 0; i < degree; ++i) {
                const VertexId x = neighbors[i];
                row[x >> 6] |= (std::uint64_t{1} << (x & 63));
            }
        }
        support_dirty_[u] = 0;
    };

    for (int round = 0; round < kMaxRefineRounds; ++round) {
        bool changed = false;
        for (std::size_t u = 0; u < query_size; ++u) {
            std::size_t neighbor_count = 0;
            const VertexId* query_neighbors = query_graph.neighbors(
                static_cast<VertexId>(u), neighbor_count);
            if (neighbor_count == 0) {
                continue;
            }
            for (std::size_t i = 0; i < neighbor_count; ++i) {
                if (support_dirty_[query_neighbors[i]] != 0) {
                    rebuild(query_neighbors[i]);
                }
            }
            std::fill(candidate_bits, candidate_bits + words, std::uint64_t{0});
            for (const VertexId v : C[u]) {
                candidate_bits[v >> 6] |= (std::uint64_t{1} << (v & 63));
            }
            for (std::size_t i = 0; i < neighbor_count; ++i) {
                const std::uint64_t* const row =
                    support + static_cast<std::size_t>(query_neighbors[i]) * words;
                for (std::size_t w = 0; w < words; ++w) {
                    candidate_bits[w] &= row[w];
                }
            }
            std::vector<VertexId>& current = C[u];
            const std::size_t before = current.size();
            std::size_t write = 0;
            for (std::size_t w = 0; w < words; ++w) {
                std::uint64_t bits = candidate_bits[w];
                while (bits != 0) {
                    const unsigned bit = static_cast<unsigned>(__builtin_ctzll(bits));
                    bits &= bits - 1;
                    const VertexId v =
                        static_cast<VertexId>((w << 6) + static_cast<std::size_t>(bit));
                    if (write < current.size()) {
                        current[write] = v;
                    } else {
                        current.push_back(v);
                    }
                    ++write;
                }
            }
            if (write != before) {
                current.resize(write);
                support_dirty_[u] = 1;
                changed = true;
                if (current.empty()) {
                    return;
                }
            }
        }
        if (!changed) {
            break;
        }
    }
}

BacktrackingVerification::Result BacktrackingVerification::verify(
    const LabeledGraph& query_graph,
    std::vector<std::vector<VertexId>>& C,
    std::size_t limit) {
    Result result;
    const std::size_t query_size = query_graph.num_vertices();
    if (query_size == 0 || query_size > MAX_QUERY_VERTICES || C.size() != query_size) {
        return result;
    }
    for (const auto& set : C) {
        if (set.empty()) {
            return result;
        }
    }

    const Clock::time_point propagation_start = Clock::now();
    refine(query_graph, C);
    const Clock::time_point propagation_end = Clock::now();
    result.propagation_us = micros_between(propagation_start, propagation_end);

    std::size_t candidate_total = 0;
    for (const auto& set : C) {
        if (set.empty()) {
            result.C_after_propagation = 0;
            return result;
        }
        candidate_total += set.size();
    }
    result.C_after_propagation = candidate_total;

    const EnumerationEngine::Result engine_result = engine_->verify(query_graph, C, limit);
    result.count = engine_result.count;
    result.early_stopped = engine_result.early_stopped;
    result.adjacency_us = engine_result.adjacency_us;
    result.enumeration_us = engine_result.enumeration_us;
    return result;
}

}
