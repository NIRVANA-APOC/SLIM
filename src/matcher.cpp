#include <slim/matcher.h>

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace slim {
namespace {

std::uint64_t micros_since(std::chrono::steady_clock::time_point start,
                           std::chrono::steady_clock::time_point end) {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::microseconds>(end - start).count());
}

}

SlimMatcher::SlimMatcher(const SlimIndex& index, const LabeledGraph& data_graph,
                         VerifierBackend backend)
    : index_(index),
      data_graph_(data_graph),
      filter_(index, data_graph),
      verifier_(data_graph, backend) {}

QueryStats SlimMatcher::match(const LabeledGraph& query_graph, std::size_t limit) {
    QueryStats stats;
    const auto start_total = std::chrono::steady_clock::now();
    const std::size_t query_size = query_graph.num_vertices();

    const auto start_sig = std::chrono::steady_clock::now();
    query_signatures_.resize(query_size);
    KHopNeighborhood neighborhood(query_graph);
    for (VertexId u = 0; u < query_size; ++u) {
        query_signatures_[u] =
            filter_.compute_query_signature(query_graph, u, neighborhood, &solver_);
    }
    const auto end_sig = std::chrono::steady_clock::now();
    stats.T_sig_us = micros_since(start_sig, end_sig);

    FilterStats filter_stats;
    const auto start_filter = std::chrono::steady_clock::now();
    filter_.filter(query_graph, query_signatures_, C_, &filter_stats);
    const auto end_filter = std::chrono::steady_clock::now();
    stats.T_filter_us = micros_since(start_filter, end_filter);
    stats.full_dominance_checks = filter_stats.full_dominance_checks;

    std::size_t after_filter = 0;
    bool has_empty = false;
    for (const std::vector<VertexId>& set : C_) {
        after_filter += set.size();
        if (set.empty()) {
            has_empty = true;
        }
    }
    stats.C_after_filter = after_filter;
    if (has_empty) {
        stats.C_after_propagation = 0;
        stats.match_count = 0;
        stats.early_stopped = false;
        stats.T_enum_us = 0;
        stats.T_total_us =
            micros_since(start_total, std::chrono::steady_clock::now());
        return stats;
    }

    const auto start_enum = std::chrono::steady_clock::now();
    const BacktrackingVerification::Result result =
        verifier_.verify(query_graph, C_, limit);
    const auto end_enum = std::chrono::steady_clock::now();
    stats.T_enum_us = micros_since(start_enum, end_enum);
    stats.T_propagation_us = result.propagation_us;
    stats.T_adjacency_us = result.adjacency_us;
    stats.T_enumeration_us = result.enumeration_us;
    stats.C_after_propagation = result.C_after_propagation;
    stats.match_count = result.count;
    stats.early_stopped = result.early_stopped;
    stats.T_total_us = micros_since(start_total, end_enum);
    return stats;
}

}
