#pragma once

#include <slim/adaptive_filter.h>
#include <slim/backtracking_verifier.h>
#include <slim/index.h>
#include <slim/labeled_graph.h>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace slim {

struct QueryStats {
    std::uint64_t T_sig_us = 0;
    std::uint64_t T_filter_us = 0;
    std::uint64_t T_enum_us = 0;
    std::uint64_t T_propagation_us = 0;
    std::uint64_t T_adjacency_us = 0;
    std::uint64_t T_enumeration_us = 0;
    std::uint64_t T_total_us = 0;
    std::size_t C_after_filter = 0;
    std::size_t C_after_propagation = 0;
    std::size_t match_count = 0;
    bool early_stopped = false;
    std::uint64_t full_dominance_checks = 0;
};

class SlimMatcher {
public:
    SlimMatcher(const SlimIndex& index, const LabeledGraph& data_graph,
                VerifierBackend backend = VerifierBackend::Ive);

    QueryStats match(const LabeledGraph& query_graph, std::size_t limit);

private:
    const SlimIndex& index_;
    const LabeledGraph& data_graph_;
    AdaptiveSpectralFilter filter_;
    BacktrackingVerification verifier_;
    std::vector<LocalSpectralSignature> query_signatures_;
    std::vector<std::vector<VertexId>> C_;
    SpectralEigenSolver solver_;
};

}
