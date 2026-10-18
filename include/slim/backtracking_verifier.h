#pragma once

#include <slim/labeled_graph.h>
#include <slim/types.h>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace slim {

constexpr std::size_t MAX_QUERY_VERTICES = 256;

enum class VerifierBackend { Ive, Lftj, Veq };

class EnumerationEngine {
public:
    struct Result {
        std::size_t count = 0;
        bool early_stopped = false;
        std::uint64_t adjacency_us = 0;
        std::uint64_t enumeration_us = 0;
    };

    virtual ~EnumerationEngine() = default;

    EnumerationEngine(const EnumerationEngine&) = delete;
    EnumerationEngine& operator=(const EnumerationEngine&) = delete;

    virtual Result verify(const LabeledGraph& query_graph,
                          std::vector<std::vector<VertexId>>& candidates,
                          std::size_t limit) = 0;

protected:
    EnumerationEngine() = default;
};

class BacktrackingVerification {
public:
    struct Result {
        std::size_t count = 0;
        bool early_stopped = false;
        std::size_t C_after_propagation = 0;
        std::uint64_t propagation_us = 0;
        std::uint64_t adjacency_us = 0;
        std::uint64_t enumeration_us = 0;
    };

    explicit BacktrackingVerification(
        const LabeledGraph& data_graph,
        VerifierBackend backend = VerifierBackend::Ive);
    ~BacktrackingVerification();

    BacktrackingVerification(const BacktrackingVerification&) = delete;
    BacktrackingVerification& operator=(const BacktrackingVerification&) = delete;

    Result verify(const LabeledGraph& query_graph,
                  std::vector<std::vector<VertexId>>& C,
                  std::size_t limit);

private:
    void refine(const LabeledGraph& query_graph, std::vector<std::vector<VertexId>>& C);

    const LabeledGraph& data_graph_;
    std::vector<std::uint64_t> support_;
    std::vector<std::uint8_t> support_dirty_;
    std::vector<std::uint64_t> candidate_bits_;
    std::unique_ptr<EnumerationEngine> engine_;
};

}
