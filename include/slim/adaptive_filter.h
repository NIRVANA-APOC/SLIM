#pragma once

#include <slim/index.h>
#include <slim/labeled_graph.h>
#include <slim/spectral_operator.h>
#include <slim/spectral_signature.h>
#include <slim/types.h>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace slim {

struct SpectralCostModel {
    double t_a = 8.6339;
    double t_build = 1.7274;
    double t_probe = 3.6941;
    double t_f = 1.8111;
    std::uint32_t k_s = 738;

    double T_idx(double lookup_steps) const { return t_a * lookup_steps; }

    double T_int(double c, double s_j) const { return t_build * c + t_probe * s_j; }

    double T_full_hat(double q_hat, std::uint32_t m) const {
        return q_hat * static_cast<double>(m) * t_f;
    }

    double T_full(double c, std::uint32_t m) const {
        return c * static_cast<double>(m) * t_f;
    }
};

struct FilterStats {
    std::uint64_t full_dominance_checks = 0;
    std::size_t candidates = 0;
};

class VertexHashSet {
public:
    void build(const std::vector<VertexId>& vertices);

    bool contains(VertexId vertex) const;

private:
    static constexpr VertexId kEmpty = 0xFFFFFFFFu;
    std::vector<VertexId> slots_;
    std::size_t mask_ = 0;
};

class AdaptiveSpectralFilter {
public:
    AdaptiveSpectralFilter(const SlimIndex& index,
                           const LabeledGraph& data_graph,
                           SpectralCostModel cost_model = {});

    LocalSpectralSignature compute_query_signature(const LabeledGraph& query_graph,
                                                   VertexId u,
                                                   KHopNeighborhood& neighborhood,
                                                   SpectralEigenSolver* solver = nullptr) const;

    void filter(const LabeledGraph& query_graph,
                const std::vector<LocalSpectralSignature>& query_signatures,
                std::vector<std::vector<VertexId>>& C,
                FilterStats* stats = nullptr);

private:
    void adaptive_spectral_filter(const LabeledGraph& query_graph,
                                  VertexId u,
                                  const LocalSpectralSignature& sigma_u,
                                  std::vector<VertexId>& C_u);

    std::uint32_t discretize(double value, double tau) const;

    const SlimIndex& index_;
    const LabeledGraph& data_graph_;
    SpectralCostModel cost_model_;
    std::uint64_t rng_state_ = 0x9E3779B97F4A7C15ull;
    std::vector<RankLookup> lookups_;
    std::vector<std::uint8_t> lookup_used_;
    std::vector<std::uint32_t> rank_hits_;
    std::vector<VertexId> C_;
    std::vector<VertexId> C_next_;
    std::vector<VertexId> bypass_;
    VertexHashSet hash_;
    std::vector<VertexId> radix_scratch_;
    FilterStats* stats_ = nullptr;
};

}
