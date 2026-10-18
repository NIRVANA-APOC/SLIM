#pragma once

#include <slim/spectral_signature.h>
#include <slim/types.h>

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace slim {

class DataAdaptiveRankSelector {
public:
    DataAdaptiveRankSelector(const SpectralSignatureStore& signatures,
                             double tau,
                             double budget_entries);

    std::uint32_t max_rank() const { return max_rank_; }

    std::uint64_t c_j(std::uint32_t j) const { return c_[j]; }

    double H_j(std::uint32_t j) const { return H_[j]; }

    double D_j(std::uint32_t j) const { return D_[j]; }

    double NMI_ij(std::uint32_t i, std::uint32_t j) const;

    double Delta(std::uint32_t j, const std::vector<std::uint32_t>& R) const;

    std::uint64_t Space(const std::vector<std::uint32_t>& R) const;

    std::vector<std::uint32_t> select_ranks() const;

private:
    double conditional_entropy(std::uint32_t rank, std::size_t limit) const;

    double conditional_mutual_information(std::uint32_t rank_i,
                                          std::uint32_t rank_j) const;

    std::uint32_t ell_of(VertexId vertex, std::uint32_t rank) const;

    std::uint32_t stratum_of_dimension(std::uint32_t dimension) const;

    const SpectralSignatureStore& signatures_;
    double tau_ = 0.0;
    double budget_entries_ = 0.0;
    std::size_t num_vertices_ = 0;
    std::uint32_t max_rank_ = 0;
    std::vector<std::uint32_t> dimensions_;
    std::vector<VertexId> order_;
    std::vector<std::uint64_t> c_;
    std::vector<double> H_;
    std::vector<double> D_;
    std::uint32_t num_strata_ = 0;
    mutable std::unordered_map<std::uint64_t, double> nmi_cache_;
};

}
