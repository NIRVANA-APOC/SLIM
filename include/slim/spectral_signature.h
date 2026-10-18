#pragma once

#include <slim/types.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace slim {

constexpr double kDominanceEpsilon = 1e-6;

struct LocalSpectralSignature {
    std::vector<double> eigenvalues;

    std::size_t dimension() const { return eigenvalues.size(); }

    double lambda_max() const { return eigenvalues.empty() ? 0.0 : eigenvalues.back(); }

    double upper_tail(std::uint32_t j) const {
        return eigenvalues[eigenvalues.size() - static_cast<std::size_t>(j)];
    }

};

class SpectralSignatureStore {
public:
    SpectralSignatureStore() = default;

    SpectralSignatureStore(std::vector<double> values, std::vector<std::uint32_t> offsets)
        : values_(std::move(values)), offsets_(std::move(offsets)) {}

    std::size_t num_vertices() const {
        return offsets_.empty() ? 0 : offsets_.size() - 1;
    }

    std::size_t dimension(VertexId v) const {
        return static_cast<std::size_t>(offsets_[v + 1] - offsets_[v]);
    }

    double upper_tail(VertexId v, std::uint32_t j) const {
        return values_[offsets_[v + 1] - static_cast<std::uint32_t>(j)];
    }

    const double* eigenvalues(VertexId v) const {
        return values_.data() + offsets_[v];
    }

    bool dominates(VertexId v, const LocalSpectralSignature& query) const {
        const std::size_t n = dimension(v);
        const std::size_t m = query.eigenvalues.size();
        if (m > n) {
            return false;
        }
        for (std::uint32_t j = 1; j <= m; ++j) {
            if (query.upper_tail(j) > upper_tail(v, j) + kDominanceEpsilon) {
                return false;
            }
        }
        return true;
    }

    const std::vector<double>& values() const { return values_; }

    const std::vector<std::uint32_t>& offsets() const { return offsets_; }

private:
    std::vector<double> values_;
    std::vector<std::uint32_t> offsets_;
};


}
