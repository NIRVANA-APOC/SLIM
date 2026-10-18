#include <slim/rank_selection.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace slim {
namespace {

constexpr double kNormalizationEps = 1e-12;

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

struct JointCell {
    std::uint32_t stratum = 0;
    std::uint32_t first = 0;
    std::uint32_t second = 0;
};

bool joint_less(const JointCell& a, const JointCell& b) {
    if (a.stratum != b.stratum) {
        return a.stratum < b.stratum;
    }
    if (a.first != b.first) {
        return a.first < b.first;
    }
    return a.second < b.second;
}

bool joint_equal(const JointCell& a, const JointCell& b) {
    return a.stratum == b.stratum && a.first == b.first && a.second == b.second;
}

}

DataAdaptiveRankSelector::DataAdaptiveRankSelector(const SpectralSignatureStore& signatures,
                                                   double tau,
                                                   double budget_entries)
    : signatures_(signatures),
      tau_(tau),
      budget_entries_(budget_entries),
      num_vertices_(signatures.num_vertices()) {
    dimensions_.resize(num_vertices_);
    for (std::size_t i = 0; i < num_vertices_; ++i) {
        const std::uint32_t dimension =
            static_cast<std::uint32_t>(signatures_.dimension(static_cast<VertexId>(i)));
        dimensions_[i] = dimension;
        if (dimension > max_rank_) {
            max_rank_ = dimension;
        }
    }
    order_.resize(num_vertices_);
    for (std::size_t i = 0; i < num_vertices_; ++i) {
        order_[i] = static_cast<VertexId>(i);
    }
    std::sort(order_.begin(), order_.end(), [this](VertexId a, VertexId b) {
        if (dimensions_[a] != dimensions_[b]) {
            return dimensions_[a] > dimensions_[b];
        }
        return a < b;
    });

    c_.assign(static_cast<std::size_t>(max_rank_) + 1, 0);
    std::vector<std::uint64_t> histogram(static_cast<std::size_t>(max_rank_) + 1, 0);
    for (std::size_t i = 0; i < num_vertices_; ++i) {
        ++histogram[dimensions_[i]];
    }
    std::uint64_t running = 0;
    for (std::uint32_t dimension = max_rank_; dimension >= 1; --dimension) {
        running += histogram[dimension];
        c_[dimension] = running;
    }

    H_.assign(c_.size(), 0.0);
    D_.assign(c_.size(), 0.0);
    num_strata_ = max_rank_ == 0 ? 0 : stratum_of_dimension(max_rank_) + 1;
    for (std::uint32_t rank = 1; rank <= max_rank_; ++rank) {
        const std::uint64_t count = c_[rank];
        if (count <= 1) {
            continue;
        }
        const double entropy =
            conditional_entropy(rank, static_cast<std::size_t>(count));
        H_[rank] = entropy;
        D_[rank] = entropy > 0.0
                       ? entropy / std::log(static_cast<double>(count))
                       : 0.0;
    }
}

std::uint32_t DataAdaptiveRankSelector::stratum_of_dimension(
    std::uint32_t dimension) const {
    std::uint32_t z = 0;
    std::uint32_t value = dimension;
    while (value > 1) {
        value >>= 1;
        ++z;
    }
    return z;
}

std::uint32_t DataAdaptiveRankSelector::ell_of(VertexId vertex,
                                               std::uint32_t rank) const {
    return discretized_rank_value(signatures_.upper_tail(vertex, rank), tau_);
}

double DataAdaptiveRankSelector::conditional_entropy(std::uint32_t rank,
                                                     std::size_t limit) const {
    if (limit < 2 || limit > num_vertices_ || rank == 0 || rank > max_rank_) {
        return 0.0;
    }
    std::vector<std::uint64_t> cells;
    cells.reserve(limit);
    std::vector<std::uint64_t> row_sums(num_strata_, 0);
    for (std::size_t i = 0; i < limit; ++i) {
        const VertexId vertex = order_[i];
        const std::uint32_t z = stratum_of_dimension(dimensions_[vertex]);
        const std::uint32_t ell = ell_of(vertex, rank);
        cells.push_back((static_cast<std::uint64_t>(z) << 32) |
                        static_cast<std::uint64_t>(ell));
        ++row_sums[z];
    }
    std::sort(cells.begin(), cells.end());
    double sum = 0.0;
    for (std::size_t begin = 0; begin < cells.size();) {
        std::size_t end = begin + 1;
        while (end < cells.size() && cells[end] == cells[begin]) {
            ++end;
        }
        const std::uint64_t count = static_cast<std::uint64_t>(end - begin);
        const std::uint32_t z = static_cast<std::uint32_t>(cells[begin] >> 32);
        const std::uint64_t row = row_sums[z];
        sum += static_cast<double>(count) *
               std::log(static_cast<double>(row) / static_cast<double>(count));
        begin = end;
    }
    return sum / static_cast<double>(limit);
}

double DataAdaptiveRankSelector::conditional_mutual_information(
    std::uint32_t rank_i, std::uint32_t rank_j) const {
    if (rank_i == 0 || rank_j == 0 || rank_i > max_rank_ || rank_j > max_rank_ ||
        num_vertices_ == 0) {
        return 0.0;
    }
    const std::uint32_t top = std::max(rank_i, rank_j);
    const std::size_t limit = static_cast<std::size_t>(c_[top]);
    if (limit < 2) {
        return 0.0;
    }
    std::vector<std::uint64_t> keys_i;
    std::vector<std::uint64_t> keys_j;
    std::vector<JointCell> joints;
    keys_i.reserve(limit);
    keys_j.reserve(limit);
    joints.reserve(limit);
    std::vector<std::uint64_t> row_sums(num_strata_, 0);
    for (std::size_t i = 0; i < limit; ++i) {
        const VertexId vertex = order_[i];
        const std::uint32_t z = stratum_of_dimension(dimensions_[vertex]);
        const std::uint32_t ell_i = ell_of(vertex, rank_i);
        const std::uint32_t ell_j = ell_of(vertex, rank_j);
        keys_i.push_back((static_cast<std::uint64_t>(z) << 32) |
                         static_cast<std::uint64_t>(ell_i));
        keys_j.push_back((static_cast<std::uint64_t>(z) << 32) |
                         static_cast<std::uint64_t>(ell_j));
        joints.push_back({z, ell_i, ell_j});
        ++row_sums[z];
    }
    const double n = static_cast<double>(limit);
    const auto entropy_of = [&row_sums, n](std::vector<std::uint64_t>& keys) {
        std::sort(keys.begin(), keys.end());
        double sum = 0.0;
        for (std::size_t begin = 0; begin < keys.size();) {
            std::size_t end = begin + 1;
            while (end < keys.size() && keys[end] == keys[begin]) {
                ++end;
            }
            const std::uint64_t count = static_cast<std::uint64_t>(end - begin);
            const std::uint32_t z = static_cast<std::uint32_t>(keys[begin] >> 32);
            const std::uint64_t row = row_sums[z];
            sum += static_cast<double>(count) *
                   std::log(static_cast<double>(row) / static_cast<double>(count));
            begin = end;
        }
        return sum / n;
    };
    const double entropy_i = entropy_of(keys_i);
    const double entropy_j = entropy_of(keys_j);
    std::sort(joints.begin(), joints.end(), joint_less);
    double joint_sum = 0.0;
    for (std::size_t begin = 0; begin < joints.size();) {
        std::size_t end = begin + 1;
        while (end < joints.size() &&
               joint_equal(joints[end], joints[begin])) {
            ++end;
        }
        const std::uint64_t count = static_cast<std::uint64_t>(end - begin);
        const std::uint64_t row = row_sums[joints[begin].stratum];
        joint_sum += static_cast<double>(count) *
                     std::log(static_cast<double>(row) / static_cast<double>(count));
        begin = end;
    }
    const double joint_entropy = joint_sum / n;
    const double mutual = entropy_i + entropy_j - joint_entropy;
    const double denominator =
        std::sqrt(std::max(0.0, entropy_i) * std::max(0.0, entropy_j));
    if (!(denominator > kNormalizationEps)) {
        return 0.0;
    }
    const double nmi = mutual / denominator;
    if (!(nmi > 0.0)) {
        return 0.0;
    }
    return nmi > 1.0 ? 1.0 : nmi;
}

double DataAdaptiveRankSelector::NMI_ij(std::uint32_t i,
                                        std::uint32_t j) const {
    if (i == 0 || j == 0 || i > max_rank_ || j > max_rank_) {
        return 0.0;
    }
    const std::uint32_t low = std::min(i, j);
    const std::uint32_t high = std::max(i, j);
    const std::uint64_t key =
        (static_cast<std::uint64_t>(low) << 32) | static_cast<std::uint64_t>(high);
    const auto it = nmi_cache_.find(key);
    if (it != nmi_cache_.end()) {
        return it->second;
    }
    const double value = conditional_mutual_information(low, high);
    nmi_cache_.emplace(key, value);
    return value;
}

double DataAdaptiveRankSelector::Delta(std::uint32_t j,
                                       const std::vector<std::uint32_t>& R) const {
    if (j == 0 || j > max_rank_ || num_vertices_ == 0) {
        return 0.0;
    }
    const std::uint64_t count = c_[j];
    if (count <= 1 || !(D_[j] > 0.0)) {
        return 0.0;
    }
    double max_nmi = 0.0;
    for (const std::uint32_t chosen : R) {
        const double value = NMI_ij(chosen, j);
        if (value > max_nmi) {
            max_nmi = value;
        }
    }
    double diversity = 1.0 - max_nmi;
    if (diversity < 0.0) {
        diversity = 0.0;
    }
    return (static_cast<double>(count) / static_cast<double>(num_vertices_)) *
           D_[j] * diversity;
}

std::uint64_t DataAdaptiveRankSelector::Space(
    const std::vector<std::uint32_t>& R) const {
    std::uint64_t total = 0;
    for (const std::uint32_t rank : R) {
        if (rank <= max_rank_) {
            total += c_[rank];
        }
    }
    return total;
}

std::vector<std::uint32_t> DataAdaptiveRankSelector::select_ranks() const {
    std::vector<std::uint32_t> selected;
    if (num_vertices_ == 0 || max_rank_ == 0) {
        return selected;
    }
    std::vector<std::uint8_t> chosen(static_cast<std::size_t>(max_rank_) + 1, 0);
    std::uint64_t space = 0;
    for (;;) {
        std::uint32_t best_rank = 0;
        double best_delta = 0.0;
        for (std::uint32_t rank = 1; rank <= max_rank_; ++rank) {
            if (chosen[rank] != 0) {
                continue;
            }
            const double projected =
                static_cast<double>(space) + static_cast<double>(c_[rank]);
            if (!(projected <= budget_entries_)) {
                continue;
            }
            const double delta = Delta(rank, selected);
            if (!(delta > 0.0)) {
                continue;
            }
            if (best_rank == 0 || delta > best_delta) {
                best_rank = rank;
                best_delta = delta;
            }
        }
        if (best_rank == 0) {
            break;
        }
        chosen[best_rank] = 1;
        selected.push_back(best_rank);
        space += c_[best_rank];
    }
    std::sort(selected.begin(), selected.end());
    return selected;
}

}
