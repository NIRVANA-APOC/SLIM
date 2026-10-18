#include <slim/adaptive_filter.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace slim {
namespace {

void sort_vertex_ids(std::vector<VertexId>& ids, std::vector<VertexId>& scratch,
                     std::uint32_t max_id) {
    const std::size_t count = ids.size();
    if (count < 2) {
        return;
    }
    if (count < 256) {
        std::sort(ids.begin(), ids.end());
        return;
    }
    unsigned passes = 1;
    for (std::uint32_t range = max_id; range > 0xFFu; range >>= 8) {
        ++passes;
    }
    scratch.resize(count);
    std::array<std::uint32_t, 256> offset;
    std::vector<VertexId>* src = &ids;
    std::vector<VertexId>* dst = &scratch;
    for (unsigned pass = 0; pass < passes; ++pass) {
        const unsigned shift = 8u * pass;
        offset.fill(0);
        for (std::size_t i = 0; i < count; ++i) {
            ++offset[((*src)[i] >> shift) & 0xFFu];
        }
        std::uint32_t running = 0;
        for (std::uint32_t& bucket : offset) {
            const std::uint32_t size = bucket;
            bucket = running;
            running += size;
        }
        for (std::size_t i = 0; i < count; ++i) {
            const VertexId v = (*src)[i];
            (*dst)[offset[(v >> shift) & 0xFFu]++] = v;
        }
        std::swap(src, dst);
    }
    if (src != &ids) {
        ids.swap(scratch);
    }
}

}

void VertexHashSet::build(const std::vector<VertexId>& vertices) {
    std::size_t required = 8;
    const std::size_t target = vertices.size() * 2;
    while (required < target) {
        required <<= 1;
    }
    if (slots_.size() < required) {
        slots_.assign(required, kEmpty);
    } else {
        std::fill(slots_.begin(), slots_.end(), kEmpty);
    }
    mask_ = slots_.size() - 1;
    for (const VertexId vertex : vertices) {
        std::size_t slot =
            (static_cast<std::size_t>(vertex) * 2654435761u) & mask_;
        while (slots_[slot] != kEmpty) {
            slot = (slot + 1) & mask_;
        }
        slots_[slot] = vertex;
    }
}

bool VertexHashSet::contains(VertexId vertex) const {
    if (slots_.empty()) {
        return false;
    }
    std::size_t slot =
        (static_cast<std::size_t>(vertex) * 2654435761u) & mask_;
    while (true) {
        const VertexId key = slots_[slot];
        if (key == vertex) {
            return true;
        }
        if (key == kEmpty) {
            return false;
        }
        slot = (slot + 1) & mask_;
    }
}

AdaptiveSpectralFilter::AdaptiveSpectralFilter(const SlimIndex& index,
                                               const LabeledGraph& data_graph,
                                               SpectralCostModel cost_model)
    : index_(index),
      data_graph_(data_graph),
      cost_model_(cost_model) {}

std::uint32_t AdaptiveSpectralFilter::ell_of(double value, double tau) const {
    if (!(tau > 0.0) || !(value > 0.0)) {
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

LocalSpectralSignature AdaptiveSpectralFilter::compute_query_signature(
    const LabeledGraph& query_graph,
    VertexId u,
    KHopNeighborhood& neighborhood,
    SpectralEigenSolver* solver) const {
    const int k = index_.k();
    const std::vector<VertexId>& hood = neighborhood.extract(u, k);
    const LabelEncoder& encoder = index_.label_encoder();
    for (const VertexId w : hood) {
        if (!encoder.contains(query_graph.label(w))) {
            return LocalSpectralSignature();
        }
    }
    const std::size_t limit = index_.neighborhood_size_limit();
    if (limit > 0 && hood.size() > limit) {
        return LocalSpectralSignature();
    }
    const LabelSpectralOperator op(index_.alpha(), index_.label_encoder());
    return compute_local_spectral_signature(query_graph, op, k, u, neighborhood, &hood,
                                            solver);
}

void AdaptiveSpectralFilter::filter(
    const LabeledGraph& query_graph,
    const std::vector<LocalSpectralSignature>& query_signatures,
    std::vector<std::vector<VertexId>>& C,
    FilterStats* stats) {
    const std::size_t query_size = query_graph.num_vertices();
    if (query_signatures.size() != query_size) {
        throw std::runtime_error("query signature count mismatch");
    }
    C.resize(query_size);
    FilterStats local_stats;
    stats_ = stats != nullptr ? stats : &local_stats;
    *stats_ = FilterStats();
    for (VertexId u = 0; u < query_size; ++u) {
        adaptive_spectral_filter(query_graph, u, query_signatures[u], C[u]);
    }
    stats_ = nullptr;
}

void AdaptiveSpectralFilter::adaptive_spectral_filter(
    const LabeledGraph& query_graph,
    VertexId u,
    const LocalSpectralSignature& sigma_u,
    std::vector<VertexId>& C_u) {
    C_u.clear();
    C_.clear();
    C_next_.clear();
    bypass_.clear();
    lookups_.clear();
    lookup_used_.clear();
    x_j_.clear();

    const std::size_t m_size = sigma_u.dimension();
    const Label query_label = query_graph.label(u);
    const std::size_t query_degree = query_graph.degree(u);
    const LabelGroup* group = index_.find_group(query_label);
    if (group == nullptr) {
        return;
    }
    const std::uint32_t max_id =
        index_.num_vertices() > 0
            ? static_cast<std::uint32_t>(index_.num_vertices() - 1)
            : 0u;

    if (m_size == 0) {
        C_u.reserve(group->vertices.size());
        for (const VertexId v : group->vertices) {
            if (data_graph_.degree(v) >= query_degree) {
                C_u.push_back(v);
            }
        }
        sort_vertex_ids(C_u, radix_scratch_, max_id);
        if (stats_ != nullptr) {
            stats_->candidates += C_u.size();
        }
        return;
    }

    const std::uint32_t m = static_cast<std::uint32_t>(m_size);
    const SpectralSignatureStore& signatures = index_.signatures();
    C_.reserve(group->vertices.size());
    bypass_.reserve(group->vertices.size());
    for (const VertexId v : group->vertices) {
        if (data_graph_.degree(v) < query_degree) {
            continue;
        }
        if (signatures.dimension(v) == 0) {
            bypass_.push_back(v);
        } else {
            C_.push_back(v);
        }
    }

    const double tau = index_.tau();
    if (!C_.empty() && tau > 0.0) {
        const DominanceIndex& dominance = index_.dominance_index();
        lookups_.reserve(dominance.selected_ranks().size());
        for (const std::uint32_t rank : dominance.selected_ranks()) {
            if (rank == 0 || rank > m) {
                continue;
            }
            const double r_query = sigma_u.r_j(rank);
            const double shifted = std::max(0.0, r_query - kDominanceEpsilon);
            const std::uint32_t ell = ell_of(shifted, tau);
            lookups_.emplace_back();
            dominance.locate(rank, m, ell, lookups_.back());
        }
        lookup_used_.assign(lookups_.size(), 0);
        x_j_.assign(lookups_.size(), 0);
        std::size_t unused = lookups_.size();

        while (!C_.empty() && unused > 0) {
            const std::size_t c = C_.size();
            const std::size_t k_s =
                cost_model_.k_s == 0
                    ? c
                    : std::min<std::size_t>(
                          static_cast<std::size_t>(cost_model_.k_s), c);
            std::fill(x_j_.begin(), x_j_.end(), 0u);
            const auto count_hits = [&](VertexId v) {
                const std::size_t dim = signatures.dimension(v);
                if (dim < m) {
                    return;
                }
                const double* values = signatures.eigenvalues(v);
                for (std::size_t idx = 0; idx < lookups_.size(); ++idx) {
                    if (lookup_used_[idx]) {
                        continue;
                    }
                    const RankLookup& lookup = lookups_[idx];
                    const double r_value =
                        values[dim - static_cast<std::size_t>(lookup.rank)];
                    const std::uint32_t ell_v = ell_of(r_value, tau);
                    if (ell_v >= lookup.ell_u) {
                        ++x_j_[idx];
                    }
                }
            };
            if (k_s == c) {
                for (const VertexId v : C_) {
                    count_hits(v);
                }
            } else {
                for (std::size_t s = 0; s < k_s; ++s) {
                    rng_state_ ^= rng_state_ >> 12;
                    rng_state_ ^= rng_state_ << 25;
                    rng_state_ ^= rng_state_ >> 27;
                    const std::uint64_t random =
                        rng_state_ * 2685821657736338717ull;
                    const std::size_t pick =
                        static_cast<std::size_t>(random % c);
                    count_hits(C_[pick]);
                }
            }

            const double c_double = static_cast<double>(c);
            const double t_full = cost_model_.T_full(c_double, m);
            double best_next = std::numeric_limits<double>::infinity();
            std::size_t best_index = lookups_.size();
            for (std::size_t idx = 0; idx < lookups_.size(); ++idx) {
                if (lookup_used_[idx]) {
                    continue;
                }
                const RankLookup& lookup = lookups_[idx];
                const double q_hat =
                    c_double * static_cast<double>(x_j_[idx]) /
                    static_cast<double>(k_s);
                const double t_next =
                    cost_model_.T_idx(lookup.lookup_steps) +
                    cost_model_.T_int(c_double,
                                      static_cast<double>(lookup.s_j)) +
                    cost_model_.T_full_hat(q_hat, m);
                if (t_next < best_next) {
                    best_next = t_next;
                    best_index = idx;
                }
            }
            if (best_index == lookups_.size() || !(best_next < t_full)) {
                break;
            }
            lookup_used_[best_index] = 1;
            --unused;
            const RankLookup& probed = lookups_[best_index];
            hash_.build(C_);
            C_next_.clear();
            C_next_.reserve(
                std::min(C_.size(), static_cast<std::size_t>(probed.s_j)));
            for (const RankRange& range : probed.ranges) {
                const RankPair* entries = range.pairs;
                for (std::uint32_t i = 0; i < range.count; ++i) {
                    const VertexId v = entries[i].id;
                    if (hash_.contains(v)) {
                        C_next_.push_back(v);
                    }
                }
            }
            C_.swap(C_next_);
        }
    }

    C_u.reserve(C_.size() + bypass_.size());
    for (const VertexId v : C_) {
        if (stats_ != nullptr) {
            ++stats_->full_dominance_checks;
        }
        if (signatures.dominates(v, sigma_u)) {
            C_u.push_back(v);
        }
    }
    for (const VertexId v : bypass_) {
        C_u.push_back(v);
    }
    sort_vertex_ids(C_u, radix_scratch_, max_id);
    if (stats_ != nullptr) {
        stats_->candidates += C_u.size();
    }
}

}
