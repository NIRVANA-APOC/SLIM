#include <slim/labeled_graph.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace slim {

LabeledGraph::LabeledGraph(
    std::size_t num_vertices,
    const std::vector<std::pair<VertexId, VertexId>>& edges,
    const std::vector<Label>& labels)
    : num_vertices_(num_vertices), labels_(labels) {
    if (labels_.size() != num_vertices_) {
        throw std::runtime_error("label count does not match vertex count");
    }
    if (edges.size() >
        static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max()) / 2) {
        throw std::runtime_error("edge count exceeds CSR offset range");
    }

    std::vector<std::uint32_t> degrees(num_vertices_, 0);
    for (const auto& edge : edges) {
        const VertexId u = edge.first;
        const VertexId v = edge.second;
        if (u == v) {
            throw std::runtime_error("self-loop is not allowed: " + std::to_string(u));
        }
        if (u >= num_vertices_ || v >= num_vertices_) {
            throw std::runtime_error("edge endpoint is out of range");
        }
        ++degrees[u];
        ++degrees[v];
    }

    offsets_.assign(num_vertices_ + 1, 0);
    for (std::size_t u = 0; u < num_vertices_; ++u) {
        offsets_[u + 1] = offsets_[u] + degrees[u];
    }

    std::vector<VertexId> adjacency(edges.size() * 2);
    std::vector<std::uint32_t> cursor = offsets_;
    cursor.resize(num_vertices_);
    for (const auto& edge : edges) {
        const VertexId u = edge.first;
        const VertexId v = edge.second;
        adjacency[cursor[u]++] = v;
        adjacency[cursor[v]++] = u;
    }

    std::vector<std::uint32_t> compact_offsets(num_vertices_ + 1, 0);
    std::size_t write = 0;
    for (std::size_t u = 0; u < num_vertices_; ++u) {
        const std::uint32_t begin = offsets_[u];
        const std::uint32_t finish = offsets_[u + 1];
        auto first = adjacency.begin() + begin;
        const auto last = adjacency.begin() + finish;
        std::sort(first, last);
        const auto unique_last = std::unique(first, last);
        compact_offsets[u] = static_cast<std::uint32_t>(write);
        for (auto it = first; it != unique_last; ++it) {
            adjacency[write++] = *it;
        }
    }
    compact_offsets[num_vertices_] = static_cast<std::uint32_t>(write);
    adjacency.resize(write);
    offsets_ = std::move(compact_offsets);
    edges_ = std::move(adjacency);
}

const VertexId* LabeledGraph::neighbors(VertexId v, std::size_t& count) const {
    if (v >= num_vertices_) {
        throw std::runtime_error("vertex id out of range: " + std::to_string(v));
    }
    const std::size_t begin = offsets_[v];
    const std::size_t finish = offsets_[v + 1];
    count = finish - begin;
    if (edges_.empty()) {
        return nullptr;
    }
    return edges_.data() + begin;
}

std::size_t LabeledGraph::degree(VertexId v) const {
    if (v >= num_vertices_) {
        throw std::runtime_error("vertex id out of range: " + std::to_string(v));
    }
    return static_cast<std::size_t>(offsets_[v + 1] - offsets_[v]);
}

std::uint64_t graph_fingerprint(const LabeledGraph& graph) {
    std::uint64_t hash = 1469598103934665603ull;
    auto mix = [&hash](std::uint64_t value) {
        for (std::size_t i = 0; i < 8; ++i) {
            hash ^= (value >> (8 * i)) & 0xFFu;
            hash *= 1099511628211ull;
        }
    };
    mix(static_cast<std::uint64_t>(graph.num_vertices()));
    mix(static_cast<std::uint64_t>(graph.num_edges()));
    for (std::size_t i = 0; i < graph.num_vertices(); ++i) {
        const VertexId vertex = static_cast<VertexId>(i);
        std::size_t degree = 0;
        const VertexId* neighbors = graph.neighbors(vertex, degree);
        mix(static_cast<std::uint64_t>(graph.label(vertex)));
        mix(static_cast<std::uint64_t>(degree));
        for (std::size_t k = 0; k < degree; ++k) {
            mix(static_cast<std::uint64_t>(neighbors[k]));
        }
    }
    return hash;
}

Label LabeledGraph::label(VertexId v) const {
    if (v >= num_vertices_) {
        throw std::runtime_error("vertex id out of range: " + std::to_string(v));
    }
    return labels_[v];
}

}

