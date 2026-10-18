#pragma once

#include <slim/types.h>

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace slim {

class LabeledGraph {
public:
    LabeledGraph() = default;

    LabeledGraph(std::size_t num_vertices,
                 const std::vector<std::pair<VertexId, VertexId>>& edges,
                 const std::vector<Label>& labels);

    std::size_t num_vertices() const { return num_vertices_; }

    std::size_t num_edges() const { return edges_.size() / 2; }

    const VertexId* neighbors(VertexId v, std::size_t& count) const;

    std::size_t degree(VertexId v) const;

    Label label(VertexId v) const;

private:
    std::size_t num_vertices_ = 0;
    std::vector<std::uint32_t> offsets_;
    std::vector<VertexId> edges_;
    std::vector<Label> labels_;
};

LabeledGraph read_graph(const std::string& path);

std::uint64_t graph_fingerprint(const LabeledGraph& graph);

}
