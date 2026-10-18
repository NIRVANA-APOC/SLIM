#ifndef SLIM_VERIFY_ENGINE_LFTJ_GRAPH_H
#define SLIM_VERIFY_ENGINE_LFTJ_GRAPH_H

// Vendored from the SubgraphMatching repository (SIGMOD 2020 "In-Memory
// Subgraph Matching: An In-Depth Study"; LFTJ / GQL / CECI / DPiso ...),
// https://github.com/RapidsAtHKUST/SubgraphMatching, MIT License,
// Copyright (c) 2021 Rapids @ HKUST. The license text is kept next to this
// file in LICENSE. See README.md for the per-file provenance and the full
// list of SLIM-side changes.
//
// Source: graph/graph.h + graph/graph.cpp and the `Edges` class of
// configuration/types.h (sha256 in README.md).
//
// Trimmed to the closure the LFTJ path needs: the CSR arrays and the
// accessors `BuildTable::buildTables`, `generateGQLQueryPlan` and
// `EvaluateQuery::LFTJ` call. Removed (not vendored):
// the file loaders (loadGraphFromFile, loadGraphFromFileCompressed,
// storeComparessedGraph), the reverse index, the k-core table, the NLF /
// label-offset structures (OPTIMIZED_LABELED_GRAPH), and all printing. Added:
// one in-memory builder, because SLIM already holds the graph as a CSR and the
// engine must not read files.

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace slim_lftj {
// configuration/types.h: `typedef unsigned int ui;` and the 32-bit vertex id.
// Everything upstream lives in the global namespace; the whole vendored copy is
// wrapped in slim_lftj so it can share a translation unit with IVE's and VEQ's
// globals (`Graph`, `Edges`, `ui`, `VertexID`, ... would otherwise collide).
using ui = unsigned int;
using VertexID = std::uint32_t;
using LabelID = ui;

// An undirected vertex-labelled graph in CSR, one row per vertex. Neighbour
// rows are sorted ascending: `checkEdgeExistence` binary-searches them.
class Graph {
public:
    Graph() = default;

    ~Graph() {
        delete[] offsets_;
        delete[] neighbors_;
        delete[] labels_;
    }

    Graph(const Graph&) = delete;
    Graph& operator=(const Graph&) = delete;

    // SLIM integration: fills the CSR from in-memory arrays instead of
    // upstream's `loadGraphFromFile`. `offsets` has `vertices_count + 1`
    // entries, `neighbors` holds both directions of every undirected edge
    // (ascending within each row), `labels` one entry per vertex.
    void build_from_csr(ui vertices_count, ui edges_count, ui labels_count, ui max_degree,
                        const std::vector<ui>& offsets,
                        const std::vector<VertexID>& neighbors,
                        const std::vector<LabelID>& labels) {
        vertices_count_ = vertices_count;
        edges_count_ = edges_count;
        labels_count_ = labels_count;
        max_degree_ = max_degree;

        offsets_ = new ui[offsets.size()];
        for (std::size_t i = 0; i < offsets.size(); ++i) {
            offsets_[i] = offsets[i];
        }
        neighbors_ = new VertexID[neighbors.size()];
        for (std::size_t i = 0; i < neighbors.size(); ++i) {
            neighbors_[i] = neighbors[i];
        }
        labels_ = new LabelID[labels.size()];
        for (std::size_t i = 0; i < labels.size(); ++i) {
            labels_[i] = labels[i];
        }
    }

    ui getVerticesCount() const { return vertices_count_; }

    ui getEdgesCount() const { return edges_count_; }

    ui getLabelsCount() const { return labels_count_; }

    ui getGraphMaxDegree() const { return max_degree_; }

    ui getVertexDegree(const VertexID id) const { return offsets_[id + 1] - offsets_[id]; }

    LabelID getVertexLabel(const VertexID id) const { return labels_[id]; }

    // N(id) as a pointer plus a count, the shape the vendored plan/enumeration
    // code loops over.
    const VertexID* getVertexNeighbors(const VertexID id, ui& count) const {
        count = offsets_[id + 1] - offsets_[id];
        return neighbors_ + offsets_[id];
    }

    // Upstream's label-free variant: search N(v) -- the higher degree endpoint
    // -- for u, the same swap and binary search as upstream. Rows are sorted
    // ascending. (SLIM integration: the neighbour count is cast to `int`
    // explicitly where upstream relies on the implicit conversion; no change
    // in behaviour.)
    bool checkEdgeExistence(VertexID u, VertexID v) const {
        if (getVertexDegree(u) < getVertexDegree(v)) {
            std::swap(u, v);
        }
        ui count = 0;
        const VertexID* neighbors = getVertexNeighbors(v, count);

        int begin = 0;
        int end = static_cast<int>(count) - 1;
        while (begin <= end) {
            const int mid = begin + ((end - begin) >> 1);
            if (neighbors[mid] == u) {
                return true;
            } else if (neighbors[mid] > u) {
                end = mid - 1;
            } else {
                begin = mid + 1;
            }
        }
        return false;
    }

private:
    ui vertices_count_ = 0;
    ui edges_count_ = 0;
    ui labels_count_ = 0;
    ui max_degree_ = 0;

    ui* offsets_ = nullptr;
    VertexID* neighbors_ = nullptr;
    LabelID* labels_ = nullptr;
};

// configuration/types.h: the edge table of one query edge's candidate
// intersections. `offset_` is the CSR row index (|C(u)| + 1 entries for the
// table keyed by u's candidates), `edge_` holds candidate *positions* in the
// other endpoint's candidate array. BuildTable allocates one per (u, u') pair
// of an edge in both directions; the destructor frees both arrays.
class Edges {
public:
    Edges() = default;

    ~Edges() {
        delete[] offset_;
        delete[] edge_;
    }

    Edges(const Edges&) = delete;
    Edges& operator=(const Edges&) = delete;

    ui* offset_ = nullptr;
    ui* edge_ = nullptr;
    ui vertex_count_ = 0;
    ui edge_count_ = 0;
    ui max_degree_ = 0;
};
}  // namespace slim_lftj

#endif  // SLIM_VERIFY_ENGINE_LFTJ_GRAPH_H
