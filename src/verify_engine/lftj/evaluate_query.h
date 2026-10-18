#ifndef SLIM_VERIFY_ENGINE_LFTJ_EVALUATE_QUERY_H
#define SLIM_VERIFY_ENGINE_LFTJ_EVALUATE_QUERY_H

// Vendored from the SubgraphMatching repository (MIT License, Copyright (c)
// 2021 Rapids @ HKUST), https://github.com/RapidsAtHKUST/SubgraphMatching.
// Source: matching/EvaluateQuery.{h,cpp} (sha256 in README.md), trimmed to the
// LFTJ path and the helpers it calls. See README.md for the per-file
// provenance and the full list of SLIM-side changes.
//
// Paper: SIGMOD 2020 "In-Memory Subgraph Matching: An In-Depth Study",
// Section 3.3 (LFTJ: the worst-case optimal join over the edge-relation tables
// built by build_table.h).
//
// SLIM integration (see README.md for the full list):
//   * the plan's `pivot` output is gone, so `generateBN` is the 3-argument
//     overload (earlier neighbours only);
//   * `generateValidCandidateIndex` starts a new connected component (or an
//     isolated query vertex) from its full candidate list: upstream reads
//     `bn[depth][0]` unconditionally, which is out of range at a component
//     root. This mirrors the multi-component fix of the IVE backend;
//   * `allocateBuffer` gives its buffers `kAvx2Slack` extra elements, the slack
//     the AVX2 intersection of computesetintersection.h reads;
//   * `DISTRIBUTION` / `ENABLE_FAILING_SET` / `SPECTRUM` / `ENABLE_QFLITER`
//     variants and the other engines (exploreGraph, GQL, QSI, DPiso, CECI) are
//     not vendored;
//   * `output_limit_num` is `std::size_t` (upstream's `size_t`) and `0` would
//     stop after the first match, so the wrapper passes SIZE_MAX for "no limit".

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <limits>
#include <vector>

#include "computesetintersection.h"
#include "graph.h"

namespace slim_lftj {
class EvaluateQuery {
public:
    // LFTJ over the edge tables. `order` is the plan from
    // generate_query_plan.h, `edge_matrix` comes from BuildTable::buildTables.
    // Stops as soon as `output_limit_num` embeddings have been produced.
    // `call_count` counts the inner-loop extensions (upstream's accounting).
    static std::size_t LFTJ(const Graph* data_graph, const Graph* query_graph,
                            Edges*** edge_matrix, ui** candidates, ui* candidates_count,
                            ui* order, std::size_t output_limit_num, std::size_t& call_count);

private:
    static void generateBN(const Graph* query_graph, ui* order, ui**& bn, ui*& bn_count);
    static void allocateBuffer(const Graph* data_graph, const Graph* query_graph,
                               ui* candidates_count, ui*& idx, ui*& idx_count, ui*& embedding,
                               ui*& idx_embedding, ui*& temp_buffer, ui**& valid_candidate_idx,
                               bool*& visited_vertices);
    static void generateValidCandidateIndex(ui depth, ui* idx_embedding, ui* idx_count,
                                            ui** valid_candidate_index, Edges*** edge_matrix,
                                            ui** bn, ui* bn_cnt, ui* order, ui*& temp_buffer,
                                            ui* candidates_count);
    static void releaseBuffer(ui query_vertices_num, ui* idx, ui* idx_count, ui* embedding,
                              ui* idx_embedding, ui* temp_buffer, ui** valid_candidate_idx,
                              bool* visited_vertices, ui** bn, ui* bn_count);
};

inline std::size_t EvaluateQuery::LFTJ(const Graph* data_graph, const Graph* query_graph,
                                       Edges*** edge_matrix, ui** candidates, ui* candidates_count,
                                       ui* order, std::size_t output_limit_num, std::size_t& call_count) {
    // Generate bn.
    ui **bn;
    ui *bn_count;
    generateBN(query_graph, order, bn, bn_count);

    // Allocate the memory buffer.
    ui *idx;
    ui *idx_count;
    ui *embedding;
    ui *idx_embedding;
    ui *temp_buffer;
    ui **valid_candidate_idx;
    bool *visited_vertices;
    allocateBuffer(data_graph, query_graph, candidates_count, idx, idx_count, embedding, idx_embedding,
                   temp_buffer, valid_candidate_idx, visited_vertices);

    size_t embedding_cnt = 0;
    int cur_depth = 0;
    int max_depth = query_graph->getVerticesCount();
    VertexID start_vertex = order[0];

    idx[cur_depth] = 0;
    idx_count[cur_depth] = candidates_count[start_vertex];

    for (ui i = 0; i < idx_count[cur_depth]; ++i) {
        valid_candidate_idx[cur_depth][i] = i;
    }

    while (true) {
        while (idx[cur_depth] < idx_count[cur_depth]) {
            ui valid_idx = valid_candidate_idx[cur_depth][idx[cur_depth]];
            VertexID u = order[cur_depth];
            VertexID v = candidates[u][valid_idx];

            if (visited_vertices[v]) {
                idx[cur_depth] += 1;
                continue;
            }

            embedding[u] = v;
            idx_embedding[u] = valid_idx;
            visited_vertices[v] = true;
            idx[cur_depth] += 1;

            if (cur_depth == max_depth - 1) {
                embedding_cnt += 1;
                visited_vertices[v] = false;

                if (embedding_cnt >= output_limit_num) {
                    goto EXIT;
                }
            } else {
                call_count += 1;
                cur_depth += 1;

                idx[cur_depth] = 0;
                generateValidCandidateIndex(cur_depth, idx_embedding, idx_count,
                                            valid_candidate_idx, edge_matrix, bn,
                                            bn_count, order, temp_buffer, candidates_count);
            }
        }

        cur_depth -= 1;
        if (cur_depth < 0)
            break;
        else {
            VertexID u = order[cur_depth];
            visited_vertices[embedding[u]] = false;
        }
    }

    // Release the buffer.

    EXIT:
    releaseBuffer(max_depth, idx, idx_count, embedding, idx_embedding, temp_buffer, valid_candidate_idx,
                  visited_vertices,
                  bn, bn_count);

    return embedding_cnt;
}

inline void EvaluateQuery::generateBN(const Graph* query_graph, ui* order,
                                      ui**& bn, ui*& bn_count) {
    ui query_vertices_num = query_graph->getVerticesCount();
    bn_count = new ui[query_vertices_num];
    std::fill(bn_count, bn_count + query_vertices_num, 0);
    bn = new ui *[query_vertices_num];
    for (ui i = 0; i < query_vertices_num; ++i) {
        bn[i] = new ui[query_vertices_num];
    }

    std::vector<bool> visited_vertices(query_vertices_num, false);
    visited_vertices[order[0]] = true;
    for (ui i = 1; i < query_vertices_num; ++i) {
        VertexID vertex = order[i];

        ui nbrs_cnt;
        const ui *nbrs = query_graph->getVertexNeighbors(vertex, nbrs_cnt);
        for (ui j = 0; j < nbrs_cnt; ++j) {
            VertexID nbr = nbrs[j];

            if (visited_vertices[nbr]) {
                bn[i][bn_count[i]++] = nbr;
            }
        }

        visited_vertices[vertex] = true;
    }
}

inline void EvaluateQuery::allocateBuffer(const Graph* data_graph, const Graph* query_graph,
                                          ui* candidates_count, ui*& idx, ui*& idx_count, ui*& embedding, ui*& idx_embedding,
                                          ui*& temp_buffer, ui**& valid_candidate_idx, bool*& visited_vertices) {
    ui query_vertices_num = query_graph->getVerticesCount();
    ui data_vertices_num = data_graph->getVerticesCount();
    ui max_candidates_num = candidates_count[0];

    for (ui i = 1; i < query_vertices_num; ++i) {
        VertexID cur_vertex = i;
        ui cur_candidate_num = candidates_count[cur_vertex];

        if (cur_candidate_num > max_candidates_num) {
            max_candidates_num = cur_candidate_num;
        }
    }

    idx = new ui[query_vertices_num];
    idx_count = new ui[query_vertices_num];
    embedding = new ui[query_vertices_num];
    idx_embedding = new ui[query_vertices_num];
    visited_vertices = new bool[data_vertices_num];
    temp_buffer = new ui[max_candidates_num + kAvx2Slack];
    valid_candidate_idx = new ui *[query_vertices_num];
    for (ui i = 0; i < query_vertices_num; ++i) {
        valid_candidate_idx[i] = new ui[max_candidates_num + kAvx2Slack];
    }

    std::fill(visited_vertices, visited_vertices + data_vertices_num, false);
}

inline void EvaluateQuery::releaseBuffer(ui query_vertices_num, ui* idx,
                                         ui* idx_count, ui* embedding, ui* idx_embedding, ui* temp_buffer,
                                         ui** valid_candidate_idx, bool* visited_vertices, ui** bn, ui* bn_count) {
    delete[] idx;
    delete[] idx_count;
    delete[] embedding;
    delete[] idx_embedding;
    delete[] visited_vertices;
    delete[] bn_count;
    delete[] temp_buffer;
    for (ui i = 0; i < query_vertices_num; ++i) {
        delete[] valid_candidate_idx[i];
        delete[] bn[i];
    }

    delete[] valid_candidate_idx;
    delete[] bn;
}

inline void EvaluateQuery::generateValidCandidateIndex(ui depth, ui* idx_embedding,
                                                       ui* idx_count, ui** valid_candidate_index, Edges*** edge_matrix, ui** bn,
                                                       ui* bn_cnt, ui* order, ui*& temp_buffer, ui* candidates_count) {
    VertexID u = order[depth];

    // SLIM integration: a vertex with no earlier neighbour is the root of a
    // new connected component, or an isolated query vertex. Upstream reads
    // bn[depth][0] unconditionally, which is out of range for those; they
    // have no edge table to intersect, exactly like depth 0, so every index
    // of C(u) is a valid candidate index.
    if (bn_cnt[depth] == 0) {
        const ui count = candidates_count[u];
        for (ui i = 0; i < count; ++i) {
            valid_candidate_index[depth][i] = i;
        }
        idx_count[depth] = count;
        return;
    }

    VertexID previous_bn = bn[depth][0];
    ui previous_index_id = idx_embedding[previous_bn];
    ui valid_candidates_count = 0;

    Edges& previous_edge = *edge_matrix[previous_bn][u];

    valid_candidates_count = previous_edge.offset_[previous_index_id + 1] - previous_edge.offset_[previous_index_id];
    ui* previous_candidates = previous_edge.edge_ + previous_edge.offset_[previous_index_id];

    memcpy(valid_candidate_index[depth], previous_candidates, valid_candidates_count * sizeof(ui));

    ui temp_count;
    for (ui i = 1; i < bn_cnt[depth]; ++i) {
        VertexID current_bn = bn[depth][i];
        Edges& current_edge = *edge_matrix[current_bn][u];
        ui current_index_id = idx_embedding[current_bn];

        ui current_candidates_count = current_edge.offset_[current_index_id + 1] - current_edge.offset_[current_index_id];
        ui* current_candidates = current_edge.edge_ + current_edge.offset_[current_index_id];

        ComputeSetIntersection::ComputeCandidates(current_candidates, current_candidates_count, valid_candidate_index[depth], valid_candidates_count,
                        temp_buffer, temp_count);

        std::swap(temp_buffer, valid_candidate_index[depth]);
        valid_candidates_count = temp_count;
    }

    idx_count[depth] = valid_candidates_count;
}
}  // namespace slim_lftj

#endif  // SLIM_VERIFY_ENGINE_LFTJ_EVALUATE_QUERY_H
