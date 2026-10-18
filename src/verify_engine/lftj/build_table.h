#ifndef SLIM_VERIFY_ENGINE_LFTJ_BUILD_TABLE_H
#define SLIM_VERIFY_ENGINE_LFTJ_BUILD_TABLE_H

// Vendored from the SubgraphMatching repository (MIT License, Copyright (c)
// 2021 Rapids @ HKUST), https://github.com/RapidsAtHKUST/SubgraphMatching.
// Source: matching/BuildTable.{h,cpp} (sha256 in README.md), trimmed to the one
// entry point the LFTJ path calls. See README.md for the per-file provenance
// and the full list of SLIM-side changes.
//
// Paper: the edge-relation tables C(u, u') of SIGMOD 2020 "In-Memory Subgraph
// Matching: An In-Depth Study" (Section 3.3): for every query edge (u, u') a
// CSR table keyed by the candidates of one endpoint holding the positions of
// the adjacent candidates of the other endpoint. LFTJ's downward candidate
// index intersection reads them.
//
// SLIM integration (see README.md):
//   * the two per-call `flag` arrays are freed before returning. Upstream never
//     frees them -- it is written for one query per process -- so an online
//     process answering many queries would leak 2 * |V| ui per query;
//   * every `edge_` array gets `kAvx2Slack` extra elements. The AVX2 set
//     intersection of computesetintersection.h loads full 8-element vectors and
//     reads up to 7 elements past the logical end of an input slice, which is
//     out of bounds when the slice ends the allocation (ASan: heap overflow on
//     dblp).

#include <algorithm>
#include <vector>

#include "computesetintersection.h"
#include "graph.h"

namespace slim_lftj {
class BuildTable {
public:
    // Allocates `edge_matrix[u][u']` for every query edge (u, u') -- both
    // directions, +1 element per candidate list for the CSR row index -- and
    // leaves the rest NULL. `candidates[u]` must be ascending and free of
    // duplicates: `edge_` holds positions in those arrays and the intersection
    // in evaluate_query.h merges them as sorted lists.
    static void buildTables(const Graph* data_graph, const Graph* query_graph,
                            ui** candidates, ui* candidates_count,
                            Edges*** edge_matrix) {
            ui query_vertices_num = query_graph->getVerticesCount();
            ui* flag = new ui[data_graph->getVerticesCount()];
            ui* updated_flag = new ui[data_graph->getVerticesCount()];
            std::fill(flag, flag + data_graph->getVerticesCount(), 0);

            for (ui i = 0; i < query_vertices_num; ++i) {
                for (ui j = 0; j < query_vertices_num; ++j) {
                    edge_matrix[i][j] = NULL;
                }
            }

            std::vector<VertexID> build_table_order(query_vertices_num);
            for (ui i = 0; i < query_vertices_num; ++i) {
                build_table_order[i] = i;
            }

            std::sort(build_table_order.begin(), build_table_order.end(), [query_graph](VertexID l, VertexID r) {
                if (query_graph->getVertexDegree(l) == query_graph->getVertexDegree(r)) {
                    return l < r;
                }
                return query_graph->getVertexDegree(l) > query_graph->getVertexDegree(r);
            });

            std::vector<ui> temp_edges(data_graph->getEdgesCount() * 2);

            for (auto u : build_table_order) {
                ui u_nbrs_count;
                const VertexID* u_nbrs = query_graph->getVertexNeighbors(u, u_nbrs_count);

                ui updated_flag_count = 0;

                for (ui i = 0; i < u_nbrs_count; ++i) {
                    VertexID u_nbr = u_nbrs[i];

                    if (edge_matrix[u][u_nbr] != NULL)
                        continue;

                    if (updated_flag_count == 0) {
                        for (ui j = 0; j < candidates_count[u]; ++j) {
                            VertexID v = candidates[u][j];
                            flag[v] = j + 1;
                            updated_flag[updated_flag_count++] = v;
                        }
                    }

                    edge_matrix[u_nbr][u] = new Edges;
                    edge_matrix[u_nbr][u]->vertex_count_ = candidates_count[u_nbr];
                    edge_matrix[u_nbr][u]->offset_ = new ui[candidates_count[u_nbr] + 1];

                    edge_matrix[u][u_nbr] = new Edges;
                    edge_matrix[u][u_nbr]->vertex_count_ = candidates_count[u];
                    edge_matrix[u][u_nbr]->offset_ = new ui[candidates_count[u] + 1];
                    std::fill(edge_matrix[u][u_nbr]->offset_, edge_matrix[u][u_nbr]->offset_ + candidates_count[u] + 1, 0);

                    ui local_edge_count = 0;
                    ui local_max_degree = 0;

                    for (ui j = 0; j < candidates_count[u_nbr]; ++j) {
                        VertexID v = candidates[u_nbr][j];
                        edge_matrix[u_nbr][u]->offset_[j] = local_edge_count;

                        ui v_nbrs_count;
                        const VertexID* v_nbrs = data_graph->getVertexNeighbors(v, v_nbrs_count);

                        ui local_degree = 0;

                        for (ui k = 0; k < v_nbrs_count; ++k) {
                            VertexID v_nbr = v_nbrs[k];

                            if (flag[v_nbr] != 0) {
                                ui position = flag[v_nbr] - 1;
                                temp_edges[local_edge_count++] = position;
                                edge_matrix[u][u_nbr]->offset_[position + 1] += 1;
                                local_degree += 1;
                            }
                        }

                        if (local_degree > local_max_degree) {
                            local_max_degree = local_degree;
                        }
                    }

                    edge_matrix[u_nbr][u]->offset_[candidates_count[u_nbr]] = local_edge_count;
                    edge_matrix[u_nbr][u]->max_degree_ = local_max_degree;
                    edge_matrix[u_nbr][u]->edge_count_ = local_edge_count;
                    edge_matrix[u_nbr][u]->edge_ = new ui[local_edge_count + kAvx2Slack];
                    std::copy(temp_edges.begin(), temp_edges.begin() + local_edge_count, edge_matrix[u_nbr][u]->edge_);

                    edge_matrix[u][u_nbr]->edge_count_ = local_edge_count;
                    edge_matrix[u][u_nbr]->edge_ = new ui[local_edge_count + kAvx2Slack];

                    local_max_degree = 0;
                    for (ui j = 1; j <= candidates_count[u]; ++j) {
                        if (edge_matrix[u][u_nbr]->offset_[j] > local_max_degree) {
                            local_max_degree = edge_matrix[u][u_nbr]->offset_[j];
                        }
                        edge_matrix[u][u_nbr]->offset_[j] += edge_matrix[u][u_nbr]->offset_[j - 1];
                    }

                    edge_matrix[u][u_nbr]->max_degree_ = local_max_degree;

                    for (ui j = 0; j < candidates_count[u_nbr]; ++j) {
                        ui begin = j;
                        for (ui k = edge_matrix[u_nbr][u]->offset_[begin]; k < edge_matrix[u_nbr][u]->offset_[begin + 1]; ++k) {
                            ui end = edge_matrix[u_nbr][u]->edge_[k];

                            edge_matrix[u][u_nbr]->edge_[edge_matrix[u][u_nbr]->offset_[end]++] = begin;
                        }
                    }

                    for (ui j = candidates_count[u]; j >= 1; --j) {
                        edge_matrix[u][u_nbr]->offset_[j] = edge_matrix[u][u_nbr]->offset_[j - 1];
                    }
                    edge_matrix[u][u_nbr]->offset_[0] = 0;
                }

                for (ui i = 0; i < updated_flag_count; ++i) {
                    VertexID v = updated_flag[i];
                    flag[v] = 0;
                }
            }

            // SLIM integration: upstream never frees these two |V|-sized arrays (it
            // is written for one query per process); an online process answering
            // many queries would leak 2 * |V| ui per query.
            delete[] flag;
            delete[] updated_flag;
    }
};
}  // namespace slim_lftj

#endif  // SLIM_VERIFY_ENGINE_LFTJ_BUILD_TABLE_H
