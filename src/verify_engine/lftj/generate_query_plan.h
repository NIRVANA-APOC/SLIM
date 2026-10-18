#ifndef SLIM_VERIFY_ENGINE_LFTJ_GENERATE_QUERY_PLAN_H
#define SLIM_VERIFY_ENGINE_LFTJ_GENERATE_QUERY_PLAN_H

// Vendored from the SubgraphMatching repository (MIT License, Copyright (c)
// 2021 Rapids @ HKUST), https://github.com/RapidsAtHKUST/SubgraphMatching.
// Source: matching/GenerateQueryPlan.{h,cpp} (sha256 in README.md), trimmed to
// the GQL plan the SubgraphMatching LFTJ path is driven by. See README.md for
// the per-file provenance and the full list of SLIM-side changes.
//
// Paper: He & Singh, SIGMOD 2008, "Graphs-at-a-time: Query Language and Access
// Methods for Graph Databases", Algorithm 3's plan generation -- "select the
// vertex adjacent to the already selected set with the fewest candidates", the
// same rule SLIM's own minimum-candidate-first order uses (bench/reports/
// verify_pilot.md sec. 5.5 measured the two orders to be identical on the 12
// bottleneck queries).
//
// SLIM integration: upstream walks the greedy rule only, and reads
// `next_vertex` uninitialized as soon as no unvisited vertex is adjacent to the
// selected set -- i.e. for every query graph that is not connected, and for a
// query with an isolated vertex that is not the start vertex. The pilot
// measured a garbage order and a SIGSEGV on such queries (bench/reports/
// lftj_equivalence.md), so the greedy falls back to a fresh component root
// here.
//
// SLIM integration: upstream also produces a `pivot[u]` (the first earlier
// neighbour of u); LFTJ never reads it -- it is used by upstream's
// exploreGraph/exploreGraphQLStyle -- so the vendored copy does not compute it.

#include <vector>

#include "graph.h"

namespace slim_lftj {
class GenerateQueryPlan {
public:
    // Plan for the LFTJ enumeration. `candidates_count[u]` is |C(u)|.
    // Allocates `order` (caller owns it).
    static void generateGQLQueryPlan(const Graph* data_graph, const Graph* query_graph,
                                     ui* candidates_count, ui*& order) {
        std::vector<bool> visited_vertices(query_graph->getVerticesCount(), false);
        std::vector<bool> adjacent_vertices(query_graph->getVerticesCount(), false);
        order = new ui[query_graph->getVerticesCount()];

        const VertexID start_vertex = selectGQLStartVertex(query_graph, candidates_count);
        order[0] = start_vertex;
        updateValidVertices(query_graph, start_vertex, visited_vertices, adjacent_vertices);

        for (ui i = 1; i < query_graph->getVerticesCount(); ++i) {
            VertexID next_vertex = 0;
            ui min_value = data_graph->getVerticesCount() + 1;
            bool found = false;
            for (ui j = 0; j < query_graph->getVerticesCount(); ++j) {
                const VertexID cur_vertex = j;

                if (!visited_vertices[cur_vertex] && adjacent_vertices[cur_vertex]) {
                    if (candidates_count[cur_vertex] < min_value) {
                        min_value = candidates_count[cur_vertex];
                        next_vertex = cur_vertex;
                        found = true;
                    } else if (candidates_count[cur_vertex] == min_value &&
                               query_graph->getVertexDegree(cur_vertex) >
                                   query_graph->getVertexDegree(next_vertex)) {
                        next_vertex = cur_vertex;
                    }
                }
            }

            // SLIM integration: start a new connected component when the greedy
            // rule has nothing to extend (see the file header).
            if (!found) {
                next_vertex = selectGQLComponentRoot(query_graph, candidates_count,
                                                     visited_vertices);
            }

            updateValidVertices(query_graph, next_vertex, visited_vertices, adjacent_vertices);
            order[i] = next_vertex;
        }
    }

private:
    static VertexID selectGQLStartVertex(const Graph* query_graph, ui* candidates_count) {
        // Upstream tie handling: (1) degree, (2) label id.
        ui start_vertex = 0;

        for (ui i = 1; i < query_graph->getVerticesCount(); ++i) {
            const VertexID cur_vertex = i;

            if (candidates_count[cur_vertex] < candidates_count[start_vertex]) {
                start_vertex = cur_vertex;
            } else if (candidates_count[cur_vertex] == candidates_count[start_vertex] &&
                       query_graph->getVertexDegree(cur_vertex) >
                           query_graph->getVertexDegree(start_vertex)) {
                start_vertex = cur_vertex;
            }
        }

        return start_vertex;
    }

    // SLIM integration: root of the next connected component. Same key as
    // selectGQLStartVertex (fewest candidates, then higher degree, then smaller
    // vertex id) restricted to unvisited vertices, so the plan stays
    // deterministic for a fixed query.
    static VertexID selectGQLComponentRoot(const Graph* query_graph, ui* candidates_count,
                                           const std::vector<bool>& visited_vertices) {
        ui start_vertex = 0;
        bool has_start = false;

        for (ui i = 0; i < query_graph->getVerticesCount(); ++i) {
            if (visited_vertices[i]) {
                continue;
            }
            if (!has_start) {
                start_vertex = i;
                has_start = true;
                continue;
            }
            if (candidates_count[i] < candidates_count[start_vertex]) {
                start_vertex = i;
            } else if (candidates_count[i] == candidates_count[start_vertex] &&
                       query_graph->getVertexDegree(i) >
                           query_graph->getVertexDegree(start_vertex)) {
                start_vertex = i;
            }
        }

        return start_vertex;
    }

    static void updateValidVertices(const Graph* query_graph, VertexID query_vertex,
                                    std::vector<bool>& visited, std::vector<bool>& adjacent) {
        visited[query_vertex] = true;
        ui nbr_cnt = 0;
        const ui* nbrs = query_graph->getVertexNeighbors(query_vertex, nbr_cnt);

        for (ui i = 0; i < nbr_cnt; ++i) {
            adjacent[nbrs[i]] = true;
        }
    }
};
}  // namespace slim_lftj

#endif  // SLIM_VERIFY_ENGINE_LFTJ_GENERATE_QUERY_PLAN_H
