#ifndef SRC_VEQ_H
#define SRC_VEQ_H

// Vendored from VEQ (source tree gpm/external/VEQ; the official repository
// github.com/SNUCSE-CTA/VEQ publishes prebuilt binaries only). The upstream project
// ships no LICENSE file, so this copy is for local research use only. Original
// comments are kept; SLIM-side changes are marked "SLIM integration:".
//
// SLIM integration changes in this file:
//   * dropped #include "graph/graph.h" (that is the upstream framework's own graph
//     IO library, which SLIM does not vendor: the graph comes from
//     slim::LabeledGraph);
//   * the entry signatures changed from "graph file path + mpz_t counter" to
//     "in-memory graph + injected candidate sets" (the file IO / CLI path is gone,
//     definitions live in veq_entry.h).

#include <slim/labeled_graph.h>

#include <unordered_map>

#include "include/run.h"

namespace VEQ {
/// @brief one-time data-side initialization: build the graph, preprocess it, and
/// allocate the data-side work arrays
/// @param graph SLIM's parsed data graph (vertex ids are VEQ's data vertex ids)
/// @param label_ids injective map from the file's labels to dense label ids
///        (the result of BuildLabelIndex)
void init_veq_data(const slim::LabeledGraph& graph,
                   const std::unordered_map<int, int>& label_ids);

/// @brief one query: inject C(u) -> build the DAG / adjacency lists -> enumerate
/// @param query the query's VEQ graph (labels mapped through the same table)
/// @param candidate_sets injected C(u), indexed by query vertex id, ascending and
///        duplicate-free
/// @param candidate_sizes the length of each candidate set above
/// @param limit match limit, 0 means no limit
/// @param self_refinement keep VEQ's own filters (default false: enumerate only)
/// @param embedding_cnt output: the match count of this query
/// @param time_total output: total query time in nanoseconds
/// @return whether the engine stopped on its internal time limit (SLIM sets none,
///         so this is always false)
bool run_veq_query(Graph* query, const int* const* candidate_sets,
                   const int* candidate_sizes, std::uint64_t limit,
                   bool self_refinement, long long& embedding_cnt,
                   int64_t& time_total);

/// @brief release one query's engine structures (Deallocate plus the query graph)
void dispose_veq_query(Graph* query);

/// @brief release the data-side one-time tables and the data graph
void dispose_veq_data();
}  // namespace VEQ

#endif  // SRC_VEQ_H
