#ifndef VEQ_ENTRY_H
#define VEQ_ENTRY_H

// Vendored from VEQ (source tree gpm/external/VEQ). The upstream project ships no
// LICENSE file, so this copy is for local research use only. SLIM-side changes are
// marked "SLIM integration:".
//
// SLIM integration: this file replaces upstream veq.cpp. Upstream's entry points
//   init_veq(d_graph_file, time_limit) / src_veq(q_graph_file, embedding_cnt, ...)
// both read graph files and link the framework's own Graph library; SLIM's
// BacktrackingVerification already holds an in-memory slim::LabeledGraph, so the entry
// points become:
//   * init_veq_data(G, table) -- build the data graph and the engine's tables
//     straight from slim::LabeledGraph;
//   * run_veq_query(Q, C)     -- inject C(u), then run build + enumerate + count.
// The file IO / CLI path (the three Read*Format readers, writeAnswer, main) is gone.
//
// Why a .h and not a .cpp: the engine defines a batch of namespace-scope globals in
// namespace VEQ (candSpace, element, nMatch, DAG_*, ...) that must be instantiated
// exactly once per process (the same rule as the vendored IVE). This file therefore
// rides along with veq_engine.h into the single TU src/backtracking_verifier.cpp.
// SLIM's CMakeLists compiles only the listed src/*.cpp files, so a .cpp here would
// not even be compiled.

#include <slim/labeled_graph.h>
#include <slim/types.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

#include "veq.h"

namespace VEQ {
// SLIM integration: VEQ indexes its arrays by label id directly (NLF, cntLabel,
// color, vertexOffset, labelToNbrOffset), so labels have to be dense in
// [0, nUniqueLabel). slim's Label is the value from the data file ("L7" -> 7); this
// returns an injective map from the original label to a dense id, and the data and
// the query graphs must both use that one table. A bijection does not change the
// matching semantics (labels only ever compare for equality).
inline std::unordered_map<int, int> BuildLabelIndex(
    const slim::LabeledGraph& data_graph) {
  std::vector<int> distinct;
  distinct.reserve(64);
  for (std::size_t v = 0; v < data_graph.num_vertices(); ++v) {
    distinct.push_back(static_cast<int>(data_graph.label(static_cast<slim::VertexId>(v))));
  }
  std::sort(distinct.begin(), distinct.end());
  distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
  std::unordered_map<int, int> label_ids;
  label_ids.reserve(distinct.size() * 2);
  for (std::size_t i = 0; i < distinct.size(); ++i) {
    label_ids[distinct[i]] = static_cast<int>(i);
  }
  return label_ids;
}

// SLIM integration: copy slim::LabeledGraph's CSR into VEQ's Graph, replacing
// upstream's ReadIgraphFormat. Vertex ids are kept as they are (a VEQ candidate id
// is a data vertex id) and neighbor lists keep slim's ascending order.
inline void FillVeqGraph(Graph& out, const slim::LabeledGraph& graph,
                         const std::unordered_map<int, int>& label_ids,
                         int num_labels) {
  const int n = static_cast<int>(graph.num_vertices());
  out.initVertex(n);
  out.initEdge(static_cast<number_type>(graph.num_edges()));
  out.nLabel = num_labels;
  out.maxDegree = 0;
  out.labelFrequency.clear();

  number_type offset = 0;
  for (int v = 0; v < n; ++v) {
    std::size_t degree = 0;
    const slim::VertexId* neighbors =
        graph.neighbors(static_cast<slim::VertexId>(v), degree);
    out.nbrOffset[v] = offset;
    for (std::size_t i = 0; i < degree; ++i) {
      out.nbr[offset + static_cast<number_type>(i)] = static_cast<int>(neighbors[i]);
    }
    offset += static_cast<number_type>(degree);
    out.degree[v] = static_cast<int>(degree);
    // Upstream's readers start core at the degree; the core decomposition runs in
    // ProcessDataGraphs / GetQueryDataStructure.
    out.core[v] = static_cast<int>(degree);
    if (static_cast<int>(degree) > out.maxDegree) out.maxDegree = static_cast<int>(degree);

    const int label =
        label_ids.at(static_cast<int>(graph.label(static_cast<slim::VertexId>(v))));
    out.label[v] = label;
    out.labelFrequency[label] += 1;
  }
  out.nbrOffset[n] = offset;
}

// SLIM integration: release the CSR and index arrays allocated by FillVeqGraph /
// sortNeighbors / computeNLF. The query-side candidate space and search structures
// are released by upstream's Deallocate() (including the NEC arrays); this helper
// only owns the graph itself. Upstream exits after a single query and has no release
// path; SLIM reuses the engine for many queries and wants clean ASan runs, so the
// release is explicit (the same reasoning as freeBsrGraph in vendored IVE).
inline void FreeVeqGraphStorage(Graph& graph) {
  delete[] graph.label;
  delete[] graph.nbr;
  delete[] graph.nbrOffset;
  delete[] graph.degree;
  delete[] graph.core;
  delete[] graph.vertex;
  delete[] graph.maxNbrDegree;
  delete[] graph.vertexOffset;
  delete[] graph.NLF;
  graph.label = nullptr;
  graph.nbr = nullptr;
  graph.nbrOffset = nullptr;
  graph.degree = nullptr;
  graph.core = nullptr;
  graph.vertex = nullptr;
  graph.maxNbrDegree = nullptr;
  graph.vertexOffset = nullptr;
  graph.NLF = nullptr;
}

// SLIM integration: release the process-lifetime data-side tables allocated by
// AllocateForDataGraph and ProcessDataGraphs, plus the data graph itself.
inline void FreeVeqDataTables() {
  delete[] pairV;
  delete[] vCandIndex;
  delete[] flagSumNECCand;
  delete[] vCandInfo;
  if (sumNECCand != nullptr) {
    for (int i = 0; i < nUniqueLabel + 1; ++i) delete[] sumNECCand[i];
    delete[] sumNECCand;
  }
  delete[] nSumNECCand;
  delete[] mapTo;
  delete[] arrayToClean;
  delete[] isVisited;
  delete[] candToPos;
  delete[] answer;
  delete[] cntLabel;
  delete[] positiveLabel;
  pairV = nullptr;
  vCandIndex = nullptr;
  flagSumNECCand = nullptr;
  vCandInfo = nullptr;
  sumNECCand = nullptr;
  nSumNECCand = nullptr;
  mapTo = nullptr;
  arrayToClean = nullptr;
  isVisited = nullptr;
  candToPos = nullptr;
  answer = nullptr;
  cntLabel = nullptr;
  positiveLabel = nullptr;

  for (Graph* graph : dataGraph) {
    FreeVeqGraphStorage(*graph);
    delete graph;
  }
  dataGraph.clear();
}

// SLIM integration: the in-memory replacement of upstream init_veq(d_graph,
// time_limit). Data-side one-time initialization: build the graph, preprocess it
// (core decomposition, neighbor lists sorted by label / degree, labelToNbrOffset,
// NLF), then allocate the data-side work arrays.
inline void init_veq_data(const slim::LabeledGraph& graph,
                          const std::unordered_map<int, int>& label_ids) {
  // Upstream's ReadIgraphFormat fills labelMap, and ProcessDataGraphs uses
  // labelMap.size() as the label count; fill it from the same dense table.
  labelMap.clear();
  for (const auto& entry : label_ids) {
    labelMap[std::to_string(entry.first)] = entry.second;
  }

  auto* data = new Graph();
  FillVeqGraph(*data, graph, label_ids, static_cast<int>(label_ids.size()));
  dataGraph.push_back(data);

  ProcessDataGraphs();
  AllocateForDataGraph();

  // Upstream init_veq initializes the counters here (the GMP version allocates
  // internals, so this must happen exactly once).
  mpq_init(nMatch);
  mpq_init(nCurrMatch);
  mpq_init(nRemainingMatch);
  mpq_init(nMaxMatch);
  mpq_init(mpqOne);
  mpq_set_d(mpqOne, 1);
  mpq_init(mpqTmp);
  mpq_init(mpqZero);
  mpq_set_d(mpqZero, 0);
}

// SLIM integration: the in-memory replacement of upstream src_veq(q_graph,
// embedding_cnt, time_total, output_limit). Takes the query graph built from the
// injected candidate sets, runs one ProcessQuery (BuildCS + Backtrack) and returns
// whether the engine hit its own time limit; the match count comes back through
// embedding_cnt.
//
// self_refinement = false leaves VEQ's own filters off (see veqSelfRefinement in
// VEQ.h). limit == 0 means no limit, the same meaning upstream gives
// output_limit == UINT64_MAX.
inline bool run_veq_query(Graph* query, const int* const* candidate_sets,
                          const int* candidate_sizes, std::uint64_t limit,
                          bool self_refinement, long long& embedding_cnt,
                          int64_t& time_total) {
  queryGraph.clear();
  queryGraph.push_back(query);

  injectedCandidates = candidate_sets;
  injectedCandidateSizes = candidate_sizes;
  veqSelfRefinement = self_refinement;

  // SLIM integration: the IVE backend has no time limit and neither has the VEQ
  // backend; upstream defaults to 1000 ms. 1e9 ms (about 11.5 days) instead of
  // INT64_MAX keeps endTime = GetClockNan() + timeLimit * 1e6 from overflowing into
  // an immediate timeout.
  timeLimit = 1000000000;

  // Upstream src_veq expresses "no limit" as output_limit == UINT64_MAX and feeds it
  // straight to mpq_set_d; SLIM's limit == 0 means the same thing (mpq_set_d
  // saturates beyond the fixed-width range, so DBL_MAX lands on the largest count).
  if (limit == 0) {
    mpq_set_d(nMaxMatch, std::numeric_limits<double>::max());
  } else {
    const double requested = (limit > static_cast<std::uint64_t>(9223372036854775807ULL))
                                 ? static_cast<double>(9223372036854775807ULL)
                                 : static_cast<double>(limit);
    mpq_set_d(nMaxMatch, requested);
  }

  mpz_t counter;
  mpz_init(counter);
  const bool exceeded = ProcessQuery(counter, time_total);
  embedding_cnt = mpz_get_si(counter);
  return exceeded;
}

// SLIM integration: release one query's engine structures (upstream calls
// Deallocate only under MULTIPLE_QUERIES, and never frees the query graph itself).
inline void dispose_veq_query(Graph* query) {
  if (query == nullptr) return;
  Deallocate(*query);
  FreeVeqGraphStorage(*query);
  delete query;
  queryGraph.clear();
}

// SLIM integration: release every data-side structure, in the reverse order of
// init_veq_data (the work arrays reference Graph fields, so the graph goes last).
inline void dispose_veq_data() {
  FreeVeqDataTables();
  labelMap.clear();
}
}  // namespace VEQ

#endif  // VEQ_ENTRY_H
