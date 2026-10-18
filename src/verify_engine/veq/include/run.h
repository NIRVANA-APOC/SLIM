// Vendored from VEQ (source tree gpm/external/VEQ; the official repository
// github.com/SNUCSE-CTA/VEQ publishes prebuilt binaries only). The upstream
// project ships no LICENSE file, so this copy is for local research use only.
// Original comments are kept; SLIM-side changes are marked "SLIM integration:".
//
// SLIM integration changes in this file:
//   * BuildCS() injects the caller's C(u) instead of running TopDownInitial, and
//     skips VEQ's own filters unless veqSelfRefinement is set;
//   * dropped writeAnswer() (file IO / CLI path) and the "Sum of |C(u)|" stdout
//     print, which would corrupt slim_query's --metrics CSV.

#ifndef VEQ_RUN_H
#define VEQ_RUN_H

// Adaptive matching order with new extendable candidate definition
#include "VEQ.h"

namespace VEQ {
// SLIM integration: upstream's writeAnswer() writes the matching data-graph ids to
// an answer file -- file IO / CLI path, removed (SLIM only takes the match count).

inline bool BuildCS() {
  if (!FilterByCount(*currQ, *currG)) return false;
  root = SelectRootVertex(*currQ, *currG);
  ExtractResidualStructures(*currQ);
  BuildDAG(*currQ);
  // SLIM integration: upstream runs its "1st refinement without neighbor-safety"
  // here -- TopDownInitial generates the initial C(u) and filters in the same pass.
  // With SLIM in front, BacktrackingVerification injects the post-propagation C(u)
  // instead (see InjectCandidateSets): the engine generates no candidates of its
  // own and runs no filters of its own (the two filteringWithDAG rounds plus
  // ConstructAdjacencyList's GlobalLabelFrequency), because SLIM's spectral
  // filtering and edge-constraint propagation already produced C(u).
  if (!InjectCandidateSets(*currQ)) return false;
#ifdef SIGMOD_DAF  // DAF
  if (!BottomUp(*currQ, *currG)) return false;
  if (!TopDown(*currQ, *currG)) return false;
  ConstructAdjacencyList(*currQ, *currG, false);
#else  // VEQ
#ifdef SUBGRAPH_MATCHING
  if (veqSelfRefinement) {
    // Neighbor-safety in the 2nd refinement for subgraph matching
    if (!filteringWithDAG(*currQ, *currG, bottomUp, childNgb, true))
      return false;
    // Neighbor-safety in the 3rd refinement
    if (!filteringWithDAG(*currQ, *currG, topDown, parentNgb, true))
      return false;
  }
  // The adjacency lists must be built either way (the search reads them); the
  // filter argument only decides whether the GlobalLabelFrequency filter runs.
  if (!ConstructAdjacencyList(*currQ, *currG, veqSelfRefinement)) return false;
#else
  if (veqSelfRefinement &&
      !filteringWithDAG(*currQ, *currG, bottomUp, childNgb, false))
    return false;
  if (veqSelfRefinement &&
      !filteringWithDAG(*currQ, *currG, topDown, parentNgb, true))
    return false;
  if (!ConstructAdjacencyList(*currQ, *currG, veqSelfRefinement)) return false;
#endif
#endif
  return true;
}

inline bool ProcessQuery(mpz_t embedding_cnt, int64_t& time_total) {
  bool isCandidate;
  chrono::high_resolution_clock::time_point startClock, endClock;
  for (int x = 0; x < queryGraph.size(); ++x) {
    exceedTimeLimit = false;
    startPoint = GetClock();
    endTime = GetClockNan();
    endTime += timeLimit * 1000 * 1000;
    filteringTime = 0;
    verificationTime = 0;
    mpq_set_d(nMatch, 0);
    nCandidate = 0;
    recursiveCallCount = 0;
    currQ = queryGraph[x];
    AllocateForQueryGraph(*currQ);
    GetQueryDataStructure(*currQ);
    isTree = true;
    for (int i = 0; i < nQueryVertex; i++) {
      if (currQ->core[i] >= 2) {
        isTree = false;
        break;
      }
    }
#ifdef MULTIPLE_QUERIES
    cout << "*Processing q" << x << "(|V|: " << currQ->nVertex << ")" << endl;
#endif
    for (int y = 0; y < dataGraph.size(); ++y) {
      SetQueryGraphResource(*currQ);
      currG = dataGraph[y];
#ifdef MAPPING_FUNCTION_LOG
      cout << "Processing g" << y << "(|V|: " << currG->nVertex << ")" << endl;
#endif

      startClock = GetClock();
      isCandidate = BuildCS();
      endClock = GetClock();
      filteringTime = std::chrono::duration_cast<std::chrono::nanoseconds>(endClock - startClock).count();
      if (!isCandidate) continue;
      ++nCandidate;
#ifdef SUBGRAPH_MATCHING
      ComputeAuxiliaryDataStructureSize();
      // SLIM integration: upstream prints "Sum of |C(u)|" here, which would corrupt
      // slim_query's --metrics CSV on stdout; removed. The value is still kept in
      // auxDataStructureSize.
#endif
#ifdef FILTERING_ONLY
#else
      startClock = GetClock();
#ifdef SIGMOD_DAF
      if (usePathSizeOrder) InitializeWeight(*currQ);
#endif
      Backtrack(*currQ, *currG, y);
      endClock = GetClock();
      verificationTime += std::chrono::duration_cast<std::chrono::nanoseconds>(endClock - startClock).count();
#endif
#ifdef SPLIT_RECURSIVE_CALLS
      cout << "Recursive calls(g" << y << "): " << recursiveCallCountPerGraph
           << endl;
#endif
    }
#ifdef MULTIPLE_QUERIES
    cout << "Exceeded Time Limit: " << (exceedTimeLimit ? 1 : 0) << endl;
#endif
    // SLIM integration: upstream only releases per query under MULTIPLE_QUERIES;
    // SLIM answers many queries in one process, so the per-query structures are
    // always released (by veq_entry.h).
    mpq_get_num(embedding_cnt, nMatch);
    endPoint = GetClock();
    time_total = std::chrono::duration_cast<std::chrono::nanoseconds>(endPoint - startPoint).count();
    return exceedTimeLimit;
  }
}
}  // namespace VEQ
#endif  // VEQ_RUN_H
