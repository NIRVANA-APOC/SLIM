// Vendored from VEQ (source tree gpm/external/VEQ; the official repository
// github.com/SNUCSE-CTA/VEQ publishes prebuilt binaries only). The upstream
// project ships no LICENSE file, so this copy is for local research use only.
// Original comments are kept; SLIM-side changes are marked "SLIM integration:".
//
// SLIM integration changes in this file:
//   * fixed the malformed `#ifdef A || B` preprocessor line (upstream emits a
//     warning; the intent, and the value of usePathSizeOrder, is unchanged).

#ifndef VEQ_CONFIG_H
#define VEQ_CONFIG_H

namespace VEQ {
// config options
#define DYNAMIC_ORDERING
#define FILTERING_BY_NEIGHBOR_SAFETY
#define LEAF_ADAPTIVE_MATCHING
#define N_OPTIMIZATION
#define PRUNING_BY_EQUIVALENCE_SETS
#define SUBGRAPH_MATCHING

typedef long long weight_type;
typedef unsigned short degree_type;
#ifdef HUGE_GRAPH
typedef long long number_type;
#else
typedef int number_type;
#endif
// Constants
#ifdef SIGMOD_DAF
const int BITS_PER_LABEL =
    1;  // the maximum number of labels per label that we count as NLF
#else
#ifdef HUGE_GRAPH
const int BITS_PER_LABEL = 1;
#else
const int BITS_PER_LABEL =
    4;  // the maximum number of labels per label that we count as NLF
#endif
#endif
const int Start = 0;
const int LoadNumVertex = 1;
const int LoadVertex = 2;
const int LoadNumEdge = 3;
const int LoadEdge = 4;
const int GFU_FORMAT = 5;
const int IGRAPH_FORMAT = 6;
const int CFL_FORMAT = 7;
const int MAX_NUM_VERTEX = 257;
const int MAX_QUERY_DEGREE = 100;
const int MAX_NUM_LABEL = 48000;
// const int INT_SIZE = sizeof(int) * 8;
const int UINT64_SIZE = sizeof(uint64_t) * 8;
// Execution option flags
#ifdef SIGMOD_DAF
const bool usePathSizeOrder = true;
#else
// SLIM integration: upstream writes `#ifdef QUERY_VERTEX_WITH_MAX ||
// CANDIDATE_VERTEX_WITH_MAX`, which only tests the first macro and makes the
// preprocessor warn; spelled out with defined() here. usePathSizeOrder keeps the
// same value (both macros stay undefined in this configuration).
#if defined(QUERY_VERTEX_WITH_MAX) || defined(CANDIDATE_VERTEX_WITH_MAX)
const bool usePathSizeOrder = true;
#else
const bool usePathSizeOrder = false;
#endif
#endif
const bool useFailingSet = true;
bool isTree = false;

int NLFSize = -1;
int nUniqueLabel = 0;
}  // namespace VEQ
#endif  // VEQ_CONFIG_H
