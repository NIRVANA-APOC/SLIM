# SLIM: Exact Subgraph Matching via Spectral Dominance

C++17 implementation of SLIM, an exact subgraph matching framework based on
label-aware local spectral dominance. The offline stage computes local spectral
signatures and builds the multi-rank dominance index; the online stage answers
queries with progressive spectral-dominance filtering (Algorithm 1), structural
refinement, and exact enumeration.

## Requirements

- C++17 compiler (GCC or Clang)
- CMake >= 3.15

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

This builds `build/slim_index` (offline) and `build/slim_query` (online).

## Data

Sample datasets and query sets are bundled under `data/`:

- `data/yeast.graph`, `data/human.graph`, `data/hprd.graph`, `data/dblp.graph`:
  data graphs.
- `data/queries/<dataset>/s<size>/*.query`: query sets, with
  `<size>` in {8, 16, 24, 32, 48, 64}.

Graph and query files use the CHIP text format: a `t <name> <n> <m>` header,
one `v <id> L<label>` line per vertex, and one `e <u> <v>` line per edge.

## Run

Build the index of a data graph:

```bash
./build/slim_index -i data/yeast.graph -o yeast.index
```

Run a single query:

```bash
./build/slim_query -i yeast.index -d data/yeast.graph -q data/queries/yeast/s8/yeast_s8_sparse_00.query
```

Run a batch of queries:

```bash
for q in data/queries/yeast/s8/*.query; do
  ./build/slim_query -i yeast.index -d data/yeast.graph -q "$q"
done
```

By default each query prints its number of matches. `-l/--limit <n>` caps the
number of matches per query, `--verifier <ive|lftj|veq>` selects the exact
enumeration backend (default `ive`), `--metrics` prints one CSV row per query,
and `--output-csv <file>` writes the CSV to a file. `--query-list <file>` runs
all queries listed in a file (one path per line) in a single process.

## Parameters

The defaults follow the paper: alpha = 1.0, k = 1,
tau = lambda_max / sqrt(|V|), index-space budget B = 4|V|, and a
neighborhood-size limit of 2048.

- `slim_index`: `-a/--alpha`, `-k/--k`, `--tau-scale`, `--budget-ratio`,
  `--neighborhood-size-limit`.
- `slim_query`: `-l/--limit`, `--verifier`, `--query-list`, `--metrics`,
  `--output-csv`.

`veq` accepts only connected query graphs without isolated vertices, up to 257
query vertices and query degree below 100; `ive` and `lftj` accept any query
shape. alpha, k, and tau are recorded in the index and used unchanged at query
time.

## Implementation

| Paper component | Code |
|---|---|
| Label spectral matrix L_alpha = L + alpha Phi_L; local signature sigma(v) | `include/slim/spectral_operator.h`, `src/spectral_operator.cpp` |
| k-hop induced neighborhood N_G^k[v] | `include/slim/k_hop_neighborhood.h`, `src/k_hop_neighborhood.cpp` |
| Rank selection (c_j, H, D_j, NMI_ij, Delta, Space) with budgeted greedy | `include/slim/rank_selection.h`, `src/rank_selection.cpp` |
| Per-rank dominance index I_j and lookup R_j(u) | `include/slim/dominance_index.h`, `src/dominance_index.cpp` |
| Algorithm 1 AdaptiveSpectralFilter | `include/slim/adaptive_filter.h`, `src/adaptive_filter.cpp` |
| Structural refinement and exact enumeration (IVE, LFTJ, VEQ) | `src/backtracking_verifier.cpp`, `src/verify_engine/` |

Input graphs and the index file are handled by `src/graph_io.cpp` and
`src/index.cpp`; the two binaries are built from `src/slim_index_main.cpp` and
`src/slim_query_main.cpp`.
