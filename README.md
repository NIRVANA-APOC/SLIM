# SLIM: Exact Subgraph Matching via Spectral Dominance

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Run

```bash
./build/slim_index -i ../../release/code/datasets/real/yeast.graph -o yeast.index && ./build/slim_query -i yeast.index -d ../../release/code/datasets/real/yeast.graph -q ../../release/code/queries/yeast/s8/yeast_s8_sparse_00.query
```
