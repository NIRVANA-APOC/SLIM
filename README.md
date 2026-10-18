# SLIM: Exact Subgraph Matching via Spectral Dominance

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Run

```bash
./build/slim_index -i include/slim/data/yeast.graph -o yeast.index
./build/slim_query -i yeast.index -d include/slim/data/yeast.graph -q include/slim/data/queries/yeast/s8/yeast_s8_sparse_00.query
for q in include/slim/data/queries/yeast/s8/*.query; do
  ./build/slim_query -i yeast.index -d include/slim/data/yeast.graph -q "$q"
done
```
