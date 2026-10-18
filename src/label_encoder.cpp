#include <slim/label_encoder.h>

#include <slim/labeled_graph.h>

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace slim {

LabelEncoder LabelEncoder::from_graph(const LabeledGraph& graph) {
    std::vector<Label> alphabet;
    alphabet.reserve(graph.num_vertices());
    for (VertexId v = 0; v < graph.num_vertices(); ++v) {
        alphabet.push_back(graph.label(v));
    }
    std::sort(alphabet.begin(), alphabet.end());
    alphabet.erase(std::unique(alphabet.begin(), alphabet.end()), alphabet.end());
    return LabelEncoder(std::move(alphabet));
}

}
