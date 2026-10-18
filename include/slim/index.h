#pragma once

#include <slim/config.h>
#include <slim/dominance_index.h>
#include <slim/label_encoder.h>
#include <slim/labeled_graph.h>
#include <slim/spectral_signature.h>
#include <slim/types.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace slim {

struct LabelGroup {
    Label label = 0;
    std::vector<VertexId> vertices;
};

class SlimIndex {
public:
    SlimIndex() = default;

    static SlimIndex build(const LabeledGraph& graph, const SlimConfig& config);

    void save(const std::string& path) const;

    static SlimIndex load(const std::string& path);

    double alpha() const { return alpha_; }

    int k() const { return k_; }

    double tau() const { return tau_; }

    std::size_t num_edges() const { return num_edges_; }

    std::uint64_t data_fingerprint() const { return data_fingerprint_; }

    std::size_t neighborhood_size_limit() const { return neighborhood_size_limit_; }

    const LabelEncoder& label_encoder() const { return label_encoder_; }

    const SpectralSignatureStore& signatures() const { return signatures_; }

    const DominanceIndex& dominance_index() const { return dominance_index_; }

    std::size_t num_vertices() const { return signatures_.num_vertices(); }
    const LabelGroup* find_group(Label label) const;

private:
    double alpha_ = 1.0;
    int k_ = 1;
    double tau_ = 0.0;
    double tau_scale_ = 1.0;
    std::size_t num_edges_ = 0;
    std::uint64_t data_fingerprint_ = 0;
    std::size_t neighborhood_size_limit_ = 2048;
    LabelEncoder label_encoder_;
    SpectralSignatureStore signatures_;
    DominanceIndex dominance_index_;
    std::vector<LabelGroup> label_groups_;
};

}
