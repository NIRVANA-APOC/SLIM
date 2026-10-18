#include <slim/index.h>

#include <slim/k_hop_neighborhood.h>
#include <slim/label_encoder.h>
#include <slim/rank_selection.h>
#include <slim/spectral_operator.h>
#include <slim/spectral_signature.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace slim {
namespace {

constexpr char kIndexMagic[8] = {'S', 'L', 'I', 'M', 'I', 'D', 'X', '2'};
constexpr std::uint32_t kIndexFormatVersion = 1;

class BinaryWriter {
public:
    explicit BinaryWriter(const std::string& path)
        : out_(path, std::ios::binary) {
        if (!out_.is_open()) {
            throw std::runtime_error("cannot open index file for writing: " + path);
        }
    }

    void bytes(const char* data, std::size_t count) {
        if (count == 0) {
            return;
        }
        out_.write(data, static_cast<std::streamsize>(count));
        if (!out_) {
            throw std::runtime_error("failed to write index file");
        }
    }

    template <typename T>
    void pod(const T& value) {
        bytes(reinterpret_cast<const char*>(&value), sizeof(T));
    }

    template <typename T>
    void container(const std::vector<T>& values) {
        const std::uint64_t count = static_cast<std::uint64_t>(values.size());
        pod(count);
        if (!values.empty()) {
            bytes(reinterpret_cast<const char*>(values.data()),
                  values.size() * sizeof(T));
        }
    }

private:
    std::ofstream out_;
};

class BinaryReader {
public:
    explicit BinaryReader(const std::string& path)
        : in_(path, std::ios::binary) {
        if (!in_.is_open()) {
            throw std::runtime_error("cannot open index file: " + path);
        }
        in_.seekg(0, std::ios::end);
        const std::streampos end = in_.tellg();
        if (!in_ || end < 0) {
            throw std::runtime_error("cannot read index file: " + path);
        }
        remaining_ = static_cast<std::size_t>(end);
        in_.seekg(0, std::ios::beg);
        if (!in_) {
            throw std::runtime_error("cannot read index file: " + path);
        }
    }

    void bytes(char* data, std::size_t count) {
        if (count == 0) {
            return;
        }
        if (count > remaining_) {
            throw std::runtime_error("truncated index file");
        }
        in_.read(data, static_cast<std::streamsize>(count));
        if (!in_) {
            throw std::runtime_error("failed to read index file");
        }
        remaining_ -= count;
    }

    template <typename T>
    T pod() {
        T value{};
        bytes(reinterpret_cast<char*>(&value), sizeof(T));
        return value;
    }

    template <typename T>
    std::vector<T> container() {
        const std::uint64_t count = pod<std::uint64_t>();
        if (count > static_cast<std::uint64_t>(remaining_ / sizeof(T))) {
            throw std::runtime_error("truncated index file");
        }
        std::vector<T> values(static_cast<std::size_t>(count));
        if (!values.empty()) {
            bytes(reinterpret_cast<char*>(values.data()),
                  values.size() * sizeof(T));
        }
        return values;
    }

    std::size_t remaining() const { return remaining_; }

private:
    std::ifstream in_;
    std::size_t remaining_ = 0;
};

}

void SlimIndex::save(const std::string& path) const {
    BinaryWriter writer(path);
    writer.bytes(kIndexMagic, sizeof(kIndexMagic));
    writer.pod(kIndexFormatVersion);
    writer.pod(alpha_);
    writer.pod(static_cast<std::int32_t>(k_));
    writer.pod(tau_);
    writer.pod(tau_scale_);
    writer.pod(static_cast<std::uint64_t>(num_edges_));
    writer.pod(data_fingerprint_);
    writer.pod(static_cast<std::uint64_t>(neighborhood_size_limit_));
    writer.container(label_encoder_.alphabet());
    writer.pod(static_cast<std::uint64_t>(signatures_.num_vertices()));
    writer.container(signatures_.offsets());
    writer.container(signatures_.values());
    writer.container(dominance_index_.selected_ranks());
    const std::vector<std::vector<RankLengthEntry>>& rank_indexes =
        dominance_index_.rank_indexes();
    writer.pod(static_cast<std::uint64_t>(rank_indexes.size()));
    for (const std::vector<RankLengthEntry>& entries : rank_indexes) {
        writer.pod(static_cast<std::uint64_t>(entries.size()));
        for (const RankLengthEntry& entry : entries) {
            writer.pod(entry.length);
            writer.container(entry.pairs);
        }
    }
    writer.pod(static_cast<std::uint64_t>(label_groups_.size()));
    for (const LabelGroup& group : label_groups_) {
        writer.pod(group.label);
        writer.container(group.vertices);
    }
}

SlimIndex SlimIndex::load(const std::string& path) {
    BinaryReader reader(path);
    char magic[sizeof(kIndexMagic)] = {};
    reader.bytes(magic, sizeof(magic));
    if (std::memcmp(magic, kIndexMagic, sizeof(kIndexMagic)) != 0) {
        throw std::runtime_error("invalid index file magic");
    }
    const std::uint32_t version = reader.pod<std::uint32_t>();
    if (version != kIndexFormatVersion) {
        throw std::runtime_error("unsupported index file version");
    }

    SlimIndex index;
    index.alpha_ = reader.pod<double>();
    index.k_ = static_cast<int>(reader.pod<std::int32_t>());
    index.tau_ = reader.pod<double>();
    index.tau_scale_ = reader.pod<double>();
    index.num_edges_ = static_cast<std::size_t>(reader.pod<std::uint64_t>());
    index.data_fingerprint_ = reader.pod<std::uint64_t>();
    index.neighborhood_size_limit_ =
        static_cast<std::size_t>(reader.pod<std::uint64_t>());

    std::vector<Label> alphabet = reader.container<Label>();
    for (std::size_t i = 1; i < alphabet.size(); ++i) {
        if (alphabet[i] <= alphabet[i - 1]) {
            throw std::runtime_error("corrupt index file: label alphabet is not ordered");
        }
    }
    index.label_encoder_ = LabelEncoder(alphabet);

    const std::uint64_t num_vertices = reader.pod<std::uint64_t>();
    std::vector<std::uint32_t> offsets = reader.container<std::uint32_t>();
    std::vector<double> values = reader.container<double>();
    if (num_vertices == 0) {
        if (!offsets.empty() || !values.empty()) {
            throw std::runtime_error("corrupt index file: empty signature store is inconsistent");
        }
    } else {
        if (offsets.size() != num_vertices + 1 || offsets.front() != 0) {
            throw std::runtime_error("corrupt index file: signature offsets are invalid");
        }
        for (std::size_t i = 1; i < offsets.size(); ++i) {
            if (offsets[i] < offsets[i - 1]) {
                throw std::runtime_error("corrupt index file: signature offsets are not ordered");
            }
        }
        if (static_cast<std::size_t>(offsets.back()) != values.size()) {
            throw std::runtime_error("corrupt index file: signature values are inconsistent");
        }
    }
    index.signatures_ = SpectralSignatureStore(std::move(values), std::move(offsets));

    std::vector<std::uint32_t> selected_ranks = reader.container<std::uint32_t>();
    for (std::size_t i = 0; i < selected_ranks.size(); ++i) {
        if (selected_ranks[i] == 0 ||
            (i > 0 && selected_ranks[i] <= selected_ranks[i - 1])) {
            throw std::runtime_error("corrupt index file: selected ranks are not ordered");
        }
    }
    const std::uint64_t rank_slots = reader.pod<std::uint64_t>();
    if (rank_slots != selected_ranks.size()) {
        throw std::runtime_error("corrupt index file: rank slot count is invalid");
    }
    std::vector<std::vector<RankLengthEntry>> rank_indexes(
        static_cast<std::size_t>(rank_slots));
    for (std::size_t slot = 0; slot < rank_indexes.size(); ++slot) {
        const std::uint64_t entry_count = reader.pod<std::uint64_t>();
        if (entry_count > static_cast<std::uint64_t>(reader.remaining() / 12)) {
            throw std::runtime_error("truncated index file");
        }
        std::vector<RankLengthEntry>& entries = rank_indexes[slot];
        entries.resize(static_cast<std::size_t>(entry_count));
        for (std::size_t e = 0; e < entries.size(); ++e) {
            entries[e].length = reader.pod<std::uint32_t>();
            if (e > 0 && entries[e].length <= entries[e - 1].length) {
                throw std::runtime_error("corrupt index file: length entries are not ordered");
            }
            entries[e].pairs = reader.container<RankPair>();
            for (std::size_t p = 0; p < entries[e].pairs.size(); ++p) {
                const RankPair& pair = entries[e].pairs[p];
                if (static_cast<std::uint64_t>(pair.id) >= num_vertices) {
                    throw std::runtime_error("corrupt index file: pair vertex is out of range");
                }
                if (p > 0) {
                    const RankPair& previous = entries[e].pairs[p - 1];
                    if (pair.ell > previous.ell ||
                        (pair.ell == previous.ell && pair.id <= previous.id)) {
                        throw std::runtime_error(
                            "corrupt index file: pairs are not ordered");
                    }
                }
            }
        }
    }
    index.dominance_index_ =
        DominanceIndex(std::move(selected_ranks), std::move(rank_indexes));

    const std::uint64_t group_count = reader.pod<std::uint64_t>();
    if (group_count > static_cast<std::uint64_t>(reader.remaining() / 12)) {
        throw std::runtime_error("truncated index file");
    }
    index.label_groups_.resize(static_cast<std::size_t>(group_count));
    std::uint64_t grouped_vertices = 0;
    for (std::size_t g = 0; g < index.label_groups_.size(); ++g) {
        LabelGroup& group = index.label_groups_[g];
        group.label = reader.pod<Label>();
        if (g > 0 && group.label <= index.label_groups_[g - 1].label) {
            throw std::runtime_error("corrupt index file: label groups are not ordered");
        }
        group.vertices = reader.container<VertexId>();
        if (group.vertices.empty()) {
            throw std::runtime_error("corrupt index file: label group is empty");
        }
        for (std::size_t v = 0; v < group.vertices.size(); ++v) {
            if (static_cast<std::uint64_t>(group.vertices[v]) >= num_vertices) {
                throw std::runtime_error("corrupt index file: group vertex is out of range");
            }
            if (v > 0 && group.vertices[v] <= group.vertices[v - 1]) {
                throw std::runtime_error("corrupt index file: group vertices are not ordered");
            }
        }
        grouped_vertices += group.vertices.size();
    }
    if (grouped_vertices != num_vertices ||
        index.label_groups_.size() != index.label_encoder_.alphabet().size()) {
        throw std::runtime_error("corrupt index file: label groups do not cover the vertices");
    }
    for (std::size_t i = 0; i < index.label_groups_.size(); ++i) {
        if (index.label_groups_[i].label != index.label_encoder_.alphabet()[i]) {
            throw std::runtime_error("corrupt index file: label groups disagree with the alphabet");
        }
    }
    if (reader.remaining() != 0) {
        throw std::runtime_error("corrupt index file: trailing bytes");
    }
    return index;
}

SlimIndex SlimIndex::build(const LabeledGraph& graph, const SlimConfig& config) {
    config.validate();
    const std::size_t num_vertices = graph.num_vertices();
    if (num_vertices == 0) {
        throw std::runtime_error("cannot build an index for an empty graph");
    }
    LabelEncoder encoder = LabelEncoder::from_graph(graph);
    std::vector<double> values;
    std::vector<std::uint32_t> offsets;
    offsets.reserve(num_vertices + 1);
    offsets.push_back(0);
    double lambda_max = 0.0;
    {
        const LabelSpectralOperator op(config.alpha, encoder);
        KHopNeighborhood neighborhood(graph);
        SpectralEigenSolver solver;
        for (std::size_t i = 0; i < num_vertices; ++i) {
            const VertexId vertex = static_cast<VertexId>(i);
            LocalSpectralSignature signature;
            bool available = true;
            if (config.neighborhood_size_limit > 0) {
                const std::vector<VertexId>& hood =
                    neighborhood.extract(vertex, config.k);
                if (hood.size() > config.neighborhood_size_limit) {
                    available = false;
                } else {
                    signature = compute_local_spectral_signature(
                        graph, op, config.k, vertex, neighborhood, &hood, &solver);
                }
            } else {
                signature = compute_local_spectral_signature(
                    graph, op, config.k, vertex, neighborhood, nullptr, &solver);
            }
            if (available && !signature.eigenvalues.empty()) {
                if (signature.eigenvalues.back() > lambda_max) {
                    lambda_max = signature.eigenvalues.back();
                }
                values.insert(values.end(), signature.eigenvalues.begin(),
                              signature.eigenvalues.end());
            }
            offsets.push_back(static_cast<std::uint32_t>(values.size()));
        }
    }
    SpectralSignatureStore signatures(std::move(values), std::move(offsets));
    const double tau = config.tau_scale * lambda_max /
                       std::sqrt(static_cast<double>(num_vertices));
    const double budget_entries =
        config.budget_ratio * static_cast<double>(num_vertices);
    DataAdaptiveRankSelector selector(signatures, tau, budget_entries);
    const std::vector<std::uint32_t> selected_ranks = selector.select_ranks();
    DominanceIndex dominance = DominanceIndex::build(signatures, tau, selected_ranks);

    const std::vector<Label>& alphabet = encoder.alphabet();
    std::vector<LabelGroup> groups(alphabet.size());
    for (std::size_t i = 0; i < alphabet.size(); ++i) {
        groups[i].label = alphabet[i];
    }
    for (std::size_t i = 0; i < num_vertices; ++i) {
        const VertexId vertex = static_cast<VertexId>(i);
        const Label label = graph.label(vertex);
        const auto it = std::lower_bound(alphabet.begin(), alphabet.end(), label);
        if (it == alphabet.end() || *it != label) {
            throw std::runtime_error("graph label is absent from the label alphabet");
        }
        groups[static_cast<std::size_t>(it - alphabet.begin())].vertices.push_back(vertex);
    }

    SlimIndex index;
    index.alpha_ = config.alpha;
    index.k_ = config.k;
    index.tau_ = tau;
    index.tau_scale_ = config.tau_scale;
    index.num_edges_ = graph.num_edges();
    index.data_fingerprint_ = graph_fingerprint(graph);
    index.neighborhood_size_limit_ = config.neighborhood_size_limit;
    index.label_encoder_ = std::move(encoder);
    index.signatures_ = std::move(signatures);
    index.dominance_index_ = std::move(dominance);
    index.label_groups_ = std::move(groups);
    return index;
}

const LabelGroup* SlimIndex::find_group(Label label) const {
    const auto it = std::lower_bound(
        label_groups_.begin(), label_groups_.end(), label,
        [](const LabelGroup& group, Label value) { return group.label < value; });
    if (it == label_groups_.end() || it->label != label) {
        return nullptr;
    }
    return &*it;
}

}
