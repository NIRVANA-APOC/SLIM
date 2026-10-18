#pragma once

#include <slim/types.h>

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace slim {

class LabeledGraph;

class LabelEncoder {
public:
    LabelEncoder() = default;

    explicit LabelEncoder(std::vector<Label> alphabet) : alphabet_(std::move(alphabet)) {}

    static LabelEncoder from_graph(const LabeledGraph& graph);

    bool contains(Label label) const {
        const auto it = std::lower_bound(alphabet_.begin(), alphabet_.end(), label);
        return it != alphabet_.end() && *it == label;
    }

    double phi(Label label) const {
        const auto it = std::lower_bound(alphabet_.begin(), alphabet_.end(), label);
        if (it == alphabet_.end() || *it != label) {
            throw std::runtime_error("label is not in Sigma");
        }
        return static_cast<double>(it - alphabet_.begin()) /
               static_cast<double>(alphabet_.size());
    }

    const std::vector<Label>& alphabet() const { return alphabet_; }

private:
    std::vector<Label> alphabet_;
};

}
