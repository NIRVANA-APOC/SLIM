#pragma once

#include <cstddef>

namespace slim {

struct SlimConfig {
    double alpha = 1.0;
    int k = 1;
    double tau_scale = 1.0;
    double budget_ratio = 4.0;
    std::size_t neighborhood_size_limit = 2048;

    void validate() const;
};

}
