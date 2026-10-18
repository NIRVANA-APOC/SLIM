#include <slim/spectral_operator.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>

namespace slim {
namespace {

constexpr double kQlTolerance = 1e-10;
constexpr int kMaxQlSweeps = 30;

std::size_t upper_triangle_offset(std::size_t row, std::size_t n) {
    return row * (2 * n - row + 1) / 2;
}

void tridiagonal_ql(double* diagonal, double* off_diagonal, std::size_t size) {
    const int n = static_cast<int>(size);
    for (int l = 0; l < n; ++l) {
        int sweep = 0;
        int m = 0;
        do {
            for (m = l; m < n - 1; ++m) {
                const double scale = std::abs(diagonal[m]) + std::abs(diagonal[m + 1]);
                if (std::abs(off_diagonal[m]) <= kQlTolerance * scale) {
                    break;
                }
            }
            if (m == l) {
                break;
            }
            if (++sweep > kMaxQlSweeps) {
                break;
            }
            double g = (diagonal[l + 1] - diagonal[l]) / (2.0 * off_diagonal[l]);
            double r = std::sqrt(g * g + 1.0);
            g = diagonal[m] - diagonal[l] +
                off_diagonal[l] / (g + (g >= 0.0 ? r : -r));
            double s = 1.0;
            double c = 1.0;
            double p = 0.0;
            int i = 0;
            for (i = m - 1; i >= l; --i) {
                const double f = s * off_diagonal[i];
                const double b = c * off_diagonal[i];
                r = std::sqrt(f * f + g * g);
                off_diagonal[i + 1] = r;
                if (r == 0.0) {
                    diagonal[i + 1] -= p;
                    off_diagonal[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = diagonal[i + 1] - p;
                r = (diagonal[i] - g) * s + 2.0 * c * b;
                p = s * r;
                diagonal[i + 1] = g + p;
                g = c * r - b;
            }
            if (r == 0.0 && i >= l) {
                continue;
            }
            diagonal[l] -= p;
            off_diagonal[l] = g;
            off_diagonal[m] = 0.0;
        } while (m != l);
    }
}

template <std::size_t FixedSize>
void house_tridiagonalize(double* const* rows,
                          std::size_t runtime_size,
                          double* reflector,
                          double* work,
                          double* diagonal,
                          double* off_diagonal) {
    std::size_t n = runtime_size;
    if constexpr (FixedSize != 0) {
        n = FixedSize;
    }
    if (n == 0) {
        return;
    }
    if (n == 1) {
        diagonal[0] = rows[0][0];
        return;
    }
    for (std::size_t i = n - 1; i >= 1; --i) {
        double norm_squared = 0.0;
        for (std::size_t j = 0; j + 1 < i; ++j) {
            const double x = rows[j][i];
            reflector[j] = x;
            norm_squared += x * x;
        }
        const double alpha = rows[i - 1][i];
        const double norm = std::sqrt(norm_squared);
        double beta = alpha;
        if (norm != 0.0) {
            beta = -std::copysign(std::hypot(alpha, norm), alpha);
            const double tau = (beta - alpha) / beta;
            const double scale = 1.0 / (alpha - beta);
            for (std::size_t j = 0; j + 1 < i; ++j) {
                reflector[j] *= scale;
            }
            reflector[i - 1] = 1.0;
            std::fill(work, work + i, 0.0);
            for (std::size_t j = 0; j < i; ++j) {
                const double* row = rows[j];
                const double vj = reflector[j];
                double sum = row[j] * vj;
                for (std::size_t k = j + 1; k < i; ++k) {
                    const double a = row[k];
                    sum += a * reflector[k];
                    work[k] += a * vj;
                }
                work[j] += sum;
            }
            double dot = 0.0;
            for (std::size_t j = 0; j < i; ++j) {
                dot += work[j] * reflector[j];
            }
            const double shift = -0.5 * tau * tau * dot;
            for (std::size_t j = 0; j < i; ++j) {
                work[j] = tau * work[j] + shift * reflector[j];
            }
            for (std::size_t j = 0; j < i; ++j) {
                double* row = rows[j];
                const double vj = reflector[j];
                const double wj = work[j];
                for (std::size_t k = j; k < i; ++k) {
                    row[k] -= vj * work[k] + wj * reflector[k];
                }
            }
        }
        off_diagonal[i - 1] = beta;
        diagonal[i] = rows[i][i];
    }
    diagonal[0] = rows[0][0];
}

void eigenvalues_2x2(double a00, double a01, double a11, double* out) {
    const double trace = a00 + a11;
    double discriminant = trace * trace - 4.0 * (a00 * a11 - a01 * a01);
    if (discriminant < 0.0) {
        discriminant = 0.0;
    }
    const double root = std::sqrt(discriminant);
    out[0] = 0.5 * (trace - root);
    out[1] = 0.5 * (trace + root);
}

void eigenvalues_3x3(const double matrix[9], double* out) {
    const double a = matrix[0];
    const double b = matrix[1];
    const double c = matrix[2];
    const double d = matrix[4];
    const double e = matrix[5];
    const double f = matrix[8];
    constexpr double kPi = 3.141592653589793238462643383279502884;

    const double off_norm = b * b + c * c + e * e;
    if (off_norm < 1e-20) {
        out[0] = a;
        out[1] = d;
        out[2] = f;
        std::sort(out, out + 3);
        return;
    }

    const double mean = (a + d + f) / 3.0;
    const double variance = (a - mean) * (a - mean) + (d - mean) * (d - mean) +
                            (f - mean) * (f - mean) + 2.0 * off_norm;
    const double scale = std::sqrt(variance / 6.0);

    double normalized[9];
    normalized[0] = (a - mean) / scale;
    normalized[1] = b / scale;
    normalized[2] = c / scale;
    normalized[3] = b / scale;
    normalized[4] = (d - mean) / scale;
    normalized[5] = e / scale;
    normalized[6] = c / scale;
    normalized[7] = e / scale;
    normalized[8] = (f - mean) / scale;

    const double determinant =
        normalized[0] * (normalized[4] * normalized[8] - normalized[5] * normalized[7]) -
        normalized[1] * (normalized[3] * normalized[8] - normalized[5] * normalized[6]) +
        normalized[2] * (normalized[3] * normalized[7] - normalized[4] * normalized[6]);
    double cosine = determinant / 2.0;
    cosine = std::max(-1.0, std::min(1.0, cosine));
    const double angle = std::acos(cosine) / 3.0;

    out[0] = mean + 2.0 * scale * std::cos(angle + 2.0 * kPi / 3.0);
    out[2] = mean + 2.0 * scale * std::cos(angle);
    out[1] = 3.0 * mean - out[0] - out[2];
    std::sort(out, out + 3);
}

void reduce_to_tridiagonal(std::size_t n,
                           double* const* rows,
                           double* reflector,
                           double* work,
                           double* diagonal,
                           double* off_diagonal) {
    switch (n) {
        case 4:
            house_tridiagonalize<4>(rows, n, reflector, work, diagonal, off_diagonal);
            break;
        case 5:
            house_tridiagonalize<5>(rows, n, reflector, work, diagonal, off_diagonal);
            break;
        case 6:
            house_tridiagonalize<6>(rows, n, reflector, work, diagonal, off_diagonal);
            break;
        case 7:
            house_tridiagonalize<7>(rows, n, reflector, work, diagonal, off_diagonal);
            break;
        case 8:
            house_tridiagonalize<8>(rows, n, reflector, work, diagonal, off_diagonal);
            break;
        default:
            house_tridiagonalize<0>(rows, n, reflector, work, diagonal, off_diagonal);
            break;
    }
}

}

void LabelSpectralOperator::build_label_spectral_matrix(
    const LabeledGraph& graph,
    const KHopNeighborhood& neighborhood,
    const std::vector<VertexId>& hood,
    double* const* rows) const {
    const std::size_t n = hood.size();
    for (std::size_t i = 0; i < n; ++i) {
        const VertexId u = hood[i];
        std::size_t neighbor_count = 0;
        const VertexId* neighbors = graph.neighbors(u, neighbor_count);
        if (i + 1 < n) {
            std::size_t next_count = 0;
            const VertexId* next_neighbors = graph.neighbors(hood[i + 1], next_count);
            if (next_count != 0) {
                __builtin_prefetch(next_neighbors);
                __builtin_prefetch(next_neighbors + next_count - 1);
            }
        }
        std::size_t internal_degree = 0;
        for (std::size_t j = 0; j < neighbor_count; ++j) {
            const VertexId w = neighbors[j];
            if (!neighborhood.contains(w)) {
                continue;
            }
            ++internal_degree;
            const std::size_t index =
                static_cast<std::size_t>(neighborhood.local_index(w) - 1);
            if (index > i) {
                rows[i][index] = -1.0;
            }
        }
        rows[i][i] = static_cast<double>(internal_degree) +
                     alpha_ * encoder_.phi(graph.label(u));
    }
}

void SpectralEigenSolver::reserve(std::size_t n) {
    if (n <= capacity_) {
        return;
    }
    packed_.resize(n * (n + 1) / 2);
    rows_.resize(n);
    tridiag_.resize(3 * n);
    eigenvalues_.resize(n);
    capacity_ = n;
}

void SpectralEigenSolver::reset_matrix() {
    std::fill(packed_.begin(), packed_.begin() + n_ * (n_ + 1) / 2, 0.0);
}

void SpectralEigenSolver::build(const LabeledGraph& graph,
                                const LabelSpectralOperator& op,
                                const KHopNeighborhood& neighborhood,
                                const std::vector<VertexId>& hood) {
    n_ = hood.size();
    reserve(n_);
    if (n_ <= TINY_MAX) {
        std::fill(tiny_, tiny_ + TINY_MAX * TINY_MAX, 0.0);
        for (std::size_t j = 0; j < n_; ++j) {
            rows_[j] = tiny_ + j * TINY_MAX;
        }
    } else {
        reset_matrix();
        for (std::size_t j = 0; j < n_; ++j) {
            rows_[j] = packed_.data() + upper_triangle_offset(j, n_) - j;
        }
    }
    op.build_label_spectral_matrix(graph, neighborhood, hood, rows_.data());
}

const double* SpectralEigenSolver::solve() {
    const std::size_t n = n_;
    if (n == 0) {
        return eigenvalues_.data();
    }
    double* result = eigenvalues_.data();
    if (n == 1) {
        result[0] = rows_[0][0];
        return result;
    }
    if (n == 2) {
        eigenvalues_2x2(rows_[0][0], rows_[0][1], rows_[1][1], result);
        return result;
    }
    if (n == 3) {
        const double matrix[9] = {rows_[0][0], rows_[0][1], rows_[0][2],
                                  rows_[0][1], rows_[1][1], rows_[1][2],
                                  rows_[0][2], rows_[1][2], rows_[2][2]};
        eigenvalues_3x3(matrix, result);
        return result;
    }
    double* reflector = tridiag_.data();
    double* work = reflector + n;
    double* off_diagonal = work + n;
    reduce_to_tridiagonal(n, rows_.data(), reflector, work, result, off_diagonal);
    tridiagonal_ql(result, off_diagonal, n);
    std::sort(result, result + n);
    return result;
}

const double* SpectralEigenSolver::compute(const LabeledGraph& graph,
                                           const LabelSpectralOperator& op,
                                           const KHopNeighborhood& neighborhood,
                                           const std::vector<VertexId>& hood) {
    build(graph, op, neighborhood, hood);
    return solve();
}

LocalSpectralSignature compute_local_spectral_signature(
    const LabeledGraph& graph,
    const LabelSpectralOperator& op,
    int k,
    VertexId v,
    KHopNeighborhood& neighborhood,
    const std::vector<VertexId>* known_hood,
    SpectralEigenSolver* solver) {
    const std::vector<VertexId>& hood =
        known_hood != nullptr ? *known_hood : neighborhood.extract(v, k);
    const std::size_t n = hood.size();
    LocalSpectralSignature signature;
    if (n == 0) {
        return signature;
    }
    if (n == 1) {
        signature.eigenvalues.push_back(op.alpha() * op.phi_of_label(graph.label(v)));
        return signature;
    }
    static thread_local SpectralEigenSolver default_workspace;
    SpectralEigenSolver& workspace = solver != nullptr ? *solver : default_workspace;
    const double* eigenvalues = workspace.compute(graph, op, neighborhood, hood);
    signature.eigenvalues.assign(eigenvalues, eigenvalues + n);
    return signature;
}

}
