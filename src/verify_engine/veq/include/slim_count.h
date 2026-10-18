#ifndef VEQ_SLIM_COUNT_H
#define VEQ_SLIM_COUNT_H

// SLIM integration: new file (no upstream counterpart). A fixed-width counter type
// plus the minimal GMP API subset the vendored VEQ engine calls, so the engine
// builds without adding a build dependency and keeps its limit / early-stop
// semantics.
//
// Upstream VEQ includes <gmp.h> from structure.h / memory.h, keeps its match
// counters as GMP rationals (mpq_t) and hands one counter back as a GMP integer
// (mpz_t). GMP's mpq_t / mpz_t are "array of length 1" types, so as function
// parameters they decay to pointers and the engine uses mpq_t parameters as output
// parameters (CountLeafMatch(query, nMatch, nCurrMatch) writes nCurrMatch). The
// typedefs below keep that array shape, so every mpq_* call site and every
// parameter spelling in the vendored engine stays exactly as upstream.
//
// Semantics, and why they are safe for this engine:
//   * every counter the engine produces is a non-negative match count; mpq_set_d is
//     the only conversion from the engine's `double` accumulators, and an
//     integer-valued double is exact below 2^53;
//   * GMP's exact add/sub/mul become the same operations on a 64-bit counter,
//     saturating instead of overflowing (the engine compares counters against the
//     caller's limit, and saturation keeps those comparisons meaningful; the
//     counter never wraps);
//   * mpq_cmp keeps GMP's three-way ordering; mpq_cmp_ui exists only for the (0, 0)
//     call site in CountLeafMatch's non-SUBGRAPH_MATCHING branch, which SLIM does
//     not compile;
//   * mpq_get_num writes the integer value of the rational, which is the counter
//     itself for an integral rational.
// The MAPPING_FUNCTION_LOG debug path prints with gmp_printf / mpq_out_str; both are
// stubbed (it is a compile-time debug path, off in this build).

#include <cstdint>
#include <cstdio>
#include <limits>

namespace veq_slim_count {
struct count_value {
  long long value;
};

inline long long add(long long a, long long b) {
  long long r;
  if (__builtin_add_overflow(a, b, &r))
    return (a < 0) ? std::numeric_limits<long long>::min()
                   : std::numeric_limits<long long>::max();
  return r;
}

inline long long sub(long long a, long long b) {
  long long r;
  if (__builtin_sub_overflow(a, b, &r))
    return (a < 0) ? std::numeric_limits<long long>::min()
                   : std::numeric_limits<long long>::max();
  return r;
}

inline long long mul(long long a, long long b) {
  long long r;
  if (__builtin_mul_overflow(a, b, &r))
    return ((a < 0) != (b < 0)) ? std::numeric_limits<long long>::min()
                                : std::numeric_limits<long long>::max();
  return r;
}
}  // namespace veq_slim_count

typedef veq_slim_count::count_value mpq_struct;
typedef mpq_struct mpq_t[1];  // SLIM integration: was GMP __mpq_struct[1]
typedef veq_slim_count::count_value mpz_struct;
typedef mpz_struct mpz_t[1];  // SLIM integration: was GMP __mpz_struct[1]

inline void mpq_init(mpq_t q) { q->value = 0; }
inline void mpq_clear(mpq_t) {}
inline void mpq_set(mpq_t out, mpq_t in) { out->value = in->value; }

inline void mpq_set_d(mpq_t out, double d) {
  // Integer-valued doubles below 2^53 convert exactly; anything at or beyond the
  // fixed-width range saturates (upstream uses numeric_limits<double>::max() as the
  // "no limit" marker, which has to land on the largest counter).
  if (d >= static_cast<double>(std::numeric_limits<long long>::max())) {
    out->value = std::numeric_limits<long long>::max();
    return;
  }
  if (d <= static_cast<double>(std::numeric_limits<long long>::min())) {
    out->value = std::numeric_limits<long long>::min();
    return;
  }
  out->value = static_cast<long long>(d);
}

inline void mpq_add(mpq_t out, mpq_t a, mpq_t b) {
  out->value = veq_slim_count::add(a->value, b->value);
}
inline void mpq_sub(mpq_t out, mpq_t a, mpq_t b) {
  out->value = veq_slim_count::sub(a->value, b->value);
}
inline void mpq_mul(mpq_t out, mpq_t a, mpq_t b) {
  out->value = veq_slim_count::mul(a->value, b->value);
}

inline int mpq_cmp(mpq_t a, mpq_t b) {
  return (a->value > b->value) ? 1 : ((a->value < b->value) ? -1 : 0);
}

inline int mpq_cmp_ui(mpq_t a, unsigned long num, unsigned long den) {
  if (den == 0) return (a->value > 0) ? 1 : ((a->value < 0) ? -1 : 0);
  long double value = static_cast<long double>(a->value) * static_cast<long double>(den);
  long double rhs = static_cast<long double>(num);
  return (value > rhs) ? 1 : ((value < rhs) ? -1 : 0);
}

inline void mpq_get_num(mpz_t num, mpq_t q) { num->value = q->value; }

inline void mpz_init(mpz_t v) { v->value = 0; }
inline long long mpz_get_si(mpz_t v) { return v->value; }

inline int mpq_out_str(std::FILE*, int, mpq_t) { return 0; }

template <typename... Args>
inline int gmp_printf(const char*, Args&&...) {
  return 0;
}

#endif  // VEQ_SLIM_COUNT_H
