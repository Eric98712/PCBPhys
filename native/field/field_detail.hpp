// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "pcbphys_field.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace pcbphys::field {

using Vec = std::vector<double>;
using Spec = pcbphys_field_spec;
using Result = pcbphys_field_result;
using Plies = std::vector<pcbphys_field_ply>;

enum CacheKind { MODES = 1, FACE = 2, VACUUM = 3 };

struct Lapack : pcbphys_field_lapack {
    pcbphys_field_cache *cache;
    uint64_t generation;

    bool find(const Vec &key, Vec &v, Vec *extra = nullptr) const;
    void put(const Vec &key, const Vec &v, const Vec &extra = {}) const;
};

inline bool valid(const pcbphys_field_lapack *lib) {
    return lib && lib->potrf && lib->potrs && lib->trtrs && lib->gesdd && lib->gemm;
}

int evaluate(const Spec &s, const Lapack &lib, Result &result);

// Distinguish malformed requests from a well-formed, unresolved field.
inline void require(bool value) {
    if (!value) throw std::invalid_argument("invalid field input");
}
inline void check(bool value) {
    if (!value) throw std::runtime_error("field residual or factorization");
}
inline bool within(double x, double lo, double hi) { return x >= lo && x <= hi; }

// Contiguous column-major storage for LAPACK. Every index is an int by design.
struct Matrix {
    int rows, cols;
    Vec values;
    Matrix(int r, int c) : rows(r), cols(c), values(static_cast<size_t>(r) * c) {}
    double *data() { return values.data(); }
    double &operator()(int i, int j) { return values[static_cast<size_t>(j) * rows + i]; }
    double operator()(int i, int j) const { return values[static_cast<size_t>(j) * rows + i]; }
    void symmetrize() {
        for (int j = 0; j < cols; ++j)
            for (int i = 0; i < j; ++i)
                (*this)(i, j) = (*this)(j, i) = ((*this)(i, j) + (*this)(j, i)) * .5;
    }
};

struct Params {
    int n, strips;
    double width_a, width_b, gap, t, h_low, h_high, extent, wall, er, coat, coat_er, eps;
    bool strip, layered;
    Plies lower, upper; // Heights scaled by the smaller dielectric gap
    explicit Params(const Spec &s);
};

Vec graded(double length, double knee, int n);
Vec nodes(const Vec &edges);

struct Modes {
    Vec k;
    Matrix dual;
    Modes(const Lapack &lib, const Vec &edges, int start, int stop, bool left, bool right);
    Matrix admittance(const Lapack &lib, double h, bool grounded) const;
    Matrix grounded_stack(const Lapack &lib, const Plies &plies) const;

private:
    Vec key;
    Matrix face(const Lapack &lib, const Vec &factors) const;
};

void coated(const Lapack &lib, const Params &p, Result &out);

} // namespace pcbphys::field
