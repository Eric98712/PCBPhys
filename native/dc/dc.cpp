// SPDX-License-Identifier: GPL-3.0-only
#include "pcbphys_dc.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <array>
#include <cmath>
#include <new>
#include <vector>

namespace {

using Mesh = pcbphys_dc_mesh;
using Input = pcbphys_dc_input;
using Output = pcbphys_dc_output;
using Buffer = pcbphys_dc_buffer;
using Triplet = Eigen::Triplet<double>;
using Sparse = Eigen::SparseMatrix<double>;
using Dense = Eigen::MatrixXd;
using Drive = std::array<double, 128>;
using Face = std::array<int, 3>;
using std::size_t;

constexpr size_t max_entries = 32000000;
constexpr size_t max_faces = 16000000;
constexpr size_t max_vertices = 8000000;

struct Failure { int code; };

inline void require(bool condition, int status = PCBPHYS_DC_INVALID) {
    if (!condition) throw Failure{status};
}

template<class F>
int dispatch(F f) {
    try {
        f();
        return PCBPHYS_DC_OK;
    } catch (const Failure &e) {
        return e.code;
    } catch (const std::bad_alloc &) {
        return PCBPHYS_DC_LIMIT;
    } catch (...) {
        return PCBPHYS_DC_NUMERICAL;
    }
}

inline bool positive(double a) { return std::isfinite(a) && a > 0; }

inline void dimensions(size_t n, size_t p) {
    require(n && p && p <= 128);
    require(n <= max_entries / p, PCBPHYS_DC_LIMIT);
}

inline double *write(Buffer b, size_t n) {
    require(n <= max_entries, PCBPHYS_DC_LIMIT);
    require(b.count >= n && (n == 0 || b.data));
    if (n) std::fill_n(b.data, n, 0.0);
    return b.data;
}

inline int index_of(int64_t index, size_t size) {
    require(index >= 0 && size_t(index) < size);
    return static_cast<int>(index);
}

void validate(const Mesh &m, size_t dofs) {
    require(m.vertices && m.vertices <= max_vertices && m.faces && m.faces <= max_faces);
    require(m.triangles && m.dof && m.grad && m.area && m.sheet_s && m.rho_ohm_m);
    require(m.materials == 1 || m.materials == m.faces);
    for (size_t i = 0; i < m.vertices; ++i) index_of(m.dof[i], dofs);
    for (size_t t = 0; t < m.materials; ++t)
        require(positive(m.sheet_s[t]) && positive(m.rho_ohm_m[t]));
    for (size_t t = 0; t < m.faces; ++t) {
        require(positive(m.area[t]));
        const auto *q = m.triangles + 3*t;
        for (int k = 0; k < 3; ++k) index_of(q[k], m.vertices);
        require(q[0] != q[1] && q[0] != q[2] && q[1] != q[2]);
        const double *g = m.grad + 6*t;
        for (int k = 0; k < 6; ++k) require(std::isfinite(g[k]));
        // A constant potential contributes no gradient on any element.
        for (int k = 0; k < 2; ++k) {
            const double scale = std::max({std::abs(g[k]), std::abs(g[2+k]), std::abs(g[4+k])});
            require(scale > 0 && std::abs(g[k] + g[2+k] + g[4+k]) <= 1e-10 * scale);
        }
    }
}

inline Face nodes(const Mesh &m, size_t t) {
    const auto *q = m.triangles + 3*t;
    return {int(m.dof[q[0]]), int(m.dof[q[1]]), int(m.dof[q[2]])};
}

inline double weight(const Mesh &m, size_t t, bool stream = false) {
    const double s = m.sheet_s[m.materials == 1 ? 0 : t];
    const double w = stream ? m.area[t] / s : m.area[t] * s;
    require(positive(w), PCBPHYS_DC_NUMERICAL);
    return w;
}

// Track physical connectivity before coalescing entries. A right triangle
// can have a zero stiffness coefficient across its hypotenuse.
class Islands {
    std::vector<int> parent_;
    int root(int a) {
        while (parent_[a] >= 0) {
            const int b = parent_[a];
            if (parent_[b] >= 0) parent_[a] = parent_[b];
            a = b;
        }
        return a;
    }
public:
    explicit Islands(size_t n) : parent_(n, -1) {}
    void join(int a, int b) {
        a = root(a);
        b = root(b);
        if (a == b) return;
        if (parent_[a] > parent_[b]) std::swap(a,b);
        parent_[a] += parent_[b];
        parent_[b] = a;
    }
    int number(int32_t *component) {
        std::vector<int> label(parent_.size(), -1);
        int next = 0;
        for (size_t i = 0; i < label.size(); ++i) {
            int &id = label[root(int(i))];
            if (id < 0) id = next++;
            component[i] = id;
        }
        return next;
    }
};

// Only strictly lower coefficients are stored. Every off-diagonal g_ij
// contributes -g_ij to BOTH diagonals, including non-Delaunay elements,
// eliminated ideal contacts and distributed interfaces.
class Laplacian {
    std::vector<Triplet> entries_;
public:
    Islands islands;
    Sparse lower;
    std::vector<double> diagonal;

    explicit Laplacian(size_t n) : islands(n), lower(int(n), int(n)), diagonal(n) {}

    void edge(int a, int b, double value) {
        require(std::isfinite(value), PCBPHYS_DC_NUMERICAL);
        if (a == b) return;
        islands.join(a,b);
        if (!value) return;
        if (a < b) std::swap(a,b);
        entries_.emplace_back(a, b, value);
    }

    void sheet(const Mesh &m, bool stream = false) {
        if (entries_.empty()) entries_.reserve(3*m.faces);
        for (size_t t = 0; t < m.faces; ++t) {
            const Face ids = nodes(m,t);
            const double *g = m.grad + 6*t;
            const double a = weight(m,t,stream);
            for (int i = 1; i < 3; ++i) {
                for (int j = 0; j < i; ++j) {
                    const double dot = g[2*i]*g[2*j] + g[2*i+1]*g[2*j+1];
                    edge(ids[i], ids[j], a*dot);
                }
            }
        }
    }

    void contact(const Mesh &m, const pcbphys_dc_interface &c) {
        const int b = index_of(c.terminal, diagonal.size());
        require(positive(c.ohm_mm2) && c.count && c.count <= m.faces && c.faces);
        for (size_t k = 0; k < c.count; ++k) {
            const size_t t = index_of(c.faces[k], m.faces);
            const Face ids = nodes(m,t);
            // Integral of [N1,N2,N3,-1]^T [N1,N2,N3,-1] / R_contact.
            const double a = (m.area[t] / c.ohm_mm2)/12;
            require(positive(a), PCBPHYS_DC_NUMERICAL);
            for (int i = 0; i < 3; ++i) {
                edge(ids[i], b, -4*a);
                for (int j = 0; j < i; ++j) edge(ids[i], ids[j], a);
            }
        }
    }

    void finish() {
        lower.setFromTriplets(entries_.begin(), entries_.end());
        std::vector<Triplet>().swap(entries_);
        lower.prune(0.0);
        for (int j = 0; j < lower.outerSize(); ++j) {
            for (Sparse::InnerIterator it(lower,j); it; ++it) {
                diagonal[it.row()] -= it.value();
                diagonal[j] -= it.value();
            }
        }
        for (const double d : diagonal) require(std::isfinite(d), PCBPHYS_DC_NUMERICAL);
    }
};

// Extract the constrained, grounded matrix in a single ordered pass.
// One sparse factorization serves all independent unit-current drives.
class Factor {
    // Eigen 3.4 AMD accumulates many neighboring vertex IDs in a StorageIndex
    // before taking the bucket modulus. A large via/contact mesh can overflow
    // 32 bits here even when every individual index and nnz count fits.
    // Keep the assembly compact, but widen ordering and factorization.
    using Matrix = Eigen::SparseMatrix<double, Eigen::ColMajor, int64_t>;
    Eigen::SimplicialLDLT<Matrix> solver_;
public:
    Factor(const Laplacian &g, const std::vector<int> &free, int unknowns) {
        require(unknowns > 0, PCBPHYS_DC_NUMERICAL);
        Matrix a(unknowns, unknowns);
        a.reserve(g.lower.nonZeros() + unknowns);
        for (int j = 0; j < g.lower.outerSize(); ++j) {
            const int col = free[j];
            if (col < 0) continue;
            require(positive(g.diagonal[j]), PCBPHYS_DC_NUMERICAL);
            a.startVec(col);
            a.insertBack(col, col) = g.diagonal[j];
            for (Sparse::InnerIterator it(g.lower,j); it; ++it) {
                const int row = free[it.row()];
                if (row >= 0) a.insertBack(row,col) = it.value();
            }
        }
        a.finalize();
        solver_.compute(a);
        require(solver_.info() == Eigen::Success && (solver_.vectorD().array() > 0).all(),
                PCBPHYS_DC_NUMERICAL);
    }
    void solve(Dense &x) const {
        x = solver_.solve(x);
        require(solver_.info() == Eigen::Success && x.allFinite(), PCBPHYS_DC_NUMERICAL);
    }
};

template <typename F>
void coefficients(const pcbphys_dc_pair &pair, F f) {
    const auto &a = pair.positive;
    const auto &b = pair.negative;
    for (size_t i = 0; i < a.count; ++i) f(a.dof[i], a.weight[i]);
    for (size_t i = 0; i < b.count; ++i) f(b.dof[i], -b.weight[i]);
}

int island(const pcbphys_dc_tap &tap, const Output &out, size_t n, int error) {
    require(tap.count && tap.count <= max_vertices && tap.dof && tap.weight);
    int label = -1;
    double sum = 0;
    for (size_t i = 0; i < tap.count; ++i) {
        const int id = index_of(tap.dof[i], n);
        require(tap.weight[i] >= 0 && tap.weight[i] <= 1.0);
        sum += tap.weight[i];
        if (label < 0) label = out.component[id];
        require(label == out.component[id], error);
    }
    require(std::abs(sum-1.0) <= 1e-8);
    return label;
}

int check_pair(const pcbphys_dc_pair &pair, const Output &out, size_t n, int error) {
    const int a = island(pair.positive, out, n, error);
    require(a == island(pair.negative, out, n, error), error);
    return a;
}

std::vector<int> ground(const Input &job, Output &out) {
    std::vector<int> active(out.components, 0);
    for (size_t i = 0; i < job.drives; ++i) {
        out.problem_index = i;
        const int id = check_pair(job.drive[i], out, job.dofs, PCBPHYS_DC_OPEN_PORT);
        active[id] = 1;
    }
    for (size_t i = 0; i < job.observations; ++i) {
        out.problem_index = i;
        const auto &obs = job.observe[i];
        const int id = check_pair(obs, out, job.dofs, PCBPHYS_DC_OPEN_OBSERVATION);
        require(active[id], PCBPHYS_DC_IDLE_OBSERVATION);
        if (obs.kelvin_link != -1) {
            const auto &r = job.link[index_of(obs.kelvin_link, job.links)];
            require(!r.wall && positive(obs.reference_ohm));
            require(out.component[r.a] == id, PCBPHYS_DC_OPEN_KELVIN);
        }
    }
    for (size_t j = 0; j < job.links; ++j) {
        const auto &l = job.link[j];
        if (l.wall) {
            const int a = island(l.mean_a, out, job.dofs, PCBPHYS_DC_INVALID);
            const int b = island(l.mean_b, out, job.dofs, PCBPHYS_DC_INVALID);
            require(a == b && a == out.component[l.a] && b == out.component[l.b]);
        }
    }
    std::vector<int> free(job.dofs, -1);
    out.driven = 0;
    out.unknowns = 0;
    for (size_t i = 0; i < job.dofs; ++i) {
        int &state = active[out.component[i]];
        if (state == 1) {
            ++out.driven;
            state = 2; // first DOF in each driven component is its datum
        } else if (state == 2) {
            free[i] = int(out.unknowns++);
        }
    }
    return free;
}

// Stable residual is assembled from edge drops, including eliminated datum
// equations. Direct multiplication can lose the small drop of a long winding.
double balance(const Input &job, const Laplacian &g, const double *x,
               bool stable, std::vector<double> &r) {
    const size_t p = job.drives;
    for (size_t i = 0; i < job.dofs; ++i)
        for (size_t k = 0; k < p; ++k)
            r[i*p+k] = stable ? 0.0 : g.diagonal[i] * x[i*p+k];
    for (int j = 0; j < g.lower.outerSize(); ++j) {
        const size_t b = size_t(j)*p;
        for (Sparse::InnerIterator it(g.lower,j); it; ++it) {
            const double value = it.value();
            const size_t a = size_t(it.row())*p;
            for (size_t k = 0; k < p; ++k) {
                if (stable) {
                    const double drop = value * (x[b+k] - x[a+k]);
                    r[a+k] += drop;
                    r[b+k] -= drop;
                } else {
                    r[a+k] += value * x[b+k];
                    r[b+k] += value * x[a+k];
                }
            }
        }
    }
    for (size_t k = 0; k < p; ++k)
        coefficients(job.drive[k], [&](size_t i, double w){ r[i*p+k] -= w; });
    double maximum = 0;
    for (double v : r) {
        require(std::isfinite(v), PCBPHYS_DC_NUMERICAL);
        maximum = std::max(maximum, std::abs(v));
    }
    return maximum;
}

void solve(const Input &job, const Laplacian &g, Output &out) {
    const size_t n = job.dofs, p = job.drives;
    double *x = write(out.voltage, n*p);
    const auto free = ground(job,out);
    Dense rhs = Dense::Zero(out.unknowns,p);
    for (size_t k = 0; k < p; ++k) {
        out.problem_index = k;
        coefficients(job.drive[k], [&](size_t i, double w){
            if (free[i] >= 0) rhs(free[i],k) += w;
        });
        require(out.unknowns && !rhs.col(k).isZero(0.0), PCBPHYS_DC_SHORT_PORT);
    }
    Factor factor(g, free, int(out.unknowns));
    factor.solve(rhs);
    for (size_t i = 0; i < n; ++i)
        if (free[i] >= 0)
            for (size_t k = 0; k < p; ++k) x[i*p+k] = rhs(free[i],k);
    std::vector<double> r(n*p);
    out.refinements = 0;
    out.initial_residual = out.max_kcl = balance(job,g,x,false,r);
    if (out.max_kcl <= 1e-9) return;
    out.max_kcl = balance(job,g,x,true,r);
    while (out.max_kcl > 1e-10 && out.refinements < 3) {
        for (size_t i = 0; i < n; ++i)
            if (free[i] >= 0)
                for (size_t k = 0; k < p; ++k) rhs(free[i],k) = r[i*p+k];
        factor.solve(rhs);
        std::vector<double> trial(n*p);
        for (size_t i = 0; i < n; ++i)
            if (free[i] >= 0)
                for (size_t k = 0; k < p; ++k) trial[i*p+k] = x[i*p+k] - rhs(free[i],k);
        const double maximum = balance(job,g,trial.data(),true,r);
        if (maximum >= out.max_kcl) break;
        std::copy(trial.begin(),trial.end(),x);
        out.max_kcl = maximum;
        ++out.refinements;
    }
}

// Integrate Joule losses from the solved field independently of X^T G X.
// Every row is a multiport contribution; preserve cross terms between drives.
void sheet_grams(const Mesh &m, const int32_t *layers, size_t p, const double *x,
                 double *grams, bool stream = false) {
    Drive dx, dy;
    for (size_t t = 0; t < m.faces; ++t) {
        const Face ids = nodes(m,t);
        const double *g = m.grad + 6*t;
        const double root = std::sqrt(weight(m,t,stream));
        for (size_t k = 0; k < p; ++k) {
            const double v0 = x[ids[0]*p+k];
            const double d1 = x[ids[1]*p+k] - v0;
            const double d2 = x[ids[2]*p+k] - v0;
            dx[k] = (g[2]*d1 + g[4]*d2)*root;
            dy[k] = (g[3]*d1 + g[5]*d2)*root;
        }
        double *gram = grams + (layers ? size_t(layers[t])*p*p : 0);
        for (size_t k = 0; k < p; ++k)
            for (size_t j = 0; j <= k; ++j)
                gram[k*p+j] += dx[k]*dx[j] + dy[k]*dy[j];
    }
}

void contact_gram(const Mesh &m, const pcbphys_dc_interface &c, size_t p,
                  const double *x, double *gram) {
    Drive v0, v1, v2, sum;
    for (size_t k = 0; k < c.count; ++k) {
        const size_t t = c.faces[k];
        const Face ids = nodes(m,t);
        const double a = (m.area[t]/c.ohm_mm2)/12;
        for (size_t i = 0; i < p; ++i) {
            const double v = x[c.terminal*p+i];
            v0[i] = x[ids[0]*p+i] - v;
            v1[i] = x[ids[1]*p+i] - v;
            v2[i] = x[ids[2]*p+i] - v;
            sum[i] = v0[i]+v1[i]+v2[i];
        }
        for (size_t i = 0; i < p; ++i)
            for (size_t j = 0; j <= i; ++j)
                gram[i*p+j] += a * (sum[i]*sum[j] + v0[i]*v0[j] + v1[i]*v1[j] + v2[i]*v2[j]);
    }
}

void mirror(double *gram, size_t p) {
    for (size_t i = 0; i < p; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            require(std::isfinite(gram[i*p+j]), PCBPHYS_DC_NUMERICAL);
            gram[j*p+i] = gram[i*p+j];
        }
    }
}

// The datum is immaterial since both taps are normalized. Subtract it
// explicitly to preserve precision on nearly equipotential via rims.
double tap_voltage(const pcbphys_dc_tap &tap, const double *x, size_t p, size_t k,
                   double datum) {
    double result = 0;
    for (size_t i = 0; i < tap.count; ++i)
        result += tap.weight[i] * (x[tap.dof[i]*p+k] - datum);
    return result;
}

double drop(const pcbphys_dc_tap &a, const pcbphys_dc_tap &b,
            const double *x, size_t p, size_t k) {
    const double datum = x[a.dof[0]*p+k];
    const double v = tap_voltage(a,x,p,k,datum) - tap_voltage(b,x,p,k,datum);
    require(std::isfinite(v), PCBPHYS_DC_NUMERICAL);
    return v;
}

void responses(const Input &job, Output &out, size_t walls) {
    const size_t p = job.drives;
    const double *x = out.voltage.data;
    double *z = write(out.z, p*p);
    double *h = write(out.h, job.observations*p);
    double *kelvin = write(out.kelvin, job.observations*p);
    double *branch = write(out.branch, job.links*p);
    double *layers = write(out.layer_loss, job.layers*p*p);
    double *contacts = write(out.interface_loss, job.interfaces*p*p);
    double *shells = write(out.wall_loss, walls*p*p);
    Dense total = Dense::Zero(p,p);
    auto add = [&](double *gram) {
        mirror(gram,p);
        total += Eigen::Map<const Dense>(gram,p,p); // symmetric
    };
    sheet_grams(*job.mesh, job.layer, p, x, layers);
    for (size_t i = 0; i < job.layers; ++i) add(layers+i*p*p);
    for (size_t i = 0; i < job.interfaces; ++i) {
        contact_gram(*job.mesh, job.contact[i], p, x, contacts+i*p*p);
        add(contacts+i*p*p);
    }
    for (size_t i = 0; i < job.links; ++i) {
        const auto &l = job.link[i];
        double *row = branch+i*p;
        for (size_t k = 0; k < p; ++k) {
            const double v = l.wall ? drop(l.mean_a,l.mean_b,x,p,k)
                                    : x[l.a*p+k] - x[l.b*p+k];
            row[k] = v / l.ohm;
            require(std::isfinite(row[k]), PCBPHYS_DC_NUMERICAL);
        }
        if (l.wall) {
            sheet_grams(*l.wall,nullptr,p,x,shells);
            add(shells);
            shells += p*p;
        } else {
            for (size_t a = 0; a < p; ++a)
                for (size_t b = 0; b < p; ++b)
                    total(a,b) += row[a]*row[b]*l.ohm;
        }
    }
    for (size_t i = 0; i < job.observations; ++i) {
        const auto &o = job.observe[i];
        for (size_t k = 0; k < p; ++k) {
            h[i*p+k] = drop(o.positive,o.negative,x,p,k);
            if (o.kelvin_link >= 0) {
                kelvin[i*p+k] = h[i*p+k] - o.reference_ohm * branch[o.kelvin_link*p+k];
                require(std::isfinite(kelvin[i*p+k]), PCBPHYS_DC_NUMERICAL);
            }
        }
    }
    for (size_t i = 0; i < p; ++i)
        for (size_t k = 0; k < p; ++k)
            z[i*p+k] = drop(job.drive[i].positive,job.drive[i].negative,x,p,k);

    // Do not symmetrize the returned Z matrix. Its asymmetry is a diagnostic.
    Dense symmetric(p,p);
    out.power_mismatch = out.reciprocity_mismatch = 0;
    double max_r = z[0];
    out.min_resistance = z[0];
    for (size_t i = 0; i < p; ++i) {
        out.min_resistance = std::min(out.min_resistance,z[i*p+i]);
        max_r = std::max(max_r,z[i*p+i]);
        for (size_t k = 0; k < p; ++k) {
            symmetric(i,k) = (z[i*p+k]+z[k*p+i])/2;
            const double weight = std::sqrt(std::max(z[i*p+i],1e-30))
                                * std::sqrt(std::max(z[k*p+k],1e-30));
            const double power = std::abs(total(i,k) - z[i*p+k]) / weight;
            const double reciprocity = std::abs(z[i*p+k] - z[k*p+i]) / weight;
            require(std::isfinite(power) && std::isfinite(reciprocity), PCBPHYS_DC_NUMERICAL);
            out.power_mismatch = std::max(out.power_mismatch,power);
            out.reciprocity_mismatch = std::max(out.reciprocity_mismatch,reciprocity);
        }
    }
    require(symmetric.allFinite(), PCBPHYS_DC_NUMERICAL);
    Eigen::SelfAdjointEigenSolver<Dense> eig(symmetric,Eigen::EigenvaluesOnly);
    require(eig.info() == Eigen::Success && eig.eigenvalues().allFinite(), PCBPHYS_DC_NUMERICAL);
    out.min_eigenvalue = eig.eigenvalues()[0];
    out.passed = out.max_kcl <= 1e-7 && out.power_mismatch <= 1e-7 &&
                 out.reciprocity_mismatch <= 1e-7 && out.min_eigenvalue >= -1e-10*max_r &&
                 out.min_resistance > 0;
}

void evaluate(const Input &job, Output &out) {
    dimensions(job.dofs,job.drives);
    require(job.layers && job.layers <= max_vertices && job.observations <= 2048 &&
            job.interfaces <= max_vertices && job.links <= max_vertices);
    require(job.mesh && job.layer && job.drive && (!job.observations || job.observe) &&
            (!job.interfaces || job.contact) && (!job.links || job.link));
    require(out.component && out.component_count >= job.dofs);
    validate(*job.mesh,job.dofs);
    for (size_t t = 0; t < job.mesh->faces; ++t) index_of(job.layer[t], job.layers);
    size_t walls = 0, faces = job.mesh->faces, contact_faces = 0;
    Laplacian g(job.dofs);
    g.sheet(*job.mesh);
    for (size_t i = 0; i < job.interfaces; ++i) {
        const auto &c = job.contact[i];
        require(c.count <= max_faces-contact_faces, PCBPHYS_DC_LIMIT);
        contact_faces += c.count;
        g.contact(*job.mesh,c);
    }
    for (size_t i = 0; i < job.links; ++i) {
        const auto &l = job.link[i];
        const int a = index_of(l.a,job.dofs);
        const int b = index_of(l.b,job.dofs);
        require(a != b && positive(l.ohm));
        if (l.wall) {
            ++walls;
            require(l.wall->faces <= max_faces-faces, PCBPHYS_DC_LIMIT);
            faces += l.wall->faces;
            validate(*l.wall,job.dofs);
            g.sheet(*l.wall);
        } else {
            g.edge(a,b,-1/l.ohm);
        }
    }
    g.finish();
    out.components = g.islands.number(out.component);
    out.matrix_nnz = job.dofs + 2*g.lower.nonZeros();
    solve(job,g,out);
    responses(job,out,walls);
}

void fields(const Mesh &m, size_t n, size_t p, const double *x, const double *amps,
            Buffer potential, Buffer current, Buffer loss) {
    dimensions(n,p);
    validate(m,n);
    require(x && amps);
    double *v = write(potential,m.vertices);
    double *j = write(current,2*m.faces);
    double *q = write(loss,m.faces);
    for (size_t i = 0; i < m.vertices; ++i) {
        double u = 0;
        for (size_t k = 0; k < p; ++k) u += x[m.dof[i]*p+k]*amps[k];
        require(std::isfinite(u), PCBPHYS_DC_NUMERICAL);
        v[i] = u;
    }
    for (size_t t = 0; t < m.faces; ++t) {
        const auto *ids = m.triangles + 3*t;
        const double d1 = v[ids[1]]-v[ids[0]], d2 = v[ids[2]]-v[ids[0]];
        const double *g = m.grad + 6*t;
        const double dx = d1*g[2] + d2*g[4], dy = d1*g[3] + d2*g[5];
        const double rho = m.rho_ohm_m[m.materials == 1 ? 0 : t];
        j[2*t]   = -dx * 1e-3 / rho;
        j[2*t+1] = -dy * 1e-3 / rho;
        q[t] = (dx*dx + dy*dy) * weight(m,t);
        require(std::isfinite(j[2*t]) && std::isfinite(j[2*t+1]) && std::isfinite(q[t]),
                PCBPHYS_DC_NUMERICAL);
    }
}

// On admissible planar sheets solve the complementary stream problem with
// prescribed boundary values. Its energy is independent of the primal X.
void upper(const Mesh &m, size_t n, size_t p, size_t count, const int64_t *fixed,
           const double *values, Buffer output) {
    dimensions(n,p);
    validate(m,n);
    require(count && count <= max_vertices && fixed && values);
    double *gram = write(output,p*p);
    std::vector<double> stream(n*p);
    std::vector<int> free(n,0);
    for (size_t i = 0; i < count; ++i) {
        const int a = index_of(fixed[i],n);
        for (size_t k = 0; k < p; ++k) {
            const double value = values[i*p+k];
            require(std::isfinite(value) && (!free[a] || stream[a*p+k] == value));
            stream[a*p+k] = value;
        }
        free[a] = -1;
    }
    int unknowns = 0;
    for (int &i : free) if (i >= 0) i = unknowns++;
    if (unknowns) {
        Laplacian g(n);
        g.sheet(m,true);
        g.finish();
        std::vector<int32_t> comp(n);
        require(g.islands.number(comp.data()) == 1);
        Dense rhs = Dense::Zero(unknowns,p);
        for (int j = 0; j < g.lower.outerSize(); ++j) {
            for (Sparse::InnerIterator it(g.lower,j); it; ++it) {
                const int i = int(it.row());
                if ((free[i] < 0) == (free[j] < 0)) continue;
                const int a = free[i] < 0 ? j : i;
                const int b = free[i] < 0 ? i : j;
                for (size_t k = 0; k < p; ++k)
                    rhs(free[a],k) -= it.value()*stream[b*p+k];
            }
        }
        Factor(g,free,unknowns).solve(rhs);
        for (size_t i = 0; i < n; ++i)
            if (free[i] >= 0)
                for (size_t k = 0; k < p; ++k) stream[i*p+k] = rhs(free[i],k);
    }
    sheet_grams(m,nullptr,p,stream.data(),gram,true);
    mirror(gram,p);
}

struct Side {
    uint64_t code;
    int index; // face * 3 + local side
    bool operator<(const Side &b) const {
        return code < b.code || (code == b.code && index < b.index);
    }
};

std::vector<Side> sorted_edges(const int64_t *triangles, size_t faces) {
    std::vector<Side> sides;
    sides.reserve(3*faces);
    for (size_t t = 0; t < faces; ++t) {
        const auto *q = triangles + 3*t;
        for (size_t k = 0; k < 3; ++k) {
            uint64_t a = q[k], b = q[(k+1)%3];
            if (a > b) std::swap(a,b);
            sides.push_back({(a<<32)|b,int(3*t+k)});
        }
    }
    std::sort(sides.begin(),sides.end());
    return sides;
}

void refine(size_t vertices, size_t faces, size_t limit, const double *xy,
            const int64_t *triangles, Buffer out, int64_t *children,
            size_t capacity, size_t &used) {
    require(vertices && vertices <= max_vertices && faces && faces <= max_faces/4);
    require(xy && triangles && out.data && children && capacity >= 12*faces);
    require(vertices <= limit, PCBPHYS_DC_LIMIT);
    require(out.count >= 2*vertices);
    for (size_t i = 0; i < 2*vertices; ++i) require(std::isfinite(xy[i]));
    for (size_t t = 0; t < faces; ++t) {
        const int64_t *q = triangles + 3*t;
        for (int i = 0; i < 3; ++i) {
            index_of(q[i], vertices);
            require(q[i] != q[(i+1)%3]);
            children[12*t+4*i] = q[i];
        }
    }
    std::copy_n(xy,2*vertices,out.data);
    used = vertices;
    // Child rows are [a,ab,ca], [ab,b,bc], [ca,bc,c], [ab,bc,ca].
    constexpr int offsets[3][3] = {{1,3,9},{5,7,10},{2,6,11}};
    const auto sides = sorted_edges(triangles,faces);
    for (size_t i = 0; i < sides.size(); ++i) {
        const auto code = sides[i].code;
        if (!i || sides[i-1].code != code) {
            const int a = int(code>>32), b = int(code & 0xffffffffu);
            require(used < limit && used < max_vertices, PCBPHYS_DC_LIMIT);
            require(used < out.count/2);
            for (int k = 0; k < 2; ++k) {
                const double mid = 0.5*(xy[2*a+k]+xy[2*b+k]);
                require(std::isfinite(mid), PCBPHYS_DC_NUMERICAL);
                out.data[2*used+k] = mid;
            }
            ++used;
        } else {
            require(i < 2 || sides[i-2].code != code, PCBPHYS_DC_NONMANIFOLD);
        }
        const size_t pos = sides[i].index;
        for (int offset : offsets[pos%3]) children[12*(pos/3)+offset] = int64_t(used-1);
    }
}

void flux(const Mesh &m, size_t n, size_t p, const double *xy, const double *x,
          const double *z, Buffer output, pcbphys_dc_edge &worst) {
    dimensions(n,p);
    validate(m,n);
    require(x && z && xy);
    for (size_t i = 0; i < 2*m.vertices; ++i) require(std::isfinite(xy[i]));
    for (size_t i = 0; i < n*p; ++i) require(std::isfinite(x[i]));
    for (size_t i = 0; i < p; ++i) require(positive(z[i*p+i]), PCBPHYS_DC_NUMERICAL);
    double *total = write(output,p);
    worst = {-1,-1,-1,-1,0};
    // Sort by geometric vertex IDs. Coincident layers and ideal ties must
    // not create spurious shared edges.
    const auto sides = sorted_edges(m.triangles,m.faces);
    for (size_t i = 1; i < sides.size(); ++i) {
        const auto code = sides[i].code;
        if (sides[i-1].code != code) continue;
        require(i+1 == sides.size() || sides[i+1].code != code, PCBPHYS_DC_NONMANIFOLD);
        const int a = int(code>>32), b = int(code & 0xffffffffu);
        if (m.dof[a] == m.dof[b]) continue;
        const double nx = xy[2*b+1]-xy[2*a+1], ny = xy[2*a]-xy[2*b];
        Drive jump;
        for (int s = 0; s < 2; ++s) {
            const int t = sides[i-1+s].index/3;
            const Face ids = nodes(m,t);
            const double *g = m.grad + 6*t;
            const double scale = std::sqrt(m.sheet_s[m.materials == 1 ? 0 : t]);
            const double f1 = (nx*g[2] + ny*g[3]) * scale;
            const double f2 = (nx*g[4] + ny*g[5]) * scale;
            for (size_t k = 0; k < p; ++k) {
                const double v0 = x[ids[0]*p+k];
                const double v = f1*(x[ids[1]*p+k]-v0) + f2*(x[ids[2]*p+k]-v0);
                if (!s) jump[k] = v;
                else jump[k] -= v;
            }
        }
        for (size_t k = 0; k < p; ++k) {
            const double q = jump[k]*jump[k]/z[k*p+k];
            total[k] += q;
            if (q > worst.contribution)
                worst = {sides[i-1].index/3,a,b,int64_t(k),q};
        }
    }
    for (size_t i = 0; i < p; ++i) require(std::isfinite(total[i]), PCBPHYS_DC_NUMERICAL);
}

} // namespace

extern "C" int pcbphys_dc_solve(const pcbphys_dc_input *job, pcbphys_dc_output *out) {
    return dispatch([&]{
        require(job && out);
        evaluate(*job,*out);
    });
}

extern "C" int pcbphys_dc_refine(size_t vertices, size_t faces, size_t limit,
                                 const double *xy, const int64_t *triangles,
                                 pcbphys_dc_buffer out, int64_t *children,
                                 size_t capacity, size_t *used) {
    return dispatch([&]{
        require(used);
        refine(vertices,faces,limit,xy,triangles,out,children,capacity,*used);
    });
}

extern "C" int pcbphys_dc_fields(const pcbphys_dc_mesh *mesh, size_t dofs, size_t drives,
                                 const double *voltage, const double *amps,
                                 pcbphys_dc_buffer potential, pcbphys_dc_buffer j,
                                 pcbphys_dc_buffer loss) {
    return dispatch([&]{
        require(mesh);
        fields(*mesh,dofs,drives,voltage,amps,potential,j,loss);
    });
}

extern "C" int pcbphys_dc_upper(const pcbphys_dc_mesh *mesh, size_t dofs, size_t drives,
                                size_t fixed_count, const int64_t *fixed, const double *values,
                                pcbphys_dc_buffer gram) {
    return dispatch([&]{
        require(mesh);
        upper(*mesh,dofs,drives,fixed_count,fixed,values,gram);
    });
}

extern "C" int pcbphys_dc_flux(const pcbphys_dc_mesh *mesh, size_t dofs, size_t drives,
                               const double *xy_mm, const double *voltage, const double *z,
                               pcbphys_dc_buffer per_port, pcbphys_dc_edge *worst) {
    return dispatch([&]{
        require(mesh && worst);
        flux(*mesh,dofs,drives,xy_mm,voltage,z,per_port,*worst);
    });
}
