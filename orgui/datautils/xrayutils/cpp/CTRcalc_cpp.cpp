#include <algorithm>
#include <array>
#include <atomic>
#include <numeric>
#include <cmath>
#include <complex>
#include <cstring>
#include <cstdint>
#include <list>
#include <map>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <xxhash.h>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "CTRthreads.hpp"

namespace py = pybind11;

using complex128 = std::complex<double>;

using Array1D = py::array_t<double, py::array::c_style>;
using Array2D = py::array_t<double, py::array::c_style>;
using Array3D = py::array_t<double, py::array::c_style>;
using ComplexArray1D = py::array_t<complex128, py::array::c_style>;
using ComplexArray2D = py::array_t<complex128, py::array::c_style>;
using IntArray1D = py::array_t<std::int64_t, py::array::c_style>;

constexpr std::size_t form_factor_cache_default_budget = 256ULL * 1024 * 1024;

struct Hash128 {
    std::uint64_t low;
    std::uint64_t high;
};

Hash128 hash_values(const double *values, const std::size_t count) {
    const XXH128_hash_t hash = XXH3_128bits(values, count * sizeof(double));
    return {hash.low64, hash.high64};
}

bool same_hash(const Hash128 &left, const Hash128 &right) {
    return left.low == right.low && left.high == right.high;
}

struct CachedSpecies {
    std::array<double, 13> row;
    Hash128 hash;
    std::shared_ptr<const std::vector<double>> values;
    // Valid once inserted into FormFactorCache::lru_; lets touch() splice
    // this entry to the LRU tail in O(1) instead of scanning lru_.
    std::list<std::shared_ptr<CachedSpecies>>::iterator lru_it;
};

struct CachedQGrid {
    std::shared_ptr<const std::vector<double>> q2;
    Hash128 hash;
    std::vector<std::shared_ptr<CachedSpecies>> species;
};

class FormFactorCache {
public:
    bool enabled() {
        std::lock_guard<std::mutex> lock(mutex_);
        return budget_bytes_ != 0;
    }

    std::shared_ptr<const std::vector<double>> find(
        const std::vector<double> &q2,
        const std::array<double, 13> &row
    ) {
        const Hash128 q_hash = hash_values(q2.data(), q2.size());
        const Hash128 row_hash = hash_values(row.data(), row.size());
        std::lock_guard<std::mutex> lock(mutex_);
        auto grid = find_grid(q2, q_hash);
        if (grid == grids_.end()) {
            ++misses_;
            return nullptr;
        }
        for (const auto &species : (*grid)->species) {
            if (same_hash(species->hash, row_hash)
                && std::memcmp(species->row.data(), row.data(), sizeof(row)) == 0) {
                touch(species);
                ++hits_;
                return species->values;
            }
        }
        ++misses_;
        return nullptr;
    }

    std::shared_ptr<const std::vector<double>> insert_or_get(
        const std::vector<double> &q2,
        const std::array<double, 13> &row,
        std::vector<double> values
    ) {
        const Hash128 q_hash = hash_values(q2.data(), q2.size());
        const Hash128 row_hash = hash_values(row.data(), row.size());
        std::lock_guard<std::mutex> lock(mutex_);
        auto grid = find_grid(q2, q_hash);
        if (grid != grids_.end()) {
            for (const auto &species : (*grid)->species) {
                if (same_hash(species->hash, row_hash)
                    && std::memcmp(species->row.data(), row.data(), sizeof(row)) == 0) {
                    touch(species);
                    ++hits_;
                    return species->values;
                }
            }
        }

        const std::size_t values_bytes = values.size() * sizeof(double);
        const std::size_t q_bytes = grid == grids_.end() ? q2.size() * sizeof(double) : 0;
        if (values_bytes + q_bytes > budget_bytes_) {
            return std::make_shared<const std::vector<double>>(std::move(values));
        }
        if (grid == grids_.end()) {
            auto new_grid = std::make_shared<CachedQGrid>();
            new_grid->q2 = std::make_shared<const std::vector<double>>(q2);
            new_grid->hash = q_hash;
            grids_.push_back(new_grid);
            grid = std::prev(grids_.end());
            grid_index_[q_hash.low].push_back(grid);
            resident_bytes_ += q_bytes;
        }
        auto species = std::make_shared<CachedSpecies>();
        species->row = row;
        species->hash = row_hash;
        species->values = std::make_shared<const std::vector<double>>(std::move(values));
        (*grid)->species.push_back(species);
        lru_.push_back(species);
        species->lru_it = std::prev(lru_.end());
        resident_bytes_ += values_bytes;
        evict_to_budget();
        return species->values;
    }

    void clear() {
        std::lock_guard<std::mutex> lock(mutex_);
        grids_.clear();
        grid_index_.clear();
        lru_.clear();
        resident_bytes_ = 0;
    }

    void reset_statistics() {
        std::lock_guard<std::mutex> lock(mutex_);
        hits_ = 0;
        misses_ = 0;
        evictions_ = 0;
    }

    void set_budget(const std::size_t bytes) {
        std::lock_guard<std::mutex> lock(mutex_);
        budget_bytes_ = bytes;
        evict_to_budget();
    }

    py::dict statistics() {
        std::lock_guard<std::mutex> lock(mutex_);
        py::dict result;
        result["hits"] = hits_;
        result["misses"] = misses_;
        result["evictions"] = evictions_;
        result["resident_bytes"] = resident_bytes_;
        result["budget_bytes"] = budget_bytes_;
        result["q_grids"] = grids_.size();
        result["species_entries"] = lru_.size();
        return result;
    }

private:
    using GridList = std::list<std::shared_ptr<CachedQGrid>>;

    // Bucketed by the low 64 bits of the Q-grid's hash; find_grid still
    // verifies the full 128-bit hash and the raw Q2 values within a bucket,
    // so a same-bucket collision can only cost extra comparisons, never a
    // wrong result.
    GridList::iterator find_grid(const std::vector<double> &q2, const Hash128 &hash) {
        const auto bucket = grid_index_.find(hash.low);
        if (bucket == grid_index_.end()) {
            return grids_.end();
        }
        for (const auto &grid : bucket->second) {
            const auto &stored = *(*grid)->q2;
            if (same_hash((*grid)->hash, hash) && stored.size() == q2.size()
                && std::memcmp(stored.data(), q2.data(), q2.size() * sizeof(double)) == 0) {
                return grid;
            }
        }
        return grids_.end();
    }

    void touch(const std::shared_ptr<CachedSpecies> &species) {
        lru_.splice(lru_.end(), lru_, species->lru_it);
    }

    void evict_to_budget() {
        while (resident_bytes_ > budget_bytes_ && !lru_.empty()) {
            const auto species = lru_.front();
            lru_.pop_front();
            for (auto grid = grids_.begin(); grid != grids_.end(); ++grid) {
                auto &entries = (*grid)->species;
                for (auto entry = entries.begin(); entry != entries.end(); ++entry) {
                    if (*entry == species) {
                        resident_bytes_ -= (*entry)->values->size() * sizeof(double);
                        entries.erase(entry);
                        ++evictions_;
                        if (entries.empty()) {
                            resident_bytes_ -= (*grid)->q2->size() * sizeof(double);
                            auto &bucket = grid_index_[(*grid)->hash.low];
                            bucket.erase(
                                std::remove(bucket.begin(), bucket.end(), grid),
                                bucket.end()
                            );
                            if (bucket.empty()) {
                                grid_index_.erase((*grid)->hash.low);
                            }
                            grids_.erase(grid);
                        }
                        goto evicted;
                    }
                }
            }
        evicted:;
        }
    }

    std::mutex mutex_;
    GridList grids_;
    std::unordered_map<std::uint64_t, std::vector<GridList::iterator>> grid_index_;
    std::list<std::shared_ptr<CachedSpecies>> lru_;
    std::size_t budget_bytes_ = form_factor_cache_default_budget;
    std::size_t resident_bytes_ = 0;
    std::uint64_t hits_ = 0;
    std::uint64_t misses_ = 0;
    std::uint64_t evictions_ = 0;
};

FormFactorCache &form_factor_cache() {
    static FormFactorCache cache;
    return cache;
}

py::dict form_factor_cache_stats() {
    return form_factor_cache().statistics();
}

void reset_form_factor_cache_stats() {
    form_factor_cache().reset_statistics();
}

struct Matrix3 {
    double value[3][3];
};

struct Inputs {
    py::buffer_info h;
    py::buffer_info k;
    py::buffer_info l;
    py::buffer_info basis;
    py::buffer_info f_factors;
    py::buffer_info ref_hkl_transform;
    py::buffer_info b_mat;
    py::buffer_info r_mat;
    py::buffer_info r_mat_inv;
    py::buffer_info coherent_domain_matrix;
    py::buffer_info coherent_domain_occupancy;
};

inline const double *ptr(const py::buffer_info &info) {
    return static_cast<const double *>(info.ptr);
}

void require_shape(
    const py::buffer_info &info,
    const int ndim,
    const char *name
) {
    if (info.ndim != ndim) {
        throw py::value_error(
            std::string(name) + " has unexpected number of dimensions"
        );
    }
}

Inputs request_inputs(
    const Array1D &h,
    const Array1D &k,
    const Array1D &l,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &ref_hkl_transform,
    const Array2D &b_mat,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy
) {
    Inputs inputs{
        h.request(),
        k.request(),
        l.request(),
        basis.request(),
        f_factors.request(),
        ref_hkl_transform.request(),
        b_mat.request(),
        r_mat.request(),
        r_mat_inv.request(),
        coherent_domain_matrix.request(),
        coherent_domain_occupancy.request(),
    };

    require_shape(inputs.h, 1, "h");
    require_shape(inputs.k, 1, "k");
    require_shape(inputs.l, 1, "l");
    require_shape(inputs.basis, 2, "basis");
    require_shape(inputs.f_factors, 2, "f_factors");
    require_shape(inputs.ref_hkl_transform, 2, "refHKLTransform");
    require_shape(inputs.b_mat, 2, "B_mat");
    require_shape(inputs.r_mat, 2, "R_mat");
    require_shape(inputs.r_mat_inv, 2, "R_mat_inv");
    require_shape(inputs.coherent_domain_matrix, 3, "coherentDomainMatrix");
    require_shape(
        inputs.coherent_domain_occupancy,
        1,
        "coherentDomainOccupancy"
    );

    const auto n = inputs.h.shape[0];
    if (inputs.k.shape[0] != n || inputs.l.shape[0] != n) {
        throw py::value_error("h, k, and l must have the same length");
    }
    if (inputs.basis.shape[1] < 7) {
        throw py::value_error("basis must have at least 7 columns");
    }
    if (inputs.f_factors.shape[0] != inputs.basis.shape[0]
        || inputs.f_factors.shape[1] < 13) {
        throw py::value_error(
            "f_factors must have one row per basis atom and at least 13 columns"
        );
    }
    if (inputs.ref_hkl_transform.shape[0] != 3
        || inputs.ref_hkl_transform.shape[1] != 3
        || inputs.b_mat.shape[0] != 3
        || inputs.b_mat.shape[1] != 3
        || inputs.r_mat.shape[0] != 3
        || inputs.r_mat.shape[1] != 3
        || inputs.r_mat_inv.shape[0] != 3
        || inputs.r_mat_inv.shape[1] != 3) {
        throw py::value_error("transform matrices must be shape (3, 3)");
    }
    if (inputs.coherent_domain_matrix.shape[1] != 3
        || inputs.coherent_domain_matrix.shape[2] != 4) {
        throw py::value_error(
            "coherentDomainMatrix must have shape (N, 3, 4)"
        );
    }
    if (inputs.coherent_domain_occupancy.shape[0]
        != inputs.coherent_domain_matrix.shape[0]) {
        throw py::value_error(
            "coherentDomainOccupancy length must match coherentDomainMatrix"
        );
    }
    return inputs;
}

inline double get2(
    const double *data,
    const py::buffer_info &info,
    const py::ssize_t i,
    const py::ssize_t j
) {
    return data[i * info.shape[1] + j];
}

inline double get3(
    const double *data,
    const py::buffer_info &info,
    const py::ssize_t i,
    const py::ssize_t j,
    const py::ssize_t k
) {
    return data[(i * info.shape[1] + j) * info.shape[2] + k];
}

std::unique_ptr<Matrix3[]> effective_domain_matrices(
    const py::buffer_info &coherent_domain_matrix,
    const py::buffer_info &r_mat_info,
    const py::buffer_info &r_mat_inv_info
) {
    const auto n_domains = coherent_domain_matrix.shape[0];
    const double *domain = ptr(coherent_domain_matrix);
    const double *r_mat = ptr(r_mat_info);
    const double *r_mat_inv = ptr(r_mat_inv_info);
    auto matrices = std::make_unique<Matrix3[]>(n_domains);

    for (py::ssize_t d = 0; d < n_domains; ++d) {
        for (int row = 0; row < 3; ++row) {
            for (int col = 0; col < 3; ++col) {
                double value = 0.0;
                for (int left = 0; left < 3; ++left) {
                    for (int right = 0; right < 3; ++right) {
                        value += (
                            r_mat_inv[row * 3 + left]
                            * get3(
                                domain,
                                coherent_domain_matrix,
                                d,
                                left,
                                right
                            )
                            * r_mat[right * 3 + col]
                        );
                    }
                }
                matrices[d].value[row][col] = value;
            }
        }
    }
    return matrices;
}

std::unique_ptr<Matrix3[]> effective_domain_matrices(const Inputs &inputs) {
    return effective_domain_matrices(
        inputs.coherent_domain_matrix,
        inputs.r_mat,
        inputs.r_mat_inv
    );
}

using FactorRow = std::array<double, 13>;

struct ReciprocalPoint {
    double h, k, l, parallel2, normal2;
};

inline ReciprocalPoint reciprocal_point(double h, double k, double l, const double *ref,
                                        const double *b) {
    if (ref) {
        const double x = h, y = k, z = l;
        h = ref[0] * x + ref[1] * y + ref[2] * z;
        k = ref[3] * x + ref[4] * y + ref[5] * z;
        l = ref[6] * x + ref[7] * y + ref[8] * z;
    }
    const double x = b[0] * h + b[1] * k + b[2] * l;
    const double y = b[3] * h + b[4] * k + b[5] * l;
    const double z = b[6] * h + b[7] * k + b[8] * l;
    return {h, k, l, x * x + y * y, z * z};
}

std::vector<double> squared_grid(py::ssize_t n, const double *h, const double *k, const double *l,
                                 const double *ref, const double *b) {
    std::vector<double> grid(n);
    for (py::ssize_t i = 0; i < n; ++i) {
        const auto q = reciprocal_point(h[i], k[i], l[i], ref, b);
        grid[i] = q.parallel2 + q.normal2;
    }
    return grid;
}

inline double real_form_factor(const FactorRow &row, double q2) {
    double value = row[10] + row[11];
    for (int j = 0; j < 5; ++j) {
        value += row[j] * std::exp(-row[j + 5] * q2);
    }
    return value;
}

std::size_t register_species(std::vector<FactorRow> &rows, const double *coeff) {
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (std::memcmp(rows[i].data(), coeff, 13 * sizeof(double)) == 0) {
            return i;
        }
    }
    FactorRow row;
    std::copy_n(coeff, row.size(), row.begin());
    rows.push_back(row);
    return rows.size() - 1;
}

// A Python-owned snapshot. Its buffers are never exposed for mutation.
struct KinematicFactors {
    std::array<std::vector<double>, 3> hkl;
    std::array<double, 9> transform, reciprocal_basis;
    std::vector<double> grid;
    Hash128 grid_hash;
    std::vector<FactorRow> rows;
    std::vector<std::vector<double>> values;

    bool same_coordinates(py::ssize_t points, const double *h, const double *k, const double *l,
                          const double *ref, const double *b) const {
        // The direct-bulk path skips the reference transform, even if it is identity.
        if (!ref || grid.size() != static_cast<std::size_t>(points)) {
            return false;
        }
        const auto bytes = grid.size() * sizeof(double);
        return std::memcmp(ref, transform.data(), 9 * sizeof(double)) == 0 &&
               std::memcmp(b, reciprocal_basis.data(), 9 * sizeof(double)) == 0 &&
               std::memcmp(h, hkl[0].data(), bytes) == 0 &&
               std::memcmp(k, hkl[1].data(), bytes) == 0 &&
               std::memcmp(l, hkl[2].data(), bytes) == 0;
    }
};

std::shared_ptr<KinematicFactors> prepare_kinematic_factors(const Array1D &h, const Array1D &k,
                                                            const Array1D &l, const Array2D &ref,
                                                            const Array2D &b,
                                                            const Array2D &coeff) {
    if (h.ndim() != 1 || k.ndim() != 1 || l.ndim() != 1 || h.size() != k.size() ||
        h.size() != l.size() || ref.ndim() != 2 || ref.shape(0) != 3 || ref.shape(1) != 3 ||
        b.ndim() != 2 || b.shape(0) != 3 || b.shape(1) != 3 || coeff.ndim() != 2 ||
        coeff.shape(1) < 13) {
        throw std::invalid_argument("Invalid scan, transform or scattering coefficient shape");
    }
    auto table = std::make_shared<KinematicFactors>();
    const auto threads = resolve_ctr_threads();
    py::gil_scoped_release release;
    table->hkl[0].assign(h.data(), h.data() + h.size());
    table->hkl[1].assign(k.data(), k.data() + k.size());
    table->hkl[2].assign(l.data(), l.data() + l.size());
    std::copy_n(ref.data(), 9, table->transform.begin());
    std::copy_n(b.data(), 9, table->reciprocal_basis.begin());
    table->grid =
        squared_grid(h.size(), table->hkl[0].data(), table->hkl[1].data(), table->hkl[2].data(),
                     table->transform.data(), table->reciprocal_basis.data());
    table->grid_hash = hash_values(table->grid.data(), table->grid.size());
    for (py::ssize_t i = 0; i < coeff.shape(0); ++i) {
        register_species(table->rows, coeff.data() + i * coeff.shape(1));
    }
    for (std::size_t s = 0; s < table->rows.size(); ++s)
        table->values.emplace_back(h.size());
    const auto grain = 1 + 1023 / std::max<std::size_t>(1, table->rows.size());
    for_ctr_profile_items(h.size(), threads, grain, [&](auto begin, auto end) {
        for (std::size_t s = 0; s < table->rows.size(); ++s) {
            for (auto p = begin; p < end; ++p)
                table->values[s][p] = real_form_factor(table->rows[s], table->grid[p]);
        }
    });
    return table;
}

py::tuple kinematic_settings() {
    return py::module_::import("orgui.datautils.xrayutils._CTRthreads")
        .attr("_kinematic_settings")().cast<py::tuple>();
}

// Each adaptive range should amortize its cost over 2048 atom-domain terms.
// Divide long scans into up to eight ranges per worker to balance uneven cores.
std::pair<py::ssize_t, py::ssize_t> kinematic_point_schedule(
    py::ssize_t points, py::ssize_t atoms, py::ssize_t domains, int threads, bool force
) {
    if (threads == 1 || points < 2 || atoms == 0 || domains == 0) return {1, 1};
    if (force) {
        const auto workers = ctr_point_range_count(points, threads, 1);
        return {workers, workers};
    }
    constexpr py::ssize_t min_contributions = 2048;
    const auto grain = 1 + (min_contributions - 1) / atoms / domains;
    const auto useful_ranges = std::max<py::ssize_t>(1, points / grain);
    const auto workers = ctr_point_range_count(useful_ranges, threads, 1);
    // One balanced range each avoids queue traffic and an uneven last wave
    // when the scan is too short for two complete tiles per worker.
    if (workers == 1 || useful_ranges / workers < 2) return {workers, workers};
    constexpr py::ssize_t tiles_per_worker = 8;
    const auto tiles = useful_ranges / workers < tiles_per_worker
        ? useful_ranges : workers * tiles_per_worker;
    return {workers, tiles};
}

template <class CalculateRange>
void for_kinematic_ranges(py::ssize_t points, py::ssize_t atoms,
                          py::ssize_t domains, const CTRThreadPolicy &policy,
                          const CalculateRange &calculate_range) {
    const auto schedule = kinematic_point_schedule(points, atoms, domains, policy.limit, policy.force);
    const auto workers = schedule.first;
    const auto tiles = schedule.second;
    if (workers == 1) {
        calculate_range(0, points);
        return;
    }
    const CTRPointRanges ranges(points, tiles);
    if (tiles == workers) {
        const auto run = [&](py::ssize_t i) { ranges.evaluate(i, calculate_range); };
        run_ctr_workers(workers, policy, run);
        return;
    }
    // A claim only assigns output indices. Inputs are immutable and workers
    // join before the caller reads the independently written amplitudes.
    std::atomic<py::ssize_t> next{0};
    run_ctr_workers(workers, policy, [&](py::ssize_t) {
        for (;;) {
            const auto tile = next.fetch_add(1, std::memory_order_relaxed);
            if (tile >= tiles) return;
            ranges.evaluate(tile, calculate_range);
        }
    });
}

using MotifPlacement = std::tuple<double, ComplexArray1D, std::array<double, 3>, Array2D>;

ComplexArray1D sum_motif_placements(const std::vector<MotifPlacement> &placements) {
    if (placements.empty()) throw std::invalid_argument("Expected at least one motif placement");
    const auto points = std::get<1>(placements.front()).size();
    struct Term {
        double weight;
        const complex128 *amplitude;
        std::array<double, 3> shift;
        const double *hkl;
    };
    std::vector<Term> terms;
    terms.reserve(placements.size());
    for (const auto &[weight, amplitude, shift, hkl] : placements) {
        if (amplitude.ndim() != 1 || amplitude.size() != points ||
            hkl.ndim() != 2 || hkl.shape(0) != 3 || hkl.shape(1) != points) {
            throw std::invalid_argument("Each motif needs N amplitudes and 3 by N local HKL");
        }
        terms.push_back({weight, amplitude.data(), shift, hkl.data()});
    }
    ComplexArray1D result(points);
    auto *out = result.mutable_data();
    const auto settings = kinematic_settings();
    const auto policy = ctr_thread_policy(settings[0].cast<py::tuple>());
    py::gil_scoped_release release;
    constexpr double two_pi = 6.283185307179586476925286766559;
    for_kinematic_ranges(points, terms.size(), 1, policy, [&](auto begin, auto end) {
        std::fill(out + begin, out + end, complex128{});
        for (const auto &term : terms) {
            const auto &[x, y, z] = term.shift;
            if (x == 0. && y == 0. && z == 0.) {
                for (auto j = begin; j < end; ++j) out[j] += term.weight * term.amplitude[j];
                continue;
            }
            const bool vertical = x == 0. && y == 0.;
            for (auto j = begin; j < end; ++j) {
                const double ell = term.hkl[2 * points + j];
                const double cycles = vertical ? z * ell :
                    x * term.hkl[j] + y * term.hkl[points + j] + z * ell;
                const double angle = two_pi * cycles;
                out[j] += (term.weight * term.amplitude[j]) *
                          complex128(std::cos(angle), std::sin(angle));
            }
        }
    });
    return result;
}

// Each worker keeps these arrays in L1 while streaming one atom/domain at a time.
constexpr py::ssize_t kinematic_block = 256;
struct alignas(64) KinematicBlock {
    double h[kinematic_block], k[kinematic_block], l[kinematic_block];
    double parallel2[kinematic_block], normal2[kinematic_block], q2[kinematic_block];
    double real[kinematic_block], imag[kinematic_block], disorder[kinematic_block];
};

struct KinematicPosition {
    double x, y, z, weight, attenuation;
};
struct KinematicAtom {
    std::size_t species;
    double dw_parallel, dw_normal, occupancy;
};
struct FactorBuffer {
    std::shared_ptr<const std::vector<double>> cached;
    const double *read = nullptr;
    std::vector<double> pending;
};

// The motif includes the first placement's translation. All other shifts
// below are relative to it, in fractional coordinates of the local cell.
struct TranslationSum {
    struct Shift {
        double x, y, z, weight;
    };
    std::vector<Shift> shifts;
    std::optional<Shift> period;

    complex128 operator()(double h, double k, double l) const {
        constexpr double pi = 3.141592653589793238462643383279502884;
        const auto cycles = [&](const Shift &s) { return h * s.x + k * s.y + l * s.z; };
        if (period) {
            // Sum exp(+2*pi*i*j*x), j=0..n-1. Reducing to the nearest
            // Bragg point keeps the denominator accurate for tiny offsets.
            const double n = static_cast<double>(shifts.size());
            const double step = cycles(*period);
            const double x = pi * (step - std::nearbyint(step));
            const double weight = shifts[0].weight;
            if (x == 0.) return {weight * n, 0.};
            const double scale = weight * (std::sin(n * x) / std::sin(x));
            const double phase = (n - 1.) * x;
            return {scale * std::cos(phase), scale * std::sin(phase)};
        }
        complex128 sum(shifts[0].weight, 0.);
        for (std::size_t d = 1; d < shifts.size(); ++d) {
            const double phase = 2. * pi * cycles(shifts[d]);
            sum += shifts[d].weight * complex128(std::cos(phase), std::sin(phase));
        }
        return sum;
    }
};

std::optional<TranslationSum> translated_domains(
    const double *matrices, const double *weights, py::ssize_t domains, py::ssize_t atoms
) {
    // A single atom only benefits from the closed form for long uniform runs.
    if (domains < 2 || !atoms || (atoms == 1 && domains < 8)) return std::nullopt;
    TranslationSum sum;
    sum.shifts.reserve(domains);
    // An arbitrary starting height can round the first difference away from
    // the true period. Estimate it over the whole stack, then verify every row.
    if (domains >= 8) {
        const double intervals = static_cast<double>(domains - 1);
        const auto *last = matrices + 12 * (domains - 1);
        sum.period = TranslationSum::Shift{(last[3] - matrices[3]) / intervals,
                                           (last[7] - matrices[7]) / intervals,
                                           (last[11] - matrices[11]) / intervals, weights[0]};
    }
    for (py::ssize_t d = 0; d < domains; ++d) {
        const auto *m = matrices + 12 * d;
        for (int row = 0; row < 3; ++row) {
            const auto *a = matrices + 4 * row;
            if (!std::equal(a, a + 3, m + 4 * row)) return std::nullopt;
        }
        sum.shifts.push_back({m[3] - matrices[3], m[7] - matrices[7],
                              m[11] - matrices[11], weights[d]});
        if (sum.period && d > 0) {
            const auto &step = *sum.period;
            // Require the original translations to be reproduced exactly.
            if (weights[d] != step.weight || m[3] != matrices[3] + d * step.x ||
                m[7] != matrices[7] + d * step.y || m[11] != matrices[11] + d * step.z) {
                sum.period.reset();
            }
        }
    }
    if (!sum.period && atoms == 1) return std::nullopt;
    return sum;
}

// Cells in a component share reference HKL. Match the complete local
// transform and reciprocal basis before sharing a Q-squared grid or factors.
struct KinematicGrid {
    const double *ref, *b;
    std::vector<FactorRow> rows;
    std::vector<double> grid;
    std::vector<FactorBuffer> factors;
    bool retain = false, need_scratch = false;

    bool matches(const double *transform, const double *basis) const {
        return ref && transform && !std::memcmp(ref, transform, 9 * sizeof(double)) &&
               !std::memcmp(b, basis, 9 * sizeof(double));
    }

    void prepare(py::ssize_t points, const double *hh, const double *kk, const double *ll,
                 const std::vector<std::shared_ptr<KinematicFactors>> &tables);
};

void KinematicGrid::prepare(py::ssize_t points, const double *hh, const double *kk,
                            const double *ll,
                            const std::vector<std::shared_ptr<KinematicFactors>> &tables) {
    factors.resize(rows.size());
    const auto ensure_grid = [&]() {
        if (grid.empty()) {
            grid = squared_grid(points, hh, kk, ll, ref, b);
        }
    };
    std::optional<Hash128> grid_hash;
    std::size_t missing_rows = rows.size();
    for (const auto &table : tables) {
        if (!missing_rows) break;
        if (table->grid.size() != static_cast<std::size_t>(points)) {
            continue;
        }
        // After the first coordinate miss, compare one computed Q² signature
        // against the rest of the tables. Always verify the actual bytes.
        if (grid_hash || !table->same_coordinates(points, hh, kk, ll, ref, b)) {
            ensure_grid();
            if (!grid_hash) grid_hash = hash_values(grid.data(), grid.size());
            if (!same_hash(*grid_hash, table->grid_hash) ||
                std::memcmp(grid.data(), table->grid.data(), grid.size() * sizeof(double))) {
                continue;
            }
        }
        for (std::size_t s = 0; s < rows.size(); ++s) {
            for (std::size_t j = 0; !factors[s].read && j < table->rows.size(); ++j) {
                if (std::memcmp(rows[s].data(), table->rows[j].data(), sizeof(FactorRow)) == 0) {
                    factors[s].read = table->values[j].data();
                    --missing_rows;
                }
            }
        }
    }
    const bool missing = missing_rows != 0;
    retain = missing && form_factor_cache().enabled();
    for (std::size_t s = 0; s < rows.size(); ++s) {
        auto &f = factors[s];
        if (f.read || !retain) {
            continue;
        }
        ensure_grid();
        f.cached = form_factor_cache().find(grid, rows[s]);
        if (f.cached) {
            f.read = f.cached->data();
        } else {
            f.pending.resize(points);
        }
    }
    need_scratch = missing && !retain;
}

struct CellInput {
    Inputs arrays;
    double crystallinity = 1., numerator = 1., denominator = 1.;
};

struct KinematicCell {
    std::size_t geometry;
    bool first_on_grid;
    double crystallinity, numerator, denominator;
    std::optional<TranslationSum> translations;
    py::ssize_t motif_domains;
    std::vector<KinematicAtom> atoms;
    std::vector<KinematicPosition> positions;
    std::vector<py::ssize_t> order;
};

template <bool surface>
py::ssize_t prepare_cell(KinematicCell &cell, const Inputs &inputs,
                         KinematicGrid &geometry, double atten) {
    const auto atom_count = inputs.basis.shape[0];
    const auto domains = inputs.coherent_domain_matrix.shape[0];
    auto &translations = cell.translations;
    if constexpr (surface) {
        translations = translated_domains(ptr(inputs.coherent_domain_matrix),
                                          ptr(inputs.coherent_domain_occupancy), domains, atom_count);
    }
    cell.motif_domains = translations ? 1 : domains;
    const auto matrices = effective_domain_matrices(inputs);
    std::vector<FactorRow> rows;
    auto &atoms = cell.atoms;
    auto &positions = cell.positions;
    for (py::ssize_t i = 0; i < atom_count; ++i) {
        const auto species = register_species(rows, ptr(inputs.f_factors) + i * inputs.f_factors.shape[1]);
        const double *a = ptr(inputs.basis) + i * inputs.basis.shape[1];
        atoms.push_back({species, a[4], a[5], a[6]});
        for (py::ssize_t d = 0; d < cell.motif_domains; ++d) {
            const auto &m = matrices[d].value;
            const auto *v = ptr(inputs.coherent_domain_matrix) + 12 * d;
            const double x = m[0][0] * a[1] + m[0][1] * a[2] + m[0][2] * a[3] + v[3];
            const double y = m[1][0] * a[1] + m[1][1] * a[2] + m[1][2] * a[3] + v[7];
            const double z = m[2][0] * a[1] + m[2][1] * a[2] + m[2][2] * a[3] + v[11];
            positions.push_back({x, y, z, translations ? 1. : ptr(inputs.coherent_domain_occupancy)[d],
                                 surface ? 1.0 : std::exp(atten * z)});
        }
    }
    auto &order = cell.order;
    order.resize(atom_count);
    std::iota(order.begin(), order.end(), 0);
    if (surface && rows.size() > 1) {
        std::stable_sort(order.begin(), order.end(),
                         [&](auto a, auto b) { return atoms[a].species < atoms[b].species; });
    }

    // Sort in the cell's original species order before sharing table rows.
    std::vector<std::size_t> indices;
    for (const auto &row : rows) indices.push_back(register_species(geometry.rows, row.data()));
    for (auto &atom : atoms) atom.species = indices[atom.species];
    const auto shift_work = translations ? (translations->period ? 2 : domains - 1) : 0;
    return (atom_count + shift_work) * cell.motif_domains;
}

template <bool surface, bool batch>
void calculate_cell(const KinematicCell &cell, KinematicGrid &geometry,
                    const double *hh, const double *kk, const double *ll, double atten,
                    bool apply_bulk_lattice_sum, py::ssize_t begin, py::ssize_t end,
                    KinematicBlock &block, std::vector<double> &scratch,
                    std::vector<const double *> &local, complex128 *out) {
    const auto &[index, first_on_grid, scale, numerator, denominator, translations, motif_domains,
                 atoms, positions, order] = cell;
    auto &[ref, b, rows, grid, factors, retain, need_scratch] = geometry;
    constexpr double pi = 3.141592653589793238462643383279502884;
    constexpr double two_pi = 2.0 * pi, dw_denominator = 16.0 * pi * pi;
    const double lattice_factor = apply_bulk_lattice_sum ? std::exp(-atten) : 1.;
    local.resize(rows.size());
    const auto scratch_stride = std::min(kinematic_block, end - begin);
    if (need_scratch) {
        scratch.resize(rows.size() * scratch_stride);
    }
    for (auto first = begin; first < end; first += kinematic_block) {
        const auto count = std::min(kinematic_block, end - first);
        for (py::ssize_t j = 0; j < count; ++j) {
            const auto p = first + j;
            const auto q = reciprocal_point(hh[p], kk[p], ll[p], ref, b);
            block.h[j] = q.h;
            block.k[j] = q.k;
            block.l[j] = q.l;
            block.parallel2[j] = q.parallel2;
            block.normal2[j] = q.normal2;
            block.q2[j] = q.parallel2 + q.normal2;
            block.real[j] = 0.;
            block.imag[j] = 0.;
        }
        for (std::size_t s = 0; s < rows.size(); ++s) {
            if (factors[s].read) {
                local[s] = factors[s].read + first;
            } else if (retain && !first_on_grid) {
                // The first cell on this grid filled this worker's entire
                // range for all species before the next cell could use it.
                local[s] = factors[s].pending.data() + first;
            } else {
                auto *dest = retain ? factors[s].pending.data() + first
                                    : scratch.data() + s * scratch_stride;
                const double *q2 = retain ? grid.data() + first : block.q2;
                for (py::ssize_t j = 0; j < count; ++j) {
                    dest[j] = real_form_factor(rows[s], q2[j]);
                }
                local[s] = dest;
            }
        }
        for (auto i : order) {
            const auto &atom = atoms[i];
            const auto *ff = local[atom.species];
            const double fi = rows[atom.species][12];
            for (py::ssize_t j = 0; j < count; ++j) {
                block.disorder[j] = std::exp(-(atom.dw_parallel * block.parallel2[j] +
                                               atom.dw_normal * block.normal2[j]) /
                                             dw_denominator) *
                                    atom.occupancy;
            }
            for (py::ssize_t d = 0; d < motif_domains; ++d) {
                const auto &pos = positions[i * motif_domains + d];
                if constexpr (surface) {
                    if (pos.weight == 0.) continue;
                }
                for (py::ssize_t j = 0; j < count; ++j) {
                    const double phase =
                        two_pi * (block.h[j] * pos.x + block.k[j] * pos.y + block.l[j] * pos.z);
                    double dr = pos.weight * std::cos(phase), di = pos.weight * std::sin(phase);
                    const double dw = block.disorder[j];
                    if constexpr (surface) {
                        block.real[j] += dw * (dr * ff[j] - di * fi);
                        block.imag[j] += dw * (dr * fi + di * ff[j]);
                    } else {
                        dr *= pos.attenuation;
                        di *= pos.attenuation;
                        const double fr = ff[j] * dw, fim = fi * dw;
                        block.real[j] += dr * fr - di * fim;
                        block.imag[j] += dr * fim + di * fr;
                    }
                }
            }
        }
        for (py::ssize_t j = 0; j < count; ++j) {
            const double re = block.real[j], im = block.imag[j];
            complex128 value(re, im);
            if (translations) {
                value *= (*translations)(block.h[j], block.k[j], block.l[j]);
            } else if (apply_bulk_lattice_sum) {
                const double phase = -two_pi * block.l[j];
                const double dr = 1.0 - lattice_factor * std::cos(phase);
                const double di = -lattice_factor * std::sin(phase);
                const double norm = dr * dr + di * di;
                value = {(re * dr + im * di) / norm, (im * dr - re * di) / norm};
            }
            if constexpr (batch) {
                value *= scale;
                if (numerator != 1. || denominator != 1.) {
                    // Match NumPy's complex array division by a real scalar.
                    value = (numerator * value) * (1. / denominator);
                }
                out[first + j] += value;
            } else {
                out[first + j] = value;
            }
        }
    }
}

template <bool surface, bool batch = false>
ComplexArray1D evaluate_cells(const Array1D &h, const Array1D &k, const Array1D &l,
                             const std::vector<CellInput> &inputs, double atten,
                             bool apply_reference_transform, bool apply_bulk_lattice_sum) {
    const auto points = h.size();
    ComplexArray1D result(points);
    if (!points) return result;
    auto *out = result.mutable_data();
    const auto settings = kinematic_settings();
    const auto policy = ctr_thread_policy(settings[0].cast<py::tuple>());
    const auto tables = settings[1].cast<std::vector<std::shared_ptr<KinematicFactors>>>();
    const double *hh = h.data(), *kk = k.data(), *ll = l.data();
    py::gil_scoped_release release;
    std::vector<KinematicGrid> grids;
    std::vector<KinematicCell> cells;
    py::ssize_t work = 0;
    for (const auto &input : inputs) {
        const auto &arrays = input.arrays;
        if constexpr (batch) {
            const auto &weights = arrays.coherent_domain_occupancy;
            if (!weights.size || std::all_of(ptr(weights), ptr(weights) + weights.size,
                                              [](double w) { return w == 0.; })) continue;
        }
        const auto *ref = apply_reference_transform ? ptr(arrays.ref_hkl_transform) : nullptr;
        const auto *b = ptr(arrays.b_mat);
        std::size_t index = 0;
        while (index < grids.size() && !grids[index].matches(ref, b)) ++index;
        const bool first_on_grid = index == grids.size();
        if (first_on_grid) grids.push_back({ref, b});
        cells.push_back({index, first_on_grid, input.crystallinity,
                         input.numerator, input.denominator});
        work += prepare_cell<surface>(cells.back(), arrays, grids[index], atten);
    }
    for (auto &g : grids) g.prepare(points, hh, kk, ll, tables);

    // Each worker accumulates the component in cell order on disjoint points.
    for_kinematic_ranges(points, work, 1, policy, [&](auto begin, auto end) {
        KinematicBlock block;
        std::vector<double> scratch;
        std::vector<const double *> local;
        if constexpr (batch) std::fill(out + begin, out + end, complex128{});
        for (const auto &cell : cells) {
            calculate_cell<surface, batch>(cell, grids[cell.geometry], hh, kk, ll, atten,
                apply_bulk_lattice_sum, begin, end, block, scratch, local, out);
        }
    });
    for (auto &g : grids) {
        for (std::size_t s = 0; s < g.rows.size(); ++s) {
            if (!g.factors[s].pending.empty()) {
                form_factor_cache().insert_or_get(g.grid, g.rows[s], std::move(g.factors[s].pending));
            }
        }
    }
    return result;
}

template <bool surface>
py::array_t<complex128>
unitcell_core(const Array1D &h, const Array1D &k, const Array1D &l, double atten,
              bool apply_reference_transform, bool apply_bulk_lattice_sum, const Array2D &basis,
              const Array2D &f_factors, const Array2D &ref_hkl_transform, const Array2D &b_mat,
              const Array2D &r_mat, const Array2D &r_mat_inv, const Array3D &coherent_domain_matrix,
              const Array1D &coherent_domain_occupancy) {
    std::vector<CellInput> inputs;
    inputs.push_back({request_inputs(h, k, l, basis, f_factors, ref_hkl_transform, b_mat,
                                     r_mat, r_mat_inv, coherent_domain_matrix,
                                     coherent_domain_occupancy)});
    return evaluate_cells<surface>(h, k, l, inputs, atten, apply_reference_transform,
                                   apply_bulk_lattice_sum);
}

using FiniteCell = std::tuple<Array2D, Array2D, Array2D, Array2D, Array2D, Array2D,
                              Array3D, Array1D, double, double, double>;

ComplexArray1D finite_cell_sum(const Array1D &h, const Array1D &k, const Array1D &l,
                               const std::vector<FiniteCell> &cells) {
    if (cells.empty()) throw py::value_error("Expected at least one finite cell");
    std::vector<CellInput> inputs;
    inputs.reserve(cells.size());
    for (const auto &[basis, factors, ref, b, r, inv, domains, weights, order, area, cell_area] : cells) {
        inputs.push_back({request_inputs(h, k, l, basis, factors, ref, b, r, inv, domains, weights),
                          order, area, cell_area});
    }
    return evaluate_cells<true, true>(h, k, l, inputs, 0., true, false);
}

py::array_t<complex128> unitcell_F_uc_bulk(
    const Array1D &h,
    const Array1D &k,
    const Array1D &l,
    const double atten,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &ref_hkl_transform,
    const Array2D &b_mat,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy,
    const double /* uc_area */
) {
    return unitcell_core<false>(
        h,
        k,
        l,
        atten,
        true,
        false,
        basis,
        f_factors,
        ref_hkl_transform,
        b_mat,
        r_mat,
        r_mat_inv,
        coherent_domain_matrix,
        coherent_domain_occupancy
    );
}

py::array_t<complex128> unitcell_F_uc_bulk_direct(
    const Array1D &h,
    const Array1D &k,
    const Array1D &l,
    const double atten,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &ref_hkl_transform,
    const Array2D &b_mat,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy,
    const double /* uc_area */
) {
    return unitcell_core<false>(
        h,
        k,
        l,
        atten,
        false,
        false,
        basis,
        f_factors,
        ref_hkl_transform,
        b_mat,
        r_mat,
        r_mat_inv,
        coherent_domain_matrix,
        coherent_domain_occupancy
    );
}

py::array_t<complex128> unitcell_F_bulk(
    const Array1D &h,
    const Array1D &k,
    const Array1D &l,
    const double atten,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &ref_hkl_transform,
    const Array2D &b_mat,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy,
    const double /* uc_area */
) {
    return unitcell_core<false>(
        h,
        k,
        l,
        atten,
        true,
        true,
        basis,
        f_factors,
        ref_hkl_transform,
        b_mat,
        r_mat,
        r_mat_inv,
        coherent_domain_matrix,
        coherent_domain_occupancy
    );
}

py::array_t<complex128> unitcell_F_uc(
    const Array1D &h,
    const Array1D &k,
    const Array1D &l,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &ref_hkl_transform,
    const Array2D &b_mat,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy,
    const double /* uc_area */
) {
    return unitcell_core<true>(h, k, l, 0., true, false, basis, f_factors,
        ref_hkl_transform, b_mat, r_mat, r_mat_inv,
        coherent_domain_matrix, coherent_domain_occupancy);
}

py::array_t<complex128> unitcell_zdensity_g(
    const Array1D &z,
    const double h,
    const double k,
    const double q_para2,
    const double c,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy,
    const double uc_area
) {
    const auto z_info = z.request();
    const auto basis_info = basis.request();
    const auto ff_info = f_factors.request();
    const auto r_info = r_mat.request();
    const auto r_inv_info = r_mat_inv.request();
    const auto domain_info = coherent_domain_matrix.request();
    const auto occupancy_info = coherent_domain_occupancy.request();

    require_shape(z_info, 1, "z");
    require_shape(basis_info, 2, "basis");
    require_shape(ff_info, 2, "f_factors");
    require_shape(r_info, 2, "R_mat");
    require_shape(r_inv_info, 2, "R_mat_inv");
    require_shape(domain_info, 3, "coherentDomainMatrix");
    require_shape(occupancy_info, 1, "coherentDomainOccupancy");
    if (basis_info.shape[1] < 7) {
        throw py::value_error("basis must have at least 7 columns");
    }
    if (ff_info.shape[0] != basis_info.shape[0] || ff_info.shape[1] < 13) {
        throw py::value_error(
            "f_factors must have one row per basis atom and at least 13 columns"
        );
    }
    if (r_info.shape[0] != 3 || r_info.shape[1] != 3
        || r_inv_info.shape[0] != 3 || r_inv_info.shape[1] != 3) {
        throw py::value_error("transform matrices must be shape (3, 3)");
    }
    if (domain_info.shape[1] != 3 || domain_info.shape[2] != 4) {
        throw py::value_error("coherentDomainMatrix must have shape (N, 3, 4)");
    }
    if (occupancy_info.shape[0] != domain_info.shape[0]) {
        throw py::value_error(
            "coherentDomainOccupancy length must match coherentDomainMatrix"
        );
    }

    const auto domain_matrices = effective_domain_matrices(
        domain_info,
        r_info,
        r_inv_info
    );
    const auto n_z = z_info.shape[0];
    const auto n_atoms = basis_info.shape[0];
    const auto n_domains = domain_info.shape[0];
    const auto *z_data = static_cast<const double *>(z_info.ptr);
    const auto *basis_data = static_cast<const double *>(basis_info.ptr);
    const auto *ff_data = static_cast<const double *>(ff_info.ptr);
    const auto *domain_data = static_cast<const double *>(domain_info.ptr);
    const auto *occupancy_data = static_cast<const double *>(occupancy_info.ptr);
    auto result = py::array_t<complex128>(n_z);
    auto *out = static_cast<complex128 *>(result.request().ptr);

    constexpr double pi = 3.141592653589793238462643383279502884;
    constexpr double two_pi = 2.0 * pi;
    struct DensityAtomDomain {
        double delta_z2;
        double delta_para_q;
        double center_z;
        double base_real;
        double base_imag;
        std::array<double, 5> term_coefficients;
        std::array<double, 5> exp_dpara_q;
        std::array<double, 5> exp_dz;
        double phase_real;
        double phase_imag;
    };

    // zDensity_G evaluates the same atom/domain geometry for every profile
    // sample. Keep the z-independent work outside the profile loop; the
    // original Python implementation obtains the same benefit by operating
    // on a whole z vector for each atom/domain pair.
    std::vector<DensityAtomDomain> atom_domains;
    atom_domains.reserve(n_atoms * n_domains);
    for (py::ssize_t i = 0; i < n_atoms; ++i) {
        const double delta_z2 = get2(basis_data, basis_info, i, 5)
            / (8.0 * pi * pi);
        const double delta_para2 = get2(basis_data, basis_info, i, 4)
            / (8.0 * pi * pi);
        const double x = get2(basis_data, basis_info, i, 1);
        const double y = get2(basis_data, basis_info, i, 2);
        const double z_frac = get2(basis_data, basis_info, i, 3);
        for (py::ssize_t d = 0; d < n_domains; ++d) {
            const Matrix3 &mat = domain_matrices[d];
            const double x_rel = mat.value[0][0] * x + mat.value[0][1] * y
                + mat.value[0][2] * z_frac
                + get3(domain_data, domain_info, d, 0, 3);
            const double y_rel = mat.value[1][0] * x + mat.value[1][1] * y
                + mat.value[1][2] * z_frac
                + get3(domain_data, domain_info, d, 1, 3);
            const double z_rel = mat.value[2][0] * x + mat.value[2][1] * y
                + mat.value[2][2] * z_frac
                + get3(domain_data, domain_info, d, 2, 3);
            DensityAtomDomain entry{
                delta_z2,
                delta_para2 * q_para2,
                z_rel * c,
                (get2(ff_data, ff_info, i, 10) + get2(ff_data, ff_info, i, 11))
                    / std::sqrt(two_pi * delta_z2),
                get2(ff_data, ff_info, i, 12) / std::sqrt(two_pi * delta_z2),
                {}, {}, {},
                0.0, 0.0,
            };
            for (int term = 0; term < 5; ++term) {
                const double exponent = get2(ff_data, ff_info, i, term + 5);
                const double exp_dpara = exponent + 0.5 * delta_para2;
                entry.exp_dz[term] = exponent + 0.5 * delta_z2;
                entry.term_coefficients[term] = get2(ff_data, ff_info, i, term)
                    / std::sqrt(4.0 * pi * entry.exp_dz[term]);
                entry.exp_dpara_q[term] = exp_dpara * q_para2;
            }
            const double phase = -two_pi * (h * x_rel + k * y_rel);
            const double weight = get2(basis_data, basis_info, i, 6)
                * occupancy_data[d];
            entry.phase_real = weight * std::cos(phase);
            entry.phase_imag = weight * std::sin(phase);
            atom_domains.push_back(entry);
        }
    }

    const auto threads = resolve_ctr_threads();
    const auto grain = 1 + 1023 / std::max<std::size_t>(1, atom_domains.size());
    py::gil_scoped_release release;
    for_ctr_profile_items(n_z, threads, grain, [&](auto begin, auto end) {
        std::fill(out + begin, out + end, complex128{0.0, 0.0});
        for (const auto &entry : atom_domains) {
            for (py::ssize_t p = begin; p < end; ++p) {
                const double dz = z_data[p] - entry.center_z;
                const double dz_squared = dz * dz;
                const double core = std::exp(-0.5 * (
                    entry.delta_para_q + dz_squared / entry.delta_z2
                ));
                double atom_real = entry.base_real * core;
                const double atom_imag = entry.base_imag * core;
                for (int term = 0; term < 5; ++term) {
                    atom_real += entry.term_coefficients[term] * std::exp(
                        -entry.exp_dpara_q[term]
                        - dz_squared / (4.0 * entry.exp_dz[term])
                    );
                }
                out[p] += complex128{
                    entry.phase_real * atom_real - entry.phase_imag * atom_imag,
                    entry.phase_real * atom_imag + entry.phase_imag * atom_real,
                };
            }
        }
        for (py::ssize_t p = begin; p < end; ++p) {
            out[p] /= uc_area;
        }
    });
    return result;
}

void set_form_factor_cache_budget(const std::size_t bytes) {
    form_factor_cache().set_budget(bytes);
}

std::size_t form_factor_cache_expected_bytes(
    const std::size_t points,
    const std::size_t species
) {
    return points * (species + 1) * sizeof(double);
}

complex128 complex_sinc(const complex128 value) {
    if (value == complex128(0.0, 0.0)) {
        return complex128(1.0, 0.0);
    }
    return std::sin(value) / value;
}

complex128 complex_expm1(const complex128 value) {
    if (std::abs(value) >= 1.0e-5) {
        return std::exp(value) - complex128(1.0, 0.0);
    }
    complex128 sum = value;
    complex128 term = value;
    for (int order = 2; order <= 12; ++order) {
        term *= value / static_cast<double>(order);
        sum += term;
    }
    return sum;
}

complex128 optical_admittance(
    const complex128 refractive_index,
    const complex128 kz,
    const bool p_polarized
) {
    if (p_polarized) {
        return -refractive_index * refractive_index / kz;
    }
    return -kz;
}

// With a real angle in a complex incident medium, q_parallel/k0 is complex:
// depth attenuation alone cannot identify an outgoing *propagating* mode.
// Continue the lossless outgoing root at fixed Re(q_parallel/k0). In the
// evanescent sector select the root decaying into increasing sample depth.
// The boundary Re(p)=Re(n) passes through the branch point p=n.
// The public kz has the opposite sign to the inward depth wave number.
complex128 outgoing_layer_kz(
    const complex128 index, const complex128 parallel_over_k0, const double k0
) {
    complex128 root = std::sqrt(index * index - parallel_over_k0 * parallel_over_k0);
    if (parallel_over_k0.real() >= index.real() && root.imag() > 0.0) {
        root = -root;
    }
    return -k0 * root;
}

inline void transfer_optical_state(
    complex128 &field,
    complex128 &derivative,
    const complex128 refractive_index,
    const complex128 kz_squared,
    const double thickness,
    const bool p_polarized,
    const bool upward,
    const complex128 cosine,
    const complex128 sinc
) {
    complex128 sin_over_admittance;
    complex128 admittance_sin;
    if (p_polarized) {
        sin_over_admittance = (
            kz_squared * thickness * sinc
            / (refractive_index * refractive_index)
        );
        admittance_sin = (
            refractive_index * refractive_index * thickness * sinc
        );
    } else {
        sin_over_admittance = thickness * sinc;
        admittance_sin = kz_squared * thickness * sinc;
    }
    const complex128 direction = upward
        ? complex128(0.0, 1.0)
        : complex128(0.0, -1.0);
    const complex128 next_field = (
        cosine * field + direction * sin_over_admittance * derivative
    );
    const complex128 next_derivative = (
        cosine * derivative + direction * admittance_sin * field
    );
    field = next_field;
    derivative = next_derivative;
}

void propagate_optical_state(
    complex128 &field, complex128 &derivative, complex128 index, complex128 kz,
    double thickness, bool p, bool upward
) {
    const auto phase = kz * thickness;
    transfer_optical_state(field, derivative, index, kz * kz, thickness, p, upward,
                           std::cos(phase), complex_sinc(phase));
}

constexpr double factorial(int n) {
    return n <= 1 ? 1. : n * factorial(n - 1);
}

// Horner evaluation of cos (even powers) or sinc (odd factorials).
template<int Order, int Last>
inline complex128 phase_series(complex128 x) {
    constexpr double coefficient = 1. / factorial(Order);
    if constexpr (Order == Last) return coefficient;
    else return coefficient - x * phase_series<Order + 2, Last>(x);
}

// Both transfer functions are even in kz. Evaluate directly in x = (kz d)^2
// for thin layers, including kz = 0. The first omitted cosine term is at
// most 1/20! for |kz d| <= 1. Narrower slabs need fewer terms for the
// same double precision (0.05^10 / 10! and 0.0001^4 / 4! respectively).
inline void thin_layer_transfer(
    complex128 &field, complex128 &derivative, complex128 index,
    complex128 kz_squared, double thickness, bool p, complex128 x
) {
    complex128 c, s;
    const double phase_fourth = std::norm(x);
    if (phase_fourth <= 1.e-16) {
        c = phase_series<0, 2>(x);
        s = phase_series<1, 3>(x);
    } else if (phase_fourth <= 6.25e-6) {
        c = phase_series<0, 8>(x);
        s = phase_series<1, 9>(x);
    } else {
        c = phase_series<0, 18>(x);
        s = phase_series<1, 19>(x);
    }
    transfer_optical_state(field, derivative, index, kz_squared, thickness, p, true, c, s);
}

void validate_layered_optics(
    const ComplexArray1D &refractive_indices,
    const Array1D &z_interfaces,
    const double k0,
    const Array1D &alpha,
    const std::string &polarization
) {
    const auto n_info = refractive_indices.request();
    const auto interface_info = z_interfaces.request();
    const auto alpha_info = alpha.request();
    require_shape(n_info, 1, "refractive_indices");
    require_shape(interface_info, 1, "z_interfaces");
    require_shape(alpha_info, 1, "alpha");
    if (n_info.shape[0] < 2) {
        throw py::value_error("at least two optical media are required");
    }
    if (interface_info.shape[0] != n_info.shape[0] - 1) {
        throw py::value_error("z_interfaces must have one fewer value than media");
    }
    if (!(k0 > 0.0) || !std::isfinite(k0)) {
        throw py::value_error("k0 must be finite and positive");
    }
    if (polarization != "s" && polarization != "p") {
        throw py::value_error("polarization must be 's' or 'p'");
    }
    constexpr double half_pi = 1.570796326794896619231321691639751442;
    for (py::ssize_t point = 0; point < alpha_info.shape[0]; ++point) {
        if (!std::isfinite(alpha.data()[point])
            || alpha.data()[point] <= 0.0
            || alpha.data()[point] > half_pi) {
            throw py::value_error(
                "alpha must contain values in (0, pi/2] radians"
            );
        }
    }
}

// One downward translation through the last complete crystalline cell.
// The two columns propagate the continuous tangential (E,H) state.
struct BlochMode {
    complex128 multiplier, field, derivative;
};

BlochMode periodic_mode(const complex128 *n, const double *edges, const complex128 *kz,
                        py::ssize_t media, py::ssize_t layers, bool p,
                        const complex128 *previous = nullptr) {
    complex128 a = 1., c = 0., b = 0., d = 1.;
    for (auto j = media - 1 - layers; j < media - 1; ++j) {
        const double width = edges[j - 1] - edges[j];
        propagate_optical_state(a, c, n[j], kz[j], width, p, false);
        propagate_optical_state(b, d, n[j], kz[j], width, p, false);
    }
    const auto half_trace = (a + d) * 0.5;
    const auto split = std::sqrt((a - d) * (a - d) * 0.25 + b * c);
    auto large = half_trace + split;
    if (std::abs(half_trace - split) > std::abs(large)) large = half_trace - split;
    auto eigenmode = [&](complex128 lambda) {
        BlochMode v{lambda, b, lambda - a};
        if (std::norm(lambda - d) + std::norm(c) > std::norm(b) + std::norm(lambda - a))
            v = {lambda, lambda - d, c};
        const double scale = std::max(std::abs(v.field), std::abs(v.derivative));
        if (scale == 0.) return BlochMode{lambda, 1., optical_admittance(n[media-2], kz[media-2], p)};
        return BlochMode{lambda, v.field / scale, v.derivative / scale};
    };
    const auto small = 1. / large;
    if (previous)
        return eigenmode(std::abs(*previous - small) <= std::abs(*previous - large) ? small : large);
    auto mode = eigenmode(small);
    // In an undamped pass band the radiation condition selects inward flux.
    if (std::abs(std::abs(large) - 1.) < 1.e-12) {
        if ((std::conj(mode.field) * mode.derivative).real() < 0.)
            mode = eigenmode(large);
    }
    return mode;
}

// Propagate one angle from the substrate to the incident interface.
// DWBA also uses the normalized surface state to reconstruct the internal fields.
complex128 surface_reflection(
    const complex128 *n_data, const double *interface_data, py::ssize_t media,
    double k0, double angle, bool p_polarized, complex128 *layer_kz,
    complex128 &field_top, complex128 &derivative_top,
    py::ssize_t periodic_layers, BlochMode &mode, bool need_waves
) {
    const complex128 parallel_over_k0 = n_data[0] * std::cos(angle);
    const auto bottom = media - 1 - periodic_layers;
    for (py::ssize_t medium = need_waves ? 1 : bottom; medium < media; ++medium) {
        layer_kz[medium] = outgoing_layer_kz(
            n_data[medium], parallel_over_k0, k0);
    }
    layer_kz[0] = -k0 * n_data[0] * std::sin(angle);

    const complex128 terminal_kz = layer_kz[media - 1];
    if (periodic_layers) {
        if (parallel_over_k0.imag() == 0.) {
            mode = periodic_mode(n_data, interface_data, layer_kz, media, periodic_layers, p_polarized);
        } else {
            // Continue the real-tangential-momentum radiation root. A real
            // angle in absorbing water can produce an inward wave with |lambda| > 1.
            // Only recompute the wavevectors of the pristine repeat along this path.
            std::vector<complex128> trial_kz(media);
            constexpr int steps = 8;
            for (int step = 0; step < steps; ++step) {
                const complex128 lateral(parallel_over_k0.real(), parallel_over_k0.imag() * step / steps);
                for (auto j = media - 1 - periodic_layers; j < media - 1; ++j)
                    trial_kz[j] = outgoing_layer_kz(n_data[j], lateral, k0);
                mode = periodic_mode(n_data, interface_data, trial_kz.data(), media, periodic_layers,
                                     p_polarized, step ? &mode.multiplier : nullptr);
            }
            mode = periodic_mode(n_data, interface_data, layer_kz, media, periodic_layers,
                                 p_polarized, &mode.multiplier);
        }
        field_top = mode.field;
        derivative_top = mode.derivative;
    } else if (p_polarized) {
        field_top = -terminal_kz / (n_data[media - 1] * n_data[media - 1]);
        derivative_top = complex128(1.0, 0.0);
    } else {
        field_top = complex128(1.0, 0.0);
        derivative_top = -terminal_kz;
    }
    for (py::ssize_t medium = media - 2; medium > 0; --medium) {
        const double thickness = (
            interface_data[medium - 1] - interface_data[medium]
        );
        if (medium < bottom) {
            const auto n = n_data[medium];
            const auto kz2 = (k0 * k0) * (n * n - parallel_over_k0 * parallel_over_k0);
            const auto x = kz2 * (thickness * thickness);
            if (std::norm(x) <= 1.) {
                thin_layer_transfer(field_top, derivative_top, n, kz2, thickness, p_polarized, x);
                continue;
            }
            if (!need_waves)
                layer_kz[medium] = outgoing_layer_kz(n, parallel_over_k0, k0);
        }
        propagate_optical_state(
            field_top,
            derivative_top,
            n_data[medium],
            layer_kz[medium],
            thickness,
            p_polarized,
            true
        );
    }

    const complex128 incident_admittance = optical_admittance(
        n_data[0], layer_kz[0], p_polarized
    );
    const complex128 normalization = 2.0 / (
        field_top + derivative_top / incident_admittance
    );
    if (periodic_layers) {
        mode.field *= normalization;
        mode.derivative *= normalization;
    }
    field_top *= normalization;
    derivative_top *= normalization;
    const complex128 tangential_reflection = 0.5 * (
        field_top - derivative_top / incident_admittance
    );
    // The transfer state stores tangential fields.  In the right-handed
    // Renaud p basis, an upward branch has the opposite tangential sign,
    // so convert at the public amplitude boundary and keep the stable
    // transfer propagation itself unchanged.
    return p_polarized
        ? -tangential_reflection : tangential_reflection;
}

template <typename SolveRange>
void solve_optical_angles(py::ssize_t points, py::ssize_t media,
                          std::optional<int> requested_threads,
                          const SolveRange &solve_range) {
    const auto threads = resolve_ctr_threads(requested_threads);
    // Amortize thread launch over a few thousand angle-medium pairs.
    constexpr py::ssize_t min_layer_angles_per_thread = 2048;
    const auto grain = threads.limit == 0 ? 1 + (min_layer_angles_per_thread - 1) / media : 1;
    py::gil_scoped_release release;
    for_ctr_points(points, threads, grain, solve_range);
}

// Empty means that every medium is retained. Native ordering is ambient first.
std::vector<py::ssize_t> retained_media(const complex128 *n, py::ssize_t media,
                                        double slab_skip_rtol) {
    if (!std::isfinite(slab_skip_rtol) || slab_skip_rtol < 0.0) {
        throw py::value_error("slab_skip_rtol must be finite and nonnegative");
    }
    // Walk upwards from the substrate. Compare to the retained medium so a
    // sequence of individually small changes cannot erase a resolved gradient.
    // Both half-spaces and the outer reference planes stay fixed.
    auto matches = [slab_skip_rtol](complex128 candidate, complex128 retained) {
        if (candidate == retained) return true;
        if (slab_skip_rtol == 0.0) return false;
        return std::abs(candidate.real() - retained.real()) <=
                   slab_skip_rtol * std::abs(1.0 - retained.real()) &&
               std::abs(candidate.imag() - retained.imag()) <=
                   slab_skip_rtol * std::abs(retained.imag());
    };
    if (media < 4 || std::adjacent_find(n + 1, n + media - 1, matches) == n + media - 1) {
        return {};
    }
    std::vector<py::ssize_t> keep{media - 1, media - 2};
    for (py::ssize_t i = media - 3; i >= 1; --i) {
        if (!matches(n[i], n[keep.back()])) keep.push_back(i);
    }
    keep.push_back(0);
    std::reverse(keep.begin(), keep.end());
    return keep;
}

ComplexArray1D effective_refractive_indices(const ComplexArray1D &indices, double rtol) {
    require_shape(indices.request(), 1, "refractive_indices");
    const auto keep = retained_media(indices.data(), indices.size(), rtol);
    if (keep.empty()) return indices;
    ComplexArray1D effective(indices.size());
    auto *out = effective.mutable_data();
    py::ssize_t first = 0;
    for (auto last : keep) {
        std::fill(out + first, out + last + 1, indices.data()[last]);
        first = last + 1;
    }
    return effective;
}

struct OpticalRunStack {
    const complex128 *n;
    const double *edges;
    py::ssize_t media;
    std::vector<py::ssize_t> keep;
    std::vector<complex128> indices;
    std::vector<double> interfaces;

    OpticalRunStack(const ComplexArray1D &input_n, const Array1D &input_edges,
                    double rtol, py::ssize_t periodic_layers)
        : n(input_n.data()), edges(input_edges.data()), media(input_n.size()),
          keep(retained_media(n, media - periodic_layers, rtol)) {
        if (keep.empty()) return;
        for (auto i = media - periodic_layers; i < media; ++i) keep.push_back(i);
        for (auto i : keep) {
            indices.push_back(n[i]);
            if (i < media - 1) interfaces.push_back(edges[i]);
        }
        n = indices.data();
        edges = interfaces.data();
        media = static_cast<py::ssize_t>(keep.size());
    }
};

py::array_t<complex128> solve_layered_reflection(
    const ComplexArray1D &refractive_indices,
    const Array1D &z_interfaces,
    const double k0,
    const Array1D &alpha,
    const std::string &polarization,
    std::optional<int> threads,
    double slab_skip_rtol,
    py::ssize_t periodic_layers
) {
    if (periodic_layers < 0 || periodic_layers > refractive_indices.size() - 2)
        throw py::value_error("invalid number of periodic substrate slabs");
    validate_layered_optics(refractive_indices, z_interfaces, k0, alpha, polarization);
    const OpticalRunStack stack(refractive_indices, z_interfaces, periodic_layers ? 0. : slab_skip_rtol, periodic_layers);
    const auto media = stack.media;
    const auto points = alpha.shape(0);
    const auto *angles = alpha.data();
    const bool p_polarized = polarization == "p";
    py::array_t<complex128> reflection(points);
    auto *r = reflection.mutable_data();
    solve_optical_angles(points, media, threads, [&](py::ssize_t begin, py::ssize_t end) {
        std::vector<complex128> layer_kz(media);
        for (py::ssize_t point = begin; point < end; ++point) {
            complex128 field, derivative;
            BlochMode mode{};
            r[point] = surface_reflection(stack.n, stack.edges, media, k0, angles[point],
                                          p_polarized, layer_kz.data(), field, derivative, periodic_layers, mode, false);
        }
    });
    return reflection;
}

py::tuple solve_layered_electric_field(
    const ComplexArray1D &refractive_indices,
    const Array1D &z_interfaces,
    const double k0,
    const Array1D &alpha,
    const std::string &polarization,
    std::optional<int> threads,
    double slab_skip_rtol,
    py::ssize_t periodic_layers
) {
    if (periodic_layers < 0 || periodic_layers > refractive_indices.size() - 2)
        throw py::value_error("invalid number of periodic substrate slabs");
    validate_layered_optics(refractive_indices, z_interfaces, k0, alpha, polarization);
    const auto media = refractive_indices.shape(0);
    const auto points = alpha.shape(0);
    auto kz = py::array_t<complex128>({media, points});
    auto A_plus = py::array_t<complex128>({media, points});
    auto A_minus = py::array_t<complex128>({media, points});
    auto A_plus_over_kz = py::array_t<complex128>({media, points});
    auto A_minus_over_kz = py::array_t<complex128>({media, points});
    auto reflection = py::array_t<complex128>(points);
    auto transmission = py::array_t<complex128>(points);
    auto bloch = py::array_t<complex128>(periodic_layers ? points : 0);
    auto *multipliers = bloch.mutable_data();
    auto z_reference = py::array_t<double>(media);

    const OpticalRunStack stack(refractive_indices, z_interfaces, periodic_layers ? 0. : slab_skip_rtol, periodic_layers);
    const ComplexArray1D effective = slab_skip_rtol > 0.0 && !stack.keep.empty()
        ? effective_refractive_indices(refractive_indices, slab_skip_rtol)
        : refractive_indices;
    const auto *n_data = effective.data();
    const auto *interface_data = z_interfaces.data();
    const auto *alpha_data = alpha.data();
    auto *kz_data = static_cast<complex128 *>(kz.request().ptr);
    auto *plus_data = static_cast<complex128 *>(A_plus.request().ptr);
    auto *minus_data = static_cast<complex128 *>(A_minus.request().ptr);
    auto *plus_over_data = static_cast<complex128 *>(A_plus_over_kz.request().ptr);
    auto *minus_over_data = static_cast<complex128 *>(A_minus_over_kz.request().ptr);
    auto *reflection_data = static_cast<complex128 *>(reflection.request().ptr);
    auto *transmission_data = static_cast<complex128 *>(transmission.request().ptr);
    auto *reference_data = static_cast<double *>(z_reference.request().ptr);
    reference_data[0] = interface_data[0];
    for (py::ssize_t medium = 1; medium < media; ++medium) {
        reference_data[medium] = interface_data[medium - 1];
    }

    const bool p_polarized = polarization == "p";
    solve_optical_angles(points, media, threads, [&](py::ssize_t begin, py::ssize_t end) {
        std::vector<complex128> layer_kz(media);
        std::vector<complex128> field_reference(media);
        std::vector<complex128> derivative_reference(media);
        for (py::ssize_t point = begin; point < end; ++point) {
            complex128 field_top, derivative_top;
            BlochMode mode{};
            reflection_data[point] = surface_reflection(
                stack.n, stack.edges, stack.media, k0, alpha_data[point], p_polarized,
                layer_kz.data(), field_top, derivative_top, periodic_layers, mode, true
            );
            // DWBA needs waves referenced to each original interface. Expand
            // the run wavevectors in place before the forward field pass.
            for (py::ssize_t j = stack.media - 1; !stack.keep.empty() && j >= 1; --j) {
                const auto wave = layer_kz[j];
                std::fill(layer_kz.begin() + stack.keep[j - 1] + 1,
                          layer_kz.begin() + stack.keep[j] + 1, wave);
            }
            const complex128 terminal_kz = layer_kz.back();
            field_reference[0] = field_top;
            derivative_reference[0] = derivative_top;
            complex128 field_at_interface = field_top;
            complex128 derivative_at_interface = derivative_top;
            for (py::ssize_t interface = 0; !periodic_layers && interface < media - 1; ++interface) {
                field_reference[interface + 1] = field_at_interface;
                derivative_reference[interface + 1] = derivative_at_interface;
                if (interface + 1 < media - 1) {
                    const double thickness = (
                        interface_data[interface] - interface_data[interface + 1]
                    );
                    propagate_optical_state(
                        field_at_interface,
                        derivative_at_interface,
                        n_data[interface + 1],
                        layer_kz[interface + 1],
                        thickness,
                        p_polarized,
                        false
                    );
                }
            }

            if (periodic_layers) {
                multipliers[point] = mode.multiplier;
                // Reconstruct from the matched interior state, avoiding
                // cancellation of exponentially growing evanescent branches.
                field_reference.back() = mode.field;
                derivative_reference.back() = mode.derivative;
                for (auto j = media - 2; j > 0; --j) {
                    propagate_optical_state(mode.field, mode.derivative, n_data[j], layer_kz[j],
                                            interface_data[j-1] - interface_data[j], p_polarized, true);
                    field_reference[j] = mode.field;
                    derivative_reference[j] = mode.derivative;
                }
            }
            for (py::ssize_t medium = 0; medium < media; ++medium) {
                const complex128 medium_kz = layer_kz[medium];
                kz_data[medium * points + point] = medium_kz;
                complex128 difference(0.0, 0.0);
                if (medium_kz != complex128(0.0, 0.0)) {
                    if (p_polarized) {
                        difference = (
                            derivative_reference[medium] * (-medium_kz)
                            / (n_data[medium] * n_data[medium])
                        );
                    } else {
                        difference = derivative_reference[medium] / (-medium_kz);
                    }
                }
                const complex128 plus = 0.5 * (
                    field_reference[medium] + difference
                );
                const complex128 tangential_minus = 0.5 * (
                    field_reference[medium] - difference
                );
                const complex128 minus = p_polarized
                    ? -tangential_minus : tangential_minus;
                plus_data[medium * points + point] = plus;
                minus_data[medium * points + point] = minus;
                if (medium_kz != complex128(0.0, 0.0)) {
                    plus_over_data[medium * points + point] = plus / medium_kz;
                    minus_over_data[medium * points + point] = minus / medium_kz;
                } else {
                    plus_over_data[medium * points + point] = complex128(0.0, 0.0);
                    minus_over_data[medium * points + point] = complex128(0.0, 0.0);
                }
            }
            plus_data[point] = complex128(1.0, 0.0);
            minus_data[point] = reflection_data[point];
            transmission_data[point] = field_reference[media - 1];
            if (periodic_layers) continue;
            plus_data[(media - 1) * points + point] = field_reference[media - 1];
            minus_data[(media - 1) * points + point] = complex128(0.0, 0.0);
            if (terminal_kz != complex128(0.0, 0.0)) {
                plus_over_data[(media - 1) * points + point] = (
                    field_reference[media - 1] / terminal_kz
                );
            } else if (p_polarized) {
                plus_over_data[(media - 1) * points + point] = (
                    -derivative_reference[media - 1]
                    / (n_data[media - 1] * n_data[media - 1])
                );
            }
            minus_over_data[(media - 1) * points + point] = complex128(0.0, 0.0);
            transmission_data[point] = field_reference[media - 1];
        }
    });
    if (periodic_layers) return py::make_tuple(kz, A_plus, A_minus, A_plus_over_kz,
        A_minus_over_kz, z_reference, reflection, transmission, bloch);
    return py::make_tuple(
        kz,
        A_plus,
        A_minus,
        A_plus_over_kz,
        A_minus_over_kz,
        z_reference,
        reflection,
        transmission
    );
}

py::tuple sample_layered_electric_field(
    const ComplexArray2D &kz,
    const ComplexArray2D &A_plus,
    const ComplexArray2D &A_minus,
    const Array1D &z_reference,
    const Array1D &z_interfaces,
    const Array1D &z,
    const std::string &polarization
) {
    const auto kz_info = kz.request();
    const auto plus_info = A_plus.request();
    const auto minus_info = A_minus.request();
    const auto reference_info = z_reference.request();
    const auto interface_info = z_interfaces.request();
    const auto z_info = z.request();
    require_shape(kz_info, 2, "kz");
    require_shape(plus_info, 2, "A_plus");
    require_shape(minus_info, 2, "A_minus");
    require_shape(reference_info, 1, "z_reference");
    require_shape(interface_info, 1, "z_interfaces");
    require_shape(z_info, 1, "z");
    if (polarization != "s" && polarization != "p") {
        throw py::value_error("polarization must be 's' or 'p'");
    }
    if (plus_info.shape != kz_info.shape || minus_info.shape != kz_info.shape) {
        throw py::value_error("kz and amplitude arrays must have matching shapes");
    }
    const auto media = kz_info.shape[0];
    const auto points = kz_info.shape[1];
    if (reference_info.shape[0] != media || interface_info.shape[0] != media - 1) {
        throw py::value_error("field reference and interface shapes do not match media");
    }

    auto E = py::array_t<complex128>({z_info.shape[0], points});
    auto medium_index = py::array_t<std::int64_t>(z_info.shape[0]);
    const auto *kz_data = static_cast<const complex128 *>(kz_info.ptr);
    const auto *plus_data = static_cast<const complex128 *>(plus_info.ptr);
    const auto *minus_data = static_cast<const complex128 *>(minus_info.ptr);
    const auto *reference_data = static_cast<const double *>(reference_info.ptr);
    const auto *interface_data = static_cast<const double *>(interface_info.ptr);
    const auto *z_data = static_cast<const double *>(z_info.ptr);
    auto *E_data = static_cast<complex128 *>(E.request().ptr);
    auto *medium_data = static_cast<std::int64_t *>(medium_index.request().ptr);

    const auto threads = resolve_ctr_threads();
    {
        py::gil_scoped_release release;
        // Splitting the flattened output also parallelizes many angles at a
        // single depth. A zero-angle grid still returns its medium indices.
        const auto stride = std::max<py::ssize_t>(1, points);
        for_ctr_profile_items(z_info.shape[0] * stride, threads, 1024, [&](auto begin, auto end) {
            while (begin < end) {
                const auto sample = begin / stride;
                const auto first = begin % stride;
                const auto length = std::min(end - begin, stride - first);
                py::ssize_t medium = 0;
                while (medium < media - 1 && z_data[sample] < interface_data[medium]) {
                    ++medium;
                }
                if (first == 0) medium_data[sample] = medium;
                const double depth = reference_data[medium] - z_data[sample];
                for (auto point = first; point < std::min(points, first + length); ++point) {
                    const auto offset = medium * points + point;
                    const complex128 phase = std::exp(
                        complex128(0.0, 1.0) * kz_data[offset] * depth
                    );
                    E_data[sample * points + point] = plus_data[offset] * phase;
                    if (polarization == "p") {
                        E_data[sample * points + point] -= minus_data[offset] / phase;
                    } else {
                        E_data[sample * points + point] += minus_data[offset] / phase;
                    }
                }
                begin += length;
            }
        });
    }
    return py::make_tuple(E, medium_index);
}

complex128 forward_atom(const double *atom, const double *factors) {
    double forward = factors[10];
    for (int j = 0; j < 5; ++j) forward += factors[j];
    return {atom[6] * (forward + factors[11]), atom[6] * factors[12]};
}

using OpticalAtomGroup = std::pair<Array2D, Array2D>;

py::array_t<double> structural_optical_profile(
    const std::vector<OpticalAtomGroup> &groups, const Array1D &origins,
    const Array1D &widths, const Array1D &slopes, const Array1D &shifts,
    const Array1D &occupancies, double c, double height, double scale_over_volume,
    bool thickness
) {
    const auto layers = static_cast<py::ssize_t>(groups.size());
    const auto domains = slopes.size();
    if (origins.ndim() != 1 || widths.ndim() != 1 || slopes.ndim() != 1 ||
        shifts.ndim() != 1 || occupancies.ndim() != 1 || origins.size() != layers ||
        widths.size() != layers || shifts.size() != domains || occupancies.size() != domains)
        throw std::invalid_argument("Optical plane and domain arrays have incompatible dimensions");
    for (const auto &[atoms, factors] : groups) {
        if (atoms.ndim() != 2 || atoms.shape(1) < 7 || factors.ndim() != 2 ||
            atoms.shape(0) != factors.shape(0) || factors.shape(1) < 13)
            throw std::invalid_argument("Optical plane atom arrays are inconsistent");
    }
    for (py::ssize_t d = 0; d < domains; ++d) {
        if (!std::isfinite(slopes.data()[d]) || slopes.data()[d] == 0.0)
            throw std::invalid_argument("Coherent-domain transforms must preserve a finite, "
                                        "nonzero surface-normal layer thickness.");
    }
    const py::ssize_t columns = thickness ? 4 : 3;
    py::array_t<double> result({layers * domains, columns});
    auto *out = result.mutable_data();
    const auto threads = resolve_ctr_threads();
    py::gil_scoped_release release;
    std::vector<complex128> densities(layers);
    for_ctr_profile_items(layers, threads, 16, [&](auto begin, auto end) {
        for (auto i = begin; i < end; ++i) {
            const auto &[atoms, factors] = groups[i];
            complex128 sum{};
            for (py::ssize_t a = 0; a < atoms.shape(0); ++a)
                sum += forward_atom(atoms.data(a, 0), factors.data(a, 0));
            densities[i] = sum * (scale_over_volume / widths.data()[i]);
        }
    });
    for_ctr_profile_items(layers * domains, threads, 256, [&](auto begin, auto end) {
        for (auto row = begin; row < end; ++row) {
            const auto plane = row / domains, d = row % domains;
            const double slope = slopes.data()[d], stretch = std::abs(slope);
            const auto density = densities[plane] * occupancies.data()[d] / stretch;
            auto *values = out + row * columns;
            values[0] = (slope * origins.data()[plane] + shifts.data()[d]) * c;
            values[1] = density.real();
            values[2] = density.imag();
            if (thickness) values[3] = height * widths.data()[plane] * stretch;
        }
    });
    return result;
}

py::array_t<double> homogeneous_bulk_optical_constants(
    const Array2D &basis,
    const Array2D &f_factors,
    const double scale_over_volume
) {
    const auto basis_info = basis.request();
    const auto factors_info = f_factors.request();
    require_shape(basis_info, 2, "basis");
    require_shape(factors_info, 2, "f_factors");
    if (basis_info.shape[1] < 7
        || factors_info.shape[0] != basis_info.shape[0]
        || factors_info.shape[1] < 13) {
        throw py::value_error("bulk optical atom arrays are inconsistent");
    }
    if (!std::isfinite(scale_over_volume) || scale_over_volume <= 0.0) {
        throw py::value_error("scale_over_volume must be finite and positive");
    }
    auto result = py::array_t<double>(2);
    auto *out = static_cast<double *>(result.request().ptr);
    const auto *basis_data = static_cast<const double *>(basis_info.ptr);
    const auto *factor_data = static_cast<const double *>(factors_info.ptr);
    const auto threads = resolve_ctr_threads();
    const auto atoms = basis_info.shape[0];
    complex128 sum{};
    {
        py::gil_scoped_release release;
        const auto contribution = [&](auto atom) {
            return forward_atom(basis_data + atom * basis_info.shape[1],
                                factor_data + atom * factors_info.shape[1]);
        };
        if (threads.limit == 1 || atoms < 2 || (!threads.force && atoms < 2048)) {
            for (py::ssize_t i = 0; i < atoms; ++i) sum += contribution(i);
        } else {
            // Retain atom-order summation across all thread counts.
            std::vector<complex128> terms(atoms);
            for_ctr_profile_items(atoms, threads, 1024, [&](auto begin, auto end) {
                for (auto i = begin; i < end; ++i) terms[i] = contribution(i);
            });
            sum = std::accumulate(terms.begin(), terms.end(), complex128{});
        }
    }
    out[0] = scale_over_volume * sum.real();
    out[1] = scale_over_volume * sum.imag();
    return result;
}

#include "CTRdwba_cpp.hpp"

PYBIND11_MODULE(_CTRcalc_cpp, module) {
    py::class_<CTRWorkerTeam, std::shared_ptr<CTRWorkerTeam>>(module, "_CTRWorkerTeam")
        .def(py::init(&CTRWorkerTeam::create))
        .def_property_readonly("in_current_process", &CTRWorkerTeam::in_current_process)
        .def_property_readonly("helper_count", &CTRWorkerTeam::helper_count);
    module.def("_sum_motif_placements", &sum_motif_placements);
    py::class_<KinematicFactors, std::shared_ptr<KinematicFactors>>(module, "_KinematicFactors");
    module.def("_prepare_kinematic_factors", &prepare_kinematic_factors);
    module.def("_kinematic_point_schedule", [](py::ssize_t points, py::ssize_t atoms,
                                               py::ssize_t domains) {
        if (points < 0 || atoms < 0 || domains < 0)
            throw std::invalid_argument("kinematic dimensions must be nonnegative");
        const auto settings = kinematic_settings();
        const auto policy = ctr_thread_policy(settings[0].cast<py::tuple>());
        return kinematic_point_schedule(points, atoms, domains, policy.limit, policy.force);
    }, "Return the native worker and tile counts for a kinematic calculation.");
    module.doc() = "CPU C++ acceleration kernels for CTR calculations.";
    module.def("unitcell_F_uc_bulk", &unitcell_F_uc_bulk);
    module.def("unitcell_F_uc_bulk_direct", &unitcell_F_uc_bulk_direct);
    module.def("unitcell_F_bulk", &unitcell_F_bulk);
    module.def("unitcell_F_uc", &unitcell_F_uc);
    module.def("finite_cell_sum", &finite_cell_sum);
    module.def("unitcell_zdensity_g", &unitcell_zdensity_g);
    module.def("form_factor_cache_stats", &form_factor_cache_stats);
    module.def("clear_form_factor_cache", []() { form_factor_cache().clear(); });
    module.def("reset_form_factor_cache_stats", &reset_form_factor_cache_stats);
    module.def("set_form_factor_cache_budget", &set_form_factor_cache_budget, py::call_guard<py::gil_scoped_release>());
    module.def("form_factor_cache_expected_bytes", &form_factor_cache_expected_bytes);
    module.def("solve_layered_reflection", &solve_layered_reflection,
               py::arg("refractive_indices"), py::arg("z_interfaces"), py::arg("k0"),
               py::arg("alpha"), py::arg("polarization"), py::arg("threads") = py::none(),
               py::arg("slab_skip_rtol") = 0.0, py::arg("periodic_layers") = 0,
               "Return complex specular amplitudes at glancing angles in radians.");
    module.def("effective_refractive_indices", &effective_refractive_indices);
    module.def("solve_layered_electric_field", &solve_layered_electric_field,
               py::arg("refractive_indices"), py::arg("z_interfaces"), py::arg("k0"),
               py::arg("alpha"), py::arg("polarization"), py::arg("threads") = py::none(),
               py::arg("slab_skip_rtol") = 0.0, py::arg("periodic_layers") = 0);
    module.def("sample_layered_electric_field", &sample_layered_electric_field);
    module.def("_structural_optical_profile", &structural_optical_profile);
    module.def(
        "homogeneous_bulk_optical_constants",
        &homogeneous_bulk_optical_constants
    );
    module.def("unitcell_F_DWBA_bulk", &unitcell_F_DWBA_bulk);
    py::class_<DWBAFiniteCache>(module, "_DWBAFiniteCache").def(py::init<>());
    py::class_<DWBAFactorCache>(module, "_DWBAFactorCache")
        .def(py::init<std::size_t>())
        .def("statistics", &DWBAFactorCache::statistics);
    module.def("unitcell_F_DWBA_records", &unitcell_F_DWBA_records,
        py::arg("Q_parallel"),
        py::arg("is_specular"),
        py::arg("reference_refractive_indices"),
        py::arg("field_i_index"),
        py::arg("field_f_index"),
        py::arg("kz_i"),
        py::arg("A_i_plus"),
        py::arg("A_i_minus"),
        py::arg("A_i_plus_over_kz"),
        py::arg("A_i_minus_over_kz"),
        py::arg("kz_f"),
        py::arg("A_f_plus"),
        py::arg("A_f_minus"),
        py::arg("A_f_plus_over_kz"),
        py::arg("A_f_minus_over_kz"),
        py::arg("z_reference_i"),
        py::arg("z_reference_f"),
        py::arg("z_interfaces"),
        py::arg("alpha_i"),
        py::arg("alpha_f"),
        py::arg("cos_azimuth"),
        py::arg("sin_azimuth"),
        py::arg("k0"),
        py::arg("polarization_i"),
        py::arg("polarization_f"),
        py::arg("reference_delta_beta"),
        py::arg("reference_area"),
        py::arg("semi_infinite"),
        py::arg("attenuation"),
        py::arg("basis"),
        py::arg("f_factors"),
        py::arg("finite_positions"),
        py::arg("finite_atom_index"),
        py::arg("finite_record_index"),
        py::arg("finite_weight"),
        py::arg("bulk_positions"),
        py::arg("bulk_atom_index"),
        py::arg("bulk_weight"),
        py::arg("bulk_repeat_coordinate"),
        py::arg("bulk_repeat"),
        py::arg("finite_cache") = nullptr, py::arg("periodic_layers") = 0,
        py::arg("bloch_i") = ComplexArray1D(0), py::arg("bloch_f") = ComplexArray1D(0),
        py::arg("factor_cache") = nullptr);
    module.def("_dwba_motif_work", []() {
        py::dict result;
        result["finite_cache_hits"] = dwba_motif_work.finite_cache_hits;
        result["finite_cache_bytes"] = dwba_motif_work.finite_cache_bytes;
        result["instances"] = dwba_motif_work.instances;
        result["motifs"] = dwba_motif_work.motifs;
        result["lateral_exponentials"] = dwba_motif_work.lateral_exponentials;
        result["normal_exponentials"] = dwba_motif_work.normal_exponentials;
        result["motif_channels"] = dwba_motif_work.motif_channels;
        return result;
    }, "Work counts for the last successful record evaluation on this thread.");
}
