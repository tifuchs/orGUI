// Native Renaud DWBA kernel, included after CTRcalc_cpp.cpp shared helpers.
// Private per-thread diagnostics for deterministic performance regressions.
struct DWBAMotifWork {
    std::size_t instances = 0, motifs = 0, lateral_exponentials = 0;
    std::size_t normal_exponentials = 0, motif_channels = 0;
    std::size_t finite_cache_hits = 0, finite_cache_bytes = 0;
};
thread_local DWBAMotifWork dwba_motif_work;

// A batch owns one last-geometry entry per state. Store field-independent
// finite sums by (record, medium), in four wave channels. Bulk attenuation
// and optical-reference subtraction are always evaluated independently.
struct DWBAFiniteData {
    std::string key;
    std::vector<std::pair<py::ssize_t, py::ssize_t>> groups;
    std::vector<complex128> values;
};
struct DWBAFiniteCache {
    std::shared_ptr<const DWBAFiniteData> data;
};
constexpr std::size_t dwba_finite_cache_limit = 1024 * 1024;

using FactorVector = std::shared_ptr<const std::vector<double>>;
using DWBAFactors = std::vector<std::array<FactorVector, 4>>;

// Each fit owns an independent LRU. Match the complete binary key even on
// hash collisions. A copied Python context can use this table concurrently.
class DWBAFactorCache {
    struct KeyHash {
        std::size_t operator()(const std::string &key) const {
            return XXH3_64bits(key.data(), key.size());
        }
    };
    struct Entry {
        std::shared_ptr<const DWBAFactors> factors;
        std::size_t bytes;
        std::list<const std::string *>::iterator position;
    };
    std::unordered_map<std::string, Entry, KeyHash> tables;
    std::list<const std::string *> order;
    std::mutex mutex;
    const std::size_t budget;
    std::size_t bytes = 0, hits = 0, misses = 0, evictions = 0, oversized = 0;

public:
    explicit DWBAFactorCache(std::size_t capacity) : budget(capacity) {}

    std::shared_ptr<const DWBAFactors> find(const std::string &key) {
        std::lock_guard<std::mutex> lock(mutex);
        auto it = tables.find(key);
        if (it == tables.end()) {
            ++misses;
            return nullptr;
        }
        ++hits;
        order.splice(order.end(), order, it->second.position);
        return it->second.factors;
    }

    void store(std::string key, DWBAFactors values) {
        // Charge vectors once per table even when opposite channels alias.
        // Different tables can independently pin the same process-cache data.
        std::size_t cost = key.capacity() + values.capacity() * sizeof(values[0]);
        std::unordered_set<const std::vector<double> *> seen;
        for (const auto &row : values)
            for (const auto &v : row)
                if (seen.insert(v.get()).second) cost += v->capacity() * sizeof(double);
        std::lock_guard<std::mutex> lock(mutex);
        if (cost > budget) {
            ++oversized;
            return;
        }
        if (tables.count(key)) return;
        while (bytes > budget - cost) {
            auto victim = tables.find(*order.front());
            bytes -= victim->second.bytes;
            order.pop_front();
            tables.erase(victim);
            ++evictions;
        }
        auto it = tables.emplace(std::move(key), Entry{
            std::make_shared<const DWBAFactors>(std::move(values)), cost, {}
        }).first;
        // Pointers to unordered_map elements survive rehashing.
        it->second.position = order.insert(order.end(), &it->first);
        bytes += cost;
    }

    py::dict statistics() {
        std::lock_guard<std::mutex> lock(mutex);
        py::dict info;
        info["hits"] = hits;
        info["misses"] = misses;
        info["oversized"] = oversized;
        info["evictions"] = evictions;
        info["entries"] = tables.size();
        info["resident_bytes"] = bytes;
        info["budget_bytes"] = budget;
        return info;
    }
};

py::array_t<complex128> unitcell_F_DWBA_bulk(
    const Array2D &Q_parallel,
    const IntArray1D &is_specular,
    const ComplexArray1D &reference_refractive_indices,
    const IntArray1D &field_i_index,
    const IntArray1D &field_f_index,
    const ComplexArray2D &kz_i,
    const ComplexArray2D &A_i_plus,
    const ComplexArray2D &A_i_minus,
    const ComplexArray2D &A_i_plus_over_kz,
    const ComplexArray2D &A_i_minus_over_kz,
    const ComplexArray2D &kz_f,
    const ComplexArray2D &A_f_plus,
    const ComplexArray2D &A_f_minus,
    const ComplexArray2D &A_f_plus_over_kz,
    const ComplexArray2D &A_f_minus_over_kz,
    const Array1D &z_reference_i,
    const Array1D &z_reference_f,
    const Array1D &alpha_i,
    const Array1D &alpha_f,
    const Array1D &cos_azimuth,
    const Array1D &sin_azimuth,
    const double k0,
    const std::string &polarization_i,
    const std::string &polarization_f,
    const IntArray1D &medium_index,
    const bool semi_infinite,
    const double attenuation,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &r_mat,
    const Array2D &r_mat_inv,
    const Array3D &coherent_domain_matrix,
    const Array1D &coherent_domain_occupancy
) {
    const auto Q_info = Q_parallel.request();
    const auto specular_info = is_specular.request();
    const auto reference_n_info = reference_refractive_indices.request();
    const auto field_i_index_info = field_i_index.request();
    const auto field_f_index_info = field_f_index.request();
    const auto kzi_info = kz_i.request();
    const auto Aip_info = A_i_plus.request();
    const auto Aim_info = A_i_minus.request();
    const auto Aipk_info = A_i_plus_over_kz.request();
    const auto Aimk_info = A_i_minus_over_kz.request();
    const auto kzf_info = kz_f.request();
    const auto Afp_info = A_f_plus.request();
    const auto Afm_info = A_f_minus.request();
    const auto Afpk_info = A_f_plus_over_kz.request();
    const auto Afmk_info = A_f_minus_over_kz.request();
    const auto zrefi_info = z_reference_i.request();
    const auto zreff_info = z_reference_f.request();
    const auto alphai_info = alpha_i.request();
    const auto alphaf_info = alpha_f.request();
    const auto cos_info = cos_azimuth.request();
    const auto sin_info = sin_azimuth.request();
    const auto medium_info = medium_index.request();
    const auto basis_info = basis.request();
    const auto factors_info = f_factors.request();
    const auto r_info = r_mat.request();
    const auto r_inv_info = r_mat_inv.request();
    const auto domain_info = coherent_domain_matrix.request();
    const auto occupancy_info = coherent_domain_occupancy.request();

    require_shape(Q_info, 2, "Q_parallel");
    require_shape(specular_info, 1, "is_specular");
    require_shape(reference_n_info, 1, "reference_refractive_indices");
    require_shape(field_i_index_info, 1, "field_i_index");
    require_shape(field_f_index_info, 1, "field_f_index");
    require_shape(kzi_info, 2, "kz_i");
    require_shape(Aip_info, 2, "A_i_plus");
    require_shape(Aim_info, 2, "A_i_minus");
    require_shape(Aipk_info, 2, "A_i_plus_over_kz");
    require_shape(Aimk_info, 2, "A_i_minus_over_kz");
    require_shape(kzf_info, 2, "kz_f");
    require_shape(Afp_info, 2, "A_f_plus");
    require_shape(Afm_info, 2, "A_f_minus");
    require_shape(Afpk_info, 2, "A_f_plus_over_kz");
    require_shape(Afmk_info, 2, "A_f_minus_over_kz");
    require_shape(zrefi_info, 1, "z_reference_i");
    require_shape(zreff_info, 1, "z_reference_f");
    require_shape(alphai_info, 1, "alpha_i");
    require_shape(alphaf_info, 1, "alpha_f");
    require_shape(cos_info, 1, "cos_azimuth");
    require_shape(sin_info, 1, "sin_azimuth");
    require_shape(medium_info, 1, "medium_index");
    require_shape(basis_info, 2, "basis");
    require_shape(factors_info, 2, "f_factors");
    require_shape(r_info, 2, "R_mat");
    require_shape(r_inv_info, 2, "R_mat_inv");
    require_shape(domain_info, 3, "coherentDomainMatrix");
    require_shape(occupancy_info, 1, "coherentDomainOccupancy");

    const auto points = Q_info.shape[0];
    const auto media = kzi_info.shape[0];
    const auto incident_fields = kzi_info.shape[1];
    const auto exit_fields = kzf_info.shape[1];
    const auto atoms = basis_info.shape[0];
    const auto domains = domain_info.shape[0];
    if (Q_info.shape[1] != 2) {
        throw py::value_error("Q_parallel must have shape (N, 2)");
    }
    if (specular_info.shape[0] != points) {
        throw py::value_error("is_specular must match the point count");
    }
    if (field_i_index_info.shape[0] != points
        || field_f_index_info.shape[0] != points) {
        throw py::value_error("field index arrays must match the point count");
    }
    if (reference_n_info.shape[0] != media) {
        throw py::value_error(
            "reference_refractive_indices must match the media count"
        );
    }
    if (kzf_info.shape[0] != media || incident_fields == 0
        || exit_fields == 0) {
        throw py::value_error(
            "incident and exit field tables must contain the same media"
        );
    }
    const auto same_incident_shape = [media, incident_fields](
        const py::buffer_info &info
    ) {
        return info.shape[0] == media && info.shape[1] == incident_fields;
    };
    const auto same_exit_shape = [media, exit_fields](
        const py::buffer_info &info
    ) {
        return info.shape[0] == media && info.shape[1] == exit_fields;
    };
    if (!same_incident_shape(Aip_info) || !same_incident_shape(Aim_info)
        || !same_incident_shape(Aipk_info) || !same_incident_shape(Aimk_info)
        || !same_exit_shape(Afp_info) || !same_exit_shape(Afm_info)
        || !same_exit_shape(Afpk_info) || !same_exit_shape(Afmk_info)) {
        throw py::value_error(
            "incident and exit field-table arrays have inconsistent shapes"
        );
    }
    if (zrefi_info.shape[0] != media || zreff_info.shape[0] != media) {
        throw py::value_error("z-reference arrays must match the media count");
    }
    if (alphai_info.shape[0] != points || alphaf_info.shape[0] != points
        || cos_info.shape[0] != points || sin_info.shape[0] != points) {
        throw py::value_error("geometry arrays must match the point count");
    }
    if (basis_info.shape[1] < 7 || factors_info.shape[0] != atoms
        || factors_info.shape[1] < 13 || medium_info.shape[0] != atoms) {
        throw py::value_error("atom, factor, and medium arrays are inconsistent");
    }
    if (r_info.shape[0] != 3 || r_info.shape[1] != 3
        || r_inv_info.shape[0] != 3 || r_inv_info.shape[1] != 3
        || domain_info.shape[1] != 3 || domain_info.shape[2] != 4
        || occupancy_info.shape[0] != domains) {
        throw py::value_error("domain and real-space transforms have invalid shapes");
    }
    if (polarization_i != "s" && polarization_i != "p") {
        throw py::value_error("polarization_i must be 's' or 'p'");
    }
    if (polarization_f != "s" && polarization_f != "p") {
        throw py::value_error("polarization_f must be 's' or 'p'");
    }
    if (!std::isfinite(attenuation) || attenuation < 0.0) {
        throw py::value_error("attenuation must be finite and non-negative");
    }
    const auto *reference_n_data = static_cast<const complex128 *>(
        reference_n_info.ptr
    );
    const auto *specular_data = static_cast<const std::int64_t *>(
        specular_info.ptr
    );
    const auto *field_i_index_data = static_cast<const std::int64_t *>(
        field_i_index_info.ptr
    );
    const auto *field_f_index_data = static_cast<const std::int64_t *>(
        field_f_index_info.ptr
    );
    for (py::ssize_t medium = 0; medium < media; ++medium) {
        if (!std::isfinite(reference_n_data[medium].real())
            || !std::isfinite(reference_n_data[medium].imag())) {
            throw py::value_error(
                "reference_refractive_indices must be finite"
            );
        }
    }
    for (py::ssize_t point = 0; point < points; ++point) {
        if (specular_data[point] != 0 && specular_data[point] != 1) {
            throw py::value_error("is_specular must contain only zero or one");
        }
        if (field_i_index_data[point] < 0
            || field_i_index_data[point] >= incident_fields
            || field_f_index_data[point] < 0
            || field_f_index_data[point] >= exit_fields) {
            throw py::value_error("field index contains an invalid column");
        }
    }
    const auto *medium_data = static_cast<const std::int64_t *>(medium_info.ptr);
    for (py::ssize_t atom = 0; atom < atoms; ++atom) {
        if (medium_data[atom] < 0 || medium_data[atom] >= media) {
            throw py::value_error("medium_index contains an invalid medium");
        }
    }

    auto result = py::array_t<complex128>(points);
    auto *out = static_cast<complex128 *>(result.request().ptr);
    const auto *Q_data = static_cast<const double *>(Q_info.ptr);
    const auto *kzi_data = static_cast<const complex128 *>(kzi_info.ptr);
    const auto *Aip_data = static_cast<const complex128 *>(Aip_info.ptr);
    const auto *Aim_data = static_cast<const complex128 *>(Aim_info.ptr);
    const auto *Aipk_data = static_cast<const complex128 *>(Aipk_info.ptr);
    const auto *Aimk_data = static_cast<const complex128 *>(Aimk_info.ptr);
    const auto *kzf_data = static_cast<const complex128 *>(kzf_info.ptr);
    const auto *Afp_data = static_cast<const complex128 *>(Afp_info.ptr);
    const auto *Afm_data = static_cast<const complex128 *>(Afm_info.ptr);
    const auto *Afpk_data = static_cast<const complex128 *>(Afpk_info.ptr);
    const auto *Afmk_data = static_cast<const complex128 *>(Afmk_info.ptr);
    const auto *zrefi_data = static_cast<const double *>(zrefi_info.ptr);
    const auto *zreff_data = static_cast<const double *>(zreff_info.ptr);
    const auto *alphai_data = static_cast<const double *>(alphai_info.ptr);
    const auto *alphaf_data = static_cast<const double *>(alphaf_info.ptr);
    const auto *cos_data = static_cast<const double *>(cos_info.ptr);
    const auto *sin_data = static_cast<const double *>(sin_info.ptr);
    const auto *basis_data = static_cast<const double *>(basis_info.ptr);
    const auto *factor_data = static_cast<const double *>(factors_info.ptr);
    const auto *r_data = static_cast<const double *>(r_info.ptr);
    const auto *occupancy_data = static_cast<const double *>(occupancy_info.ptr);
    const auto domain_matrices = effective_domain_matrices(
        domain_info, r_info, r_inv_info
    );

    constexpr double pi = 3.141592653589793238462643383279502884;
    constexpr double classical_electron_radius = 2.8179403262e-5;
    constexpr double dw_denominator = 16.0 * pi * pi;
    constexpr int sigma_i[4] = {1, 1, -1, -1};
    constexpr int sigma_f[4] = {1, -1, 1, -1};
    const bool p_i = polarization_i == "p";
    const bool p_f = polarization_f == "p";
    const double c_vector[3] = {r_data[2], r_data[5], r_data[8]};
    const double a_vector[3] = {r_data[0], r_data[3], r_data[6]};
    const double b_vector[3] = {r_data[1], r_data[4], r_data[7]};
    const double area_cross[3] = {
        a_vector[1] * b_vector[2] - a_vector[2] * b_vector[1],
        a_vector[2] * b_vector[0] - a_vector[0] * b_vector[2],
        a_vector[0] * b_vector[1] - a_vector[1] * b_vector[0],
    };
    const double bulk_uc_area = std::sqrt(
        area_cross[0] * area_cross[0]
        + area_cross[1] * area_cross[1]
        + area_cross[2] * area_cross[2]
    );
    if (!(bulk_uc_area > 0.0) || !std::isfinite(bulk_uc_area)) {
        throw py::value_error("bulk lateral unit-cell area must be positive");
    }
    if (!(c_vector[2] > 0.0) || !std::isfinite(c_vector[2])) {
        throw py::value_error(
            "bulk surface-normal repeat must be finite and positive"
        );
    }
    const complex128 bulk_scattering_density = (
        k0 * k0 / (2.0 * pi * classical_electron_radius)
    ) * (complex128(1.0, 0.0) - reference_n_data[media - 1]);

    const auto threads = resolve_ctr_threads();
    {
    py::gil_scoped_release release;
    const auto geometry_index = [points](
        const py::ssize_t medium,
        const int channel,
        const py::ssize_t point
    ) {
        return (medium * 4 + channel) * points + point;
    };
    const std::size_t geometry_size = static_cast<std::size_t>(
        media * 4 * points
    );
    std::vector<complex128> channel_Qz(geometry_size);
    std::vector<complex128> channel_Q2(geometry_size);
    std::vector<complex128> channel_coefficient(geometry_size);
    for (py::ssize_t medium = 0; medium < media; ++medium) {
        for (int channel = 0; channel < 4; ++channel) {
            for (py::ssize_t point = 0; point < points; ++point) {
                const auto incident_offset = medium * incident_fields
                    + field_i_index_data[point];
                const auto exit_offset = medium * exit_fields
                    + field_f_index_data[point];
                const auto index = geometry_index(medium, channel, point);
                const double Qx = Q_data[point * 2];
                const double Qy = Q_data[point * 2 + 1];
                const double Q_parallel_squared = Qx * Qx + Qy * Qy;
                const complex128 incident_amplitude = sigma_i[channel] > 0
                    ? Aip_data[incident_offset] : Aim_data[incident_offset];
                const complex128 exit_amplitude = sigma_f[channel] > 0
                    ? Afp_data[exit_offset] : Afm_data[exit_offset];
                const complex128 Qz = -(
                    static_cast<double>(sigma_i[channel])
                    * kzi_data[incident_offset]
                    + static_cast<double>(sigma_f[channel])
                    * kzf_data[exit_offset]
                );
                channel_Qz[index] = Qz;
                channel_Q2[index] = Q_parallel_squared + Qz * Qz;
                if (incident_amplitude == complex128(0.0, 0.0)
                    || exit_amplitude == complex128(0.0, 0.0)) {
                    channel_coefficient[index] = complex128(0.0, 0.0);
                    continue;
                }
                const double incident_sine = std::sin(alphai_data[point]);
                const double exit_sine = std::sin(alphaf_data[point]);
                complex128 vector_weight;
                if (!p_i && !p_f) {
                    vector_weight = (
                        incident_amplitude * exit_amplitude * cos_data[point]
                    );
                } else if (!p_i && p_f) {
                    vector_weight = (
                        -incident_amplitude
                        * static_cast<double>(sigma_f[channel])
                        * exit_amplitude
                        * exit_sine * sin_data[point]
                    );
                } else if (p_i && !p_f) {
                    vector_weight = (
                        -static_cast<double>(sigma_i[channel])
                        * incident_amplitude * incident_sine
                        * exit_amplitude * sin_data[point]
                    );
                } else {
                    const complex128 incident_over_kz = sigma_i[channel] > 0
                        ? Aipk_data[incident_offset] : Aimk_data[incident_offset];
                    const complex128 exit_over_kz = sigma_f[channel] > 0
                        ? Afpk_data[exit_offset] : Afmk_data[exit_offset];
                    const complex128 tangent = (
                        -static_cast<double>(sigma_i[channel])
                        * static_cast<double>(sigma_f[channel])
                        * incident_amplitude * exit_amplitude
                        * incident_sine * exit_sine * cos_data[point]
                    );
                    const complex128 incident_normal = (
                        -k0 * std::cos(alphai_data[point]) * incident_sine
                        * incident_over_kz
                    );
                    const complex128 exit_normal = (
                        -k0 * std::cos(alphaf_data[point]) * exit_sine
                        * exit_over_kz
                    );
                    vector_weight = tangent + incident_normal * exit_normal;
                }
                const complex128 reference_phase = std::exp(
                    complex128(0.0, 1.0) * (
                        static_cast<double>(sigma_i[channel])
                        * kzi_data[incident_offset] * zrefi_data[medium]
                        + static_cast<double>(sigma_f[channel])
                        * kzf_data[exit_offset] * zreff_data[medium]
                    )
                );
                channel_coefficient[index] = vector_weight * reference_phase;
            }
        }
    }

    struct AtomGroup {
        py::ssize_t medium;
        std::array<double, 13> factor_row;
        std::array<std::shared_ptr<const std::vector<double>>, 4> factors;
    };
    std::vector<AtomGroup> groups;
    std::vector<std::size_t> atom_group(static_cast<std::size_t>(atoms));
    for (py::ssize_t atom = 0; atom < atoms; ++atom) {
        std::array<double, 13> row;
        for (int column = 0; column < 13; ++column) {
            row[column] = get2(factor_data, factors_info, atom, column);
        }
        const auto medium = static_cast<py::ssize_t>(medium_data[atom]);
        std::size_t group_index = groups.size();
        for (std::size_t candidate = 0; candidate < groups.size(); ++candidate) {
            if (groups[candidate].medium == medium
                && std::memcmp(
                    groups[candidate].factor_row.data(),
                    row.data(),
                    sizeof(row)
                ) == 0) {
                group_index = candidate;
                break;
            }
        }
        if (group_index == groups.size()) {
            groups.push_back(AtomGroup{medium, row, {}});
        }
        atom_group[static_cast<std::size_t>(atom)] = group_index;
    }
    for (auto &group : groups) {
        for (int channel = 0; channel < 4; ++channel) {
            std::vector<double> complex_grid(
                1 + static_cast<std::size_t>(2 * points)
            );
            complex_grid[0] = std::numeric_limits<double>::quiet_NaN();
            for (py::ssize_t point = 0; point < points; ++point) {
                const complex128 value = channel_Q2[
                    geometry_index(group.medium, channel, point)
                ];
                complex_grid[1 + 2 * point] = value.real();
                complex_grid[2 + 2 * point] = value.imag();
            }
            auto factors = form_factor_cache().find(
                complex_grid, group.factor_row
            );
            if (!factors) {
                std::vector<double> calculated(
                    static_cast<std::size_t>(2 * points)
                );
                for (py::ssize_t point = 0; point < points; ++point) {
                    const complex128 Q_squared = channel_Q2[
                        geometry_index(group.medium, channel, point)
                    ];
                    complex128 value(
                        group.factor_row[10] + group.factor_row[11],
                        group.factor_row[12]
                    );
                    for (int term = 0; term < 5; ++term) {
                        value += group.factor_row[term] * std::exp(
                            -group.factor_row[term + 5] * Q_squared
                        );
                    }
                    calculated[2 * point] = value.real();
                    calculated[2 * point + 1] = value.imag();
                }
                factors = form_factor_cache().insert_or_get(
                    complex_grid,
                    group.factor_row,
                    std::move(calculated)
                );
            }
            group.factors[channel] = factors;
        }
    }

    const bool apply_empirical_attenuation = (
        semi_infinite && attenuation != 0.0
    );
    std::vector<double> atom_positions(
        static_cast<std::size_t>(atoms * domains * 3)
    );
    std::vector<double> atom_repeat_coordinates;
    if (apply_empirical_attenuation) {
        atom_repeat_coordinates.resize(
            static_cast<std::size_t>(atoms * domains)
        );
    }
    const auto *domain_data = static_cast<const double *>(domain_info.ptr);
    for (py::ssize_t atom = 0; atom < atoms; ++atom) {
        const double fractional[3] = {
            get2(basis_data, basis_info, atom, 1),
            get2(basis_data, basis_info, atom, 2),
            get2(basis_data, basis_info, atom, 3),
        };
        for (py::ssize_t domain = 0; domain < domains; ++domain) {
            double transformed[3] = {0.0, 0.0, 0.0};
            for (int row = 0; row < 3; ++row) {
                transformed[row] = get3(
                    domain_data, domain_info, domain, row, 3
                );
                for (int col = 0; col < 3; ++col) {
                    transformed[row] += (
                        domain_matrices[domain].value[row][col]
                        * fractional[col]
                    );
                }
            }
            for (int row = 0; row < 3; ++row) {
                double cartesian = 0.0;
                for (int col = 0; col < 3; ++col) {
                    cartesian += r_data[row * 3 + col] * transformed[col];
                }
                atom_positions[
                    static_cast<std::size_t>((atom * domains + domain) * 3 + row)
                ] = cartesian;
            }
            if (apply_empirical_attenuation) {
                atom_repeat_coordinates[
                    static_cast<std::size_t>(atom * domains + domain)
                ] = transformed[2];
            }
        }
    }

    std::vector<double> attenuated_domain_weights;
    if (apply_empirical_attenuation) {
        attenuated_domain_weights.resize(
            static_cast<std::size_t>(atoms * domains)
        );
        for (py::ssize_t atom = 0; atom < atoms; ++atom) {
            for (py::ssize_t domain = 0; domain < domains; ++domain) {
                const auto offset = static_cast<std::size_t>(
                    atom * domains + domain
                );
                attenuated_domain_weights[offset] = occupancy_data[domain]
                    * std::exp(
                        attenuation * atom_repeat_coordinates[offset]
                    );
            }
        }
    }

    // Amortize automatic thread launches over atom-domain terms in the four
    // channels. The complete amplitude for each point stays on one thread.
    const auto min_points = 1 + 1023 / std::max<py::ssize_t>(1, atoms)
                                     / std::max<py::ssize_t>(1, domains);
    for_ctr_points(points, threads, min_points, [&](py::ssize_t begin, py::ssize_t end) {
        for (py::ssize_t point = begin; point < end; ++point) {
            const double Qx = Q_data[point * 2];
            const double Qy = Q_data[point * 2 + 1];
            const double Q_parallel_squared = Qx * Qx + Qy * Qy;
            complex128 total(0.0, 0.0);

            for (int channel = 0; channel < 4; ++channel) {
                complex128 finite_atoms(0.0, 0.0);
                complex128 bulk_atoms(0.0, 0.0);
                for (py::ssize_t atom = 0; atom < atoms; ++atom) {
                    const auto medium = static_cast<py::ssize_t>(medium_data[atom]);
                    const auto index = geometry_index(medium, channel, point);
                    const complex128 coefficient = channel_coefficient[index];
                    if (coefficient == complex128(0.0, 0.0)) {
                        continue;
                    }
                    const complex128 Qz = channel_Qz[index];
                    const auto &cached = *groups[
                        atom_group[static_cast<std::size_t>(atom)]
                    ].factors[channel];
                    complex128 atomic_factor(
                        cached[2 * point], cached[2 * point + 1]
                    );
                    atomic_factor *= std::exp(
                        -(
                            get2(basis_data, basis_info, atom, 4)
                            * Q_parallel_squared
                            + get2(basis_data, basis_info, atom, 5) * Qz * Qz
                        ) / dw_denominator
                    );
                    atomic_factor *= get2(basis_data, basis_info, atom, 6);

                    complex128 domain_sum(0.0, 0.0);
                    if (apply_empirical_attenuation && medium == media - 1) {
                        for (py::ssize_t domain = 0; domain < domains; ++domain) {
                            const auto domain_offset = static_cast<std::size_t>(
                                atom * domains + domain
                            );
                            const auto position_offset = 3 * domain_offset;
                            domain_sum += attenuated_domain_weights[domain_offset]
                                * std::exp(
                                    complex128(0.0, 1.0) * (
                                        Qx * atom_positions[position_offset]
                                        + Qy * atom_positions[position_offset + 1]
                                        + Qz * atom_positions[position_offset + 2]
                                    )
                                );
                        }
                    } else {
                        for (py::ssize_t domain = 0; domain < domains; ++domain) {
                            const auto position_offset = static_cast<std::size_t>(
                                (atom * domains + domain) * 3
                            );
                            domain_sum += occupancy_data[domain] * std::exp(
                                complex128(0.0, 1.0) * (
                                    Qx * atom_positions[position_offset]
                                    + Qy * atom_positions[position_offset + 1]
                                    + Qz * atom_positions[position_offset + 2]
                                )
                            );
                        }
                    }
                    const complex128 contribution = (
                        coefficient * atomic_factor * domain_sum
                    );
                    if (semi_infinite && medium == media - 1) {
                        bulk_atoms += contribution;
                    } else {
                        finite_atoms += contribution;
                    }
                }
                if (semi_infinite) {
                    const py::ssize_t terminal_incident_offset =
                        (media - 1) * incident_fields + field_i_index_data[point];
                    const py::ssize_t terminal_exit_offset =
                        (media - 1) * exit_fields + field_f_index_data[point];
                    const complex128 Qz = -(
                        static_cast<double>(sigma_i[channel])
                        * kzi_data[terminal_incident_offset]
                        + static_cast<double>(sigma_f[channel])
                        * kzf_data[terminal_exit_offset]
                    );
                    const complex128 repeat_phase = (
                        Qx * c_vector[0] + Qy * c_vector[1] + Qz * c_vector[2]
                    );
                    const complex128 denominator = -complex_expm1(
                        -complex128(0.0, 1.0) * repeat_phase - attenuation
                    );
                    if (specular_data[point] != 0 && channel == 0) {
                        const auto terminal_index = geometry_index(
                            media - 1, channel, point
                        );
                        const complex128 mean_decay = (
                            complex128(0.0, 1.0) * Qz
                            + attenuation / c_vector[2]
                        );
                        complex128 mean_depth;
                        if (mean_decay == complex128(0.0, 0.0)) {
                            mean_depth = c_vector[2];
                        } else {
                            mean_depth = -complex_expm1(
                                -mean_decay * c_vector[2]
                            ) / mean_decay;
                        }
                        const double bulk_top = zrefi_data[media - 1];
                        const complex128 boundary_phase = std::exp(
                            complex128(0.0, 1.0) * Qz * bulk_top
                        );
                        bulk_atoms -= (
                            channel_coefficient[terminal_index]
                            * boundary_phase
                            * bulk_uc_area
                            * bulk_scattering_density
                            * mean_depth
                        );
                    }
                    if (bulk_atoms != complex128(0.0, 0.0)) {
                        const double pole_tolerance = 16.0
                            * std::numeric_limits<double>::epsilon()
                            * (1.0 + std::abs(repeat_phase));
                        if (attenuation == 0.0
                            && std::abs(denominator) <= pole_tolerance) {
                            throw std::domain_error(
                                "zero-attenuation semi-infinite bulk has an exact Bragg pole"
                            );
                        }
                        bulk_atoms /= denominator;
                    }
                }
                total += finite_atoms + bulk_atoms;
            }
            out[point] = total;
        }
    });
    }
    return result;
}

#define DWBA_REUSE_FINITE 0
#include "CTRdwba_records.hpp"
#undef DWBA_REUSE_FINITE
#define DWBA_REUSE_FINITE 1
#include "CTRdwba_records.hpp"
#undef DWBA_REUSE_FINITE

py::tuple unitcell_F_DWBA_records(
    const Array2D &Q_parallel,
    const IntArray1D &is_specular,
    const ComplexArray1D &reference_refractive_indices,
    const IntArray1D &field_i_index,
    const IntArray1D &field_f_index,
    const ComplexArray2D &kz_i,
    const ComplexArray2D &A_i_plus,
    const ComplexArray2D &A_i_minus,
    const ComplexArray2D &A_i_plus_over_kz,
    const ComplexArray2D &A_i_minus_over_kz,
    const ComplexArray2D &kz_f,
    const ComplexArray2D &A_f_plus,
    const ComplexArray2D &A_f_minus,
    const ComplexArray2D &A_f_plus_over_kz,
    const ComplexArray2D &A_f_minus_over_kz,
    const Array1D &z_reference_i,
    const Array1D &z_reference_f,
    const Array1D &z_interfaces,
    const Array1D &alpha_i,
    const Array1D &alpha_f,
    const Array1D &cos_azimuth,
    const Array1D &sin_azimuth,
    const double k0,
    const std::string &polarization_i,
    const std::string &polarization_f,
    const Array3D &reference_delta_beta,
    const double reference_area,
    const bool semi_infinite,
    const double attenuation,
    const Array2D &basis,
    const Array2D &f_factors,
    const Array2D &finite_positions,
    const IntArray1D &finite_atom_index,
    const IntArray1D &finite_record_index,
    const Array1D &finite_weight,
    const Array2D &bulk_positions,
    const IntArray1D &bulk_atom_index,
    const Array1D &bulk_weight,
    const Array1D &bulk_repeat_coordinate,
    const Array1D &bulk_repeat,
    DWBAFiniteCache *finite_cache = nullptr, py::ssize_t periodic_layers = 0,
    const ComplexArray1D &bloch_i = ComplexArray1D(0),
    const ComplexArray1D &bloch_f = ComplexArray1D(0),
    DWBAFactorCache *factor_cache = nullptr
) {
    const auto threads = resolve_ctr_threads();
    // Keep dense single-channel scans on the branch-free instantiation. The
    // bounded batch cache targets small multi-channel/domain scan blocks.
    if (finite_cache && Q_parallel.ndim() == 2 && Q_parallel.shape(0) <= 128) {
        return unitcell_F_DWBA_records_cached(
        Q_parallel, is_specular, reference_refractive_indices, field_i_index,
        field_f_index, kz_i, A_i_plus, A_i_minus,
        A_i_plus_over_kz, A_i_minus_over_kz, kz_f, A_f_plus,
        A_f_minus, A_f_plus_over_kz, A_f_minus_over_kz, z_reference_i,
        z_reference_f, z_interfaces, alpha_i, alpha_f,
        cos_azimuth, sin_azimuth, k0, polarization_i,
        polarization_f, reference_delta_beta, reference_area, semi_infinite,
        attenuation, basis, f_factors, finite_positions,
        finite_atom_index, finite_record_index, finite_weight, bulk_positions,
        bulk_atom_index, bulk_weight, bulk_repeat_coordinate, bulk_repeat,
        periodic_layers, bloch_i, bloch_f, threads, factor_cache, finite_cache);
    }
    return unitcell_F_DWBA_records_uncached(
        Q_parallel, is_specular, reference_refractive_indices, field_i_index,
        field_f_index, kz_i, A_i_plus, A_i_minus,
        A_i_plus_over_kz, A_i_minus_over_kz, kz_f, A_f_plus,
        A_f_minus, A_f_plus_over_kz, A_f_minus_over_kz, z_reference_i,
        z_reference_f, z_interfaces, alpha_i, alpha_f,
        cos_azimuth, sin_azimuth, k0, polarization_i,
        polarization_f, reference_delta_beta, reference_area, semi_infinite,
        attenuation, basis, f_factors, finite_positions,
        finite_atom_index, finite_record_index, finite_weight, bulk_positions,
        bulk_atom_index, bulk_weight, bulk_repeat_coordinate, bulk_repeat,
        periodic_layers, bloch_i, bloch_f, threads, factor_cache);
}
