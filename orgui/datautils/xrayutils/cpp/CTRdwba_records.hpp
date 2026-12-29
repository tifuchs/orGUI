// Intentionally included twice by CTRdwba_cpp.hpp. One source of scientific
// arithmetic, two compiled paths: the uncached expansion retains the original
// kernel without cache scratch objects or their exception-cleanup machinery.
// Do not add an include guard or pragma once to this implementation file.

#if DWBA_REUSE_FINITE
py::tuple unitcell_F_DWBA_records_cached(
#else
py::tuple unitcell_F_DWBA_records_uncached(
#endif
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
    const py::ssize_t periodic_layers,
    const ComplexArray1D &bloch_i, const ComplexArray1D &bloch_f,
    const CTRThreadPolicy threads, DWBAFactorCache *factor_cache
#if DWBA_REUSE_FINITE
    , DWBAFiniteCache *finite_cache
#endif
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
    const auto interface_info = z_interfaces.request();
    const auto alphai_info = alpha_i.request();
    const auto alphaf_info = alpha_f.request();
    const auto cos_info = cos_azimuth.request();
    const auto sin_info = sin_azimuth.request();
    const auto reference_share_info = reference_delta_beta.request();
    const auto basis_info = basis.request();
    const auto factors_info = f_factors.request();
    const auto finite_position_info = finite_positions.request();
    const auto finite_atom_info = finite_atom_index.request();
    const auto finite_record_info = finite_record_index.request();
    const auto finite_weight_info = finite_weight.request();
    const auto bulk_position_info = bulk_positions.request();
    const auto bulk_atom_info = bulk_atom_index.request();
    const auto bulk_weight_info = bulk_weight.request();
    const auto bulk_coordinate_info = bulk_repeat_coordinate.request();
    const auto bulk_repeat_info = bulk_repeat.request();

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
    require_shape(interface_info, 1, "z_interfaces");
    require_shape(alphai_info, 1, "alpha_i");
    require_shape(alphaf_info, 1, "alpha_f");
    require_shape(cos_info, 1, "cos_azimuth");
    require_shape(sin_info, 1, "sin_azimuth");
    require_shape(reference_share_info, 3, "reference_delta_beta");
    require_shape(basis_info, 2, "basis");
    require_shape(factors_info, 2, "f_factors");
    require_shape(finite_position_info, 2, "finite_positions");
    require_shape(finite_atom_info, 1, "finite_atom_index");
    require_shape(finite_record_info, 1, "finite_record_index");
    require_shape(finite_weight_info, 1, "finite_weight");
    require_shape(bulk_position_info, 2, "bulk_positions");
    require_shape(bulk_atom_info, 1, "bulk_atom_index");
    require_shape(bulk_weight_info, 1, "bulk_weight");
    require_shape(bulk_coordinate_info, 1, "bulk_repeat_coordinate");
    require_shape(bulk_repeat_info, 1, "bulk_repeat");

    const auto points = Q_info.shape[0];
    const auto media = kzi_info.shape[0];
    const auto incident_fields = kzi_info.shape[1];
    const auto exit_fields = kzf_info.shape[1];
    if (periodic_layers < 0 || periodic_layers > media - 2 ||
        (periodic_layers && (bloch_i.ndim() != 1 || bloch_f.ndim() != 1 ||
            bloch_i.size() != incident_fields || bloch_f.size() != exit_fields))) {
        throw py::value_error("periodic substrate and field dimensions differ");
    }
    const auto *lambda_i = bloch_i.data();
    const auto *lambda_f = bloch_f.data();
    const auto records = reference_share_info.shape[0];
    const auto atoms = basis_info.shape[0];
    const auto finite_instances = finite_position_info.shape[0];
    const auto bulk_instances = bulk_position_info.shape[0];
    // A bare substrate can be evaluated on a shared multilayer reference.
    // One atomic record does not imply homogeneous distorted fields.
    const bool homogeneous_bulk_only = records == 1 && media == 2;
    if (Q_info.shape[1] != 2 || records < 1 || media < 2) {
        throw py::value_error("DWBA geometry requires records and at least two media");
    }
    if (reference_n_info.shape[0] != media
        || reference_share_info.shape[1] != media
        || reference_share_info.shape[2] != 2
        || interface_info.shape[0] != media - 1
        || zrefi_info.shape[0] != media || zreff_info.shape[0] != media) {
        throw py::value_error("DWBA reference arrays have inconsistent shapes");
    }
    if (specular_info.shape[0] != points
        || field_i_index_info.shape[0] != points
        || field_f_index_info.shape[0] != points
        || alphai_info.shape[0] != points || alphaf_info.shape[0] != points
        || cos_info.shape[0] != points || sin_info.shape[0] != points) {
        throw py::value_error("DWBA point arrays have inconsistent shapes");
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
        throw py::value_error("DWBA field tables have inconsistent shapes");
    }
    if (basis_info.shape[1] < 7 || factors_info.shape[0] != atoms
        || factors_info.shape[1] < 13) {
        throw py::value_error("DWBA atom and factor arrays are inconsistent");
    }
    if (finite_position_info.shape[1] != 3
        || finite_atom_info.shape[0] != finite_instances
        || finite_record_info.shape[0] != finite_instances
        || finite_weight_info.shape[0] != finite_instances
        || bulk_position_info.shape[1] != 3
        || bulk_atom_info.shape[0] != bulk_instances
        || bulk_weight_info.shape[0] != bulk_instances
        || bulk_coordinate_info.shape[0] != bulk_instances
        || bulk_repeat_info.shape[0] != 3) {
        throw py::value_error("DWBA packed atomic arrays are inconsistent");
    }
    if (polarization_i != "s" && polarization_i != "p") {
        throw py::value_error("polarization_i must be 's' or 'p'");
    }
    if (polarization_f != "s" && polarization_f != "p") {
        throw py::value_error("polarization_f must be 's' or 'p'");
    }
    if (!std::isfinite(k0) || k0 <= 0.0
        || !std::isfinite(reference_area) || reference_area <= 0.0
        || !std::isfinite(attenuation) || attenuation < 0.0) {
        throw py::value_error("DWBA scales and attenuation must be finite and valid");
    }

    const auto *specular_data = static_cast<const std::int64_t *>(specular_info.ptr);
    const auto *field_i_index_data = static_cast<const std::int64_t *>(field_i_index_info.ptr);
    const auto *field_f_index_data = static_cast<const std::int64_t *>(field_f_index_info.ptr);
    const auto *finite_atom_data = static_cast<const std::int64_t *>(finite_atom_info.ptr);
    const auto *finite_record_data = static_cast<const std::int64_t *>(finite_record_info.ptr);
    const auto *bulk_atom_data = static_cast<const std::int64_t *>(bulk_atom_info.ptr);
    for (py::ssize_t point = 0; point < points; ++point) {
        if ((specular_data[point] != 0 && specular_data[point] != 1)
            || field_i_index_data[point] < 0
            || field_i_index_data[point] >= incident_fields
            || field_f_index_data[point] < 0
            || field_f_index_data[point] >= exit_fields) {
            throw py::value_error("DWBA point index arrays contain invalid values");
        }
    }
    for (py::ssize_t instance = 0; instance < finite_instances; ++instance) {
        if (finite_atom_data[instance] < 0 || finite_atom_data[instance] >= atoms
            || finite_record_data[instance] <= 0
            || finite_record_data[instance] >= records) {
            throw py::value_error("finite DWBA instance index is invalid");
        }
    }
    for (py::ssize_t instance = 0; instance < bulk_instances; ++instance) {
        if (bulk_atom_data[instance] < 0 || bulk_atom_data[instance] >= atoms) {
            throw py::value_error("bulk DWBA atom index is invalid");
        }
    }

    auto atomic = py::array_t<complex128>({records, points});
    auto reference = py::array_t<complex128>({records, points});
    auto *atomic_out = static_cast<complex128 *>(atomic.request().ptr);
    auto *reference_out = static_cast<complex128 *>(reference.request().ptr);
    std::fill(atomic_out, atomic_out + records * points, complex128(0.0, 0.0));
    std::fill(reference_out, reference_out + records * points, complex128(0.0, 0.0));

    const auto *Q_data = static_cast<const double *>(Q_info.ptr);
    const auto *reference_n_data = static_cast<const complex128 *>(reference_n_info.ptr);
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
    const auto *interface_data = static_cast<const double *>(interface_info.ptr);
    const auto *alphai_data = static_cast<const double *>(alphai_info.ptr);
    const auto *alphaf_data = static_cast<const double *>(alphaf_info.ptr);
    const auto *cos_data = static_cast<const double *>(cos_info.ptr);
    const auto *sin_data = static_cast<const double *>(sin_info.ptr);
    const auto *share_data = static_cast<const double *>(reference_share_info.ptr);
    const auto *basis_data = static_cast<const double *>(basis_info.ptr);
    const auto *factor_data = static_cast<const double *>(factors_info.ptr);
    const auto *finite_position_data = static_cast<const double *>(finite_position_info.ptr);
    const auto *finite_weight_data = static_cast<const double *>(finite_weight_info.ptr);
    const auto *bulk_position_data = static_cast<const double *>(bulk_position_info.ptr);
    const auto *bulk_weight_data = static_cast<const double *>(bulk_weight_info.ptr);
    const auto *bulk_coordinate_data = static_cast<const double *>(bulk_coordinate_info.ptr);
    const auto *repeat_data = static_cast<const double *>(bulk_repeat_info.ptr);
    for (py::ssize_t medium = 0; medium < media; ++medium) {
        if (!std::isfinite(reference_n_data[medium].real())
            || !std::isfinite(reference_n_data[medium].imag())) {
            throw py::value_error("reference refractive indices must be finite");
        }
    }
    if (!(repeat_data[2] > 0.0) || !std::isfinite(repeat_data[2])) {
        throw py::value_error("bulk repeat must point towards positive surface z");
    }

    constexpr double pi = 3.141592653589793238462643383279502884;
    constexpr double classical_electron_radius = 2.8179403262e-5;
    constexpr double dw_denominator = 16.0 * pi * pi;
    constexpr int sigma_i[4] = {1, 1, -1, -1};
    constexpr int sigma_f[4] = {1, -1, 1, -1};
    const bool p_i = polarization_i == "p";
    const bool p_f = polarization_f == "p";

    // Take/publish shared immutable entries under the GIL. Concurrent native
    // calls can safely finish using the old entry while another replaces it.
#if DWBA_REUSE_FINITE
    const auto retained = finite_cache ? finite_cache->data : nullptr;
    std::shared_ptr<DWBAFiniteData> pending;
    bool finite_cache_unstable = false;
#endif
    {
    py::gil_scoped_release release;
    // The optical grid can contain thousands of propagation-only slabs.
    // Index wave channels only for media used in the scattering integral.
    std::vector<std::size_t> channel_offset(media);
    const auto geometry_index = [points, &channel_offset](
        const py::ssize_t medium,
        const int channel,
        const py::ssize_t point
    ) {
        return channel_offset[medium] + channel * points + point;
    };
    std::vector<complex128> channel_Qz, channel_coefficient;
    const auto fill_medium = [&](py::ssize_t medium) {
        for (int channel = 0; channel < 4; ++channel) {
            for (py::ssize_t point = 0; point < points; ++point) {
                const auto incident_offset = medium * incident_fields
                    + field_i_index_data[point];
                const auto exit_offset = medium * exit_fields
                    + field_f_index_data[point];
                const auto index = geometry_index(medium, channel, point);
                const complex128 incident_amplitude = sigma_i[channel] > 0
                    ? Aip_data[incident_offset] : Aim_data[incident_offset];
                const complex128 exit_amplitude = sigma_f[channel] > 0
                    ? Afp_data[exit_offset] : Afm_data[exit_offset];
                const complex128 Qz = -(
                    static_cast<double>(sigma_i[channel]) * kzi_data[incident_offset]
                    + static_cast<double>(sigma_f[channel]) * kzf_data[exit_offset]
                );
                channel_Qz[index] = Qz;
                if (incident_amplitude == complex128(0.0, 0.0)
                    || exit_amplitude == complex128(0.0, 0.0)) {
                    channel_coefficient[index] = complex128(0.0, 0.0);
                    continue;
                }
                const double incident_sine = p_i ? std::sin(alphai_data[point]) : 0.;
                const double exit_sine = p_f ? std::sin(alphaf_data[point]) : 0.;
                complex128 vector_weight;
                if (!p_i && !p_f) {
                    vector_weight = incident_amplitude * exit_amplitude
                        * cos_data[point];
                } else if (!p_i && p_f) {
                    vector_weight = -incident_amplitude
                        * static_cast<double>(sigma_f[channel])
                        * exit_amplitude * exit_sine * sin_data[point];
                } else if (p_i && !p_f) {
                    vector_weight = -static_cast<double>(sigma_i[channel])
                        * incident_amplitude * incident_sine
                        * exit_amplitude * sin_data[point];
                } else {
                    const complex128 incident_over_kz = sigma_i[channel] > 0
                        ? Aipk_data[incident_offset] : Aimk_data[incident_offset];
                    const complex128 exit_over_kz = sigma_f[channel] > 0
                        ? Afpk_data[exit_offset] : Afmk_data[exit_offset];
                    const complex128 tangent = -static_cast<double>(sigma_i[channel])
                        * static_cast<double>(sigma_f[channel])
                        * incident_amplitude * exit_amplitude
                        * incident_sine * exit_sine * cos_data[point];
                    const complex128 incident_normal = -k0 * reference_n_data[0]
                        * std::cos(alphai_data[point]) * incident_sine
                        * incident_over_kz;
                    const complex128 exit_normal = -k0 * reference_n_data[0]
                        * std::cos(alphaf_data[point]) * exit_sine
                        * exit_over_kz;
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
    };
    const auto fill_channels = [&](const std::vector<py::ssize_t> &active) {
        const auto stride = static_cast<std::size_t>(4 * points);
        for (std::size_t i = 0; i < active.size(); ++i)
            channel_offset[active[i]] = i * stride;
        channel_Qz.resize(active.size() * stride);
        channel_coefficient.resize(active.size() * stride);
        for_ctr_profile_items(active.size(), threads,
            1 + 1023 / std::max<py::ssize_t>(1, points),
            [&](py::ssize_t begin, py::ssize_t end) {
                for (auto i = begin; i < end; ++i) fill_medium(active[i]);
            });
    };

#if DWBA_REUSE_FINITE
    // The finite cache's zero-channel mask covers the complete grid, even
    // if later reuse allows the finite scattering pairs to be omitted.
    std::vector<py::ssize_t> all_media(media);
    for (py::ssize_t m = 0; m < media; ++m) all_media[m] = m;
    fill_channels(all_media);
    std::string finite_key;
    if (finite_cache) {
        const std::array<const py::buffer_info *, 12> inputs = {
            &Q_info, &basis_info, &factors_info, &finite_position_info,
            &finite_atom_info, &finite_record_info, &finite_weight_info,
            &interface_info, &kzi_info, &kzf_info,
            &field_i_index_info, &field_f_index_info
        };
        std::size_t bytes = sizeof(records) + (channel_coefficient.size() + 7) / 8;
        for (const auto info : inputs) {
            bytes += info->shape.size() * sizeof(py::ssize_t) + info->size * info->itemsize;
        }
        // Dense scans should not pay to retain hundreds of MB across terraces
        // for a single call. Larger requests use the full uncached kernel.
        if (bytes <= dwba_finite_cache_limit) {
            finite_key.reserve(bytes);
            const auto append = [&](const py::buffer_info &info) {
                finite_key.append(reinterpret_cast<const char *>(info.shape.data()),
                                  info.shape.size() * sizeof(py::ssize_t));
                finite_key.append(static_cast<const char *>(info.ptr),
                                  info.size * info.itemsize);
            };
            for (const auto info : inputs) append(*info);
            finite_key.append(reinterpret_cast<const char *>(&records), sizeof(records));
            // Indexed kz tables determine Qz exactly, without retaining its four
            // expanded wave-channel grids in every terrace's cache key.
            // Zero channels were deliberately not evaluated (evanescent phases
            // can overflow in unused branches). Never reuse such a missing sum.
            for (std::size_t start = 0; start < channel_coefficient.size(); start += 8) {
                unsigned char mask = 0;
                for (std::size_t bit = 0; bit < 8 && start + bit < channel_coefficient.size(); ++bit) {
                    mask |= (channel_coefficient[start + bit] != complex128(0.0, 0.0)) << bit;
                }
                finite_key.push_back(static_cast<char>(mask));
            }
        }
    }
    const bool reuse_finite = retained
        && !finite_key.empty() && retained->key == finite_key;
    if (finite_cache && !finite_key.empty() && !reuse_finite) {
        pending = std::make_shared<DWBAFiniteData>();
        pending->key = std::move(finite_key);
    }

#endif
    struct FormFactorGroup {
        std::array<double, 13> factor_row;
        std::vector<FactorVector> factors;
    };
    // Displacement and occupancy values are part of the exact state key.  This
    // lets the complete atomic factor be reused without merging refinable atoms.
    struct ScatteringState {
        std::size_t form_factor_group;
        std::array<double, 3> parameters;
    };
    std::vector<FormFactorGroup> form_factor_groups;
    std::vector<ScatteringState> scattering_states;
    std::vector<std::size_t> atom_scattering_state(static_cast<std::size_t>(atoms));
    for (py::ssize_t atom = 0; atom < atoms; ++atom) {
        std::array<double, 13> row;
        for (int column = 0; column < 13; ++column) {
            row[column] = get2(factor_data, factors_info, atom, column);
        }
        std::size_t form_factor_group = form_factor_groups.size();
        for (std::size_t candidate = 0; candidate < form_factor_groups.size(); ++candidate) {
            if (std::memcmp(
                form_factor_groups[candidate].factor_row.data(), row.data(), sizeof(row)
            ) == 0) {
                form_factor_group = candidate;
                break;
            }
        }
        if (form_factor_group == form_factor_groups.size()) {
            form_factor_groups.push_back(FormFactorGroup{
                row,
                std::vector<FactorVector>(
                    static_cast<std::size_t>(media * 4)
                )
            });
        }
        const std::array<double, 3> parameters = {
            get2(basis_data, basis_info, atom, 4),
            get2(basis_data, basis_info, atom, 5),
            get2(basis_data, basis_info, atom, 6),
        };
        std::size_t scattering_state = scattering_states.size();
        for (std::size_t candidate = 0; candidate < scattering_states.size(); ++candidate) {
            if (scattering_states[candidate].form_factor_group == form_factor_group
                && std::memcmp(
                    scattering_states[candidate].parameters.data(),
                    parameters.data(),
                    sizeof(parameters)
                ) == 0) {
                scattering_state = candidate;
                break;
            }
        }
        if (scattering_state == scattering_states.size()) {
            scattering_states.push_back(ScatteringState{
                form_factor_group, parameters
            });
        }
        atom_scattering_state[static_cast<std::size_t>(atom)] = scattering_state;
    }
    const auto medium_for_z = [media, interface_data](const double z) {
        py::ssize_t medium = 0;
        while (medium < media - 1 && z < interface_data[medium]) {
            ++medium;
        }
        return medium;
    };
    std::vector<py::ssize_t> finite_medium(static_cast<std::size_t>(finite_instances));
#if DWBA_REUSE_FINITE
    if (!reuse_finite) {
#endif
    for (py::ssize_t instance = 0; instance < finite_instances; ++instance) {
        finite_medium[static_cast<std::size_t>(instance)] = medium_for_z(
            finite_position_data[instance * 3 + 2]
        );
    }
#if DWBA_REUSE_FINITE
    }
#endif
    // A translated atom on an interface belongs to its upper medium even if
    // repeated floating-point subtraction places it a few ulps below it.
    const double edge_epsilon = periodic_layers ? 64 * std::numeric_limits<double>::epsilon()
        * std::max({1., std::abs(interface_data[media-2]), std::abs(repeat_data[2])}) : 0.;
    py::ssize_t terminal_repeat = 0;
    const auto first_period_medium = media - 1 - periodic_layers;
    std::vector<py::ssize_t> first_tail_repeat;
    if (periodic_layers && semi_infinite) {
        const double cut = interface_data[first_period_medium - 1];
        const double period = cut - interface_data[media - 2];
        if (std::abs(period - repeat_data[2]) > 1.e-9 * period)
            throw py::value_error("optical and atomic normal repeat lengths differ");
        first_tail_repeat.resize(bulk_instances);
        // Different atoms of the crystallographic motif can straddle the
        // optical cut. Enter the tail separately for each atomic orbit.
        for (py::ssize_t atom = 0; atom < bulk_instances; ++atom) {
            const double height = bulk_position_data[3 * atom + 2];
            auto start = static_cast<py::ssize_t>(std::floor((height + edge_epsilon - cut) / repeat_data[2])) + 1;
            start = std::max<py::ssize_t>(0, start);
            first_tail_repeat[atom] = start;
            terminal_repeat = std::max(terminal_repeat, start);
        }
    }

    if (!periodic_layers && semi_infinite && bulk_instances > 0 && !homogeneous_bulk_only) {
        double maximum_z = -std::numeric_limits<double>::infinity();
        for (py::ssize_t instance = 0; instance < bulk_instances; ++instance) {
            maximum_z = std::max(maximum_z, bulk_position_data[instance * 3 + 2]);
        }
        const double terminal_boundary = interface_data[media - 2];
        if (maximum_z >= terminal_boundary) {
            terminal_repeat = static_cast<py::ssize_t>(
                std::floor((maximum_z - terminal_boundary) / repeat_data[2]) + 1.0
            );
        }
        if (terminal_repeat > 1000000) {
            throw std::domain_error("graded DWBA bulk requires too many explicit repeats");
        }
    }

    const py::ssize_t explicit_repeats = semi_infinite ? terminal_repeat : 1;
    constexpr std::size_t missing_pair = std::numeric_limits<std::size_t>::max();
    // Only state/medium pairs reached by a packed instance enter the scratch
    // table.  Its size is independent of the number of scan points and domains.
    struct ScatteringPair {
        std::size_t state;
        py::ssize_t medium;
    };
    std::vector<ScatteringPair> scattering_pairs;
    std::vector<std::size_t> pair_lookup(
        scattering_states.size() * static_cast<std::size_t>(media), missing_pair
    );
    const auto register_pair = [
        media, &pair_lookup, &scattering_pairs
    ](const std::size_t state, const py::ssize_t medium) {
        const auto key = state * static_cast<std::size_t>(media)
            + static_cast<std::size_t>(medium);
        auto &pair_index = pair_lookup[key];
        if (pair_index == missing_pair) {
            pair_index = scattering_pairs.size();
            scattering_pairs.push_back(ScatteringPair{state, medium});
        }
        return pair_index;
    };

    std::vector<std::size_t> finite_factor_index(
        static_cast<std::size_t>(finite_instances)
    );
#if DWBA_REUSE_FINITE
    if (!reuse_finite) {
#endif
    for (py::ssize_t instance = 0; instance < finite_instances; ++instance) {
        const auto atom = static_cast<std::size_t>(finite_atom_data[instance]);
        finite_factor_index[static_cast<std::size_t>(instance)] = register_pair(
            atom_scattering_state[atom],
            finite_medium[static_cast<std::size_t>(instance)]
        );
    }
#if DWBA_REUSE_FINITE
    }
#endif
    for (py::ssize_t repeat = 0; repeat < explicit_repeats; ++repeat) {
        for (py::ssize_t instance = 0; instance < bulk_instances; ++instance) {
            if (!first_tail_repeat.empty() && repeat >= first_tail_repeat[instance]) continue;
            const double z = bulk_position_data[instance * 3 + 2]
                - repeat * repeat_data[2];
            const auto medium = homogeneous_bulk_only ? media - 1 : medium_for_z(z + edge_epsilon);
            const auto atom = static_cast<std::size_t>(bulk_atom_data[instance]);
            register_pair(atom_scattering_state[atom], medium);
        }
    }
    if (semi_infinite) {
        for (py::ssize_t instance = 0; instance < bulk_instances; ++instance) {
            const auto atom = static_cast<std::size_t>(bulk_atom_data[instance]);
            const auto medium = periodic_layers ? medium_for_z(bulk_position_data[instance*3+2]
                - first_tail_repeat[instance] * repeat_data[2] + edge_epsilon) : media - 1;
            if (periodic_layers && (medium < first_period_medium || medium == media - 1))
                throw py::value_error("first periodic bulk atom lies outside the represented period");
            register_pair(atom_scattering_state[atom], medium);
        }
    }

    // Only atomic form factors depend on the occupied species/medium pairs.
    // The planar reference and all four complex wave coefficients stay separate.
    std::vector<std::vector<std::size_t>> occupied(media);
    for (const auto &pair : scattering_pairs) {
        auto &rows = occupied[pair.medium];
        const auto row = scattering_states[pair.state].form_factor_group;
        if (std::find(rows.begin(), rows.end(), row) == rows.end()) rows.push_back(row);
    }

    // Density is independent of the scattering point. Keep the original
    // record/medium summation order but skip empty shares on every point.
    std::vector<std::vector<std::pair<py::ssize_t, complex128>>> densities;
    std::vector<bool> planar_medium(media);
    if (semi_infinite && std::any_of(
            specular_data, specular_data + points, [](auto s) { return s != 0; })) {
        densities.resize(records);
        for (py::ssize_t r = 0; r < records; ++r) {
            for (py::ssize_t m = 1; m < media - (periodic_layers ? 1 : 0); ++m) {
                const auto offset = (r * media + m) * 2;
                const auto density = (k0 * k0 / (2.0 * pi * classical_electron_radius))
                    * complex128(share_data[offset], share_data[offset + 1]);
                if (density == complex128(0., 0.)) continue;
                densities[r].emplace_back(m, density);
                planar_medium[m] = true;
            }
        }
    }
#if !DWBA_REUSE_FINITE
    std::vector<py::ssize_t> active;
    for (py::ssize_t m = 0; m < media; ++m) {
        if (!occupied[m].empty() || planar_medium[m]) active.push_back(m);
    }
    fill_channels(active);
#endif

    // Snapshot the exact inputs to Q², including the mapping of repeated
    // angles into the field tables. Live packing determines which rows are
    // needed even for frozen optics. Ignore empty media and field amplitudes.
    std::string factor_key;
    std::shared_ptr<const DWBAFactors> saved;
    if (factor_cache) {
        const auto append = [&](const auto *data, std::size_t count) {
            if (count) factor_key.append(reinterpret_cast<const char *>(data),
                                         sizeof(*data) * count);
        };
        append(&points, 1);
        append(&incident_fields, 1);
        append(&exit_fields, 1);
        append(Q_data, 2 * points);
        append(field_i_index_data, points);
        append(field_f_index_data, points);
        for (py::ssize_t m = 0; m < media; ++m) {
            const auto count = occupied[m].size();
            if (!count) continue;
            append(&m, 1);
            append(&count, 1);
            append(kzi_data + m * incident_fields, incident_fields);
            append(kzf_data + m * exit_fields, exit_fields);
            for (auto row : occupied[m]) append(form_factor_groups[row].factor_row.data(), 13);
        }
        saved = factor_cache->find(factor_key);
    }
    // Separate media write disjoint four-channel slots. Keep publication
    // order deterministic regardless of the native worker count.
    std::vector<std::size_t> row_start(media + 1);
    std::vector<py::ssize_t> factor_media;
    for (py::ssize_t medium = 0; medium < media; ++medium) {
        row_start[medium + 1] = row_start[medium] + occupied[medium].size();
        if (!occupied[medium].empty()) factor_media.push_back(medium);
    }
    DWBAFactors to_store(factor_cache && !saved ? row_start.back() : 0);
    const auto fill_factors = [&](py::ssize_t medium) {
        const auto &rows = occupied[medium];
        auto next = row_start[medium];
        const auto offset = medium * 4;
        if (saved) {
            for (auto row : rows) {
                const auto &vectors = (*saved)[next++];
                std::copy(vectors.begin(), vectors.end(),
                          form_factor_groups[row].factors.begin() + offset);
            }
            return;
        }

        // Reversing both wave signs normally yields the same complex Q².
        // Compare actual grid bytes, including signed zeros, before reuse.
        std::vector<double> first(1 + 2 * points), opposite(first.size());
        for (int pair = 0; pair < 2; ++pair) {
            for (int channel : {pair, 3 - pair}) {
                auto &complex_grid = channel == pair ? first : opposite;
                complex_grid[0] = std::numeric_limits<double>::quiet_NaN();
                for (py::ssize_t point = 0; point < points; ++point) {
                    const double Qx = Q_data[point * 2];
                    const double Qy = Q_data[point * 2 + 1];
                    const complex128 Qz = channel_Qz[geometry_index(medium, channel, point)];
                    // Q in inverse angstroms. Never replace Qz² with |Qz|².
                    const complex128 value = Qx * Qx + Qy * Qy + Qz * Qz;
                    complex_grid[1 + 2 * point] = value.real();
                    complex_grid[2 + 2 * point] = value.imag();
                }
                const bool match = channel != pair && std::memcmp(
                    first.data(), opposite.data(), first.size() * sizeof(double)) == 0;
                for (auto row : rows) {
                    auto &group = form_factor_groups[row];
                    if (match) {
                        group.factors[offset + channel] = group.factors[offset + pair];
                        continue;
                    }
                    auto factors = form_factor_cache().find(complex_grid, group.factor_row);
                    if (!factors) {
                        std::vector<double> calculated(static_cast<std::size_t>(2 * points));
                        for (py::ssize_t point = 0; point < points; ++point) {
                            const complex128 Q_squared(complex_grid[1 + 2 * point],
                                                       complex_grid[2 + 2 * point]);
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
                            complex_grid, group.factor_row, std::move(calculated)
                        );
                    }
                    group.factors[offset + channel] = std::move(factors);
                }
            }
        }
        if (factor_cache) {
            for (auto row : rows) {
                const auto start = form_factor_groups[row].factors.begin() + offset;
                std::copy_n(start, 4, to_store[next++].begin());
            }
        }
    };
    for_ctr_profile_items(factor_media.size(), threads,
        saved ? 512 : 1 + 1023 / std::max<py::ssize_t>(1, points),
        [&](py::ssize_t begin, py::ssize_t end) {
            for (auto i = begin; i < end; ++i) fill_factors(factor_media[i]);
        });
    if (factor_cache && !saved && !to_store.empty())
        factor_cache->store(std::move(factor_key), std::move(to_store));

    // Positions are in Angstrom and Q in inverse Angstrom. Separate the real
    // in-plane phase from the complex normal phase, reusing exact coordinate
    // pairs only. No optical interfaces or atomic weights are merged. These
    // tables live for this invocation, so changed fit parameters need no
    // invalidation. Each output record retains its signed atomic contribution.
    struct PhaseIndex { std::size_t lateral, normal; };
    std::vector<std::array<double, 2>> lateral_positions;
    std::vector<std::pair<py::ssize_t, double>> normal_positions;
    std::map<std::array<std::uint64_t, 2>, std::size_t> lateral_lookup, normal_lookup;
    const auto register_phase = [&](const double *position, py::ssize_t medium) {
        std::array<std::uint64_t, 2> xy, mz;
        std::memcpy(xy.data(), position, sizeof(xy));
        mz[0] = static_cast<std::uint64_t>(medium);
        std::memcpy(&mz[1], position + 2, sizeof(double));
        const auto lateral = lateral_lookup.emplace(xy, lateral_positions.size());
        if (lateral.second) {
            lateral_positions.push_back({position[0], position[1]});
        }
        const auto normal = normal_lookup.emplace(mz, normal_positions.size());
        if (normal.second) {
            normal_positions.emplace_back(medium, position[2]);
        }
        return PhaseIndex{lateral.first->second, normal.first->second};
    };
    // Sum only the lateral motif of atoms with identical scattering state,
    // depth and output record. This is an exact linear decomposition of the
    // atomic sum (up to roundoff), not an averaged field or density model.
    struct Motif {
        py::ssize_t record, medium;
        std::size_t factor;
        std::size_t normal;
        std::vector<std::pair<std::size_t, double>> terms;
    };
    std::vector<Motif> motifs;
    std::map<std::array<std::size_t, 3>, std::size_t> motif_lookup;
    const auto append_motif = [&](py::ssize_t record, py::ssize_t medium,
                                  std::size_t factor, PhaseIndex phase, double weight) {
        const std::array<std::size_t, 3> key = {
            static_cast<std::size_t>(record), factor, phase.normal
        };
        const auto found = motif_lookup.emplace(key, motifs.size());
        if (found.second) {
            motifs.push_back(Motif{record, medium, factor, phase.normal, {}});
        }
        motifs[found.first->second].terms.emplace_back(phase.lateral, weight);
    };
#if DWBA_REUSE_FINITE
    if (!reuse_finite) {
#endif
    for (py::ssize_t instance = 0; instance < finite_instances; ++instance) {
        const auto medium = finite_medium[instance];
        append_motif(finite_record_data[instance], medium, finite_factor_index[instance],
                     register_phase(finite_position_data + instance * 3, medium),
                     finite_weight_data[instance]);
    }
#if DWBA_REUSE_FINITE
    }
#endif
    const auto append_bulk = [&](py::ssize_t explicit_repeat, bool terminal) {
        for (py::ssize_t instance = 0; instance < bulk_instances; ++instance) {
            if (!terminal && !first_tail_repeat.empty() && explicit_repeat >= first_tail_repeat[instance])
                continue;
            const auto repeat = terminal && periodic_layers ? first_tail_repeat[instance] : explicit_repeat;
            const double position[3] = {
                bulk_position_data[instance * 3] - repeat * repeat_data[0],
                bulk_position_data[instance * 3 + 1] - repeat * repeat_data[1],
                bulk_position_data[instance * 3 + 2] - repeat * repeat_data[2],
            };
            const auto medium = (terminal && !periodic_layers) || homogeneous_bulk_only
                ? media - 1 : medium_for_z(position[2] + edge_epsilon);
            const auto atom = static_cast<std::size_t>(bulk_atom_data[instance]);
            const auto factor = pair_lookup[
                atom_scattering_state[atom] * static_cast<std::size_t>(media)
                + static_cast<std::size_t>(medium)
            ];
            const double empirical = semi_infinite
                ? std::exp(attenuation * (bulk_coordinate_data[instance] - repeat))
                : 1.0;
            // The terminal numerator has its own accumulator, before division
            // by the unchanged semi-infinite repeat denominator.
            append_motif(terminal ? -1 : 0, medium, factor,
                         register_phase(position, medium),
                         bulk_weight_data[instance] * empirical);
        }
    };
    for (py::ssize_t repeat = 0; repeat < explicit_repeats; ++repeat) {
        append_bulk(repeat, false);
    }
    if (semi_infinite) {
        append_bulk(terminal_repeat, true);
    }
#if DWBA_REUSE_FINITE
    std::vector<std::size_t> finite_group(motifs.size());
    if (pending) {
        std::map<std::pair<py::ssize_t, py::ssize_t>, std::size_t> lookup;
        for (std::size_t index = 0; index < motifs.size(); ++index) {
            const auto &motif = motifs[index];
            if (motif.record <= 0) continue;
            const auto key = std::make_pair(motif.record, motif.medium);
            const auto found = lookup.emplace(key, pending->groups.size());
            if (found.second) pending->groups.push_back(key);
            finite_group[index] = found.first->second;
        }
        const auto values_size = pending->groups.size() * 4 * points;
        const auto bytes = pending->key.capacity() + values_size * sizeof(complex128)
            + pending->groups.capacity() * sizeof(std::pair<py::ssize_t, py::ssize_t>);
        if (bytes <= dwba_finite_cache_limit) pending->values.resize(values_size);
        else pending.reset();
    }
#endif
    DWBAMotifWork work;
#if DWBA_REUSE_FINITE
    work.finite_cache_hits = reuse_finite ? 1 : 0;
    const auto stored = pending ? pending.get() : (reuse_finite ? retained.get() : nullptr);
    if (stored) work.finite_cache_bytes = stored->key.capacity()
        + stored->values.capacity() * sizeof(complex128)
        + stored->groups.capacity() * sizeof(std::pair<py::ssize_t, py::ssize_t>);
#endif
    work.instances = static_cast<std::size_t>(finite_instances)
        + static_cast<std::size_t>(explicit_repeats + (semi_infinite ? 1 : 0))
          * static_cast<std::size_t>(bulk_instances);
    work.motifs = motifs.size();
#if DWBA_REUSE_FINITE
    if (reuse_finite) work.instances -= static_cast<std::size_t>(finite_instances);
#endif

    const auto compute_lateral = [&](const double *q, std::vector<complex128> &phases,
                                     std::vector<complex128> &sums) {
        const double Qx = q[0], Qy = q[1];
        for (std::size_t index = 0; index < lateral_positions.size(); ++index) {
            const auto &xy = lateral_positions[index];
            phases[index] = std::exp(
                complex128(0.0, Qx * xy[0] + Qy * xy[1])
            );
        }
        for (std::size_t index = 0; index < motifs.size(); ++index) {
            complex128 sum(0.0, 0.0);
            for (const auto &term : motifs[index].terms) {
                sum += term.second * phases[term.first];
            }
            sums[index] = sum;
        }
    };

    // Grain for automatic selection reflects the four wave channels and the
    // phase, form-factor and motif work per point. Explicit thread limits
    // may still split a short scan.
    const auto terms_per_channel = std::max<std::size_t>(
        1, motifs.size() + normal_positions.size() + scattering_pairs.size());
    const auto min_points = static_cast<py::ssize_t>(1 + 1023 / terms_per_channel);
    const auto ranges = ctr_point_range_count(points, threads.limit, min_points);
    const bool common_lateral = ranges > 1 && points > 1
        && std::memcmp(Q_data, Q_data + 2, (points - 1) * 2 * sizeof(double)) == 0;
    std::vector<complex128> rod_sums;
    if (common_lateral) {
        // All ranges on a rod share the same immutable lateral motif sums.
        rod_sums.resize(motifs.size());
        std::vector<complex128> phases(lateral_positions.size());
        compute_lateral(Q_data, phases, rod_sums);
        work.lateral_exponentials = lateral_positions.size();
    }

    std::mutex work_mutex;
    for_ctr_points(points, threads, min_points, [&](py::ssize_t begin, py::ssize_t end) {
        std::vector<complex128> atom_factors(scattering_pairs.size() * 4);
        std::vector<complex128> normal_phases(normal_positions.size() * 4);
        std::vector<complex128> lateral_phases(common_lateral ? 0 : lateral_positions.size());
        std::vector<complex128> varying_sums(common_lateral ? 0 : motifs.size());
        const auto &lateral_sums = common_lateral ? rod_sums : varying_sums;
        DWBAMotifWork range_work;
#if DWBA_REUSE_FINITE
        bool range_unstable = false;
#endif
        for (py::ssize_t point = begin; point < end; ++point) {
            const double *q = Q_data + point * 2;
            const double Qx = q[0], Qy = q[1];
            const double Q_parallel_squared = Qx * Qx + Qy * Qy;
            if (!common_lateral && (point == begin || std::memcmp(q, q - 2, 2 * sizeof(double)) != 0)) {
                compute_lateral(q, lateral_phases, varying_sums);
                range_work.lateral_exponentials += lateral_positions.size();
            }
            complex128 tail_sum(1.);
            if (periodic_layers && semi_infinite) {
                const auto incident = lambda_i[field_i_index_data[point]];
                const auto exit = lambda_f[field_f_index_data[point]];
                const double lateral = -Qx * repeat_data[0] - Qy * repeat_data[1];
                const auto ratio = incident * exit * std::exp(complex128(-attenuation, lateral));
                auto denominator = 1. - ratio;
                if (std::abs(denominator) < 1.e-5) {
                    const double phase = std::remainder(std::arg(incident) + std::arg(exit) + lateral, 2 * pi);
                    denominator = -complex_expm1({std::log(std::abs(incident))
                                                  + std::log(std::abs(exit)) - attenuation, phase});
                }
                if (std::abs(denominator) <= 16 * std::numeric_limits<double>::epsilon())
                    throw std::domain_error("periodic substrate has an exact Bragg pole");
                tail_sum = 1. / denominator;
            }
            complex128 numerator(0.0, 0.0);
            for (int channel = 0; channel < 4; ++channel) {
#if DWBA_REUSE_FINITE
                if (reuse_finite) {
                    for (std::size_t group = 0; group < retained->groups.size(); ++group) {
                        const auto [record, medium] = retained->groups[group];
                        atomic_out[record * points + point] +=
                            channel_coefficient[geometry_index(medium, channel, point)]
                            * retained->values[(point * 4 + channel) * retained->groups.size() + group];
                    }
                }
#endif
                for (std::size_t index = 0; index < normal_positions.size(); ++index) {
                    const auto &mz = normal_positions[index];
                    const auto geometry = geometry_index(mz.first, channel, point);
                    if (channel_coefficient[geometry] != complex128(0.0, 0.0)) {
                        ++range_work.normal_exponentials;
                        normal_phases[channel * normal_positions.size() + index] =
                            std::exp(complex128(0.0, 1.0) * channel_Qz[geometry] * mz.second);
                    }
                }
                for (
                    std::size_t pair_index = 0;
                    pair_index < scattering_pairs.size();
                    ++pair_index
                ) {
                    const auto pair = scattering_pairs[pair_index];
                    const auto geometry = geometry_index(pair.medium, channel, point);
                    if (channel_coefficient[geometry] == complex128(0.0, 0.0)) {
                        atom_factors[static_cast<std::size_t>(channel) * scattering_pairs.size()
                            + pair_index] = complex128(0.0, 0.0);
                        continue;
                    }
                    const auto &state = scattering_states[pair.state];
                    const auto &cached = *form_factor_groups[
                        state.form_factor_group
                    ].factors[static_cast<std::size_t>(pair.medium * 4 + channel)];
                    complex128 factor(cached[2 * point], cached[2 * point + 1]);
                    const complex128 Qz = channel_Qz[geometry];
                    factor *= std::exp(-(
                        state.parameters[0] * Q_parallel_squared
                        + state.parameters[1] * Qz * Qz
                    ) / dw_denominator);
                    factor *= state.parameters[2];
                    atom_factors[static_cast<std::size_t>(channel) * scattering_pairs.size()
                        + pair_index] = factor;
                }
                for (std::size_t index = 0; index < motifs.size(); ++index) {
                    const auto &motif = motifs[index];
                    if (!periodic_layers && motif.record == -1 && channel != 0) {
                        continue;
                    }
                    const auto geometry = geometry_index(motif.medium, channel, point);
                    const complex128 coefficient = channel_coefficient[geometry];
                    if (coefficient == complex128(0.0, 0.0)) {
                        continue;
                    }
                    const complex128 value = coefficient
                        * atom_factors[
                            static_cast<std::size_t>(channel) * scattering_pairs.size()
                            + motif.factor
                        ]
                        * (lateral_sums[index]
                           * normal_phases[channel * normal_positions.size() + motif.normal]);
#if DWBA_REUSE_FINITE
                    if (pending && motif.record > 0) {
                        const auto factor = atom_factors[
                            static_cast<std::size_t>(channel) * scattering_pairs.size() + motif.factor];
                        const auto phase = lateral_sums[index]
                            * normal_phases[channel * normal_positions.size() + motif.normal];
                        const complex128 unscaled = factor * phase;
                        range_unstable |= !std::isfinite(unscaled.real())
                            || !std::isfinite(unscaled.imag())
                            || std::fpclassify(unscaled.real()) == FP_SUBNORMAL
                            || std::fpclassify(unscaled.imag()) == FP_SUBNORMAL
                            || (unscaled == complex128(0.0, 0.0)
                                && factor != complex128(0.0, 0.0) && phase != complex128(0.0, 0.0));
                        pending->values[(point * 4 + channel) * pending->groups.size() + finite_group[index]] += unscaled;
                    }
#endif
                    ++range_work.motif_channels;
                    if (motif.record == -1) {
                        numerator += value;
                    } else {
#if DWBA_REUSE_FINITE
                        if (pending && motif.record > 0) continue;
#endif
                        atomic_out[motif.record * points + point] += value;
                    }
                }
#if DWBA_REUSE_FINITE
                if (pending) {
                    for (std::size_t group = 0; group < pending->groups.size(); ++group) {
                        const auto [record, medium] = pending->groups[group];
                        atomic_out[record * points + point] +=
                            channel_coefficient[geometry_index(medium, channel, point)]
                            * pending->values[(point * 4 + channel) * pending->groups.size() + group];
                    }
                }
#endif
            }
            if (periodic_layers && semi_infinite) {
                atomic_out[point] += numerator * tail_sum;
            } else if (semi_infinite && bulk_instances > 0) {
                const py::ssize_t medium = media - 1;
                const int channel = 0;
                const auto geometry = geometry_index(medium, channel, point);
                const complex128 Qz = channel_Qz[geometry];
                if (numerator != complex128(0.0, 0.0)) {
                    const complex128 repeat_phase = Qx * repeat_data[0]
                        + Qy * repeat_data[1] + Qz * repeat_data[2];
                    const complex128 denominator = -complex_expm1(
                        -complex128(0.0, 1.0) * repeat_phase - attenuation
                    );
                    const double pole_tolerance = 16.0
                        * std::numeric_limits<double>::epsilon()
                        * (1.0 + std::abs(repeat_phase));
                    if (attenuation == 0.0 && std::abs(denominator) <= pole_tolerance) {
                        throw std::domain_error(
                            "zero-attenuation semi-infinite bulk has an exact Bragg pole"
                        );
                    }
                    atomic_out[point] += numerator / denominator;
                }
            }

            if (semi_infinite && specular_data[point] != 0) {
                for (py::ssize_t record = 0; record < records; ++record) {
                    for (const auto &[medium, density] : densities[record]) {
                        for (int channel = 0; channel < 4; ++channel) {
                            const auto geometry = geometry_index(medium, channel, point);
                            const complex128 coefficient = channel_coefficient[geometry];
                            if (coefficient == complex128(0.0, 0.0)) {
                                continue;
                            }
                            complex128 q = channel_Qz[geometry];
                            if (record == 0 && attenuation != 0.0) {
                                q -= complex128(0.0, attenuation / repeat_data[2]);
                            }
                            const complex128 iq = complex128(0.0, 1.0) * q;
                            complex128 phi;
                            if (medium == media - 1) {
                                if (iq == complex128(0.0, 0.0)) {
                                    throw std::domain_error(
                                        "terminal reference integral does not converge"
                                    );
                                }
                                const double upper = interface_data[media - 2];
                                phi = std::exp(iq * upper) / iq;
                            } else {
                                const double lower = interface_data[medium];
                                const double upper = interface_data[medium - 1];
                                const double thickness = upper - lower;
                                if (iq == complex128(0.0, 0.0)) {
                                    phi = complex128(thickness, 0.0);
                                } else {
                                    phi = std::exp(iq * lower)
                                        * complex_expm1(iq * thickness) / iq;
                                }
                            }
                            if (periodic_layers && medium >= first_period_medium && semi_infinite)
                                phi *= tail_sum;
                            reference_out[record * points + point] +=
                                reference_area * density * coefficient * phi;
                        }
                    }
                }
            }
        }
        // Outputs and pending cache entries are disjoint by point. Only the
        // diagnostics and failure flag need a reduction, once per range.
        const std::lock_guard<std::mutex> lock(work_mutex);
        work.lateral_exponentials += range_work.lateral_exponentials;
        work.normal_exponentials += range_work.normal_exponentials;
        work.motif_channels += range_work.motif_channels;
#if DWBA_REUSE_FINITE
        finite_cache_unstable |= range_unstable;
#endif
    });
    dwba_motif_work = work;
    }
#if DWBA_REUSE_FINITE
    // Preserve scaled multiplication for extreme-range atomic/optical factors.
    for (py::ssize_t index = 0; index < records * points; ++index) {
        finite_cache_unstable |= !std::isfinite(atomic_out[index].real())
            || !std::isfinite(atomic_out[index].imag());
    }
    if (finite_cache_unstable) {
        finite_cache->data.reset();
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
    if (pending) finite_cache->data = std::move(pending);
#endif
    return py::make_tuple(atomic, reference);
}
