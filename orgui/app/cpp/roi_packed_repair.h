// Independent scratch for the mask-dependent Poisson estimator. All donor lists
// and their maximum sizes are known from the detector mask at preparation.
template<class T> std::size_t vector_bytes(const std::vector<T>& a) {
    return a.capacity() * sizeof(T);
}

struct PackedRepairFrame : RoiRepairFrame {
    struct Donors {
        const py::ssize_t* data;
        std::size_t size;
        const py::ssize_t* begin() const { return data; }
        const py::ssize_t* end() const { return size ? data + size : data; }
    };
    struct ClusterView { bool median; Donors donors; };

    std::vector<double> median_values;
    std::unique_ptr<bool[]> repaired;
    std::vector<std::size_t> owner, parent, offsets, cursor;
    std::vector<py::ssize_t> cluster_donors;
    std::vector<unsigned char> median_groups;
    roi_median_poisson_detail::PoissonSupport support;
    RepairCovarianceScratch covariance;

    ClusterView cluster(std::size_t i) const {
        if (cached_clusters) {
            const auto& group = (*cached_clusters)[i];
            return {group.median, {group.donors.data(), group.donors.size()}};
        }
        return {median_groups[i] != 0,
                {cluster_donors.data() + offsets[i], offsets[i + 1] - offsets[i]}};
    }

    std::size_t root(std::size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
};

class PackedRepairGeometry {
public:
    PackedRepairGeometry(const PixelRepairPlan& plan, const py::buffer_info& center,
                         py::ssize_t height, py::ssize_t width, const bool* mask)
        : min_neighbors_(plan.min_valid_neighbors_), tables_(plan.moment_tables_.get()),
          image_size_(height * width) {
        if (!std::equal(plan.mask_.begin(), plan.mask_.end(), mask,
                [](unsigned char a, bool b) { return (a != 0) == b; }))
            throw py::value_error("repair plan and ROI mask must match");
        // A remote component can share donors (and their estimated rate) with
        // a repaired center. Retain entire connected neighborhoods.
        RoiRepairFrame all;
        const auto* groups = &plan.moment_clusters_;
        const auto* component_groups = &plan.component_clusters_;
        std::vector<std::size_t> computed_groups;
        if (!tables_) {
            for (const auto& c : plan.components_) {
                RoiRepairRecord record;
                record.median = c.median;
                for (const auto& d : c.candidates) record.donors.emplace_back(d.index, 0.);
                all.records.push_back(std::move(record));
            }
            all.connect(nullptr);
            for (const auto& r : all.records) computed_groups.push_back(r.cluster);
            groups = &all.clusters;
            component_groups = &computed_groups;
        }
        std::vector<unsigned char> centers(image_size_, 0), needed(groups->size(), 0);
        for (py::ssize_t i = 0; i < center.shape[0]; ++i) {
            const auto r = repair_rectangle(center, i);
            for (auto y = r.y0; y < r.y1; ++y)
                std::fill(centers.begin()+y*width+r.x0, centers.begin()+y*width+r.x1, 1);
        }
        for (std::size_t i = 0; i < plan.components_.size(); ++i) {
            for (auto target : plan.components_[i].targets)
                if (centers[target]) needed[(*component_groups)[i]] = 1;
        }
        for (std::size_t i = 0; i < plan.components_.size(); ++i) {
            if (!needed[(*component_groups)[i]]) continue;
            const auto& c = plan.components_[i];
            for (const auto target : c.targets)
                targets_.emplace_back(target, components_.size());
            components_.push_back(&c);
            RoiRepairRecord record;
            record.median = c.median;
            for (const auto& d : c.candidates) {
                donor_pixels_.push_back(d.index);
                record.donors.emplace_back(d.index, 0.);
            }
            geometry_.records.push_back(std::move(record));
            max_candidates_ = std::max(max_candidates_, c.candidates.size());
            donor_total_ += c.candidates.size();
            target_total_ += c.targets.size();
            has_median_ |= c.median;
        }
        std::sort(targets_.begin(), targets_.end());
        geometry_.connect(nullptr);
        std::sort(donor_pixels_.begin(), donor_pixels_.end());
        donor_pixels_.erase(std::unique(donor_pixels_.begin(), donor_pixels_.end()), donor_pixels_.end());
        for (const auto* c : components_) {
            auto& slots = candidate_slots_.emplace_back();
            for (const auto& d : c->candidates)
                slots.push_back(std::lower_bound(donor_pixels_.begin(), donor_pixels_.end(), d.index)
                                - donor_pixels_.begin());
        }
        // Bound the per-ROI covariance merge, including direct donors from
        // connected medians. Losing donors in a frame can only split clusters.
        std::vector<std::size_t> used;
        for (py::ssize_t n = 0; n < center.shape[0]; ++n) {
            auto r = repair_rectangle(center, n);
            auto first = std::lower_bound(components_.begin(), components_.end(),
                r.y0-plan.max_span_+1, [width](const auto* c, auto row) {
                    return c->targets.front()/width < row;
                });
            used.clear();
            std::size_t sources = 0;
            for (; first != components_.end() && (*first)->targets.front()/width < r.y1; ++first) {
                const auto& c = **first;
                if (std::none_of(c.targets.begin(), c.targets.end(),
                    [&](auto p) { return r.contains(p, width); })) continue;
                sources += c.candidates.size();
                used.push_back(geometry_.records[first-components_.begin()].cluster);
            }
            max_selected_ = std::max(max_selected_, used.size());
            std::sort(used.begin(), used.end());
            used.erase(std::unique(used.begin(), used.end()), used.end());
            for (auto group : used)
                if (geometry_.clusters[group].median)
                    sources += geometry_.clusters[group].donors.size();
            max_sources_ = std::max(max_sources_, sources);
        }
        // The prepared donor lists live in PixelRepairPlan; only the compact
        // cluster mapping is needed here after computing the bounds.
        for (auto& r : geometry_.records) decltype(r.donors)().swap(r.donors);
    }

    std::size_t storage_bytes() const {
        std::size_t bytes = sizeof(*this) + vector_bytes(components_)
            + vector_bytes(geometry_.records) + vector_bytes(geometry_.clusters)
            + vector_bytes(donor_pixels_) + vector_bytes(candidate_slots_) + vector_bytes(targets_);
        for (const auto& v : candidate_slots_) bytes += vector_bytes(v);
        for (const auto& c : geometry_.clusters) bytes += vector_bytes(c.donors);
        return bytes;
    }

    std::size_t scratch_bytes() const {
        const auto n = components_.size(), d = donor_pixels_.size();
        return sizeof(PackedRepairFrame) + image_size_*sizeof(bool)
            + n*sizeof(RoiRepairRecord) + donor_total_*sizeof(std::pair<py::ssize_t,double>)
            + target_total_*sizeof(py::ssize_t) + max_candidates_*sizeof(double)
            + n*(sizeof(double) + sizeof(unsigned char) + 3*sizeof(std::size_t))
            + sizeof(std::size_t) + d*(sizeof(std::size_t)+sizeof(py::ssize_t))
            + max_selected_*(sizeof(std::pair<const RoiRepairRecord*,int>)+sizeof(std::size_t))
            + max_sources_*sizeof(RepairCovarianceScratch::Source)
            + (has_median_ ? 3*sizeof(double)*roi_median_poisson_detail::PoissonSupport::maximum_length : 0);
    }

    void allocate(PackedRepairFrame& f) const {
        const auto n = components_.size();
        f.repaired = std::make_unique<bool[]>(image_size_);
        f.records.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            f.records[i].targets = components_[i]->targets;
            f.records[i].donors.reserve(components_[i]->candidates.size());
        }
        f.tables = tables_;
        f.rates.resize(n);
        f.median_values.reserve(max_candidates_);
        f.owner.resize(donor_pixels_.size());
        f.cluster_donors.resize(donor_pixels_.size());
        f.parent.resize(n);
        f.offsets.resize(n+1);
        f.cursor.resize(n);
        f.median_groups.resize(n);
        f.covariance.selected.reserve(max_selected_);
        f.covariance.clusters.reserve(max_selected_);
        f.covariance.sources.reserve(max_sources_);
        if (has_median_) {
            f.support.reserve_maximum();
            f.poisson_workspace = &f.support;
        }
    }

    RoiRepairValues values(const PackedRepairFrame& f) const {
        return {&targets_, &f.records};
    }

    void apply(const double* input, PackedRepairFrame& f) const {
        bool complete = true;
        for (std::size_t i = 0; i < components_.size(); ++i) {
            const auto& c = *components_[i];
            auto& r = f.records[i];
            r.median = c.median;
            r.moments_ready = false;
            r.cluster = geometry_.records[i].cluster;
            r.donors.clear();
            f.median_values.clear();
            unsigned char sides = 0;
            double sum = 0., weight = 0.;
            for (const auto& d : c.candidates) {
                const double value = input[d.index];
                if (std::isnan(value)) { complete = false; continue; }
                sides |= d.sides;
                r.donors.emplace_back(d.index, c.median ? 0. : d.inverse_distance2);
                if (c.median) f.median_values.push_back(value);
                else { weight += d.inverse_distance2; sum += value*d.inverse_distance2; }
            }
            const bool valid = r.donors.size() >= static_cast<std::size_t>(min_neighbors_)
                               && side_count(sides) >= 2;
            if (!valid) { r.donors.clear(); complete = false; }
            else if (c.median) {
                auto& values = f.median_values;
                std::sort(values.begin(), values.end());
                auto mid = values.size()/2;
                r.value = values.size()%2 ? values[mid] : 0.5*(values[mid-1]+values[mid]);
            } else {
                r.value = sum / weight;
                for (auto& d : r.donors) d.second /= weight;
            }
            for (auto target : c.targets) f.repaired[target] = valid;
        }
        if (complete) {
            f.cached_clusters = &geometry_.clusters;
            f.estimate_rates(input);
            return;
        }
        f.cached_clusters = nullptr;
        reconnect(input, f);
    }
private:
    void reconnect(const double* image, PackedRepairFrame& f) const {
        const auto n = components_.size();
        std::fill(f.owner.begin(), f.owner.end(), n);
        for (std::size_t i = 0; i < n; ++i) {
            f.parent[i] = i;
            if (f.records[i].donors.empty()) continue;
            for (auto slot : candidate_slots_[i]) {
                if (std::isnan(image[donor_pixels_[slot]])) continue;
                if (f.owner[slot] == n) f.owner[slot] = i;
                else f.parent[f.root(i)] = f.root(f.owner[slot]);
            }
        }
        f.rates.resize(n);
        std::fill(f.rates.begin(), f.rates.end(), 0.);
        std::fill(f.offsets.begin(), f.offsets.end(), 0);
        std::fill(f.median_groups.begin(), f.median_groups.end(), 0);
        for (std::size_t i = 0; i < n; ++i) {
            auto& r = f.records[i];
            r.cluster = f.root(i);
            if (!r.donors.empty() && r.median) f.median_groups[r.cluster] = 1;
        }
        for (auto& owner : f.owner) if (owner != n) {
            owner = f.root(owner);
            ++f.offsets[owner+1];
        }
        for (std::size_t i = 0; i < n; ++i) {
            f.cursor[i] = f.offsets[i];
            f.offsets[i+1] += f.offsets[i];
        }
        for (std::size_t j = 0; j < donor_pixels_.size(); ++j) {
            const auto group = f.owner[j];
            if (group == n) continue;
            const auto donor = donor_pixels_[j];
            const auto v = image[donor];
            f.cluster_donors[f.cursor[group]++] = donor;
            f.rates[group] += std::isfinite(v) && v >= 0. ? v
                : std::numeric_limits<double>::quiet_NaN();
        }
        for (std::size_t i=0; i<n; ++i) {
            const auto count = f.offsets[i+1]-f.offsets[i];
            if (count) f.rates[i] /= static_cast<double>(count);
        }
    }

    int min_neighbors_;
    const RoiMedianTableBank* tables_;
    std::size_t image_size_, max_candidates_=0, max_selected_=0, max_sources_=0;
    std::size_t donor_total_=0, target_total_=0;
    bool has_median_ = false;
    RoiRepairFrame geometry_;
    std::vector<const PlannedRepairComponent*> components_;
    std::vector<py::ssize_t> donor_pixels_;
    std::vector<RoiRepairValues::Target> targets_;
    std::vector<std::vector<std::size_t>> candidate_slots_;
};
