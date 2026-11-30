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
    std::vector<unsigned char> median_groups, group_seen;
    std::vector<std::size_t> active_groups;
    roi_median_poisson_detail::PoissonSupport support;
    RepairCovarianceScratch covariance;

    ClusterView cluster(std::size_t i) const {
        if (i < cached_clusters->size()) {
            const auto& group = (*cached_clusters)[i];
            return {group.median, {group.donors.data(), group.donors.size()}};
        }
        i -= cached_clusters->size();
        return {median_groups[i] != 0,
                {cluster_donors.data() + offsets[i], cursor[i] - offsets[i]}};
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
        members_.resize(geometry_.clusters.size());
        donor_offsets_.push_back(0);
        for (const auto& group : geometry_.clusters) {
            donor_offsets_.push_back(donor_offsets_.back() + group.donors.size());
            max_group_donors_ = std::max(max_group_donors_, group.donors.size());
        }
        for (std::size_t i = 0; i < components_.size(); ++i) {
            const auto group = geometry_.records[i].cluster;
            members_[group].push_back(i);
            const auto& donors = geometry_.clusters[group].donors;
            auto& slots = candidate_slots_.emplace_back();
            for (const auto& d : components_[i]->candidates)
                slots.push_back(std::lower_bound(donors.begin(), donors.end(), d.index)
                                - donors.begin());
        }
        // Bound the per-ROI covariance merge, including direct donors from
        // connected medians. Losing donors in a frame can only split clusters.
        roi_components_.resize(center.shape[0]);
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
                const auto index = first - components_.begin();
                roi_components_[n].push_back(index);
                used.push_back(geometry_.records[index].cluster);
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
            + vector_bytes(donor_offsets_) + vector_bytes(candidate_slots_) + vector_bytes(targets_)
            + vector_bytes(members_) + vector_bytes(roi_components_);
        for (const auto& v : members_) bytes += vector_bytes(v);
        for (const auto& v : roi_components_) bytes += vector_bytes(v);
        for (const auto& v : candidate_slots_) bytes += vector_bytes(v);
        for (const auto& c : geometry_.clusters) bytes += vector_bytes(c.donors);
        return bytes;
    }

    std::size_t scratch_bytes() const {
        const auto n = components_.size();
        return sizeof(PackedRepairFrame) + image_size_*sizeof(bool)
            + n*sizeof(RoiRepairRecord) + donor_total_*sizeof(std::pair<py::ssize_t,double>)
            + target_total_*sizeof(py::ssize_t) + max_candidates_*sizeof(double)
            + n*(sizeof(double) + sizeof(unsigned char) + 3*sizeof(std::size_t))
            + max_group_donors_*sizeof(std::size_t) + donor_offsets_.back()*sizeof(py::ssize_t)
            + members_.size()*(sizeof(unsigned char)+sizeof(std::size_t)+sizeof(double))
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
        f.cached_clusters = &geometry_.clusters;
        f.rates.resize(members_.size() + n);
        f.median_values.reserve(max_candidates_);
        f.group_seen.resize(members_.size());
        f.active_groups.reserve(members_.size());
        f.owner.resize(max_group_donors_);
        f.cluster_donors.resize(donor_offsets_.back());
        f.parent.resize(n);
        f.offsets.resize(n);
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

    const std::vector<std::size_t>& components_for(std::size_t roi) const {
        return roi_components_[roi];
    }

    void apply(const double* input, py::ssize_t first, py::ssize_t stop,
               PackedRepairFrame& f) const {
        f.active_groups.clear();
        const auto total = static_cast<py::ssize_t>(roi_components_.size());
        for (auto slot = first; slot < stop; ++slot) {
            for (auto i : components_for(slot < total ? slot : slot-total)) {
                const auto group = geometry_.records[i].cluster;
                if (!f.group_seen[group]) {
                    f.group_seen[group] = 1;
                    f.active_groups.push_back(group);
                }
            }
        }
        // A missing donor may split one connected neighborhood. Keep static
        // cluster IDs and dynamic component-root IDs in separate namespaces.
        for (auto group : f.active_groups) {
            f.group_seen[group] = 0;
            bool complete = true;
            for (auto i : members_[group])
                if (!estimate_component(input, i, f)) complete = false;
            if (complete)
                f.rates[group] = RoiRepairFrame::estimate_rate(input, geometry_.clusters[group]);
            else
                reconnect(input, group, f);
        }
    }

private:
    bool estimate_component(const double* input, std::size_t i, PackedRepairFrame& f) const {
        bool complete = true;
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
            if (!std::isfinite(value)) { complete = false; continue; }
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
        return complete;
    }

    void reconnect(const double* image, std::size_t group, PackedRepairFrame& f) const {
        const auto n = components_.size();
        const auto& donors = geometry_.clusters[group].donors;
        const auto& members = members_[group];
        std::fill_n(f.owner.begin(), donors.size(), n);
        for (auto i : members) {
            f.rates[members_.size() + i] = 0.;
            f.cursor[i] = 0;
            f.median_groups[i] = 0;
            f.parent[i] = i;
            if (f.records[i].donors.empty()) continue;
            for (auto slot : candidate_slots_[i]) {
                if (!std::isfinite(image[donors[slot]])) continue;
                if (f.owner[slot] == n) f.owner[slot] = i;
                else f.parent[f.root(i)] = f.root(f.owner[slot]);
            }
        }
        for (auto i : members) {
            auto& r = f.records[i];
            const auto root = f.root(i);
            r.cluster = members_.size() + root;
            if (!r.donors.empty() && r.median) f.median_groups[root] = 1;
        }
        for (std::size_t slot = 0; slot < donors.size(); ++slot) {
            auto& owner = f.owner[slot];
            if (owner == n) continue;
            owner = f.root(owner);
            ++f.cursor[owner];
        }
        std::size_t offset = donor_offsets_[group];
        for (auto i : members) {
            const auto count = f.cursor[i];
            f.offsets[i] = f.cursor[i] = offset;
            offset += count;
        }
        for (std::size_t j = 0; j < donors.size(); ++j) {
            const auto root = f.owner[j];
            if (root == n) continue;
            const auto donor = donors[j];
            const auto v = image[donor];
            f.cluster_donors[f.cursor[root]++] = donor;
            f.rates[members_.size() + root] += std::isfinite(v) && v >= 0. ? v
                : std::numeric_limits<double>::quiet_NaN();
        }
        for (auto i : members) {
            const auto count = f.cursor[i] - f.offsets[i];
            if (count) f.rates[members_.size() + i] /= static_cast<double>(count);
        }
    }

    int min_neighbors_;
    const RoiMedianTableBank* tables_;
    std::size_t image_size_, max_candidates_=0, max_selected_=0, max_sources_=0;
    std::size_t donor_total_=0, target_total_=0, max_group_donors_=0;
    bool has_median_ = false;
    RoiRepairFrame geometry_;
    std::vector<const PlannedRepairComponent*> components_;
    std::vector<std::size_t> donor_offsets_;
    std::vector<RoiRepairValues::Target> targets_;
    std::vector<std::vector<std::size_t>> candidate_slots_, members_, roi_components_;
};
