// Workers share the immutable geometry. Each worker owns its scratch and each
// invocation owns an exclusive, contiguous view of the caller's packed buffer.
#include "roi_packed_repair.h"

class PackedRoiPlan;

struct PackedRoiScratch {
    const PackedRoiPlan* owner;
    std::atomic_flag busy = ATOMIC_FLAG_INIT;
    std::unique_ptr<PackedRepairFrame> repair;
    explicit PackedRoiScratch(const PackedRoiPlan* plan) : owner(plan) {}
};

class PackedRoiPlan {
public:
    PackedRoiPlan(BoolArray2D mask, Array2D correction, RoiArray3D center,
                  RoiArray3D left, RoiArray3D right, RoiArray3D top, RoiArray3D bottom,
                  py::object background, py::object fit_order, const PixelRepairPlan* repair)
        : geometry_(mask, center, left, right, top, bottom,
                    fit_order.is_none() ? -1 : fit_order.cast<int>(), repair, fit_order.is_none()),
          fitted_(!fit_order.is_none()), has_background_(!background.is_none()),
          field_count_((repair || fitted_) ? 16 : (has_background_ ? 12 : 8)) {
        if (fitted_ && has_background_)
            throw py::value_error("choose a fitted or detector background");
        if (fitted_ && geometry_.order_ < 0)
            throw py::value_error("fit_order must be between 0 and 4");
        const auto info = mask.request();
        require_same_image_shape(info, correction.request(), "correction");
        for (int j=0; j<5; ++j) regions_[j] = geometry_.rois_[j].request();
        correction_.assign(correction.data(), correction.data()+correction.size());
        const bool* masked = geometry_.mask_.data();
        if (!repair)
            for (py::ssize_t i=0; i<mask.size(); ++i)
                if (masked[i]) correction_[i] = std::numeric_limits<double>::quiet_NaN();
        if (repair) {
            repair_ = std::make_unique<PackedRepairGeometry>(*repair, regions_[0],
                geometry_.height_, geometry_.width_, masked);
        }
        if (has_background_) {
            const auto bg = background.cast<Array2D>();
            require_same_image_shape(info, bg.request(), "background");
            background_.resize(regions_[0].shape[0]);
            for (py::ssize_t n = 0; n < regions_[0].shape[0]; ++n) {
                auto& row = background_[n];
                for (int j=0; j<5; ++j) {
                    const auto& r = regions_[j];
                    const auto s = sum_roi_with_mask(bg.data(), bg.data(), nullptr, masked,
                        nullptr, false, geometry_.width_, roi_ptr(r), r, n);
                    const int i = j == 0 ? 0 : 2;
                    row[i] += s.image;
                    row[i+1] += s.pixels;
                }
            }
        }
    }

    int field_count() const { return field_count_; }
    std::size_t scratch_bytes() const {
        return sizeof(PackedRoiScratch) + (repair_ ? repair_->scratch_bytes() : 0);
    }
    std::size_t storage_bytes() const {
        return sizeof(*this) + geometry_.configuration()["storage_bytes"].cast<std::size_t>()
            + vector_bytes(correction_) + vector_bytes(background_)
            + (repair_ ? repair_->storage_bytes() : 0);
    }
    std::unique_ptr<PackedRoiScratch> make_scratch() const {
        auto scratch = std::make_unique<PackedRoiScratch>(this);
        if (repair_) {
            scratch->repair = std::make_unique<PackedRepairFrame>();
            repair_->allocate(*scratch->repair);
        }
        return scratch;
    }

    void sum_into(const Array2D& image, py::ssize_t first, py::ssize_t stop,
                  Array2D& out, PackedRoiScratch& scratch) const {
        if (stop > regions_[0].shape[0])
            throw py::value_error("invalid active ROI range");
        sum_cyclic_into(image, first, stop, out, scratch);
    }

    void sum_cyclic_into(const Array2D& image, py::ssize_t first, py::ssize_t stop,
                         Array2D& out, PackedRoiScratch& scratch) const {
        const auto total = regions_[0].shape[0];
        if (first < 0 || first > total || stop < first || stop-first > total)
            throw py::value_error("invalid cyclic active ROI range");
        if (image.ndim() != 2 || image.shape(0) != geometry_.height_
                || image.shape(1) != geometry_.width_)
            throw py::value_error("image shape must match the plan mask");
        if (out.ndim() != 2 || out.shape(0) != stop-first || out.shape(1) != field_count_
                || !out.writeable())
            throw py::value_error("out must be a writable packed array matching the active range");
        if (scratch.owner != this) throw py::value_error("scratch belongs to another ROI plan");
        if (first == stop) return;
        const auto img_addr = reinterpret_cast<std::uintptr_t>(image.data());
        const auto out_addr = reinterpret_cast<std::uintptr_t>(out.data());
        if (img_addr < out_addr+out.nbytes() && out_addr < img_addr+image.nbytes())
            throw py::value_error("packed output must not overlap the input image");
        if (scratch.busy.test_and_set()) throw py::value_error("scratch is already in use");
        struct ReleaseScratch {
            std::atomic_flag& flag;
            ~ReleaseScratch() { flag.clear(); }
        } guard{scratch.busy};
        double* dest = out.mutable_data();
        const double* data = image.data();
        const bool* mask = geometry_.mask_.data();
        const py::buffer_info* background[4] = {
            &regions_[1], &regions_[2], &regions_[3], &regions_[4]};
        py::gil_scoped_release release;
        const bool* repaired = nullptr;
        RoiRepairValues repair_values;
        if (repair_) {
            repair_->apply(data, first, stop, *scratch.repair);
            repaired = scratch.repair->repaired.get();
            repair_values = repair_->values(*scratch.repair);
        }
        const PackedRepairFrame empty{};
        const auto& frame = repair_ ? *scratch.repair : empty;
        for (auto slot = first; slot < stop; ++slot, dest+=field_count_) {
            const auto n = slot < total ? slot : slot-total;
            if (field_count_ == 16) std::fill_n(dest+8, 4, 0.);
            if (has_background_) std::copy_n(background_[n].data(), 4, dest+8);
            if (fitted_) {
                geometry_.sum_fitted_row(n, data, correction_.data(), mask, repaired,
                    regions_[0], background, frame, dest, dest+4, dest+12,
                    repair_ ? &scratch.repair->covariance : nullptr,
                    repair_ ? &repair_values : nullptr,
                    repair_ ? &repair_->components_for(n) : nullptr);
            } else {
                std::fill_n(dest, 8, 0.);
                for (int j=0; j<5; ++j) {
                    const auto& r = regions_[j];
                    const auto s = sum_roi_with_mask(data, correction_.data(), nullptr, mask,
                        repaired, repaired && j==0, geometry_.width_, roi_ptr(r), r, n,
                        repair_ ? &repair_values : nullptr);
                    const int i = j==0 ? 0 : 2;
                    dest[i] += s.image;
                    dest[i+1] += s.pixels;
                    dest[i+4] += s.correction;
                    dest[i+5] += s.pixels;
                }
                if (repair_) summed_moments(n, data, mask, dest, *scratch.repair);
            }
        }
    }
private:
    void summed_moments(py::ssize_t n, const double* data, const bool* mask,
                        double* row, PackedRepairFrame& frame) const {
        const auto width = geometry_.width_;
        const auto center = repair_rectangle(regions_[0], n);
        RoiRepairRectangle bg[4];
        double* moments = row+12;
        moments[0] = row[0];
        moments[1] = row[2];
        moments[2] = 0.;
        for (int j=0; j<4; ++j) {
            bg[j] = repair_rectangle(regions_[j+1], n);
            moments[2] += repair_overlap_sum(center, bg[j], data, mask, width);
            for (int k=0; k<j; ++k)
                moments[1] += 2.*repair_overlap_sum(bg[j], bg[k], data, mask, width);
        }
        const double ratio = row[3] > 0. ? row[1]/row[3] : 0.;
        moments[3] = moments[0] + ratio*ratio*moments[1] - 2.*ratio*moments[2];
        add_repair_covariance(frame, center, data, width, geometry_.repair_plan_->maximum_span(),
            row[1], row[3], [&](py::ssize_t p) {
                int count = 0;
                for (const auto& rect : bg) count += rect.contains(p,width);
                return static_cast<double>(count);
            }, moments, true, &frame.covariance, &repair_->components_for(n));
    }

    PolynomialBackgroundPlan geometry_;
    bool fitted_, has_background_;
    int field_count_;
    std::array<py::buffer_info,5> regions_;
    std::vector<double> correction_;
    std::vector<std::array<double,4>> background_;
    std::unique_ptr<PackedRepairGeometry> repair_;
};

void bind_packed_roi(py::module_& module) {
    py::class_<PackedRoiScratch>(module, "_PackedRoiScratch");
    py::class_<PackedRoiPlan>(module, "_PackedRoiPlan")
        .def(py::init<BoolArray2D,Array2D,RoiArray3D,RoiArray3D,RoiArray3D,
                      RoiArray3D,RoiArray3D,py::object,py::object,const PixelRepairPlan*>(),
             py::keep_alive<1,11>())
        .def_property_readonly("field_count", &PackedRoiPlan::field_count)
        .def_property_readonly("scratch_bytes", &PackedRoiPlan::scratch_bytes)
        .def_property_readonly("storage_bytes", &PackedRoiPlan::storage_bytes)
        .def("make_scratch", &PackedRoiPlan::make_scratch, py::keep_alive<0,1>())
        .def("sum_into", &PackedRoiPlan::sum_into, py::arg("image").noconvert(),
             py::arg("first"), py::arg("stop"), py::arg("out").noconvert(), py::arg("scratch"))
        .def("sum_cyclic_into", &PackedRoiPlan::sum_cyclic_into, py::arg("image").noconvert(),
             py::arg("first"), py::arg("stop"), py::arg("out").noconvert(), py::arg("scratch"));
}
