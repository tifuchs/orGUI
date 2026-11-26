// Brent's bracketed search with the tolerances and update order used by
// scipy.optimize.brentq. Each unconverged line supplies one trial width in
// the next batch. Projection, detector clipping and medians stay in NumPy.
namespace {

struct RockingWidthSearch {
    py::ssize_t line;
    double previous, current, opposite;
    double f_previous, f_current, f_opposite;
    double previous_step, step;

    bool advance() {
        if (f_previous != 0.0 && f_current != 0.0
                && std::signbit(f_previous) != std::signbit(f_current)) {
            opposite = previous;
            f_opposite = f_previous;
            previous_step = step = current - previous;
        }
        if (std::abs(f_opposite) < std::abs(f_current)) {
            previous = current;
            f_previous = f_current;
            current = opposite;
            f_current = f_opposite;
            opposite = previous;
            f_opposite = f_previous;
        }
        const double tolerance = (2e-12 + 4 * std::numeric_limits<double>::epsilon()
                                           * std::abs(current)) / 2;
        const double bisect = (opposite - current) / 2;
        if (f_current == 0 || std::abs(bisect) < tolerance) return false;

        double next_step = bisect;
        double last_step = bisect;
        if (std::abs(previous_step) > tolerance && std::abs(f_current) < std::abs(f_previous)) {
            double trial;
            if (previous == opposite) {
                trial = -f_current * (current - previous) / (f_current - f_previous);
            } else {
                const double previous_slope = (f_previous - f_current) / (previous - current);
                const double opposite_slope = (f_opposite - f_current) / (opposite - current);
                trial = -f_current * (f_opposite * opposite_slope - f_previous * previous_slope)
                        / (opposite_slope * previous_slope * (f_opposite - f_previous));
            }
            if (2 * std::abs(trial) < std::min(std::abs(previous_step),
                                              3 * std::abs(bisect) - tolerance)) {
                last_step = step;
                next_step = trial;
            }
        }
        previous_step = last_step;
        step = next_step;
        previous = current;
        f_previous = f_current;
        current += std::abs(step) > tolerance ? step : std::copysign(tolerance, bisect);
        return true;
    }
};

py::array_t<double> brent_rocking_widths(
        py::array_t<py::ssize_t, py::array::c_style> line_ids,
        Array2D lower, Array2D f_lower, Array2D f_upper, const py::function& spacing) {
    const auto ids = line_ids.unchecked<1>();
    const auto start = lower.unchecked<1>();
    const auto f0 = f_lower.unchecked<1>();
    const auto f1 = f_upper.unchecked<1>();
    const auto n = ids.shape(0);
    if (start.shape(0) != n || f0.shape(0) != n || f1.shape(0) != n)
        throw py::value_error("Mismatched rocking-width brackets");

    std::vector<RockingWidthSearch> searches;
    std::vector<py::ssize_t> active;
    searches.reserve(n);
    active.reserve(n);
    py::array_t<double> roots(n);
    for (py::ssize_t i = 0; i < n; ++i) {
        searches.push_back({ids(i), start(i), 5., start(i), f0(i), f1(i), f0(i),
                            5. - start(i), 5. - start(i)});
        active.push_back(i);
    }
    for (int iteration = 0; iteration < 100; ++iteration) {
        std::size_t used = 0;
        for (const auto i : active) {
            auto& search = searches[i];
            if (search.advance()) active[used++] = i;
            else roots.mutable_at(i) = search.current;
        }
        active.resize(used);
        if (active.empty()) return roots;
        py::array_t<py::ssize_t> selected(used);
        py::array_t<double> widths(used);
        for (std::size_t j = 0; j < used; ++j) {
            const auto& search = searches[active[j]];
            selected.mutable_data()[j] = search.line;
            widths.mutable_data()[j] = search.current;
        }
        const auto values = spacing(selected, widths).cast<Array2D>();
        if (values.ndim() != 1 || values.shape(0) != static_cast<py::ssize_t>(used))
            throw py::value_error("Expected one detector spacing per active rocking line");
        for (std::size_t j = 0; j < used; ++j)
            searches[active[j]].f_current = values.data()[j] - 1.0000001;
    }
    throw std::runtime_error("Adaptive detector sampling failed to converge");
}

}  // namespace
