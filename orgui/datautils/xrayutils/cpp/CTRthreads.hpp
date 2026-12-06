#pragma once

#include <algorithm>
#include <functional>
#include <future>
#include <optional>
#include <stdexcept>
#include <thread>
#include <vector>

#include <pybind11/pybind11.h>

// Resolve the calling Python context once, while holding the GIL.
inline int resolve_ctr_threads(std::optional<int> requested = std::nullopt) {
    if (!requested) {
        return pybind11::module_::import("orgui.datautils.xrayutils._CTRthreads")
            .attr("get_ctr_threads")().cast<int>();
    }
    if (*requested < 0) {
        throw std::invalid_argument("CTR threads must be nonnegative");
    }
    return *requested;
}

inline pybind11::ssize_t ctr_point_range_count(pybind11::ssize_t points, int threads,
                                               pybind11::ssize_t min_points_per_thread) {
    if (threads == 1 || points < 2) return 1;
    static const auto hardware = std::max(1u, std::thread::hardware_concurrency());
    const auto limit = std::min<pybind11::ssize_t>(points, hardware);
    if (threads != 0) return std::min<pybind11::ssize_t>(limit, threads);
    const auto grain = std::max<pybind11::ssize_t>(1, min_points_per_thread);
    return std::max<pybind11::ssize_t>(1, std::min(limit, points / grain));
}

// The caller controls GIL release. Count includes the calling thread.
template <typename Worker>
void run_ctr_workers(pybind11::ssize_t count, const Worker &fn) {
    if (count == 1) {
        fn(0);
        return;
    }
    std::vector<std::future<void>> tasks;
    tasks.reserve(count - 1);
    for (pybind11::ssize_t i = 0; i < count - 1; ++i) {
        tasks.emplace_back(std::async(std::launch::async, std::cref(fn), i));
    }
    fn(count - 1);
    // get() propagates thread errors. Async futures also join on unwinding.
    for (auto &task : tasks) {
        task.get();
    }
}

// Divide the points into contiguous ranges whose sizes differ by at most one.
struct CTRPointRanges {
    pybind11::ssize_t width, remainder;
    CTRPointRanges(pybind11::ssize_t points, pybind11::ssize_t count)
        : width(points / count), remainder(points % count) {}

    template <typename RangeFunction>
    void evaluate(pybind11::ssize_t index, const RangeFunction &fn) const {
        const auto begin = index * width + std::min(index, remainder);
        fn(begin, begin + width + (index < remainder));
    }
};

template <typename RangeFunction>
void for_ctr_points(pybind11::ssize_t points, int threads,
                    pybind11::ssize_t min_points_per_thread, const RangeFunction &fn) {
    const auto count = ctr_point_range_count(points, threads, min_points_per_thread);
    if (count == 1) {
        fn(0, points);
        return;
    }
    const CTRPointRanges ranges(points, count);
    run_ctr_workers(count, [&](pybind11::ssize_t index) { ranges.evaluate(index, fn); });
}
