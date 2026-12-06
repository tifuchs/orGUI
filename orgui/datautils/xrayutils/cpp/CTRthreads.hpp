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

// The caller controls GIL release and provides independent, native-only ranges.
// Count includes the calling thread, which processes the final range.
template <typename RangeFunction>
void for_ctr_points(pybind11::ssize_t points, int threads,
                    pybind11::ssize_t min_points_per_thread, const RangeFunction &fn) {
    const auto count = ctr_point_range_count(points, threads, min_points_per_thread);
    if (count == 1) {
        fn(0, points);
        return;
    }
    std::vector<std::future<void>> tasks;
    tasks.reserve(count - 1);
    const auto width = points / count;
    const auto remainder = points % count;
    pybind11::ssize_t begin = 0;
    for (pybind11::ssize_t i = 0; i < count - 1; ++i) {
        const auto end = begin + width + (i < remainder);
        tasks.emplace_back(std::async(std::launch::async, std::cref(fn), begin, end));
        begin = end;
    }
    fn(begin, points);
    // get() propagates thread errors. Async futures also join on unwinding.
    for (auto &task : tasks) {
        task.get();
    }
}
