#pragma once

#include <algorithm>
#include <condition_variable>
#include <exception>
#include <functional>
#include <future>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <unistd.h>
#endif

#include <pybind11/pybind11.h>

// Owned by a single calling Python thread inside a ctr_threads context.
// Helpers have stable indices. A job wakes up to count - 1 of them, and
// the caller evaluates the final range before waiting for completion.
class CTRWorkerTeam {
public:
    static std::shared_ptr<CTRWorkerTeam> create() {
        return {new CTRWorkerTeam, [](CTRWorkerTeam *team) {
            // A forked child inherits the memory, but none of the helpers.
            // Joining or destroying their inherited synchronization objects is unsafe.
            if (team->in_current_process()) delete team;
        }};
    }

    bool in_current_process() const {
#ifdef _WIN32
        return true;
#else
        return owner_pid_ == getpid();
#endif
    }

    ~CTRWorkerTeam() {
        {
            std::lock_guard<std::mutex> guard(mutex_);
            stopping_ = true;
        }
        ready_.notify_all();
        for (auto &helper : helpers_) helper.join();
    }

    std::size_t helper_count() {
        std::lock_guard<std::mutex> lock(mutex_);
        return helpers_.size();
    }

    template <class Work>
    void run(pybind11::ssize_t count, const Work &work) {
        std::unique_lock<std::mutex> lock(mutex_);
        while (helpers_.size() < static_cast<std::size_t>(count - 1)) {
            helpers_.emplace_back(&CTRWorkerTeam::worker, this, helpers_.size(), generation_);
        }
        active_ = pending_ = count - 1;
        error_ = nullptr;
        work_ = &work;
        invoke_ = [](const void *context, pybind11::ssize_t i) {
            (*static_cast<const Work *>(context))(i);
        };
        ++generation_;
        lock.unlock();
        ready_.notify_all();
        std::exception_ptr caller_error;
        try {
            work(count - 1);
        } catch (...) {
            caller_error = std::current_exception();
        }
        lock.lock();
        done_.wait(lock, [&] { return pending_ == 0; });
        work_ = nullptr;
        if (caller_error) std::rethrow_exception(caller_error);
        if (error_) std::rethrow_exception(error_);
    }

private:
#ifndef _WIN32
    const pid_t owner_pid_ = getpid();
#endif
    void worker(pybind11::ssize_t index, std::size_t seen) {
        std::unique_lock<std::mutex> lock(mutex_);
        for (;;) {
            ready_.wait(lock, [&] {
                return stopping_ || (generation_ != seen && index < active_);
            });
            if (stopping_) return;
            seen = generation_;
            lock.unlock();
            std::exception_ptr error;
            try {
                invoke_(work_, index);
            } catch (...) {
                error = std::current_exception();
            }
            lock.lock();
            if (error) error_ = error;
            if (--pending_ == 0) done_.notify_one();
        }
    }

    std::mutex mutex_;
    std::condition_variable ready_, done_;
    std::vector<std::thread> helpers_;
    std::size_t generation_ = 0;
    pybind11::ssize_t active_ = 0, pending_ = 0;
    bool stopping_ = false;
    std::exception_ptr error_;
    const void *work_ = nullptr;
    void (*invoke_)(const void *, pybind11::ssize_t) = nullptr;
};

struct CTRThreadPolicy {
    int limit;
    bool force;
    std::shared_ptr<CTRWorkerTeam> team;
};

inline CTRThreadPolicy ctr_thread_policy(const pybind11::tuple &settings) {
    return {settings[0].cast<int>(), settings[1].cast<bool>(),
            settings[2].cast<std::shared_ptr<CTRWorkerTeam>>()};
}

// Resolve the calling Python context once, while holding the GIL.
inline CTRThreadPolicy resolve_ctr_threads(std::optional<int> requested = std::nullopt) {
    if (requested && *requested < 0) {
        throw std::invalid_argument("CTR threads must be nonnegative");
    }
    if (requested && *requested == 1) return {1, false, nullptr};
    const auto resolve = pybind11::module_::import("orgui.datautils.xrayutils._CTRthreads")
        .attr("_thread_settings");
    const auto settings = (requested ? resolve(*requested) : resolve()).cast<pybind11::tuple>();
    return ctr_thread_policy(settings);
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
void run_ctr_workers(pybind11::ssize_t count, const CTRThreadPolicy &policy, const Worker &fn) {
    if (count == 1) {
        fn(0);
        return;
    }
    if (policy.team) {
        policy.team->run(count, fn);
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
void for_ctr_points(pybind11::ssize_t points, CTRThreadPolicy threads,
                    pybind11::ssize_t min_points_per_thread, const RangeFunction &fn) {
    const auto count = ctr_point_range_count(points, threads.limit, min_points_per_thread);
    if (count == 1) {
        fn(0, points);
        return;
    }
    const CTRPointRanges ranges(points, count);
    const auto run = [&](pybind11::ssize_t index) { ranges.evaluate(index, fn); };
    run_ctr_workers(count, threads, run);
}

// Most profiles have few structural planes. Honor a forced comparison but
// amortize dispatch for ordinary positive limits and automatic selection.
template <typename RangeFunction>
void for_ctr_profile_items(pybind11::ssize_t points, CTRThreadPolicy threads,
                           pybind11::ssize_t grain, const RangeFunction &fn) {
    if (!threads.force && threads.limit > 1) {
        threads.limit = static_cast<int>(std::clamp<pybind11::ssize_t>(
            points / grain, 1, threads.limit));
    }
    for_ctr_points(points, threads, grain, fn);
}
