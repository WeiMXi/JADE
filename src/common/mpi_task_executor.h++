#pragma once

/// \file mpi_task_executor.h++
/// \brief Reusable MPI master-worker task executor.
///
/// With multiple ranks, rank 0 exclusively dispatches tasks and collects results.
/// A single-rank run computes tasks serially on rank 0.
///
/// Example usage:
/// ```
/// #include "mpi_task_executor.h++"
///
/// int main(int argc, char** argv) {
///     MPI_Init(&argc, &argv);
///     jade::mpi::TaskExecutor<4> exec;
///
///     // Initialize shared libraries on every process.
///     setup_my_library();
///
///     if (exec.is_master()) {
///         auto results = exec.run_master(total_tasks, my_compute);
///         // Consume results...
///     } else {
///         exec.run_worker(my_compute);
///     }
///
///     MPI_Finalize();
/// }
/// ```

#if __has_include(<mpi.h>)
#include <mpi.h>
#else
// Editor-only fallback declarations when the local IntelliSense process
// cannot resolve MPI headers. Real builds still use the system MPI header.
extern "C" {
using MPI_Comm = int;
using MPI_Request = int;
inline constexpr MPI_Request MPI_REQUEST_NULL = 0;

struct MPI_Status {
    int MPI_SOURCE;
    int MPI_TAG;
    int MPI_ERROR;
};

inline constexpr MPI_Comm MPI_COMM_WORLD = 0;
inline constexpr int MPI_INT = 0;
inline constexpr int MPI_DOUBLE = 1;
inline constexpr int MPI_ANY_SOURCE = -1;
inline constexpr int MPI_ANY_TAG = -1;
inline constexpr MPI_Status* MPI_STATUS_IGNORE = nullptr;

int MPI_Init(int* argc, char*** argv);
int MPI_Finalize();
int MPI_Abort(MPI_Comm comm, int errorcode);
int MPI_Barrier(MPI_Comm comm);
int MPI_Initialized(int* flag);
int MPI_Comm_rank(MPI_Comm comm, int* rank);
int MPI_Comm_size(MPI_Comm comm, int* size);
int MPI_Send(const void* buf, int count, int datatype, int dest, int tag, MPI_Comm comm);
int MPI_Recv(void* buf, int count, int datatype, int source, int tag, MPI_Comm comm, MPI_Status* status);
int MPI_Iprobe(int source, int tag, MPI_Comm comm, int* flag, MPI_Status* status);
int MPI_Isend(const void*, int, int, int, int, MPI_Comm, MPI_Request*);
int MPI_Irecv(void*, int, int, int, int, MPI_Comm, MPI_Request*);
int MPI_Test(MPI_Request*, int*, MPI_Status*);
int MPI_Get_count(const MPI_Status*, int, int*);
double MPI_Wtime();
}
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <stdexcept>
#include <thread>
#include <utility>
#include <cstdio>
#include <format>
#include <functional>
#include <string>
#include <vector>

namespace jade::mpi {

// =========================================================================
// TaskExecutor — reusable MPI master-worker executor
// =========================================================================

/// Master-worker task executor built on top of MPI.
///
/// @tparam ResultLen Number of `double` values returned by each task.
///                   Tasks are identified by a flat integer index and return a fixed-size array.
template <std::size_t ResultLen>
class TaskExecutor {
public:
    using Result = std::array<double, ResultLen>;
    using ComputeFunc = std::function<Result(int task_idx)>;

    /// Progress information passed to the callback.
    struct [[nodiscard]] Progress {
        int completed = 0;
        int total = 0;
        double elapsed = 0.0; ///< Elapsed time [s].
        double speed = 0.0;   ///< Throughput [tasks/s].
        double eta = 0.0;     ///< Estimated remaining time [s].
    };

    using ProgressCallback = std::function<void(const Progress&)>;

    // ---------------------------------------------------------------------
    // Construction
    // ---------------------------------------------------------------------

    TaskExecutor() {
        MPI_Comm_rank(MPI_COMM_WORLD, &myid_);
        MPI_Comm_size(MPI_COMM_WORLD, &nprc_);
    }

    [[nodiscard]] bool is_master() const noexcept { return myid_ == 0; }
    [[nodiscard]] int rank() const noexcept { return myid_; }
    [[nodiscard]] int size() const noexcept { return nprc_; }

    // ---------------------------------------------------------------------
    // Master path: dispatch work, collect results, and compute locally
    // ---------------------------------------------------------------------

    /// Master entry point.
    /// @param total_tasks Total task count with indices in `[0, total_tasks)`.
    /// @param compute Task function `compute(idx) -> Result`.
    /// @param on_progress Optional throttled progress callback. Pass `nullptr` to disable output.
    /// @return Results ordered by task index.
    [[nodiscard]]
    auto run_master(int total_tasks,
                    const ComputeFunc& compute,
                    ProgressCallback on_progress = nullptr)
        -> std::vector<Result>;

    /// Same as above, but writes into caller-owned storage.
    /// Useful when results must be flushed incrementally.
    /// @param results Caller-provided storage resized to `total_tasks`.
    void run_master(std::vector<Result>& results, int total_tasks,
                    const ComputeFunc& compute,
                    ProgressCallback on_progress = nullptr);

    struct PendingPoint {
        int task, rank;
        double seconds;
    };
    using ReceiptCallback = std::function<void(const Result&, int rank, double seconds)>;
    struct TailTimeout {
        double longest, idle_seconds, idle_limit;
        bool point_expired, idle_expired;
    };
    static constexpr double kDefaultTailIdleSeconds = 600.0;
    using TailCallback = std::function<void(const TailTimeout&, const std::vector<PendingPoint>&)>;

    // Grid-only path: commit each result before acknowledging it in progress.
    [[nodiscard]] auto run_scan_master(int total, const ComputeFunc& compute,
                                      const ReceiptCallback& commit, const TailCallback& on_timeout,
                                      ProgressCallback progress = nullptr,
                                      double tail_idle_seconds = kDefaultTailIdleSeconds) -> std::vector<Result>;

    // ---------------------------------------------------------------------
    // Worker path: receive work, compute, and send results back
    // ---------------------------------------------------------------------

    void run_worker(const ComputeFunc& compute);

    // =====================================================================
    // Convenience helpers
    // =====================================================================

    /// Default single-line progress-bar callback.
    ///
    /// @param bar_width Progress bar width in characters.
    /// @return Callback ready to be passed to `run_master`.
    [[nodiscard]]
    static auto make_progress_bar(int bar_width = 40) -> ProgressCallback;

private:
    static constexpr int kTagWork = 1;
    static constexpr int kTagStop = 0;
    static constexpr int kTagResult = 2;
    static constexpr double kProgressIntervalSec = 0.2;

    int myid_ = 0;
    int nprc_ = 1;
};

// =========================================================================
// Implementation
// =========================================================================

template <std::size_t N>
auto TaskExecutor<N>::run_master(int total_tasks,
                                 const ComputeFunc& compute,
                                 ProgressCallback on_progress)
    -> std::vector<Result> {
    auto results = std::vector<Result>(static_cast<std::size_t>(total_tasks));
    run_master(results, total_tasks, compute, on_progress);

    return results;
}

// -------------------------------------------------------------------------
// run_master — caller-owned storage variant
// -------------------------------------------------------------------------

template <std::size_t N>
void TaskExecutor<N>::run_master(std::vector<Result>& results, int total_tasks,
                                 const ComputeFunc& compute,
                                 ProgressCallback on_progress) {
    results.resize(static_cast<std::size_t>(total_tasks));

    const auto t_start = MPI_Wtime();
    double last_progress_time = t_start - kProgressIntervalSec;
    int active_workers = 0;
    int next_idx = 0;
    int completed = 0;

    auto emit_progress = [&](bool force = false) {
        if (!on_progress) return;

        const double now = MPI_Wtime();
        if (!force && now - last_progress_time < kProgressIntervalSec) return;

        last_progress_time = now;

        Progress p{.completed = completed,
                   .total = total_tasks,
                   .elapsed = now - t_start,
                   .speed = 0.0,
                   .eta = 0.0};
        p.speed = (p.elapsed > 0.0) ? completed / p.elapsed : 0.0;
        p.eta = (p.speed > 0.0) ? (total_tasks - completed) / p.speed : 0.0;
        on_progress(p);
    };

    // --- Single-process fallback ---
    if (nprc_ == 1) {
        if (on_progress) {
            for (int i = 0; i < total_tasks; ++i) {
                results[i] = compute(i);
                ++completed;
                emit_progress();
            }
            emit_progress(true);
        } else {
            for (int i = 0; i < total_tasks; ++i) results[i] = compute(i);
        }
        return;
    }

    // --- Multi-process initial dispatch ---
    for (int w = 1; w < nprc_; ++w) {
        if (next_idx < total_tasks) {
            MPI_Send(&next_idx, 1, MPI_INT, w, kTagWork, MPI_COMM_WORLD);
            ++next_idx;
            ++active_workers;
        } else {
            int dummy = 0;
            MPI_Send(&dummy, 0, MPI_INT, w, kTagStop, MPI_COMM_WORLD);
        }
    }

    auto recv_buf = Result{};

    // Rank 0 never runs compute() here: long fits must not stall replenishment.
    while (active_workers > 0) {
        MPI_Status status;
        MPI_Recv(recv_buf.data(), static_cast<int>(N), MPI_DOUBLE,
                 MPI_ANY_SOURCE, kTagResult, MPI_COMM_WORLD, &status);

        const int idx = static_cast<int>(recv_buf[0]);
        results[idx] = recv_buf;
        ++completed;

        if (next_idx < total_tasks) {
            MPI_Send(&next_idx, 1, MPI_INT, status.MPI_SOURCE, kTagWork, MPI_COMM_WORLD);
            ++next_idx;
        } else {
            int dummy = 0;
            MPI_Send(&dummy, 0, MPI_INT, status.MPI_SOURCE, kTagStop, MPI_COMM_WORLD);
            --active_workers;
        }
        emit_progress();
    }

    emit_progress(true);
}

// -------------------------------------------------------------------------

template <std::size_t N>
auto TaskExecutor<N>::run_scan_master(int total, const ComputeFunc& compute,
                                     const ReceiptCallback& commit, const TailCallback& on_timeout,
                                     ProgressCallback progress, double tail_idle_seconds) -> std::vector<Result> {
    using Clock = std::chrono::steady_clock;
    using Seconds = std::chrono::duration<double>;
    struct Worker {
        int task = -1;
        int command = -1;
        MPI_Request send = MPI_REQUEST_NULL, receive = MPI_REQUEST_NULL;
        Result row{};
        Clock::time_point start{};
    };
    const auto start = Clock::now();
    std::vector<Result> rows(static_cast<std::size_t>(total));
    int done = 0;
    auto last_commit = start;
    auto idle_armed = Clock::time_point{};
    auto accept = [&](const Result& row, int task, int rank, double seconds) {
        if (row[0] != task) throw std::runtime_error("scan result does not match dispatched task");
        commit(row, rank, seconds);
        rows[task] = row;
        ++done;
        last_commit = Clock::now();
        const auto elapsed = Seconds(Clock::now() - start).count();
        const auto rate = elapsed > 0 ? done / elapsed : 0.0;
        if (progress) progress({done, total, elapsed, rate, rate > 0 ? (total - done) / rate : 0.0});
    };
    if (nprc_ == 1) {
        for (int i = 0; i < total; ++i) {
            const auto dispatched = Clock::now();
            const auto row = compute(i);
            accept(row, i, 0, Seconds(Clock::now() - dispatched).count());
        }
        return rows;
    }

    std::vector<Worker> workers(static_cast<std::size_t>(nprc_));
    int next = 0;
    auto dispatch = [&](int rank) {
        auto& w = workers[rank];
        w.task = w.command = next < total ? next++ : -1;
        w.start = Clock::now();
        if (w.task >= 0 && MPI_Irecv(w.row.data(), static_cast<int>(N), MPI_DOUBLE, rank,
                                   kTagResult, MPI_COMM_WORLD, &w.receive) != 0)
            throw std::runtime_error("scan MPI receive registration failed");
        if (MPI_Isend(&w.command, w.task < 0 ? 0 : 1, MPI_INT, rank,
                      w.task < 0 ? kTagStop : kTagWork, MPI_COMM_WORLD, &w.send) != 0)
            throw std::runtime_error("scan MPI dispatch failed");
    };
    for (int rank = 1; rank < nprc_; ++rank) dispatch(rank);
    double longest = 0;
    std::vector<std::pair<int, double>> ready_results;
    ready_results.reserve(workers.size());
    while (true) {
        // An already-available result is processed before enforcing a deadline.
        ready_results.clear();
        for (int rank = 1; rank < nprc_; ++rank) {
            auto& w = workers[rank];
            if (w.task < 0) continue;
            int ready = 0;
            MPI_Status status{};
            if (MPI_Test(&w.receive, &ready, &status) != 0)
                throw std::runtime_error("scan MPI receive failed");
            if (!ready) continue;
            int count = 0;
            if (status.MPI_SOURCE != rank || MPI_Get_count(&status, MPI_DOUBLE, &count) != 0
                || count != static_cast<int>(N))
                throw std::runtime_error("scan result has the wrong source or length");
            const auto seconds = Seconds(Clock::now() - w.start).count();
            ready_results.emplace_back(rank, seconds);
        }
        for (const auto& [rank, seconds] : ready_results) {
            auto& w = workers[rank];
            accept(w.row, w.task, rank, seconds);
            longest = std::max(longest, seconds);
            w.task = -1;
        }
        bool sends_pending = false;
        for (int rank = 1; rank < nprc_; ++rank) {
            auto& w = workers[rank];
            int sent = 0;
            if (MPI_Test(&w.send, &sent, MPI_STATUS_IGNORE) != 0)
                throw std::runtime_error("scan MPI send progress failed");
            if (sent && w.task < 0 && w.command >= 0) dispatch(rank);
            sends_pending |= w.send != MPI_REQUEST_NULL;
        }
        if (done == total && !sends_pending) return rows;
        if (next == total) {
            const auto now = Clock::now();
            std::vector<PendingPoint> pending;
            bool expired = false;
            for (int rank = 1; rank < nprc_; ++rank) {
                const auto& w = workers[rank];
                if (w.task < 0 && w.send == MPI_REQUEST_NULL) continue;
                const auto seconds = Seconds(now - w.start).count();
                if (w.task >= 0 || (longest > 0 && seconds >= 2 * longest)) pending.push_back({w.task, rank, seconds});
                expired |= longest > 0 && seconds >= 2 * longest;
            }
            // Arm only in the last two points. Earlier idle time cannot consume this budget.
            const bool idle_enabled = tail_idle_seconds > 0 && total - done > 0 && total - done <= 2;
            if (idle_enabled && idle_armed == Clock::time_point{}) idle_armed = now;
            const auto idle = idle_enabled ? Seconds(now - std::max(last_commit, idle_armed)).count() : 0.0;
            const bool idle_expired = idle_enabled && idle >= tail_idle_seconds;
            if (expired || idle_expired) {
                on_timeout({longest, idle, tail_idle_seconds, expired, idle_expired}, pending);
                MPI_Abort(MPI_COMM_WORLD, 124);
                std::abort();
            }
        }
        if (ready_results.empty()) std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
}

template <std::size_t N>
void TaskExecutor<N>::run_worker(const ComputeFunc& compute) {
    while (true) {
        int idx = -1;
        MPI_Status status;
        MPI_Recv(&idx, 1, MPI_INT, 0, MPI_ANY_TAG, MPI_COMM_WORLD, &status);

        if (status.MPI_TAG == kTagStop) break;

        auto res = compute(idx);
        MPI_Send(res.data(), static_cast<int>(N), MPI_DOUBLE, 0, kTagResult, MPI_COMM_WORLD);
    }
}

// =========================================================================
// make_progress_bar
// =========================================================================

template <std::size_t N>
auto TaskExecutor<N>::make_progress_bar(int bar_width) -> ProgressCallback {
    return [bar_width](const Progress& p) {
        // Write directly to the controlling terminal so mpirun cannot buffer
        // carriage-return-only progress updates in its stderr forwarding pipe.
        static std::FILE* tty = std::fopen("/dev/tty", "w");
        std::FILE* output = tty != nullptr ? tty : stderr;

        const double frac = (p.total > 0)
            ? static_cast<double>(p.completed) / static_cast<double>(p.total)
            : 0.0;
        const int filled = static_cast<int>(frac * static_cast<double>(bar_width));

        auto bar = std::string(static_cast<std::size_t>(bar_width), '-');
        for (int i = 0; i < filled; ++i) bar[static_cast<std::size_t>(i)] = '#';

        auto elapsed_str = [](double s) -> std::string {
            if (s <= 0.0) return "--";

            const auto total = static_cast<long long>(s + 0.5);
            const auto hour = total / 3600;
            const auto minute = (total % 3600) / 60;
            const auto second = total % 60;

            if (hour > 0) return std::format("{}h{:02}m", hour, minute);
            if (minute > 0) return std::format("{}m{:02}s", minute, second);
            return std::format("{}s", second);
        };

        auto line = std::format("\r[{:s}] {:5.1f}% ({:d}/{:d})  {:6.1f} pts/s  {}  ETA {}  ",
                                bar, frac * 100.0, p.completed, p.total,
                                p.speed, elapsed_str(p.elapsed), elapsed_str(p.eta));
        std::fputs(line.c_str(), output);
        std::fflush(output);

        if (p.completed >= p.total) std::fputc('\n', output);
    };
}

}  // namespace jade::mpi
