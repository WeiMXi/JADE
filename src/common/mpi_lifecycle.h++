#pragma once

#include <mpi.h>

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <utility>

namespace jade::mpi {

/// Run all rank-local work and cleanup before coordinated MPI shutdown.
/// TaskExecutor workers may stop while other ranks still compute or write output;
/// its stop message is not a job-wide completion notification. Keep the barrier
/// here, after the callable (including its scope guards) has finished, rather
/// than inside the executor, which cannot account for master postprocessing.
template <typename Run>
int run_with_mpi(int& argc, char**& argv, Run&& run) {
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return EXIT_FAILURE;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    try {
        const int result = std::forward<Run>(run)();
        if (MPI_Barrier(MPI_COMM_WORLD) != MPI_SUCCESS) {
            std::fprintf(stderr, "[MPI rank %d] completion barrier failed\n", rank);
            MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
            std::abort();
        }
        // Once Finalize returns, MPI_Abort is no longer a legal recovery call.
        return MPI_Finalize() == MPI_SUCCESS ? result : EXIT_FAILURE;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "[MPI rank %d] %s\n", rank, error.what());
    } catch (...) {
        std::fprintf(stderr, "[MPI rank %d] unknown exception\n", rank);
    }
    // A rank-local failure cannot safely join a normal completion collective:
    // other ranks may be blocked waiting for this rank's task/result messages.
    std::fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    std::abort(); // MPI_Abort is not required by its C signature to be noreturn.
}

} // namespace jade::mpi
