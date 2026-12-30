#pragma once

#include <atomic>
#include <cstddef>
#include <functional>
#include <string>

namespace HartreeFock {
    // Called on the dispatching thread at the start of each stage and as
    // jobs finish. The caller can set the supplied cancellation flag.
    using PropertyProgress = std::function<void(const std::string& stage,
        std::size_t completed, std::size_t total)>;

    // A positive request is an upper bound. Zero selects automatically.
    // estimatedBytes is the peak incremental workspace per concurrent job.
    int SurfaceJobCount(int requested, std::size_t tasks, double estimatedBytes);

    // Each job owns a distinct result slot. Use the job's cancellation flag
    // in the solver so that a failure also stops its siblings. The flag is
    // valid only for the duration of the job and can be null in serial mode.
    void RunSurfaceJobs(int requested, std::size_t tasks, double estimatedBytes,
        const std::string& stage, const PropertyProgress& progress,
        const std::atomic_bool* cancel,
        const std::function<void(std::size_t,const std::atomic_bool*)>& job);
}
