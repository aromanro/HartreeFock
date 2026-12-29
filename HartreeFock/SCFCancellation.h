#pragma once

#include "HartreeFockAlgorithm.h"
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace HartreeFock {
    // The existing solvers poll their own atomic flag, including within post-HF
    // and integral loops. Keep this object inside the lifetime of the solver
    // and the caller's flag. Cancellation remains set on the solver.
    class SCFCancellation {
        std::mutex mutex;
        std::condition_variable changed;
        bool done = false;
        std::thread watch;
    public:
        SCFCancellation(const std::atomic_bool* cancel, HartreeFockAlgorithm& hf)
        {
            if (!cancel) return;
            if (*cancel) throw std::runtime_error("Calculation cancelled.");
            watch = std::thread([this, cancel, &hf] {
                std::unique_lock<std::mutex> lock(mutex);
                while (!done) {
                    if (*cancel) { hf.terminate = true; break; }
                    changed.wait_for(lock, std::chrono::milliseconds(10));
                }
            });
        }
        ~SCFCancellation()
        {
            if (!watch.joinable()) return;
            { std::lock_guard<std::mutex> lock(mutex); done = true; }
            changed.notify_one();
            watch.join();
        }
    };
}
