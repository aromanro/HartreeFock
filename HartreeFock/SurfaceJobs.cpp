#include "SurfaceJobs.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>
#ifdef _WIN32
#include <Windows.h>
#elif defined(__linux__)
#include <fstream>
#include <unistd.h>
#endif

namespace HartreeFock {
    namespace {
        double availableMemory() {
#ifdef _WIN32
            MEMORYSTATUSEX memory{};
            memory.dwLength=sizeof(memory);
            if (GlobalMemoryStatusEx(&memory))
                return double((std::min)(memory.ullAvailPhys,memory.ullAvailPageFile));
#elif defined(__linux__)
            const long pages=sysconf(_SC_AVPHYS_PAGES), size=sysconf(_SC_PAGESIZE);
            if (pages>0 && size>0) {
                double available=double(pages)*size;
                // Containers can have a smaller budget than the host.
                double limit,used;
                if ((std::ifstream("/sys/fs/cgroup/memory.max")>>limit) &&
                    (std::ifstream("/sys/fs/cgroup/memory.current")>>used))
                    available=(std::min)(available,(std::max)(0.,limit-used));
                return available;
            }
#endif
            return 0.;
        }
    }

    int SurfaceJobCount(int requested,std::size_t tasks,double estimatedBytes)
    {
        if (requested<0 || !(estimatedBytes>=0.) || !std::isfinite(estimatedBytes))
            throw std::invalid_argument("Invalid job count or workspace estimate.");
        if (!tasks) return 0;
        const auto hardware=(std::max)(1u,std::thread::hardware_concurrency());
        const auto limit=requested ? requested : (std::numeric_limits<int>::max)();
        int count=int((std::min)({tasks,std::size_t(hardware),std::size_t(limit)}));
        if (count<=1 || !estimatedBytes) return count;
        // Reserve room for the UI, worker stacks and other applications. A
        // single solve still has its own guards if memory cannot be queried.
        const double budget=.75*availableMemory();
        if (estimatedBytes*count>budget) count=(std::max)(1,int(budget/estimatedBytes));
        return count;
    }

    void RunSurfaceJobs(int requested,std::size_t tasks,double estimatedBytes,
        const std::string& stage,const PropertyProgress& progress,
        const std::atomic_bool* cancel,
        const std::function<void(std::size_t,const std::atomic_bool*)>& job)
    {
        const int count=SurfaceJobCount(requested,tasks,estimatedBytes);
        const auto check=[&] {
            if (cancel && *cancel) throw std::runtime_error("Calculation cancelled.");
        };
        check();
        if (!count) return;
        if (progress) progress(stage,0,tasks);
        check();
        if (count==1) {
            for (std::size_t i=0;i<tasks;++i) {
                job(i,cancel);
                check();
                if (progress) progress(stage,i+1,tasks);
                check();
            }
            return;
        }

        // Dynamic assignment accommodates jobs with different SCF iteration
        // counts. No callback runs under the lock or on a worker thread.
        std::atomic_bool stop{false};
        std::atomic_size_t next{0};
        std::mutex mutex;
        std::condition_variable changed;
        std::exception_ptr failure;
        std::size_t completed=0,reported=0;
        const auto worker=[&] {
            try {
                while (!stop) {
                    const auto i=next.fetch_add(1);
                    if (i>=tasks) return;
                    check();
                    job(i,&stop);
                    {
                        std::lock_guard lock(mutex);
                        ++completed;
                    }
                    changed.notify_one();
                }
            } catch (...) {
                {
                    std::lock_guard lock(mutex);
                    if (!failure) failure=std::current_exception();
                    stop=true;
                }
                changed.notify_one();
            }
        };
        std::vector<std::jthread> workers;
        workers.reserve(count);
        try {
            for (int i=0;i<count && !stop;++i) workers.emplace_back(worker);
            while (reported<tasks) {
                std::unique_lock lock(mutex);
                changed.wait_for(lock,std::chrono::milliseconds(10),
                    [&] { return failure || completed>reported; });
                check();
                if (failure) std::rethrow_exception(failure);
                const auto done=completed;
                lock.unlock();
                if (progress && done>reported) progress(stage,done,tasks);
                reported=done;
                check();
            }
        } catch (...) {
            stop=true;
            throw; // jthread destructors join all workers before returning
        }
    }
}
