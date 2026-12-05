// Running work on several threads.

#include "parallel.hpp"

#include <algorithm>
#include <atomic>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

std::atomic<int> threads_set{0};

} // namespace

int thread_count()
{
    const int set = threads_set.load();
    if (set > 0) return set;
    return std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
}

void set_thread_count(int threads)
{
    if (threads < 0)
        throw Error(message("the threads are ", threads, ", but they must be at least 0"));
    threads_set.store(threads);
}

void parallel_ranges(std::size_t count, std::size_t minimum_size,
                     const std::function<void(int, std::size_t, std::size_t)> & work)
{
    const std::size_t most =
        std::max<std::size_t>(1, count / std::max<std::size_t>(1, minimum_size));
    const int threads = static_cast<int>(std::min<std::size_t>(thread_count(), most));
    if (threads <= 1)
    {
        if (count > 0) work(0, 0, count);
        return;
    }
    std::exception_ptr failure;
    std::mutex failure_lock;
    std::vector<std::thread> running;
    const auto run = [&](int thread)
    {
        try
        {
            work(thread, count * thread / threads, count * (thread + 1) / threads);
        }
        catch (...)
        {
            const std::lock_guard lock(failure_lock);
            if (!failure) failure = std::current_exception();
        }
    };
    try
    {
        for (int thread = 1; thread < threads; thread++) running.emplace_back(run, thread);
    }
    catch (...)
    {
        // a thread that cannot start: join those that did before stopping
        for (auto & thread : running) thread.join();
        throw;
    }
    run(0);
    for (auto & thread : running) thread.join();
    if (failure) std::rethrow_exception(failure);
}

} // namespace triangle_utils
