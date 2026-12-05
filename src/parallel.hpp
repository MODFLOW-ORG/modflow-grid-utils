// Running work on several threads.

#ifndef TRIANGLE_UTILS_PARALLEL_HPP
#define TRIANGLE_UTILS_PARALLEL_HPP

#include <cstddef>
#include <functional>

namespace triangle_utils
{

// The threads parallel work uses: the number set, or every core if 0.
int thread_count();

// Set the threads parallel work uses, 0 for every core. Throws Error if
// negative.
void set_thread_count(int threads);

// Call work(thread, first, last) on ranges that split 0 to count among the
// threads, each range at least minimum_size long, and rethrow the first
// exception.
void parallel_ranges(std::size_t count, std::size_t minimum_size,
                     const std::function<void(int, std::size_t, std::size_t)> & work);

} // namespace triangle_utils

#endif
