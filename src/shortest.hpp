// Numbers written with the fewest digits that read back to them.

#ifndef TRIANGLE_UTILS_SHORTEST_HPP
#define TRIANGLE_UTILS_SHORTEST_HPP

#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <ostream>
#include <type_traits>

#include "classic_numbers.hpp"

namespace triangle_utils
{

// Apple's library has floating point to_chars only from macOS 13.3, and the
// wheel is built for older macOS
#if defined(__ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__) &&                                      \
    __ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__ < 130300
constexpr bool FLOAT_TO_CHARS = false;
#else
constexpr bool FLOAT_TO_CHARS = true;
#endif

// Write a number with the fewest digits that read back to it.
template <typename T> std::ostream & write_shortest(std::ostream & output, T value)
{
    char text[32];
    if constexpr (std::is_floating_point_v<T> && !FLOAT_TO_CHARS)
    {
        const ClassicNumbers classic;
        // the fewest of 15 to 17 significant digits that read back
        for (const int digits : {15, 16, 17})
        {
            std::snprintf(text, sizeof text, "%.*g", digits, static_cast<double>(value));
            if (static_cast<T>(std::strtod(text, nullptr)) == value) break;
        }
        return output << text;
    }
    else
    {
        const auto result = std::to_chars(text, text + sizeof text, value);
        return output.write(text, result.ptr - text);
    }
}

} // namespace triangle_utils

#endif
