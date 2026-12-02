// The error the core throws when it cannot complete an action, and the
// warnings it keeps when it completes one with part of its input left out.

#ifndef TRIANGLE_UTILS_ERROR_HPP
#define TRIANGLE_UTILS_ERROR_HPP

#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace triangle_utils
{

// An error with a message that names the input and what is wrong with it.
class Error : public std::runtime_error
{
public:
    explicit Error(const std::string & message) : std::runtime_error(message) {}
};

// A message joined from its parts, which can be strings or numbers.
template <typename... Parts> std::string message(const Parts &... parts)
{
    std::ostringstream text;
    (text << ... << parts);
    return text.str();
}

// The warnings kept since they were last cleared.
inline std::vector<std::string> & warnings()
{
    static std::vector<std::string> kept;
    return kept;
}

// Keep a warning joined from its parts.
template <typename... Parts> void warn(const Parts &... parts)
{
    warnings().push_back(message(parts...));
}

} // namespace triangle_utils

#endif
