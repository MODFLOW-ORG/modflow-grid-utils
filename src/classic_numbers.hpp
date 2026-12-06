// A scope in which this thread reads and writes numbers with a '.', whatever
// locale the host program has set.

#ifndef TRIANGLE_UTILS_CLASSIC_NUMBERS_HPP
#define TRIANGLE_UTILS_CLASSIC_NUMBERS_HPP

#include <clocale>
#include <cstdlib>
#include <string>

#ifndef _WIN32
#include <locale.h>
#if defined(__APPLE__)
#include <xlocale.h>
#endif
#endif

namespace triangle_utils
{

// Set this thread's numeric locale to "C" until the scope ends; on POSIX the
// thread's whole locale is "C".
class ClassicNumbers
{
public:
    ClassicNumbers()
    {
#ifdef _WIN32
        m_mode = _configthreadlocale(_ENABLE_PER_THREAD_LOCALE);
        if (m_mode != _ENABLE_PER_THREAD_LOCALE && m_mode != _DISABLE_PER_THREAD_LOCALE) return;
        const char * current = std::setlocale(LC_NUMERIC, nullptr);
        if (current != nullptr) m_previous = current;
        std::setlocale(LC_NUMERIC, "C");
#else
        // made once and shared by every thread
        static const locale_t classic = newlocale(LC_ALL_MASK, "C", nullptr);
        if (classic != nullptr) m_previous = uselocale(classic);
#endif
    }

    ~ClassicNumbers()
    {
#ifdef _WIN32
        if (m_mode != _ENABLE_PER_THREAD_LOCALE && m_mode != _DISABLE_PER_THREAD_LOCALE) return;
        if (!m_previous.empty()) std::setlocale(LC_NUMERIC, m_previous.c_str());
        _configthreadlocale(m_mode);
#else
        if (m_previous != nullptr) uselocale(m_previous);
#endif
    }

    ClassicNumbers(const ClassicNumbers &) = delete;
    ClassicNumbers & operator=(const ClassicNumbers &) = delete;

private:
#ifdef _WIN32
    int m_mode = 0;
    std::string m_previous;
#else
    locale_t m_previous = nullptr;
#endif
};

} // namespace triangle_utils

#endif
