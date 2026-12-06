// A scope in which this thread reads and writes numbers with a '.', whatever
// locale the host program has set.

#ifndef TRIANGLE_UTILS_CLASSIC_NUMBERS_HPP
#define TRIANGLE_UTILS_CLASSIC_NUMBERS_HPP

#include <clocale>
#include <string>

#ifndef _WIN32
#include <locale.h>
#if defined(__APPLE__)
#include <xlocale.h>
#endif
#endif

namespace triangle_utils
{

// Set this thread's numeric locale to "C" until the scope ends.
class ClassicNumbers
{
public:
    ClassicNumbers()
    {
#ifdef _WIN32
        m_mode = _configthreadlocale(_ENABLE_PER_THREAD_LOCALE);
        const char * current = std::setlocale(LC_NUMERIC, nullptr);
        if (current != nullptr) m_previous = current;
        std::setlocale(LC_NUMERIC, "C");
#else
        m_locale = newlocale(LC_NUMERIC_MASK, "C", duplocale(LC_GLOBAL_LOCALE));
        if (m_locale != nullptr) m_previous = uselocale(m_locale);
#endif
    }

    ~ClassicNumbers()
    {
#ifdef _WIN32
        if (!m_previous.empty()) std::setlocale(LC_NUMERIC, m_previous.c_str());
        _configthreadlocale(m_mode);
#else
        if (m_locale == nullptr) return;
        uselocale(m_previous);
        freelocale(m_locale);
#endif
    }

    ClassicNumbers(const ClassicNumbers &) = delete;
    ClassicNumbers & operator=(const ClassicNumbers &) = delete;

private:
#ifdef _WIN32
    int m_mode = 0;
    std::string m_previous;
#else
    locale_t m_locale = nullptr;
    locale_t m_previous = nullptr;
#endif
};

} // namespace triangle_utils

#endif
