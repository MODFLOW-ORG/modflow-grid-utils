// A scope in which the program's locale writes decimals with a comma.

#ifndef TRIANGLE_UTILS_TEST_COMMA_LOCALE_HPP
#define TRIANGLE_UTILS_TEST_COMMA_LOCALE_HPP

#include <clocale>
#include <cstring>
#include <string>

// Set a locale with a decimal comma until the scope ends, if the system has one.
class CommaLocale
{
public:
    CommaLocale()
    {
        m_previous = std::setlocale(LC_ALL, nullptr);
        for (const char * name : {"de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8", "de_DE",
                                  "German_Germany.1252", "de-DE"})
        {
            if (std::setlocale(LC_ALL, name) != nullptr &&
                std::strcmp(std::localeconv()->decimal_point, ",") == 0)
            {
                m_set = true;
                return;
            }
        }
        std::setlocale(LC_ALL, m_previous.c_str());
    }

    ~CommaLocale() { std::setlocale(LC_ALL, m_previous.c_str()); }

    CommaLocale(const CommaLocale &) = delete;
    CommaLocale & operator=(const CommaLocale &) = delete;

    bool set() const { return m_set; }

private:
    std::string m_previous;
    bool m_set = false;
};

#endif
