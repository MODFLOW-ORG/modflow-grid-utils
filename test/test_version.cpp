// Tests the version macros and the Triangle version.

#include <regex>
#include <string>

#include <gtest/gtest.h>

#include "triangle_status.h"
#include "mgu_version.h"

TEST(Version, MacrosMatchVersionString)
{
    std::string parts = std::to_string(MGU_VERSION_MAJOR) + "." +
                        std::to_string(MGU_VERSION_MINOR) + "." + std::to_string(MGU_VERSION_PATCH);
    // a pre-release (0.2.0a1) adds a suffix the numbers leave out
    std::regex suffix("(a|b|rc)(0|[1-9][0-9]*)");
    std::string version = MGU_VERSION;
    ASSERT_EQ(version.rfind(parts, 0), 0u);
    std::string rest = version.substr(parts.size());
    EXPECT_TRUE(rest.empty() || std::regex_match(rest, suffix)) << version;
    EXPECT_STREQ(triangle_version(), "1.6");
}
