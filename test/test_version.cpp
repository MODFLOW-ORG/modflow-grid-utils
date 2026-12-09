// Tests the version macros and the Triangle version.

#include <string>

#include <gtest/gtest.h>

#include "triangle_status.h"
#include "mgu_version.h"

TEST(Version, MacrosMatchVersionString)
{
    std::string parts = std::to_string(MGU_VERSION_MAJOR) + "." +
                        std::to_string(MGU_VERSION_MINOR) + "." + std::to_string(MGU_VERSION_PATCH);
    EXPECT_EQ(parts, MGU_VERSION);
    EXPECT_STREQ(triangle_version(), "1.6");
}
