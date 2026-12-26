#include <stdexcept>

#include <gtest/gtest.h>

#include "cuda_backend.hpp"

TEST(CudaBackend, SelectionAndRestoration) {
    using namespace astro_cuda;
    ScopedMode const host(Mode::cpu);
    EXPECT_FALSE(enabled(100000));
    {
        ScopedMode const automatic(Mode::automatic);
        EXPECT_FALSE(enabled(1));
        EXPECT_EQ(enabled(100000), available());
        ScopedMode const device(Mode::gpu);
        EXPECT_FALSE(enabled(0));
        if (available()) {
            EXPECT_TRUE(enabled(1));
        } else {
            EXPECT_THROW(enabled(1), std::runtime_error);
        }
    }
    EXPECT_FALSE(enabled(100000));
}
