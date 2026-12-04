#include <controlpp/Storage.hpp>

#include <gtest/gtest.h>

TEST(DynamicStorage, default_construct){
    using namespace controlpp;

    DynamicStorage<int> s;

    // has local capacity
    EXPECT_NE(s.capacity(), 0);

    // has no elements
    EXPECT_EQ(s.size(), 0);
}
