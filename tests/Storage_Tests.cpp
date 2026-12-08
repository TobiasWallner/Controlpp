#include <controlpp/Storage.hpp>
#include <controlpp/Vector.hpp>
#include <controlpp/Matrix.hpp>

#include <gtest/gtest.h>

TEST(StorageTraits, policy_metadata)
{
    using namespace controlpp;

    static_assert(StorageTraits<3>::type == EStorageType::Static);
    static_assert(StorageTraits<3>::capacity == 3);
    static_assert(StorageTraits<4>::capacity ==
                  StaticStorageTraits<4>::capacity);
    static_assert(StorageTraits<4U>::capacity ==
                  StaticStorageTraits<4>::capacity);
    static_assert(StorageTraits<4UL>::capacity ==
                  StaticStorageTraits<4>::capacity);
    static_assert(StorageTraits<Bounded{5}>::type == EStorageType::Bounded);
    static_assert(StorageTraits<Bounded{5}>::capacity == 5);
    static_assert(StorageTraits<Dynamic>::type == EStorageType::Dynamic);

    SUCCEED();
}

TEST(StorageBuffer, static_storage)
{
    using namespace controlpp;

    StorageBuffer<int, 4> storage;

    EXPECT_EQ(storage.size(), 4U);
    EXPECT_EQ(storage.capacity(), 4U);
    EXPECT_EQ(storage[0], 0);

    storage[0] = 3;
    storage.resize(2);
    EXPECT_EQ(storage[0], 3);
    EXPECT_EQ(storage[2], 0);
    EXPECT_THROW(storage.resize(5), StorageOverflow);
    EXPECT_THROW(storage.reserve(5), StorageOverflow);
}

TEST(StorageBuffer, integral_static_storage)
{
    using namespace controlpp;

    StorageBuffer<int, 3> storage;
    EXPECT_EQ(storage.size(), 3U);
    EXPECT_EQ(storage.capacity(), 3U);
}

TEST(StorageBuffer, bounded_storage)
{
    using namespace controlpp;

    StorageBuffer<int, Bounded{5}> storage;
    EXPECT_EQ(storage.size(), 0U);
    EXPECT_EQ(storage.capacity(), 5U);

    storage.resize(3);
    EXPECT_EQ(storage.size(), 3U);
    EXPECT_EQ(storage[2], 0);

    storage.resize(5, 7);
    EXPECT_EQ(storage.size(), 5U);
    EXPECT_EQ(storage[3], 7);
    EXPECT_THROW(storage.resize(6), StorageOverflow);

    storage.clear();
    EXPECT_EQ(storage.size(), 0U);
}

TEST(StorageBuffer, dynamic_storage)
{
    using namespace controlpp;

    StorageBuffer<int, Dynamic> storage;
    EXPECT_EQ(storage.size(), 0U);

    storage.reserve(20);
    EXPECT_GE(storage.capacity(), 20U);
    EXPECT_EQ(storage.size(), 0U);

    storage.resize(3);
    EXPECT_EQ(storage.size(), 3U);
    EXPECT_EQ(storage[0], 0);

    storage.clear();
    EXPECT_EQ(storage.size(), 0U);
    EXPECT_GE(storage.capacity(), 20U);
}

TEST(StorageBuffer, dynamic_small_buffer_transitions)
{
    using namespace controlpp;

    StorageBuffer<int, Dynamic> storage;
    constexpr std::size_t inline_capacity =
        StorageBuffer<int, Dynamic>::InlineCapacity;

    EXPECT_EQ(storage.capacity(), inline_capacity);
    EXPECT_FALSE(storage.using_heap());

    storage.resize(inline_capacity);
    for (std::size_t i = 0; i < inline_capacity; ++i)
    {
        storage[i] = static_cast<int>(i + 1);
    }

    EXPECT_FALSE(storage.using_heap());
    EXPECT_EQ(storage.capacity(), inline_capacity);

    storage.resize(inline_capacity + 1);
    EXPECT_TRUE(storage.using_heap());
    EXPECT_GT(storage.capacity(), inline_capacity);
    EXPECT_EQ(storage[0], 1);
    EXPECT_EQ(storage[inline_capacity - 1],
              static_cast<int>(inline_capacity));
    EXPECT_EQ(storage[inline_capacity], 0);

    storage.resize(4);
    storage.shrink_to_fit();

    EXPECT_FALSE(storage.using_heap());
    EXPECT_EQ(storage.capacity(), inline_capacity);
    EXPECT_EQ(storage.size(), 4U);
    EXPECT_EQ(storage[0], 1);
    EXPECT_EQ(storage[3], 4);
}

TEST(StorageBuffer, dynamic_small_buffer_heap_shrink_stays_on_heap_when_large)
{
    using namespace controlpp;

    StorageBuffer<int, Dynamic> storage;
    const std::size_t inline_capacity =
        StorageBuffer<int, Dynamic>::InlineCapacity;

    storage.resize(inline_capacity + 4);
    storage[inline_capacity + 3] = 77;
    storage.shrink_to_fit();

    EXPECT_TRUE(storage.using_heap());
    EXPECT_EQ(storage.size(), inline_capacity + 4);
    EXPECT_EQ(storage[inline_capacity + 3], 77);
    EXPECT_GE(storage.capacity(), storage.size());
}

TEST(Vector, eigen_maps_and_expression_assignment)
{
    using namespace controlpp;

    DynamicVector<double> vector{1.0, 2.0, 3.0};
    vector.array() *= 2.0;

    EXPECT_DOUBLE_EQ(vector[0], 2.0);
    EXPECT_DOUBLE_EQ(vector[1], 4.0);
    EXPECT_DOUBLE_EQ(vector[2], 6.0);

    Eigen::Vector3d expression;
    expression << 4.0, 5.0, 6.0;
    vector = expression + Eigen::Vector3d::Ones();

    EXPECT_DOUBLE_EQ(vector[0], 5.0);
    EXPECT_DOUBLE_EQ(vector[1], 6.0);
    EXPECT_DOUBLE_EQ(vector[2], 7.0);
}

TEST(Vector, storage_policies)
{
    using namespace controlpp;

    StaticVector<int, 3> fixed{1, 2, 3};
    EXPECT_EQ(fixed.size(), 3U);
    EXPECT_THROW(fixed.resize(2), StorageOverflow);

    StaticVector<int, 3> padded{1, 2};
    EXPECT_EQ(padded.size(), 3U);
    EXPECT_EQ(padded[2], 0);

    BoundedVector<int, 5> bounded{1, 2, 3};
    EXPECT_EQ(bounded.size(), 3U);
    EXPECT_EQ(bounded.capacity(), 5U);
    bounded.resize(5);
    EXPECT_EQ(bounded.size(), 5U);
    EXPECT_THROW(bounded.resize(6), StorageOverflow);
}

TEST(Matrix, maps_and_expression_templates)
{
    using namespace controlpp;

    DynamicMatrix<double> matrix(2, 3);
    matrix.setZero();
    matrix(1, 2) = 4.0;

    EXPECT_EQ(matrix.rows(), 2);
    EXPECT_EQ(matrix.cols(), 3);
    EXPECT_DOUBLE_EQ(matrix.matrix()(1, 2), 4.0);

    matrix.array() += 1.0;
    EXPECT_DOUBLE_EQ(matrix(1, 2), 5.0);
    EXPECT_DOUBLE_EQ(matrix(0, 0), 1.0);

    Eigen::Matrix<double, 2, 3> expression =
        Eigen::Matrix<double, 2, 3>::Ones() * 3.0;
    matrix = expression + expression;
    EXPECT_DOUBLE_EQ(matrix(0, 0), 6.0);
}

TEST(Matrix, assignment_handles_aliasing)
{
    using namespace controlpp;

    DynamicMatrix<int> matrix(2, 2);
    matrix.matrix() << 1, 2, 3, 4;

    matrix = matrix.matrix().transpose();

    EXPECT_EQ(matrix(0, 0), 1);
    EXPECT_EQ(matrix(0, 1), 3);
    EXPECT_EQ(matrix(1, 0), 2);
    EXPECT_EQ(matrix(1, 1), 4);
}

TEST(Matrix, bounded_storage_capacity)
{
    using namespace controlpp;

    BoundedMatrix<double, 8> matrix(2, 3);
    EXPECT_EQ(matrix.size(), 6U);
    EXPECT_EQ(matrix.capacity(), 8U);

    EXPECT_THROW(matrix.resize(3, 3), StorageOverflow);
}

TEST(Matrix, static_storage_capacity)
{
    using namespace controlpp;

    StaticMatrix<double, 6> matrix(2, 3);
    EXPECT_EQ(matrix.size(), 6U);
    EXPECT_EQ(matrix.capacity(), 6U);

    EXPECT_THROW(matrix.resize(2, 4), StorageOverflow);
}
