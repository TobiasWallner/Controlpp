
#include <controlpp/new_Polynom.hpp>

#include <complex>
#include <gtest/gtest.h>

TEST(NewPolynom, default_create_static){
    using namespace controlpp;
    NewPolynom<double, 4> p;
    EXPECT_EQ(p.size(), 4);
    EXPECT_EQ(p.capacity(), 4);
    EXPECT_EQ(p.order(), 0);
}

TEST(NewPolynom, default_create_static_alternative){
    using namespace controlpp;
    NewPolynom<double, 4> p;
    EXPECT_EQ(p.size(), 4);
    EXPECT_EQ(p.capacity(), 4);
    EXPECT_EQ(p.order(), 0);
}

TEST(NewPolynom, default_create_bounded){
    using namespace controlpp;
    NewPolynom<double, Bounded{4}> p;
    EXPECT_EQ(p.size(), 0);
    EXPECT_EQ(p.capacity(), 4);
    EXPECT_EQ(p.order(), 0);
}

TEST(NewPolynom, default_create_dynamic){
    using namespace controlpp;
    NewPolynom<double, Dynamic> p;
    EXPECT_EQ(p.size(), 0);
    EXPECT_EQ(p.capacity(), 0);
    EXPECT_EQ(p.order(), 0);
}

TEST(NewPolynom, construct_static_from_initializer_list){
    using namespace controlpp;
    NewPolynom<double, 3> p{1, 2, 3};
    EXPECT_EQ(p.size(), 3);
    EXPECT_EQ(p.capacity(), 3);
    EXPECT_EQ(p.order(), 2);
    EXPECT_EQ(p[0], 1);
    EXPECT_EQ(p[1], 2);
    EXPECT_EQ(p[2], 3);
}

TEST(NewPolynom, construct_static_from_smaller_initializer_list){
    using namespace controlpp;
    NewPolynom<double, 4> p{1, 2, 3};
    EXPECT_EQ(p.size(), 4);
    EXPECT_EQ(p.capacity(), 4);
    EXPECT_EQ(p.order(), 2);
    EXPECT_EQ(p[0], 1);
    EXPECT_EQ(p[1], 2);
    EXPECT_EQ(p[2], 3);
    EXPECT_EQ(p[3], 0);
}

TEST(NewPolynom, construct_static_from_pointer_and_size){
    using namespace controlpp;
    int array[] = {1, 2, 3};
    std::cout << "sizeof(array): " << sizeof(array) << std::endl;
    NewPolynom<double, 3> p(array, sizeof(array)/sizeof(int));
    EXPECT_EQ(p.size(), 3);
    EXPECT_EQ(p.capacity(), 3);
    EXPECT_EQ(p[0], 1);
    EXPECT_EQ(p[1], 2);
    EXPECT_EQ(p[2], 3);
}

TEST(NewPolynom, eval_scalar)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> p{1.0, -5.0, 2.0};

    EXPECT_DOUBLE_EQ(p.eval(3.0), 4.0);
    EXPECT_DOUBLE_EQ(p.eval(-2.0), 19.0);
    EXPECT_DOUBLE_EQ(p(3.0), 4.0);
}

TEST(NewPolynom, eval_promotes_result_for_complex_input)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> p{1.0, 2.0};
    const std::complex<double> x{0.0, 1.0};

    const std::complex<double> result = p.eval(x);

    EXPECT_DOUBLE_EQ(result.real(), 1.0);
    EXPECT_DOUBLE_EQ(result.imag(), 2.0);
}

TEST(NewPolynom, eval_empty_polynomial)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> p;

    EXPECT_DOUBLE_EQ(p.eval(2.0), 0.0);
}

TEST(NewPolynom, Static_addition){
    using namespace controlpp;

    const NewPolynom<double, 4> a{3,2,1,1};
    const NewPolynom<double, 3> b{4,3,2};
    const auto c = a + b;

    static_assert(std::same_as<std::remove_cvref_t<decltype(c)>, NewPolynom<double, std::size_t{4}>>);
    ASSERT_EQ(c.size(), 4U);
    EXPECT_DOUBLE_EQ(c[0], 7);
    EXPECT_DOUBLE_EQ(c[1], 5);
    EXPECT_DOUBLE_EQ(c[2], 3);
    EXPECT_DOUBLE_EQ(c[3], 1);
}

TEST(NewPolynom, bounded_addition_uses_maximum_capacity)
{
    using namespace controlpp;

    const NewPolynom<double, Bounded{5}> a{3, 2, 1};
    const NewPolynom<double, Bounded{3}> b{4, 3};
    const auto c = a + b;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(c)>,
        NewPolynom<double, Bounded{5}>>);
    EXPECT_EQ(c.capacity(), 5);
    ASSERT_EQ(c.size(), 3U);
    EXPECT_DOUBLE_EQ(c[0], 7);
    EXPECT_DOUBLE_EQ(c[1], 5);
    EXPECT_DOUBLE_EQ(c[2], 1);
}

TEST(NewPolynom, static_and_bounded_addition_uses_bounded_capacity)
{
    using namespace controlpp;

    const NewPolynom<double, 3> fixed{1, 2, 3};
    const NewPolynom<double, Bounded{5}> bounded{4, 5};
    const auto result = fixed + bounded;
    const auto reverse_result = bounded + fixed;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Bounded{5}>>);
    static_assert(std::same_as<
        std::remove_cvref_t<decltype(reverse_result)>,
        NewPolynom<double, Bounded{5}>>);

    ASSERT_EQ(result.size(), 3U);
    EXPECT_EQ(result.capacity(), 5);
    EXPECT_DOUBLE_EQ(result[0], 5);
    EXPECT_DOUBLE_EQ(result[1], 7);
    EXPECT_DOUBLE_EQ(result[2], 3);
    for (std::size_t i = 0; i < result.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(result[i], reverse_result[i]);
    }
}

TEST(NewPolynom, dynamic_addition_stays_dynamic)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> a{1, 2, 3};
    const NewPolynom<double, Dynamic> b{4, 5};
    const auto result = a + b;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic_t{}>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 5);
    EXPECT_DOUBLE_EQ(result[1], 7);
    EXPECT_DOUBLE_EQ(result[2], 3);
}

TEST(NewPolynom, adding_dynamic_storage_produces_dynamic_result)
{
    using namespace controlpp;

    const NewPolynom<double, 2> fixed{1, 2};
    const NewPolynom<double, Bounded{4}> bounded{3, 4};
    const NewPolynom<double, Dynamic> dynamic{5, 6, 7};

    const auto static_dynamic = fixed + dynamic;
    const auto bounded_dynamic = bounded + dynamic;
    const auto bounded_static = bounded + fixed;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(static_dynamic)>,
        NewPolynom<double, Dynamic_t{}>>);
    static_assert(std::same_as<
        std::remove_cvref_t<decltype(bounded_dynamic)>,
        NewPolynom<double, Dynamic_t{}>>);
    static_assert(std::same_as<
        std::remove_cvref_t<decltype(bounded_static)>,
        NewPolynom<double, Bounded{4}>>);

    EXPECT_DOUBLE_EQ(static_dynamic[2], 7);
    EXPECT_DOUBLE_EQ(bounded_dynamic[2], 7);
    EXPECT_DOUBLE_EQ(bounded_static[0], 4);
    EXPECT_DOUBLE_EQ(bounded_static[1], 6);
}

TEST(NewPolynom, adding_differend_types){
        using namespace controlpp;

    const NewPolynom<int, 4> a{3,2,1,1};
    const NewPolynom<double, 3> b{4,3,2};
    const auto c = a + b;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(c)>,
        NewPolynom<double, std::size_t{4}>>);
    ASSERT_EQ(c.size(), 4U);
    EXPECT_DOUBLE_EQ(c[0], 7);
    EXPECT_DOUBLE_EQ(c[1], 5);
    EXPECT_DOUBLE_EQ(c[2], 3);
    EXPECT_DOUBLE_EQ(c[3], 1);
}

TEST(NewPolynom, dynamic_addition_reuses_rvalue_right_operand)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> lhs{1.0, 2.0};
    auto result = lhs + NewPolynom<double, Dynamic>{3.0, 4.0, 5.0};

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 4.0);
    EXPECT_DOUBLE_EQ(result[1], 6.0);
    EXPECT_DOUBLE_EQ(result[2], 5.0);
}

TEST(NewPolynom, dynamic_addition_reuses_rvalue_left_operand)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> rhs{3.0, 4.0, 5.0};
    auto result = NewPolynom<double, Dynamic>{1.0, 2.0} + rhs;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 4.0);
    EXPECT_DOUBLE_EQ(result[1], 6.0);
    EXPECT_DOUBLE_EQ(result[2], 5.0);
}

TEST(NewPolynom, dynamic_addition_reuses_rvalue_both_operand)
{
    using namespace controlpp;

    auto result = NewPolynom<double, Dynamic>{1.0, 2.0} + NewPolynom<double, Dynamic>{3.0, 4.0, 5.0};

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 4.0);
    EXPECT_DOUBLE_EQ(result[1], 6.0);
    EXPECT_DOUBLE_EQ(result[2], 5.0);
}