
#include <controlpp/new_Polynom.hpp>

#include <complex>
#include <gtest/gtest.h>

TEST(NewPolynom, default_create_static){
    using namespace controlpp;
    NewPolynom<double, Static{4}> p;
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