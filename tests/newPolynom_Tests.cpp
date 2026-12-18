
#include <controlpp/NewPolynom.hpp>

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


TEST(NewPolynom, construct_static_from_expression){
    using namespace controlpp::polynom;
    controlpp::NewPolynom<double, 4> p = 1 + 2*x + 3*x*x;
    EXPECT_EQ(p.size(), 4);
    EXPECT_EQ(p.capacity(), 4);
    EXPECT_EQ(p.order(), 2);
    EXPECT_EQ(p[0], 1);
    EXPECT_EQ(p[1], 2);
    EXPECT_EQ(p[2], 3);
    EXPECT_EQ(p[3], 0);
}

TEST(NewPolynom, construct_static_from_smaller_static){
    using namespace controlpp;
    NewPolynom<double, 4> p1{1, 2, 3};
    NewPolynom<double, 4> p2 = p1;
    EXPECT_EQ(p2.size(), 4);
    EXPECT_EQ(p2.capacity(), 4);
    EXPECT_EQ(p2.order(), 2);
    EXPECT_EQ(p2[0], 1);
    EXPECT_EQ(p2[1], 2);
    EXPECT_EQ(p2[2], 3);
    EXPECT_EQ(p2[3], 0);
}

TEST(NewPolynom, construct_static_from_dynamic){
    using namespace controlpp;
    NewPolynom<double, Dynamic> p1{1, 2, 3};
    NewPolynom<double, 4> p2 = p1;
    EXPECT_EQ(p2.size(), 4);
    EXPECT_EQ(p2.capacity(), 4);
    EXPECT_EQ(p2.order(), 2);
    EXPECT_EQ(p2[0], 1);
    EXPECT_EQ(p2[1], 2);
    EXPECT_EQ(p2[2], 3);
    EXPECT_EQ(p2[3], 0);
}

TEST(NewPolynom, construct_bounded_from_dynamic){
    using namespace controlpp;
    NewPolynom<double, Dynamic> p1{1, 2, 3};
    NewPolynom<double, Bounded{4}> p2 = p1;
    EXPECT_EQ(p2.size(), p1.size());
    EXPECT_EQ(p2.capacity(), 4);
    EXPECT_EQ(p2.order(), 2);
    EXPECT_EQ(p2[0], 1);
    EXPECT_EQ(p2[1], 2);
    EXPECT_EQ(p2[2], 3);
    EXPECT_EQ(p2[3], 0);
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

TEST(NewPolynom, eval_double_values)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> p{1.0, -5.0, 2.0};
    const double inputs[] = {-2.0, -1.0, 0.0, 1.0, 2.0};
    double outputs[5]{};
    constexpr std::size_t value_count = sizeof(inputs) / sizeof(inputs[0]);

    p.eval(outputs, value_count, inputs, value_count);

    const double expected[] = {19.0, 8.0, 1.0, -2.0, -1.0};
    for(std::size_t i = 0; i < value_count; ++i){
        EXPECT_DOUBLE_EQ(outputs[i], expected[i]) << "input: " << inputs[i];
    }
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

TEST(NewPolynom, eval_complex_values)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> p{1.0, -5.0, 2.0};
    const std::complex<double> inputs[] = {
        {0.0, 1.0},
        {1.0, 1.0},
        {0.0, -1.0},
    };
    std::complex<double> outputs[3]{};

    p.eval(outputs, 3, inputs, 3);

    const std::complex<double> expected[] = {
        {-1.0, -5.0},
        {-4.0, -1.0},
        {-1.0, 5.0},
    };
    for(std::size_t i = 0; i < 3; ++i){
        EXPECT_DOUBLE_EQ(outputs[i].real(), expected[i].real());
        EXPECT_DOUBLE_EQ(outputs[i].imag(), expected[i].imag());
    }
}

TEST(NewPolynom, eval_empty_polynomial)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> p;

    EXPECT_DOUBLE_EQ(p.eval(2.0), 0.0);
}

TEST(NewPolynom, mutable_view_refers_to_polynomial_storage)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial{1.0, 2.0, 3.0};
    auto view = polynomial.view();

    EXPECT_EQ(view.data(), polynomial.data());
    EXPECT_EQ(view.size(), polynomial.size());
    EXPECT_DOUBLE_EQ(view.eval(2.0), 17.0);

    view[1] = 5.0;
    EXPECT_DOUBLE_EQ(polynomial[1], 5.0);
    view.vector()[2] = 7.0;
    EXPECT_DOUBLE_EQ(polynomial[2], 7.0);
}

TEST(NewPolynom, const_view_is_read_only_and_can_view_mutable_view)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial{1.0, 2.0, 3.0};
    NewPolynomView<double> mutable_view = polynomial.view();
    ConstNewPolynomView<double> const_view = mutable_view;

    EXPECT_EQ(const_view.data(), polynomial.data());
    EXPECT_EQ(const_view.size(), polynomial.size());
    EXPECT_DOUBLE_EQ(const_view.eval(2.0), 17.0);
    EXPECT_EQ(const_view.order(), 2U);
}

TEST(NewPolynom, const_polynomial_produces_const_view)
{
    using namespace controlpp;

    const NewPolynom<double, Dynamic> polynomial{2.0, 3.0};
    const auto view = polynomial.view();

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(view)>,
        ConstNewPolynomView<double>>);
    EXPECT_EQ(view.data(), polynomial.data());
    EXPECT_DOUBLE_EQ(view(2.0), 8.0);
}

TEST(NewPolynom, views_are_implicitly_constructible_from_polynomial_lvalues)
{
    using namespace controlpp;

    using Polynomial = NewPolynom<double, Dynamic>;
    static_assert(std::is_convertible_v<Polynomial&, NewPolynomView<double>>);
    static_assert(std::is_convertible_v<
        const Polynomial&, ConstNewPolynomView<double>>);
    static_assert(!std::is_constructible_v<
        NewPolynomView<double>, Polynomial&&>);
    static_assert(!std::is_constructible_v<
        ConstNewPolynomView<double>, Polynomial&&>);

    Polynomial polynomial{1.0, 2.0, 3.0};
    NewPolynomView<double> mutable_view = polynomial;
    ConstNewPolynomView<double> const_view = polynomial;

    EXPECT_EQ(mutable_view.data(), polynomial.data());
    EXPECT_EQ(const_view.data(), polynomial.data());
    mutable_view[0] = 4.0;
    EXPECT_DOUBLE_EQ(polynomial[0], 4.0);
}
/*
TEST(NewPolynom, parse_polynomial_examples)
{
    using namespace controlpp;

    const std::string_view examples[] = {
        "1 + 2x + 3x^2 + 4x^3",
        "-1 + 2x - 3x^2 + 4x^3",
        "2x - 3x^2 + 4x^3",
        "1x^0 - 2x^1 + 3x^2 - 4x^3",
        "-2*x + 3*x^2 - 4*x^3",
    };

    for(std::size_t sample = 0; sample < std::size(examples); ++sample)
    {
        NewPolynom<double, Dynamic> polynomial;
        const std::size_t parsed = parse(examples[sample], polynomial);

        EXPECT_EQ(parsed, examples[sample].size());
        ASSERT_EQ(polynomial.size(), 4U);
        if(sample == 0)
        {
            EXPECT_DOUBLE_EQ(polynomial[0], 1.0);
            EXPECT_DOUBLE_EQ(polynomial[1], 2.0);
            EXPECT_DOUBLE_EQ(polynomial[2], 3.0);
            EXPECT_DOUBLE_EQ(polynomial[3], 4.0);
        }
        else if(sample == 1)
        {
            EXPECT_DOUBLE_EQ(polynomial[0], -1.0);
            EXPECT_DOUBLE_EQ(polynomial[1], 2.0);
            EXPECT_DOUBLE_EQ(polynomial[2], -3.0);
            EXPECT_DOUBLE_EQ(polynomial[3], 4.0);
        }
        else if(sample == 2)
        {
            EXPECT_DOUBLE_EQ(polynomial[0], 0.0);
            EXPECT_DOUBLE_EQ(polynomial[1], 2.0);
            EXPECT_DOUBLE_EQ(polynomial[2], -3.0);
            EXPECT_DOUBLE_EQ(polynomial[3], 4.0);
        }
        else if(sample == 3)
        {
            EXPECT_DOUBLE_EQ(polynomial[0], 1.0);
            EXPECT_DOUBLE_EQ(polynomial[1], -2.0);
            EXPECT_DOUBLE_EQ(polynomial[2], 3.0);
            EXPECT_DOUBLE_EQ(polynomial[3], -4.0);
        }
        else
        {
            EXPECT_DOUBLE_EQ(polynomial[0], 0.0);
            EXPECT_DOUBLE_EQ(polynomial[1], -2.0);
            EXPECT_DOUBLE_EQ(polynomial[2], 3.0);
            EXPECT_DOUBLE_EQ(polynomial[3], -4.0);
        }
    }
}

TEST(NewPolynom, parse_polynomial_accepts_spacing_reordering_and_duplicate_powers)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial;
    constexpr std::string_view input = " 3 * x ^ 2 - 4x + 1 + 2x^0";
    const std::size_t parsed = parse(input, polynomial);

    EXPECT_EQ(parsed, input.size());
    ASSERT_EQ(polynomial.size(), 3U);
    EXPECT_DOUBLE_EQ(polynomial[0], 3.0);
    EXPECT_DOUBLE_EQ(polynomial[1], -4.0);
    EXPECT_DOUBLE_EQ(polynomial[2], 3.0);
}

TEST(NewPolynom, parse_polynomial_supports_implicit_coefficient_and_custom_variable)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial;
    constexpr std::string_view input = "- s + 2.5 * s ^ 2";
    const std::size_t parsed = parse(input, polynomial, "s");

    EXPECT_EQ(parsed, input.size());
    ASSERT_EQ(polynomial.size(), 3U);
    EXPECT_DOUBLE_EQ(polynomial[0], 0.0);
    EXPECT_DOUBLE_EQ(polynomial[1], -1.0);
    EXPECT_DOUBLE_EQ(polynomial[2], 2.5);
}

TEST(NewPolynom, parse_polynomial_constants_and_zero_exponents)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial;
    constexpr std::string_view input = " 5 - 2x^0 + 3x^1 ";
    const std::size_t parsed = parse(input, polynomial);

    EXPECT_EQ(parsed, input.size() - 1);
    ASSERT_EQ(polynomial.size(), 2U);
    EXPECT_DOUBLE_EQ(polynomial[0], 3.0);
    EXPECT_DOUBLE_EQ(polynomial[1], 3.0);
    EXPECT_EQ(polynom_order("x + x^0 + 2*x^7"), 7U);
}

TEST(NewPolynom, parse_polynomial_returns_prefix_length_and_preserves_output_on_no_match)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial{8.0, 9.0};
    constexpr std::string_view input = "1 + 2x trailing";
    const std::size_t parsed = parse(input, polynomial);

    EXPECT_EQ(parsed, input.find(" trailing"));
    ASSERT_EQ(polynomial.size(), 2U);
    EXPECT_DOUBLE_EQ(polynomial[0], 1.0);
    EXPECT_DOUBLE_EQ(polynomial[1], 2.0);

    const std::size_t no_match = parse("not a polynomial", polynomial);
    EXPECT_EQ(no_match, 0U);
    ASSERT_EQ(polynomial.size(), 2U);
    EXPECT_DOUBLE_EQ(polynomial[0], 1.0);
    EXPECT_DOUBLE_EQ(polynomial[1], 2.0);
}

TEST(NewPolynom, parse_polynomial_returns_zero_if_result_exceeds_fixed_capacity)
{
    using namespace controlpp;

    NewPolynom<double, 2> polynomial{7.0, 8.0};
    EXPECT_EQ(parse("1 + 2x^2", polynomial), 0U);
    EXPECT_DOUBLE_EQ(polynomial[0], 7.0);
    EXPECT_DOUBLE_EQ(polynomial[1], 8.0);
}

TEST(NewPolynom, parse_polynomial_returns_zero_for_empty_variable)
{
    using namespace controlpp;

    NewPolynom<double, Dynamic> polynomial{7.0, 8.0};
    EXPECT_EQ(parse("1 + 2x", polynomial, ""), 0U);
    ASSERT_EQ(polynomial.size(), 2U);
    EXPECT_DOUBLE_EQ(polynomial[0], 7.0);
    EXPECT_DOUBLE_EQ(polynomial[1], 8.0);
}
*/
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

TEST(NewPolynom, static_subtraction_instantiates_general_overload)
{
    using namespace controlpp;

    const NewPolynom<double, 3> lhs{7.0, 5.0, 3.0};
    const NewPolynom<double, 2> rhs{2.0, 1.0};
    const auto result = lhs - rhs;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, std::size_t{3}>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 5.0);
    EXPECT_DOUBLE_EQ(result[1], 4.0);
    EXPECT_DOUBLE_EQ(result[2], 3.0);
}

TEST(NewPolynom, dynamic_rvalue_left_subtraction_with_fixed_polynomial)
{
    using namespace controlpp;

    const NewPolynom<double, 3> rhs{2.0, 1.0, 4.0};
    const auto result =
        NewPolynom<double, Dynamic>{7.0, 5.0, 9.0} - rhs;

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 5.0);
    EXPECT_DOUBLE_EQ(result[1], 4.0);
    EXPECT_DOUBLE_EQ(result[2], 5.0);
}

TEST(NewPolynom, fixed_polynomial_subtraction_with_dynamic_rvalue)
{
    using namespace controlpp;

    const NewPolynom<double, 3> lhs{7.0, 5.0, 9.0};
    const auto result =
        lhs - NewPolynom<double, Dynamic>{2.0, 1.0, 4.0};

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 5.0);
    EXPECT_DOUBLE_EQ(result[1], 4.0);
    EXPECT_DOUBLE_EQ(result[2], 5.0);
}

TEST(NewPolynom, two_dynamic_rvalue_subtraction_instantiates)
{
    using namespace controlpp;

    const auto result =
        NewPolynom<double, Dynamic>{7.0, 5.0, 9.0} -
        NewPolynom<double, Dynamic>{2.0, 1.0, 4.0};

    static_assert(std::same_as<
        std::remove_cvref_t<decltype(result)>,
        NewPolynom<double, Dynamic>>);
    ASSERT_EQ(result.size(), 3U);
    EXPECT_DOUBLE_EQ(result[0], 5.0);
    EXPECT_DOUBLE_EQ(result[1], 4.0);
    EXPECT_DOUBLE_EQ(result[2], 5.0);
}

TEST(parse_polynom_therm, parse_constant){
    std::string_view str = "3";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 0);

}

TEST(parse_polynom_therm, parse_constant_with_spaces_1){
    std::string_view str = "   3";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 0);
}

TEST(parse_polynom_therm, parse_constant_with_spaces_2){
    std::string_view str = "3   ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 0);
}

TEST(parse_polynom_therm, parse_constant_with_spaces_3){
    std::string_view str = "\t3  ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 0);
}

TEST(parse_polynom_therm, parse_linear){
    std::string_view str = "3x";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_linear_spaces_1){
    std::string_view str = " 3x";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}


TEST(parse_polynom_therm, parse_linear_spaces_2){
    std::string_view str = " 3 x";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_linear_spaces_3){
    std::string_view str = " 3 x ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}


TEST(parse_polynom_therm, parse_linear_spaces_4){
    std::string_view str = "\t3 x ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_linear_spaces_5){
    std::string_view str = "\t3\tx ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}


TEST(parse_polynom_therm, parse_linear_spaces_6){
    std::string_view str = "\t3\tx\t";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}


TEST(parse_polynom_therm, parse_linear_spaces_7){
    std::string_view str = " \t 3 \t x \t ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_linear_mult_7){
    std::string_view str = "3*x";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_linear_mult_spaces_7){
    std::string_view str = "  3   *  x   ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_linear_mult_tabs_7){
    std::string_view str = "\t3\t\t*\t\t\t\tx\t";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 1);

}

TEST(parse_polynom_therm, parse_exponent){
    std::string_view str = "3x^2";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 3);
    EXPECT_EQ(term.exponent, 2);
}

TEST(parse_polynom_therm, parse_negative){
    std::string_view str = "-1";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, -1);
    EXPECT_EQ(term.exponent, 0);
}

TEST(parse_polynom_therm, parse_x_with_positive_sign){
    std::string_view str = "+ x";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 1);
    EXPECT_EQ(term.exponent, 1);
}

TEST(parse_polynom_therm, parse_negative_quadratic){
    std::string_view str = "-3x^2";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, -3);
    EXPECT_EQ(term.exponent, 2);
}

TEST(parse_polynom_therm, parse_qubic_with_positive_sign_and_multiplication){
    std::string_view str = " + 43 * x ^ 4 ";

    controlpp::PolynomTerm<float> term; 
    std::size_t out_pos = parse_polynom_term(term, str);

    ASSERT_NE(out_pos, 0);
    ASSERT_NE(out_pos, str.npos);
    EXPECT_EQ(term.param, 43);
    EXPECT_EQ(term.exponent, 4);
}

TEST(parse_polynom, parse_polynomial){
    controlpp::NewPolynom<double, controlpp::Bounded{10}> p;
    std::string_view str = "-1 + x -3x^2 + 43 * x ^ 4 ";
    const std::size_t pos = controlpp::parse(p, str);

    ASSERT_NE(pos, 0);
    ASSERT_NE(pos, str.npos);
    ASSERT_EQ(p.size(), 5);
    EXPECT_FLOAT_EQ(p[0], -1);
    EXPECT_FLOAT_EQ(p[1], 1);
    EXPECT_FLOAT_EQ(p[2], -3);
    EXPECT_FLOAT_EQ(p[3], 0);
    EXPECT_FLOAT_EQ(p[4], 43);
}

TEST(parse_polynom, polynom_from_string){
    std::string_view str = "-1 + x -3x^2 + 43 * x ^ 4 ";
    const auto p = controlpp::NewPolynom<double, controlpp::Bounded{10}>::from(str);

    ASSERT_EQ(p.size(), 5);
    EXPECT_FLOAT_EQ(p[0], -1);
    EXPECT_FLOAT_EQ(p[1], 1);
    EXPECT_FLOAT_EQ(p[2], -3);
    EXPECT_FLOAT_EQ(p[3], 0);
    EXPECT_FLOAT_EQ(p[4], 43);
}

TEST(parse_polynom, ends_with_newline){
    std::string_view str = "-1 + x \n  ";
    const auto p = controlpp::NewPolynom<double, controlpp::Bounded{10}>::from(str);

    ASSERT_EQ(p.size(), 2);
    EXPECT_FLOAT_EQ(p[0], -1);
    EXPECT_FLOAT_EQ(p[1], 1);
}

TEST(NewPolynom, multiplication){
    /* ```
     * (1 + x + x^2) * (2 + 2x) = 
     *  2 + 2x + 2x^2
     *      2x + 2x^2 + 2x^3
     * ----------------------------------
     *  2 + 4x + 4x^2 + 2x^3
     * ```
     */

    controlpp::NewPolynom<float, 3> p1{1, 1, 1};
    controlpp::NewPolynom<float, 2> p2{2, 2};
    controlpp::NewPolynom<float, 4> result = p1 * p2;
    
    ASSERT_EQ(result.size(), 4);
    ASSERT_EQ(result.order(), 3);
    EXPECT_FLOAT_EQ(result[0], 2);
    EXPECT_FLOAT_EQ(result[1], 4);
    EXPECT_FLOAT_EQ(result[2], 4);
    EXPECT_FLOAT_EQ(result[3], 2);
}

TEST(NewPolynom, rvalue_polynomial_times_scalar){
    auto polynomial_times_scalar =
        controlpp::NewPolynom<int, controlpp::Dynamic>{1, 2, 3} * 2;
    static_assert(std::same_as<
        decltype(polynomial_times_scalar),
        controlpp::NewPolynom<int, controlpp::Dynamic>>);

    ASSERT_EQ(polynomial_times_scalar.size(), 3);
    EXPECT_EQ(polynomial_times_scalar[0], 2);
    EXPECT_EQ(polynomial_times_scalar[1], 4);
    EXPECT_EQ(polynomial_times_scalar[2], 6);
}

TEST(NewPolynom, scalar_times_rvalue_polynomial){
    auto scalar_times_polynomial =
        2 * controlpp::NewPolynom<int, controlpp::Dynamic>{1, 2, 3};
    static_assert(std::same_as<
        decltype(scalar_times_polynomial),
        controlpp::NewPolynom<int, controlpp::Dynamic>>);

    ASSERT_EQ(scalar_times_polynomial.size(), 3);
    EXPECT_EQ(scalar_times_polynomial[0], 2);
    EXPECT_EQ(scalar_times_polynomial[1], 4);
    EXPECT_EQ(scalar_times_polynomial[2], 6);
}

TEST(NewPolynom, polynomial_minus_scalar){
    using Polynomial = controlpp::NewPolynom<int, controlpp::Dynamic>;
    const Polynomial polynomial{1, 2, 3};

    auto lvalue_result = polynomial - 5;
    auto rvalue_result = Polynomial{1, 2, 3} - 5;

    static_assert(std::same_as<decltype(lvalue_result), Polynomial>);
    static_assert(std::same_as<decltype(rvalue_result), Polynomial>);
    for (const auto* result : {&lvalue_result, &rvalue_result}){
        ASSERT_EQ(result->size(), 3U);
        EXPECT_EQ((*result)[0], -4);
        EXPECT_EQ((*result)[1], 2);
        EXPECT_EQ((*result)[2], 3);
    }
    EXPECT_EQ(polynomial[0], 1);
}

TEST(NewPolynom, scalar_minus_polynomial){
    using Polynomial = controlpp::NewPolynom<int, controlpp::Dynamic>;
    const Polynomial polynomial{1, 2, 3};

    auto lvalue_result = 5 - polynomial;
    auto rvalue_result = 5 - Polynomial{1, 2, 3};

    static_assert(std::same_as<decltype(lvalue_result), Polynomial>);
    static_assert(std::same_as<decltype(rvalue_result), Polynomial>);
    for (const auto* result : {&lvalue_result, &rvalue_result}){
        ASSERT_EQ(result->size(), 3U);
        EXPECT_EQ((*result)[0], 4);
        EXPECT_EQ((*result)[1], -2);
        EXPECT_EQ((*result)[2], -3);
    }
    EXPECT_EQ(polynomial[0], 1);
}

TEST(NewPolynom, polynomial_division_by_scalar){
    using Polynomial = controlpp::NewPolynom<double, controlpp::Dynamic>;
    const Polynomial polynomial{2.0, 4.0, 6.0};

    auto lvalue_result = polynomial / 2.0;
    auto rvalue_result = Polynomial{2.0, 4.0, 6.0} / 2.0;

    static_assert(std::same_as<decltype(lvalue_result), Polynomial>);
    static_assert(std::same_as<decltype(rvalue_result), Polynomial>);
    for (const auto* result : {&lvalue_result, &rvalue_result}){
        ASSERT_EQ(result->size(), 3U);
        EXPECT_DOUBLE_EQ((*result)[0], 1.0);
        EXPECT_DOUBLE_EQ((*result)[1], 2.0);
        EXPECT_DOUBLE_EQ((*result)[2], 3.0);
    }
    EXPECT_DOUBLE_EQ(polynomial[0], 2.0);
}

TEST(NewPolynom, polynomial_division_operator){
    using Polynomial = controlpp::NewPolynom<double, controlpp::Dynamic>;
    const Polynomial dividend{2.0, 3.0, 1.0};
    const Polynomial divisor{1.0, 1.0};
    const Polynomial expected_quotient{2.0, 1.0};

    const Polynomial quotient = dividend / divisor;

    ASSERT_EQ(quotient.order(), expected_quotient.order());
    EXPECT_EQ(quotient, expected_quotient);
}


TEST(NewPolynom, polynomial_remainder_operator){
    using Polynomial = controlpp::NewPolynom<double, controlpp::Dynamic>;
    const Polynomial dividend{2.0, 3.0, 1.0};
    const Polynomial divisor{1.0, 1.0};
    const Polynomial expected_remainder{0.0};

    const Polynomial remainder = dividend % divisor;

    ASSERT_EQ(remainder.order(), expected_remainder.order());
    
    EXPECT_EQ(remainder, expected_remainder);
}
