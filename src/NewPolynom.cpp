#include <controlpp/new_Polynom.hpp>

namespace controlpp
{
    std::size_t polynom_order(std::string_view str, std::string_view var)
    {
        if(var.empty())
        {
            return 0;
        }

        std::size_t order = 0;
        std::size_t pos = 0;
        bool first_term = true;
        PolynomialTerm term;
        while(parse_polynomial_term(str, var, pos, first_term, term))
        {
            if(term.power > order)
            {
                order = term.power;
            }
            pos = term.end;
            first_term = false;
        }

        return order;
    }


        bool is_space(char character) noexcept
        {
            return character == ' ' || character == '\t' ||
                   character == '\n' || character == '\v' ||
                   character == '\r' || character == '\f';
        }

        void skip_polynomial_spaces(
            std::string_view str,
            std::size_t& pos) noexcept
        {
            while(pos < str.size() && is_space(str[pos]))
            {
                ++pos;
            }
        }

        bool parse_polynomial_number(
            std::string_view str,
            std::size_t pos,
            long double& value,
            std::size_t& end) noexcept
        {
            if(pos == str.size() || str[pos] == '+' || str[pos] == '-')
            {
                return false;
            }

            const char* first = str.data() + pos;
            const char* last = str.data() + str.size();
            const auto result = std::from_chars(
                first, last, value, std::chars_format::general);
            if(result.ec != std::errc{} || result.ptr == first)
            {
                return false;
            }

            end = static_cast<std::size_t>(result.ptr - str.data());
            return true;
        }

        bool parse_polynomial_term(
            std::string_view str,
            std::string_view var,
            std::size_t pos,
            bool first_term,
            PolynomialTerm& term)
        {
            skip_polynomial_spaces(str, pos);
            if(pos == str.size())
            {
                return false;
            }

            int sign = 1;
            if(str[pos] == '+' || str[pos] == '-')
            {
                sign = str[pos] == '-' ? -1 : 1;
                ++pos;
                skip_polynomial_spaces(str, pos);
            }
            else if(!first_term)
            {
                return false;
            }

            long double coefficient = 1.0L;
            std::size_t number_end = pos;
            const bool has_number =
                parse_polynomial_number(str, pos, coefficient, number_end);
            if(has_number)
            {
                pos = number_end;
            }

            skip_polynomial_spaces(str, pos);
            bool has_multiplication = false;
            if(has_number && pos < str.size() && str[pos] == '*')
            {
                has_multiplication = true;
                ++pos;
                skip_polynomial_spaces(str, pos);
            }

            const bool has_variable =
                !var.empty() && var.size() <= str.size() - pos &&
                str.substr(pos, var.size()) == var;

            std::size_t power = 0;
            std::size_t term_end = pos;
            if(has_variable)
            {
                pos += var.size();
                term_end = pos;

                std::size_t exponent_pos = pos;
                skip_polynomial_spaces(str, exponent_pos);
                if(exponent_pos < str.size() && str[exponent_pos] == '^')
                {
                    ++exponent_pos;
                    skip_polynomial_spaces(str, exponent_pos);
                    if(exponent_pos < str.size() && str[exponent_pos] == '+')
                    {
                        ++exponent_pos;
                    }
                    else if(exponent_pos < str.size() &&
                            str[exponent_pos] == '-')
                    {
                        return false;
                    }

                    const char* first = str.data() + exponent_pos;
                    const char* last = str.data() + str.size();
                    std::size_t parsed_power = 0;
                    const auto exponent_result =
                        std::from_chars(first, last, parsed_power);
                    if(exponent_result.ec != std::errc{} ||
                       exponent_result.ptr == first)
                    {
                        return false;
                    }

                    power = parsed_power;
                    term_end = static_cast<std::size_t>(
                        exponent_result.ptr - str.data());
                }
                else
                {
                    power = 1;
                }
            }
            else if(!has_number || has_multiplication)
            {
                return false;
            }
            else
            {
                term_end = number_end;
            }

            term.coefficient =
                static_cast<long double>(sign) * coefficient;
            term.power = power;
            term.end = term_end;
            return true;
        }

}
