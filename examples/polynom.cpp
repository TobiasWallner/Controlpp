#include <iostream>

#include <controlpp/new_Polynom.hpp>

int main(){

    controlpp::NewPolynom p{1, 2, 3, 4};
    std::cout << p << std::endl;

    std::cout << controlpp::NewPolynom{-1, 2, -3, 4} << std::endl;
    std::cout << controlpp::NewPolynom{0, 2, -3, 4} << std::endl;
    std::cout << controlpp::NewPolynom{1, -2, 3, -4} << std::endl;
    std::cout << controlpp::NewPolynom{0, -2, 3, -4} << std::endl;

    std::string_view str = "x^2 + 1 + 3*x^4 + 2x^2";
    auto r = controlpp::parse(str, p, "x");
    std::cout << "parse result: " << r << std::endl;
    std::cout << "parsed polynom: " << p << std::endl;

}
