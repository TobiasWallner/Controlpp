#include <iostream>

#include <controlpp/new_Polynom.hpp>

int main(){

    controlpp::NewPolynom p{1, 2, 3, 4};
    std::cout << p << std::endl;

    std::cout << controlpp::NewPolynom{-1, 2, -3, 4} << std::endl;
    std::cout << controlpp::NewPolynom{0, 2, -3, 4} << std::endl;
    std::cout << controlpp::NewPolynom{1, -2, 3, -4} << std::endl;
    std::cout << controlpp::NewPolynom{0, -2, 3, -4} << std::endl;

}
