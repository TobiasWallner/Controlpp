#include <iostream>

#include <controlpp/new_Polynom.hpp>

int main(){

    using namespace controlpp;

    {
        NewPolynom<double, Static{4}> p;
        std::cout << "NewPolynom<double, Static{4}>" << std::endl;
        std::cout << "p.size(): " << p.size() << std::endl;
        std::cout << "p.capacity(): " << p.capacity() << std::endl;
    }

    {
        NewPolynom<double, 4> p;
        std::cout << "NewPolynom<double, 4>" << std::endl;
        std::cout << "p.size(): " << p.size() << std::endl;
        std::cout << "p.capacity(): " << p.capacity() << std::endl;
    }

    {
        NewPolynom<double, Bounded{4}> p;
        std::cout << "NewPolynom<double, Bounded{4}>" << std::endl;
        std::cout << "p.size(): " << p.size() << std::endl;
        std::cout << "p.capacity(): " << p.capacity() << std::endl;
    }

    {
        NewPolynom<double, Dynamic> p;
        std::cout << "NewPolynom<double, Dynamic>" << std::endl;
        std::cout << "p.size(): " << p.size() << std::endl;
        std::cout << "p.capacity(): " << p.capacity() << std::endl;
    }
}
