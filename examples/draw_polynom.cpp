
#include <algorithm>
#include <cmath>
#include <iostream>

#include <controlpp/NewPolynom.hpp>

int main(int argc, char** argv){

    if(argc < 2){
        std::cout << "Expected a polynom argument" << std::endl;
        return -1;
    }

    controlpp::NewPolynom<double> p;

    std::size_t parsed = parse(p, argv[1]);
    if(parsed == std::string_view::npos){
        std::cout << "parsing error" << std::endl;
        return -1;
    }

    std::vector<double> x_grid;
    for(double x = -10; x <= 10; x += 1){
        x_grid.push_back(x);
    }

    std::vector<double> y_values;
    y_values.resize(x_grid.size());
    p.eval(y_values.data(), y_values.size(), x_grid.data(), x_grid.size());

    std::cout << "x: ";
    for(const double x : x_grid){
        std::cout << x << ", ";
    }
    std::cout << std::endl;

    std::cout << "y: ";
    for(const double y : y_values){
        std::cout << y << ", ";
    }
    std::cout << std::endl;

    // draw the polynomial to the console using ASCII characters
    constexpr std::size_t plot_width = 21;
    constexpr std::size_t plot_height = 21;

    double y_min = 0.0;
    double y_max = 0.0;
    bool has_finite_value = false;
    for(const double y : y_values){
        if(std::isfinite(y)){
            if(!has_finite_value){
                y_min = y;
                y_max = y;
                has_finite_value = true;
            }else{
                y_min = std::min(y_min, y);
                y_max = std::max(y_max, y);
            }
        }
    }

    if(!has_finite_value){
        std::cout << "Cannot draw: polynomial returned no finite values" << std::endl;
        return -1;
    }

    y_min = std::min(y_min, 0.0);
    y_max = std::max(y_max, 0.0);
    if(y_min == y_max){
        y_min -= 1.0;
        y_max += 1.0;
    }

    char canvas[plot_height][plot_width];
    for(std::size_t row = 0; row < plot_height; ++row){
        for(std::size_t col = 0; col < plot_width; ++col){
            canvas[row][col] = ' ';
        }
    }

    const std::size_t y_axis_col = 10;
    const std::size_t x_axis_row = static_cast<std::size_t>(
        std::round((y_max - 0.0) / (y_max - y_min) * (plot_height - 1))
    );

    for(std::size_t row = 0; row < plot_height; ++row){
        if(row == x_axis_row){
            for(std::size_t col = 0; col < plot_width; ++col){
                canvas[row][col] = '-';
            }
        }
        canvas[row][y_axis_col] = '|';
    }
    canvas[x_axis_row][y_axis_col] = '+';

    for(std::size_t i = 0; i < x_grid.size() && i < plot_width; ++i){
        if(!std::isfinite(y_values[i])){
            continue;
        }

        const std::size_t row = static_cast<std::size_t>(
            std::round((y_max - y_values[i]) / (y_max - y_min) * (plot_height - 1))
        );
        canvas[row][i] = '*';
    }

    std::cout << std::endl;
    std::cout << "Polynomial plot" << std::endl;
    for(std::size_t row = 0; row < plot_height; ++row){
        std::cout << canvas[row][0];
        for(std::size_t col = 1; col < plot_width; ++col){
            std::cout << canvas[row][col];
        }
        std::cout << std::endl;
    }
    std::cout << "-10";
    for(std::size_t i = 1; i < plot_width - 1; ++i){
        std::cout << ' ';
    }
    std::cout << "10" << std::endl;

}