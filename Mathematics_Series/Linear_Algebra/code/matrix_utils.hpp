#pragma once
#include <iostream>
#include <string>
#include <vector>
#include <random>

using namespace std;

inline void display_mat(
    const std::vector<std::vector<double>>& mat,
    const std::string& name = ""
){
    if(!name.empty())
        std::cout << "Matrix " << name << ":\n";

    for(const auto& row: mat){
        for(double value: row){
            std::cout << value << " ";
        }

        std::cout << "\n";
    }

    std::cout << "\n";
}


inline void get_random_2D_matrix(vector<vector<double>>& mat){

    random_device rd;

    mt19937 gen(rd());

    uniform_real_distribution<double> dist(0.0,1.0);

    size_t r = mat.size();
    size_t c = mat[0].size();

    for(int i=0;i < r;i++)
        for(int j=0;j<c;j++)
            mat[i][j] = dist(gen);

}