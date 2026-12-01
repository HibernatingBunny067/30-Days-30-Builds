// Writing matrix multiplication after watching lecture 3 from MIT 18.06
#include "matrix_utils.hpp"
#include <iostream>
#include <string>
#include <vector>
using namespace std; 

void fill(vector<vector<double>> &a, double val){

    for(int i=0;i<a.size();i++){
        for(int j=0;j<a[0].size();j++){
            a[i][j] = val;
        }
    }
}

void mat_mull(
    const vector<vector<double>>& a, 
    const vector<vector<double>>& b, 
    vector<vector<double>>& c){

        size_t rows = a.size();
        size_t inner = b.size();
        size_t cols = b[0].size();

        for(size_t i=0;i <rows;i++){
            for(size_t j=0;j<cols;j++){
                for(size_t k=0;k<inner;k++){
                    c[i][j] += a[i][k] + b[k][j];
                }
            }
        }
    }

int main()
{   

    vector<vector<double>> a(3, vector<double>(3,1));
    vector<vector<double>> b(3, vector<double>(3,1));
    vector<vector<double>> c(3, vector<double>(3,1));
    fill(a,2);
    fill(b,3);
    fill(c,0);


    mat_mull(a,b,c);  

    display_mat(c,"c");

    return 0;
}

