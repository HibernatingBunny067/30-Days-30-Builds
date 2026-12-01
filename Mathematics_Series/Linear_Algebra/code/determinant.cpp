#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;


double det(const vector<vector<double>>& mat){
    const size_t n = mat.size();

    if(n == 0){
        throw invalid_argument("The matrix must not be empty.");
    }

    for(const auto& row : mat){
        if(row.size() != n){
            throw invalid_argument("The matrix must be square.");
        }
    }

    if(n == 1) return mat[0][0];
    if(n == 2) return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0];

    double result = 0.0;
    for(size_t col = 0; col < n; ++col){
        vector<vector<double>> minor(n - 1, vector<double>(n - 1));
        for(size_t row = 1; row < n; ++row){
            size_t minor_col = 0;
            for(size_t current_col = 0; current_col < n; ++current_col){
                if(current_col == col) continue;
                minor[row - 1][minor_col++] = mat[row][current_col];
            }
        }

        const double sign = (col % 2 == 0) ? 1.0 : -1.0;
        result += sign * mat[0][col] * det(minor);
    }

    return result;
}

int main(){
    const vector<vector<double>> matrix = {
        {1, 2, 3, 3},
        {0, 4, 5, 3},
        {1, 0, 6, 3},
        {1, 0, 6, -3},
    };

    cout << "Determinant: " << det(matrix) << endl;
    return 0;
}