#include "matrix_utils.hpp"
#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;


void invertMatrix(const vector<vector<double>>& A, vector<vector<double>>& A_inv){
    int n = A.size(); //assuming the matrix is square.

    if(n==0 || A[0].size() != n){
        cout << "Matrix should not be empty." << endl;
        return;
    }

    //create augmented matrix
    vector<vector<double>> aug(n, vector<double>(2*n, 0.0));
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){
            aug[i][j] = A[i][j];
        }
        aug[i][n+i] = 1.0;
    }

    //Gauss-Jordan with pivot

    for(int col=0;col < n;col++){
        int pivotRow = col;

        for(int row = col+1; row < n;row++){
            if(abs(aug[row][col]) > abs(aug[row][pivotRow]))
                pivotRow = row;
        }

        if(abs(aug[pivotRow][col]) < 1e-12){
            cout << "Matrix is singular" << endl;
            return;
        }

        double pivotVal = aug[col][col];
        for(int j=0;j<2*n;j++){
            aug[col][j] = aug[col][j] / pivotVal;
        }
        
        for (int row = 0; row < n; ++row) {
            if (row != col) {
                double factor = aug[row][col];
                for (int j = 0; j < 2 * n; ++j) {
                    aug[row][j] -= factor * aug[col][j];
                }
            }
        }
    }

    // vector<vector<double>> inv(n, std::vector<double>(n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A_inv[i][j] = aug[i][n + j];
        }
    }
}

int main(){

    vector<vector<double>> A = {
        {2, 1, 1},
        {1, 3, 2},
        {1, 0, 0}
    };

    vector<vector<double>> A_inv(3,vector<double>(3));

    invertMatrix(A,A_inv);

    display_mat(A_inv,"A_inv");


    return 0;
}