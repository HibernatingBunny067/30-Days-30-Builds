#include "matrix_utils.hpp"
#include <vector>
#include <cmath>
#include <stdexcept>

using namespace std;

void LU(const vector<vector<double>>& A,
    vector<vector<double>>& L,
    vector<vector<double>>& U){


    // L is basically an Identity matrix 
    size_t n = A.size();

    for(int i=0;i<n;i++){
        for(int k=i;k<n;k++){
            double sum = 0.0;
            for(int j=0;j<i;j++){
                sum+= (L[i][j]*U[j][k]);
            }
            U[i][k] = A[i][k] - sum;
        }

        if(abs(U[i][i]) < 1e-9)
            throw invalid_argument("Matrix is singular");
        

        for(int k=i;k<n;k++){
            if(i==k){
                L[i][k] = 1.0;
            }
            else{
                double sum = 0.0;
                for(int j=0;j<i;j++){
                    sum += L[k][j]*U[j][i];
                }
                L[k][i] = (A[k][i]-sum)/U[i][i];
            }
        }
    }
    


}

int main(){

    vector<vector<double>> mat = {
        {2,1},
        {3,7}
    };

    vector<vector<double>> L(2,vector<double>(2,0.0));
    vector<vector<double>> U(2,vector<double>(2,0.0));

    LU(mat,L,U);

    display_mat(mat, "A");
    display_mat(L, "L");
    display_mat(U, "U");

    return 0;
}