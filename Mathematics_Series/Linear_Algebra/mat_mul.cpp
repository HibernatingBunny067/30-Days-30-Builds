// Writing matrix multiplication after watching lecture 3 from MIT 18.06

#include <iostream>
#include <string>
#include <vector>
using namespace std; 

void fill(vector<vector<int>> &a, int val){

    for(int i=0;i<a.size();i++){
        for(int j=0;j<a[0].size();j++){
            a[i][j] = val;
        }
    }
}

void mat_mull(
    const vector<vector<int>>& a, 
    const vector<vector<int>>& b, 
    vector<vector<int>>& c){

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

void display_mat(const vector<vector<int>> mat, string name = ""){

    if(name != ""){
        cout << "Matrix "<< name << ": " << "\n";
    }

    size_t r = mat.size();
    size_t c = mat[0].size();

    for(int i=0;i<r;i++){
        for(size_t j=0;j<c;j++){
                cout << mat[i][j] << " ";
        }
        cout << "\n";
    }
    cout << endl;
}

int main()
{   

    vector<vector<int>> a(3, vector<int>(3,1));
    vector<vector<int>> b(3, vector<int>(3,1));
    vector<vector<int>> c(3, vector<int>(3,1));
    fill(a,2);
    fill(b,3);
    fill(c,0);


    mat_mull(a,b,c);  

    display_mat(c,"c");

    return 0;
}

