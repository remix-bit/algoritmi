#include <iostream>
#include <iomanip>

using namespace std;

void MatrixVec(double**, double*, double*, int, int);

int main() {
  cout << fixed << setprecision(2);

  // native c++: the beginner way!
  const int nrow = 4;
  const int ncol = 4;
  double A[nrow][ncol] = { { 1,  2,  3,  4}, 
                     { 5,  6,  7,  8}, 
                     { 9, 10, 11, 12},
                     {13, 14, 15, 16}};

  for (int i = 0; i < nrow; i++) {
    for (int j = 0; j < ncol; j++) {
      cout << setw(10) << right << A[i][j] << "  ";
    }
    cout << endl;
  }

  cout << endl << endl;

  // here nrow and ncol need not be predetermined
  double **B;                 // define the total pointer
  // alloc memory for pointer to double pointers
  B = new double*[nrow];  
  // alloc memory for (first) pointer to doubles
  B[0] = new double [ncol*ncol];   

  for (int i = 1; i < nrow; i++) {
    B[i] = B[i-1] + ncol;   // define pointer to next row 
                            // (memory has already been allocated)
  }

  for (int i = 0; i < nrow; i++) {
    for (int j = 0; j < ncol; j++) {
      B[i][j] = A[j][i];    // dependent on nrow = ncol
      cout << setw(10) << right << B[i][j] << "  ";
    }
    cout << endl;
  }

  // now we implement matrix multiplication with vector

  double *invec;
  invec = new double [ncol];
  invec[0] = 1; invec[1] = 0; invec[2] = 0; invec[3] = 0;

  double *outvec;
  outvec = new double [ncol];
  MatrixVec(B, invec, outvec, nrow, ncol);

  for (int i = 0; i < ncol; i++) {
    cout << outvec[i] << endl;
  }

  // we need to free our memory (at the end)
  delete[] B[0];
  delete[] B;
  delete[] invec;
  delete[] outvec;

  return 0;
}

void MatrixVec(double** M, double* vec, double* out, 
                  int nrow, int ncol) {
  for (int i = 0; i < nrow; i++) {
    out[i] = 0;
    for (int j = 0; j < ncol; j++) {
      out[i] += M[i][j] * vec[j];
    }
  }
}
