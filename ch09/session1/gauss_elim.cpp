#include <iostream>
#include <iomanip>

using namespace std;

int main() {
  int n = 3;
  cout << fixed << setprecision(2);  

  double **A;
  A    = new double*[n];
  A[0] = new double [n*n];

  for (int i = 1; i < n; i++) {
    A[i] = A[i-1] + n;
  }

  A[0][0] = 2; A[0][1] = -1; A[0][2] = 0;
  A[1][0] = -1; A[1][1] = 2; A[1][2] = -1;
  A[2][0] = 0; A[2][1] = -1; A[2][2] = 2;

  double *b;
  b = new double [n];

  b[0] = 1; b[1] = 2; b[2] = 1;

  double *x;
  x = new double [n];

  // now gauss elimination
  double g;
  for (int k = 0; k < n - 1; k++) {     // loop over G matrices
    for (int i = k + 1; i < n; i++) {   // loop over rows
      g = A[i][k] / A[k][k];            // compute g(ik)

      // loop over elements in row that dont become 0
      for (int j = k + 1; j < n; j++) A[i][j] -= g * A[k][j];
      
      A[i][k] = 0.0;   // set new zero
                      // (other zero elements were set already)

      // finally update vector with same transform (fixed row)
      b[i]   -= g * b[k]; 
    }
  }

  // now solve with back-sub
  double tmp;
  for (int i = n - 1; i >= 0; i--) {
    tmp = b[i];
    // this is safe: x[j] is always defined in prev iteration
    for (int j = n - 1; j > i; j--) tmp -= x[j] * A[i][j];
    x[i] = tmp / A[i][i];
  }

  // print out
  for (int i = 0; i < n; i++) {
    cout << setw(10) << right << x[i] << "  ";
  }

  cout << endl;

  delete[] A[0];
  delete[] A;
  delete[] b;
  delete[] x;

  return 0;
}
