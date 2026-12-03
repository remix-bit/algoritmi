#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;

void SwapRows(double**, double*, int, int , int);

int main() {
  int n = 4;
  cout << fixed << setprecision(2);  

  double **A;
  A    = new double*[n];

  double *data;  // this is the old A[0]
  data = new double [n*n];

  // we redefined this loop
  for (int i = 0; i < n; i++) {
    A[i] = data + (i * n);
  }

  // if we dont implement pivoting we get a division by zero
  A[0][0] = 1; A[0][1] = 2; A[0][2] = 1; A[0][3] = -1;
  A[1][0] = 3; A[1][1] = 6; A[1][2] = 4; A[1][3] = 4;
  A[2][0] = 4; A[2][1] = 4; A[2][2] = 3; A[2][3] = 4;
  A[3][0] = 2; A[3][1] = 0; A[3][2] = 1; A[3][3] = 5;

  double *b;
  b = new double [n];

  b[0] = 5; b[1] = 16; b[2] = 22; b[3] = 15;

  double *x;
  x = new double [n];

  // now gauss elimination
  double g, tmp1, Amax;
  for (int k = 0; k < n - 1; k++) {     // loop over G matrices
    // here partial pivoting
    
    Amax = fabs(A[k][k]);
    int jmax = k;
    for (int j = k+1; j < n; j++) {
      tmp1 = fabs(A[j][k]);
      if (tmp1 > Amax) {
        jmax = j;
        Amax = tmp1;
      }
    }
    if (k != jmax) SwapRows(A, b, k, jmax, n);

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

  delete[] data;
  delete[] A;
  delete[] b;
  delete[] x;

  return 0;
}


void SwapRows(double **A, double *b, int row1, int row2, int size) {
  double tmp;    // = temporay double to store values 

  // switch rows in A matrix
  for (int col = 0; col < size; col++) {
    tmp = A[row1][col];
    A[row1][col] = A[row2][col];
    A[row2][col] = tmp;
  }

  // switch rows in b vector
  tmp = b[row1];
  b[row1] = b[row2];
  b[row2] = tmp;
}
