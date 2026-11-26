#include <iostream>
#include <iomanip>

using namespace std;

void MatrixProd(double**, double**, double**, int, int);

int main() {
  cout << fixed << setprecision(2);

  // native c++: the beginner way!
  const int nrow = 3;
  const int ncol = 3;

  double **A0;
  A0 = new double*[nrow];  
  A0[0] = new double [ncol*ncol];   
  for (int i = 1; i < nrow; i++) {
    A0[i] = A0[i-1] + ncol;
  }

  A0[0][0] = 1; A0[0][1] = 2; A0[0][2] = -1;
  A0[1][0] = 2; A0[1][1] = 3; A0[1][2] = 4;
  A0[2][0] = 0; A0[2][1] = -1; A0[2][2] = 2;

  double **A2;
  A2 = new double*[nrow];  
  A2[0] = new double [ncol*ncol];   
  for (int i = 1; i < nrow; i++) {
    A2[i] = A2[i-1] + ncol;
  }

  double **A1;
  A1 = new double*[nrow];  
  A1[0] = new double [ncol*ncol];   
  for (int i = 1; i < nrow; i++) {
    A1[i] = A1[i-1] + ncol;
  }

  double **G1;
  G1 = new double*[nrow];  
  G1[0] = new double [ncol*ncol];   
  for (int i = 1; i < nrow; i++) {
    G1[i] = G1[i-1] + ncol;
  }

  G1[0][0] = 1; G1[0][1] = 0; G1[0][2] = 0;
  G1[1][0] = -2; G1[1][1] = 1; G1[1][2] = 0;
  G1[2][0] = 0; G1[2][1] = 0; G1[2][2] = 1;

  double **G2;
  G2 = new double*[nrow];  
  G2[0] = new double [ncol*ncol];   
  for (int i = 1; i < nrow; i++) {
    G2[i] = G2[i-1] + ncol;
  }

  G2[0][0] = 1; G2[0][1] = 0; G2[0][2] = 0;
  G2[1][0] = 0; G2[1][1] = 1; G2[1][2] = 0;
  G2[2][0] = 0; G2[2][1] = -1; G2[2][2] = 1;

  MatrixProd(G1, A0, A1, nrow, ncol);
  MatrixProd(G2, A1, A2, nrow, ncol);

  for (int i = 0; i < nrow; i++) {
    for (int j = 0; j < ncol; j++) {
      cout << setw(10) << right << A2[i][j] << "  ";
    }
    cout << endl;
  }

  delete[] A0[0];
  delete[] A0;
  delete[] A1[0];
  delete[] A1;
  delete[] A2[0];
  delete[] A2;
  delete[] G1[0];
  delete[] G1;
  delete[] G2[0];
  delete[] G2;

  return 0;
}

void MatrixProd(double** A, double** B, double** out, 
                  int nrow, int ncol) {
  for (int i = 0; i < nrow; i++) {
    for (int j = 0; j < ncol; j++) {
      out[i][j] = A[i][j] * B[j][i];
    }
  }
}
