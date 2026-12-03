#include <iostream>
#include <cmath>

using namespace std;

void TriDiag(double **, double *, double *, int);

int main() {
  int N = 5;

  double **A;
  A    = new double*[N];
  A[0] = new double [N*N];

  for (int i = 1; i < N; i++) {
    A[i] = A[i-1] + N;
  }

  double *b;
  b = new double [N];

  double *sol;
  sol = new double [N];

  A[0][0] = 2; A[0][1] = 1; A[0][2] = 0; A[0][3] = 0; A[0][4] = 0;
  A[1][0] = 1; A[1][1] = 2; A[1][2] = 1; A[1][3] = 0; A[1][4] = 0;
  A[2][0] = 0; A[2][1] = 1; A[2][2] = 2; A[2][3] = 1; A[2][4] = 0;
  A[3][0] = 0; A[3][1] = 0; A[3][2] = 1; A[3][3] = 2; A[3][4] = 1;
  A[4][0] = 0; A[4][1] = 0; A[4][2] = 0; A[4][3] = 1; A[4][4] = 2;

  b[0] = 1; b[1] = 0; b[2] = 3; b[3] = 1; b[4] = 0;

  TriDiag(A, b, sol, N);

  cout << sol[0] << endl;
  cout << sol[1] << endl;
  cout << sol[2] << endl;
  cout << sol[3] << endl;
  cout << sol[4] << endl;

  delete[] A[0];
  delete[] A;
  delete[] b;
  delete[] sol;

  return 0;
}

// let's start by being inefficient
void TriDiag(double **A, double *b, double *sol, int N) {
  double *h = new double [N - 1];     // = matrix entries above diag
  double *p = new double [N];         // = vector entries

  // first we apply the triadiag algorithm
  // (we separate the first pathological cases)

  h[0] = A[0][1] / A[0][0];     // h1 = c1 / b1
  p[0] = b[0]    / A[0][0];     // p1 = r1 / b1

  double aa, bb, cc, rr;
  for (int row = 1; row < N - 1; row++) {
    aa = A[row][row-1];
    bb = A[row][row];
    cc = A[row][row+1];
    rr = b[row];

    h[row] = cc                   / (bb - aa * h[row-1]);
    p[row] = (rr - aa * p[row-1]) / (bb - aa * h[row-1]);
  }

  // (last case because p is longer than h)
  p[N-1] = (b[N-1] - A[N-1][N-2] * p[N-2]) /
             (A[N-1][N-1] - A[N-1][N-2] * h[N-2]);

  // then we use backsub (also separating the first pathological case)

  sol[N-1] = p[N-1];
  for (int i = N - 2; i >= 0; i--) {
    sol[i] = p[i] - h[i] * sol[i+1];
  }

  delete[] p;
  delete[] h;
}
