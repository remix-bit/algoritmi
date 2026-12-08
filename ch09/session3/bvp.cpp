#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

using namespace std;

double RHS(double x) {
  return 1;
}

void TrueTriDiag(double *, double*, double *, double *, double*, int);
void TriDiag(double **, double *, double *, int);

// he just uses pointer algebra: define the arrays from 1 to n-1,
// and then pass to TrueTriDiag a+1, b+1, c+1, with lenght n-2.

int main() {
  ofstream fdata;
  fdata.open("bvp.dat");

  int Npt  = 32;         // = number of points
  int Nint = Npt -1;     // = number of intervals
  int Ninc = Npt - 2;    // = number of unknowns

  double xi = 0; double yi = 1;
  double xf = 1; double yf = 0.9;
  double h  = fabs(xf-xi) / Nint;
  double x = xi;
  
  double **A;
  A    = new double*[Ninc];
  A[0] = new double [Ninc*Ninc];

  for (int i = 1; i < Ninc; i++) {
    A[i] = A[i-1] + Ninc;
  }

  double *b;
  b = new double [Ninc];

  double *sol;
  sol = new double [Ninc];

  // setting pathological cases

  A[0][0]           = -2; A[0][1]           = 1;
  A[Ninc-1][Ninc-2] = 1;  A[Ninc-1][Ninc-1] = -2;

  b[0]      = (h*h) * RHS(xi) - yi;
  b[Ninc-1] = (h*h) * RHS(xf) - yf; 

  for (int row = 1; row < Ninc - 1; row++) {
    x = xi + row * h;
    A[row][row-1] =  1;
    A[row][row]   = -2;
    A[row][row+1] =  1;

    b[row] = (h * h) * RHS(x);
  }

  TriDiag(A, b, sol, Ninc);

  x = xi;
  
  fdata << x << "  " << yi << endl;

  for (int i = 0; i < Ninc; i++) {
    x = xi + (i+1) * h;
    fdata << x << "  " << sol[i] << endl;
  }

  fdata << xf << "  " << yf << endl;
  
  fdata.close();

  delete[] A[0];
  delete[] A;
  delete[] b;
  delete[] sol;

  return 0;
}

// this should be reworked by storing only a, b, c 
// there's no need to consider an entire matrix!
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


// this is the correct way to do it
// TODO: check that this is actually correct)
void TrueTriDiag(double *a, double *b, double *c, 
                 double *v, double *sol, int N) {
  double *h = new double [N - 1];     // = matrix entries above diag
  double *p = new double [N];         // = vector entries

  // first we apply the triadiag algorithm
  // (we separate the first pathological cases)

  h[0] = c[0] / b[0];     // h1 = c1 / b1
  p[0] = v[0] / b[0];     // p1 = r1 / b1

  double den;
  for (int row = 1; row < N - 1; row++) {
    den = b[row] - a[row] * h[row-1];
    h[row] = c[row] / den;
    p[row] = (v[row] - a[row] * p[row-1]) / den;
  }

  // (last case because p is longer than h)
  p[N-1] = (v[N-1] - a[N-1] * p[N-2]) /
             (b[N-1] - a[N-1] * h[N-2]);

  // then we use backsub (also separating the first pathological case)

  sol[N-1] = p[N-1];
  for (int i = N - 2; i >= 0; i--) {
    sol[i] = p[i] - h[i] * sol[i+1];
  }

  delete[] p;
  delete[] h;
}


