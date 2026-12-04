#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

using namespace std;

double RHS(double x) {
  return 1;
}

void TriDiag(double *, double*, double *, double *, double*, int);

// he just uses pointer algebra: define the arrays from 1 to n-1,
// and then pass to TrueTriDiag a+1, b+1, c+1, with lenght n-2.

int main() {
  ofstream fdata;
  fdata.open("altbvp.dat");

  int Npt  = 32;         // = number of points
  int Nint = Npt -1;     // = number of intervals
  int Ninc = Npt - 2;    // = number of unknowns

  double xi = 0; double yi = 0;
  double xf = 1; double yf = 1;
  double h  = fabs(xf-xi) / Nint;
  
  // everything has length Npt, then we fix what we need later
  double a[Npt], b[Npt], c[Npt], v[Npt];
  double x[Npt];
  double y[Npt];   // = sol

  y[0] = yi; y[Npt-1] = yf;

  for (int i = 0; i < Npt; i++) {
    x[i] = xi + i * h;
    a[i] = 1; b[i] = - 2; c[i] = 1;
    v[i] = h * h * RHS(x[i]);
  }

  v[1]     -= yi;
  v[Npt-2] -= yf;

  TriDiag(a + 1, b + 1, c + 1, v + 1, y + 1, Ninc);

  for (int i = 0; i < Npt; i++) {
    fdata << x[i] << "  " << y[i] << endl;
  }
  
  fdata.close();

  return 0;
}

// TODO: check that this is actually correct)
void TriDiag(double *a, double *b, double *c, 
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
  p[N-1] = (v[N-1] - a[N-2] * p[N-2]) /
             (b[N-1] - a[N-2] * h[N-2]);

  // then we use backsub (also separating the first pathological case)

  sol[N-1] = p[N-1];
  for (int i = N - 2; i >= 0; i--) {
    sol[i] = p[i] - h[i] * sol[i+1];
  }

  delete[] p;
  delete[] h;
}
