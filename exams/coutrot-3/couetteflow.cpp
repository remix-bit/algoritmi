#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

using namespace std;

double RHS(double x) {
  return 1;
}

void TriDiag(double *, double*, double *, double *, double*, int);

int main() {
  ofstream fdata;
  fdata.open("couetteflow.dat");

  int Npt  = 201;       // = number of points
  int Nint = Npt -1;     // = number of intervals
  int Ninc = Npt - 2;    // = number of unknowns

  double ri = 1;  double ui = 0;
  double rf = 10; double uf = 0.6;
  double h  = fabs(rf-ri) / Nint;
  
  double a[Npt], b[Npt], c[Npt], v[Npt];
  double r[Npt];
  double u[Npt];   // = sol

  u[0] = ui; u[Npt-1] = uf;

  for (int i = 0; i < Npt; i++) {
    r[i] = ri + i * h;
    a[i] = 1.0 - 0.5 * h / r[i]; 
    b[i] = -2.0 - h * h / (r[i] * r[i]); 
    c[i] = 1.0 + 0.5 * h / r[i];
    v[i] = 0; 
  }

  v[1]     -= ui;
  v[Npt-2] -= uf;
  

  TriDiag(a + 1, b + 1, c + 1, v + 1, u + 1, Ninc);

  for (int i = 0; i < Npt; i++) {
    fdata << r[i] << "  " << u[i] << endl;
  }
  
  fdata.close();

  return 0;
}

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


