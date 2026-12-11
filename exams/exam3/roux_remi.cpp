// Name: Rémi Roux
// Date: 11 December 2026
//
// Code output:
// ******************************************************************
// vx0  = 4.204464e+00
// vy0  = 2.810149e+01
// maxy = 3.163992e+01
// ******************************************************************
#include <iostream>
//#include <fstream>
#include <iomanip>
#include <cmath>

#define NSTEPS 100  // = number of steps in integration

// constants in ODEs
#define GRAV  9.81
#define KAPPA 0.25

using namespace std;

void TriDiag(double *, double*, double *, double *, double*, int);

int main() {
  cout << setiosflags(ios_base::scientific) << setprecision(6);

  const int Npt  = (NSTEPS) + 1;        // = number of points
  int       Nint = Npt - 1;             // = number of intervals
  int       Ninc = Npt - 2;             // = number of unknowns

  // definition of boundary conditions
  double tL = 0; double tR =  5;
  double xL = 0; double xR = 12;
  double yL = 4; double yR =  0;

  double h  = fabs(tR - tL) / Nint;   // = time step

  // **********************************************
  //           first diff eq: x
  // **********************************************
    
  // a, b, c = entries in tridiagonal matrix M
  // v       = vector in M T = v
  double a[Npt], b[Npt], c[Npt], v[Npt];
  double T[Npt];      // = indep variable
  double solX[Npt];   // = sol vector

  solX[0] = xL; solX[Npt-1] = xR;

  // init of entries in vectors/matrix for tridiag solution
  for (int i = 0; i < Npt; i++) {
    T[i] = tL + i * h;
    a[i] = 1.0 - (KAPPA) * h * 0.5;
    b[i] = -2.0; 
    c[i] = 1.0 + (KAPPA) * h * 0.5;
    v[i] = 0; 
  }

  // subtract boundary conditions (appropriately rescaled)
  v[1]     -= a[1]     * xL;
  v[Npt-2] -= c[Npt-2] * xR;
  
  // solve finite difference system, then write to file solution
  TriDiag(a + 1, b + 1, c + 1, v + 1, solX + 1, Ninc);

  // **********************************************
  //           second diff eq: y
  // **********************************************

  double solY[Npt];   // = sol vector

  solY[0] = yL; solY[Npt-1] = yR;

  // init of entries in vectors/matrix for tridiag solution
  // (here T, a, b, c have already been inited correctly)
  for (int i = 0; i < Npt; i++) {
    //T[i] = tL + i * h;
    //a[i] = 1.0 - (KAPPA) * h * 0.5;
    //b[i] = -2.0; 
    //c[i] = 1.0 + (KAPPA) * h * 0.5;
    v[i] = - h * h * (GRAV);   // just the forcing term needs to be updated
  }

  // subtract boundary conditions (appropriately rescaled)
  v[1]     -= a[1]     * yL;
  v[Npt-2] -= c[Npt-2] * yR;
  
  // solve finite difference system
  TriDiag(a + 1, b + 1, c + 1, v + 1, solY + 1, Ninc);


  // write values to file (not needed)
  //ofstream fdata;
  //fdata.open("problem.dat");
  //fdata << setiosflags(ios_base::scientific) << setprecision(8);

  //for (int i = 0; i < Npt; i++) {
  //  fdata << T[i] << "  " << solX[i] << "  " << solY[i] << endl;
  //}

  //fdata.close();

  // **********************************************
  //         solving for init vels and max h
  // **********************************************

  double vxi, vyi;

  // second order one-sided approximation:
  //    dx/dt = (-3*x0 + 4*x1 - x2) / (2h)
  vxi = (- solX[2] + solX[1] * 4.0 - solX[0] * 3.0) * 0.5 / h;
  vyi = (- solY[2] + solY[1] * 4.0 - solY[0] * 3.0) * 0.5 / h;

  cout << "vx0  = " << vxi << endl;
  cout << "vy0  = " << vyi << endl;

  double maxy = solY[0];
  for (int i = 1; i < Npt; i++) {
    if (solY[i] > maxy)   maxy = solY[i]; 
  }

  cout << "maxy = " << maxy << endl;

  return 0;
}

// LIBRARY FUNCTIONS

void TriDiag(double *a, double *b, double *c, 
                 double *v, double *sol, int N) {
  double *h = new double [N - 1];     // = matrix entries above diag
  double *p = new double [N];         // = vector entries

  // first we apply the tridiag algorithm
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
