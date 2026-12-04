#include <iostream>
#include <fstream>
#include <cmath>

#define NX 32
#define NY 32

#define IBEG 1
#define IEND NX-2
#define JBEG 1
#define JEND NY-2

using namespace std;

double S(double x, double y) {
  return (double)2;
}

double BCphi(double x, double y) {
  double s = S(x, y);
  return exp(- M_PI * x) * sin(- M_PI * y) + 0.25 * s * (x * x + y * y);
}

int main() {
  double xL = 0; double xR = 1;
  double yD = 0; double yU = 1;

  // memory allocation for two solutions
  double **phi0;
  phi0    = new double*[NX];
  phi0[0] = new double[NX * NY];

  double **phi1;
  phi1    = new double*[NX];
  phi1[0] = new double[NX * NY];

  for (int i = 1; i < NX; i++) {
    phi0[i] = phi0[i-1] + NY;
    phi1[i] = phi1[i-1] + NY;
  }

  // definition of grid arrays
  double *x;
  x = new double[NX];
  double dx = fabs(xR-xL) / (NX - 1);   // intervals = points - 1

  double *y;
  y = new double[NY];
  double dy = fabs(yU-yD) / (NY - 1);

  for (int i = 0; i < NX; i++) {
    x[i] = xL + dx * i;
  }

  for (int j = 0; j < NY; j++) {
    y[j] = yD + dy * j;
  }

  // init boundary conditions
  // (it'd be better to set each time the boundary conditions: if we use
  //  the Neumann convention the boundary conditions would change:
  //  the cost of assigning the boundary conditions is small, because 
  //  it increases with N instead of N*N)
  for (int j = 0; j < NY; j++) {
    phi0[0][j]    = BCphi(x[0], y[j]);
    phi0[NX-1][j] = BCphi(x[NX-1], y[j]);
    phi1[0][j]    = BCphi(x[0], y[j]);
    phi1[NX-1][j] = BCphi(x[NX-1], y[j]);
  }

  for (int i = 0; i < NX; i++) {
    phi0[i][0]    = BCphi(x[i], y[0]);
    phi0[i][NY-1] = BCphi(x[i], y[NY-1]);
    phi1[i][0]    = BCphi(x[i], y[0]);
    phi1[i][NY-1] = BCphi(x[i], y[NY-1]);
  }

  // init solutions at first iteration (as zeroes)
  for (int i = IBEG; i <= IEND; i++) {
    for (int j = JBEG; j <= JEND; j++) {
      phi0[i][j] = 0;
    }
  }

  double epsilon;
  double tol = 1e-7;

  double **readphi  = phi0;
  double **writephi = phi1;
  double **tmp      = nullptr;

  int counter = 0;

  do {
    epsilon = 0;
    for (int i = IBEG; i <= IEND; i++) {
      for (int j = JBEG; j <= JEND; j++) {
        writephi[i][j] = 0.25 * (readphi[i+1][j] + readphi[i-1][j] 
                               + readphi[i][j+1] + readphi[i][j-1] 
                               - dx * dy * S(x[i], y[j]));
        // check if correct TODO
        epsilon += fabs(readphi[i+1][j] + readphi[i-1][j] 
                       + readphi[i][j+1] + readphi[i][j-1]
                       - readphi[i][j] * 4
                       - dx * dy * S(x[i], y[j]));
      }
    }
    // switching pointers
    tmp      = readphi;
    readphi  = writephi;
    writephi = tmp;
  } while (epsilon > tol && counter++ < 10000);

  cout << "******** Jacobi method ********" << endl;
  cout << "iterations = " << counter << endl;
  cout << "epsilon    = " << epsilon << endl;

  delete[] phi0[0];
  delete[] phi0;
  delete[] phi1[0];
  delete[] phi1;
  delete[] x;
  delete[] y;

  return 0;
}
