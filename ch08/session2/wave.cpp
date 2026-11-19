#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include "../../libs/root_finders.h"
#include "../../libs/ode_solvers.h"

using namespace std;

double g_k;  // global definition of k 

// we could have avoided using a global variable by treating k
// as another variable that satisfies the equation dk/dx = 0.
// every time we used g_k, we could have subbed it by saying Y[2] = k

void dYdt(double, double*, double*);
double Residual(double);

int main() {
  double xs = 0;   // = start point
  double xe = 1;   // = end point

       g_k = 1;    // = initial guess for eigenvalue
  double s = 1;    // = guess for first derivative 
                   //   (does not matter)

  int N     = 100;
  double dx = fabs(xe - xs) / N;
  const int neq = 2;

  ofstream fdata;
  fdata.open("wave.dat");
  fdata << setiosflags(ios_base::scientific) << setprecision(6);
  cout << setiosflags(ios_base::scientific) << setprecision(6);

  // looping over different values of k, to see what sticks!
  for (int j = 1; j < 6; j++) {
    g_k = (double)j;
    double Y[2] = {xs, s};
    double x = xs;

    fdata << x << "  " << Y[0] << "  " << Y[1] << endl;

    for (int i = 0; i < N; i++) {
      RK4Step(x, Y, dYdt, dx, neq);
      x += dx;
      fdata << x << "  " << Y[0] << "  " << Y[1] << endl;
    }

    fdata << endl << endl;
  }

  fdata.close();

  // now we want to actually look for the correct eigenvalues!

  double A    = 0;
  double B    = 20;
  double xtol = 1e-7;
  double ytol = -1;
  double eigenk;

  const int n = 20;
  double start[n];
  double end[n];
  int possibleroots;

  Bracket(Residual, A, B, n, start, end, possibleroots);

  for (int j = 0; j < possibleroots; j++) {
    Bisection(Residual, start[j], end[j], xtol, ytol, eigenk);
    cout << "eigenk for bracket " << j + 1 << " = " 
         << eigenk << " = " << eigenk / M_PI << " * pi" << endl;
  }

  return 0;
}

// problem dependent equation we want to solve (RHS)
void dYdt(double x, double *Y, double *R) {
  double phi    = Y[0];
  double derphi = Y[1];

  R[0] = derphi;
  R[1] = - g_k * g_k * phi;
}

// returns value of phi(1) 
// (we will apply bisection to this function to find the correct eigenvalue)
double Residual(double k) {
  double xs = 0;   // = start point
  double xe = 1;   // = end point

  double s = 1;    // = guess for first derivative 
                   //   (does not matter)

  int N     = 1000;
  double dx = fabs(xe - xs) / N;
  const int neq = 2;

  double Y[2] = {xs, s};
          g_k = k;
  double x = xs;

  for (int i = 0; i < N; i++) {
      RK4Step(x, Y, dYdt, dx, neq);
      x += dx;
    }

  // the end value should be 0 (so we dont have to subtract anything)
  return Y[0];
}
