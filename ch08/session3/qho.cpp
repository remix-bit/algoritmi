#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include "../../libs/root_finders.h"
#include "../../libs/ode_solvers.h"

using namespace std;

void dYdt(double, double*, double*);
double Residual(double);

double ground(double x) {
  return exp(-x*x*0.5) * M_PI / sqrt(fabs(x));
}

double derground(double x) {
  return - ground(x) * x * (x * x * 2.0 + 1.0) * 0.5 / (x * x);
}

// it would be best not to use a different density of points on the left
// and on the right: fix the total number of points, and subdivide them
// into two non-equal sets.
// doing it this way we have the same precision on both sides

// he even uses x = xi + (i+1) * dx instead of x += dx, when updating time
// inside of the loops
// (i think this way is better because of precision limits)

int main() {
  ofstream fdata;
  fdata.open("qho.dat");
  fdata << setiosflags(ios_base::scientific) << setprecision(6);
  cout << setiosflags(ios_base::scientific) << setprecision(6);


  // we start by solving everything either forwards or backwards

  double a      = -10;
  double b      = 10;
  int N         = 800;
  double dx     = fabs(b-a) / N;
  const int neq = 3;

  // forward starting point
  double E = 0.5;
  double x = a;
  double Y[3] = {ground(a), derground(a),E};

  fdata << x << "  " << Y[0] << "  " << Y[1] << endl;

  for (int i = 0; i < N; i++) {
    RK4Step(x, Y, dYdt, dx, neq);
    x += dx;
    fdata << x << "  " << Y[0] << "  " << Y[1] << endl;
  }

  fdata << endl << endl;

  // backward starting point
  x = b;
  dx = - dx;
  Y[0] = ground(b);
  Y[1] = derground(b);
  Y[2] = E;

  fdata << x << "  " << Y[0] << "  " << Y[1] << endl;

  for (int i = 0; i < N; i++) {
    RK4Step(x, Y, dYdt, dx, neq);
    x += dx;
    fdata << x << "  " << Y[0] << "  " << Y[1] << endl;
  }

  fdata << endl << endl;

  // now we try to plot the residual

  double Ei = 0;
  double Ef = 5;
  int NE = 500;
  double dE = fabs(Ef - Ei) / NE;
  
  for (int i = 0; i < NE; i++) {
    fdata << Ei << "  " << Residual(Ei) << endl;
    Ei += dE;
  }

  fdata.close();

  Ei = 0;

  double xtol = 1e-8;
  double ytol = -1;
  double eigenE;

  const int n = 12;
  double start[n];
  double end[n];
  int possibleroots;

  Bracket(Residual, Ei, Ef, n, start, end, possibleroots);

  for (int j = 0; j < possibleroots; j++) {
    Bisection(Residual, start[j], end[j], xtol, ytol, eigenE);
    cout << "eigen energy for bracket " << j+1 << " = "
         << eigenE << endl;
  }

  // TODO: plot the eigenfunctions, and remember that the initial conditions
  // should be properly inited so that odd functions are in fact odd
  // (the residual is transparent to changes in sign that involve both the
  // function and the derivative. we should change the sign of the init
  // conditions by hand)

  return 0;
}

// problem dependent equation we want to solve (RHS)
void dYdt(double x, double *Y, double *R) {
  double psi    = Y[0];
  double derpsi = Y[1];
  double E      = Y[2];

  R[0] = derpsi;
  R[1] = (- E * 2 + x * x) * psi;
  R[2] = 0;         // we avoid using a global variable,
                    // but then dE / dx = 0
}

double Residual(double E) {
  double xm = 0.5;  // = matching point
                    
  double a      = -10;
  double b      = 10;
  int N         = 800;
  double dxf    = fabs(xm-a) / N;        // forward time step
  double dxb    = - fabs(b-xm) / N;      // backward time step
  const int neq = 3;

  // forward starting point
  double x = a;
  double Y[3] = {ground(a), derground(a),E};

  for (int i = 0; i < N; i++) {
    RK4Step(x, Y, dYdt, dxf, neq);
    x += dxf;
  }

  // saving psi and derpsi values at midpoint from forward evolution
  double psiL    = Y[0];
  double derpsiL = Y[1];

  // backward starting point
  x = b;
  Y[0] = ground(b);
  Y[1] = derground(b);
  Y[2] = E;

  for (int i = 0; i < N; i++) {
    RK4Step(x, Y, dYdt, dxb, neq);
    x += dxb;
  }

  // saving psi and derpsi values at midpoint from backward evolution
  double psiR    = Y[0];
  double derpsiR = Y[1];

  double A   = derpsiL * psiR;
  double B   = derpsiR * psiL;
  double eps = 1e-8;              // to avoid div by zero
  
  // returning the residual (which should be = 0)
  return (A - B) / (sqrt(A * A + B * B) + eps);
}
