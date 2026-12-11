// Name: Rémi Roux
// Date: 27 November 2026
//
// Code output:
// ******************************************************************
//      N  err
// ----------------------
//    80  3.36887801e-04
//   160  3.03513926e-05
//   320  2.55133700e-06
//   640  2.02633741e-07
//  1280  1.54296890e-08
//  2560  1.13910895e-09
//  5120  8.21724078e-11
// ******************************************************************
//
// 30
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

#define BB 0.5      // = b (parameter of ODEs)

using namespace std;

// ode-solvers
void RK4Step(double, double*, void (*) (double, double *, double *),
             double, int);

// problem dependent equations we solve
void dYdt(double, double *, double *);

// functions in RHS of odes
double omega(double);
double rho(double);

int main() {
  ofstream fdata;
  fdata.open("rotating_disk.dat");
  fdata << setiosflags(ios_base::scientific) << setprecision(10);
  cout << setiosflags(ios_base::scientific) << setprecision(8);

  const int neq = 3;
  double ri = 0;        // = initial radius
  double rf = 5;        // = final radius
  double  r;            // = live radius

  // initial conditions for v, g, P
  double vi = 0;
  double gi = 0;
  double Pi = 0.6;

  double Y[3];

  int Ni   = 40;      // = starting number of points in RK$ iterations
  int NMAX = 5120;    // = max number of points in RK4 iterations
  double dr;          // = radius step

  double oldP;    // = value of P(rf) of previous iteration

  cout << "     N  err" << endl;
  cout << "----------------------" << endl;

  // ***********************************************
  //           start RK4 loop for each N
  // ***********************************************

  for (int N = Ni; N <= NMAX; N *= 2) {
    dr = fabs(rf - ri) / (double)N;   // = radius step for iteration

    // setup initial conditions for new iteration
    r = ri;
    Y[0] = vi; Y[1] = gi; Y[2] = Pi;

    fdata << r << "  " << Y[0] << "  " << Y[1] << "  " << Y[2] << endl;

    for (int i = 0; i < N; i++) {
      RK4Step(r, Y, dYdt, dr, neq);
      r = ri + dr * (i + 1);
      fdata << r << "  " << Y[0] << "  " << Y[1] << "  " << Y[2] << endl;
    }
    fdata << endl << endl;

    // error logic: after the first iteration print out the error
    //              (Y[2] = P(rf), after we leave the last step)
    if (N != Ni) cout << setw(6) << N << "  " << fabs(Y[2] - oldP) << endl;
    oldP = Y[2];     // save last value of P(rf)
  }

  fdata.close();

  return 0;
}

double omega(double r) {
  double r2overb2 = (r * r) / ((BB) * (BB));
  return exp(- r2overb2) * 2.0 * (1.0 - r2overb2);
}

double rho(double r) {
  double r2plus1 = r * r + 1.0;
  return 2.0 / (r2plus1 * r2plus1);
}

void dYdt(double r, double *Y, double *R) {
  double v = Y[0];
  double g = Y[1];
  // double P = Y[2];

  double voverr;
  double goverr;

  // if r close to 0 the ratios become singular, thus Taylor-expand
  if (fabs(r) < 1e-10) {
    voverr = 1.0 - (r * r) / ((BB) * (BB));
    goverr = 1.0 - (r * r);
  } else {
    voverr = v / r;
    goverr = g / r;
  }

  R[0] = omega(r) - voverr;           // = dv/dr
  R[1] = rho(r) - goverr;             // = dg/dr
  R[2] = rho(r) * (v * voverr - g);   // = dP/dr
}

// ODE SOLVERS (LIBRARY FUNCTIONS)

void RK4Step (double t, double *Y, 
    void (*RHSFunc)(double, double *, double *), double dt, int neq) {
  if (neq > 256) std::cout << "RK4: too many equations" << std::endl;

  double Y1[256], Y2[256], Y3[256];
  double k1[256], k2[256], k3[256], k4[256];

  // successive refined estimates for slope
  RHSFunc(t, Y, k1);
  for (int i = 0; i < neq; i++) Y1[i] = Y[i] + 0.5 * dt * k1[i];

  RHSFunc(t + 0.5 * dt, Y1, k2);
  for (int i = 0; i < neq; i++) Y2[i] = Y[i] + 0.5 * dt * k2[i];

  RHSFunc(t + 0.5 * dt, Y2, k3);
  for (int i = 0; i < neq; i++) Y3[i] = Y[i] + dt * k3[i];

  RHSFunc(t + dt, Y3, k4);
  for (int i = 0; i < neq; i++) {
    // weights through simpson
    Y[i] += dt * (k1[i] + k2[i] * 2 + k3[i] * 2 + k4[i]) / 6;
  }
}
