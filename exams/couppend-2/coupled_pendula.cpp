// NAME + STUFF

#include <iostream>
#include <iomanip>
#include <cmath>
#include <fstream>
#include "ode_solvers.h"

#define K 0.8
#define G 9.8
#define L 1

using namespace std;

void dYdt(double, double*, double*);
void Acceleration(double*, double*);

int main() {
  const int neq  = 4;
  const int nvar = 2;

  ofstream fdata;
  fdata.open("coup.dat");
  fdata << setiosflags(ios_base::scientific) << setprecision(7);

  // initial conditions
  double theta1 = - M_PI_4;
  double theta2 = 0;
  double omega1 = 0;
  double omega2 = 0;

  // coordinates we'll time-evolve
  double posVerlet[2] = {theta1, theta2};
  double velVerlet[2] = {omega1, omega2};
  double YRK[4]       = {theta1, theta2, omega1, omega2};

  double t   = 0;     // = live time
  double dt  = 0.1;   // = time step
  double tol = 0.25;  // = tolerance for loop exit condition

  int turning1 = 0;   // = turning point counters
  int turning2 = 0;

  // saving to memory last omegas to check turning points
  double oldomega1 = omega1;
  double oldomega2 = omega2;

  // difference in positions from Verlet as RK
  double eps1 = fabs(posVerlet[0] - YRK[0]) / M_PI;
  double eps2 = fabs(posVerlet[1] - YRK[1]) / M_PI;

  fdata << t << "  " << YRK[0] << "  " << YRK[1] << "  "
        << posVerlet[0] << "  " << posVerlet[1] << endl;

  while (eps1 < tol && eps2 < tol) {
    VerletPosStep(posVerlet, velVerlet, Acceleration, dt, nvar);
    RK4Step(t, YRK, dYdt, dt, neq);
    t += dt;

    fdata << t << "  " << YRK[0] << "  " << YRK[1] << "  "
          << posVerlet[0] << "  " << posVerlet[1] << endl;

    eps1 = fabs(posVerlet[0] - YRK[0]) / M_PI;
    eps2 = fabs(posVerlet[1] - YRK[1]) / M_PI;

    if (oldomega1 * YRK[2] <= 0) turning1++;
    if (oldomega2 * YRK[3] <= 0) turning2++;

    oldomega1 = YRK[2];
    oldomega2 = YRK[3];
  }

  fdata.close();

  cout << "theta1 turned " << turning1 << " times" << endl;
  cout << "theta2 turned " << turning2 << " times" << endl;

  return 0;
}

void dYdt(double t, double *Y, double *R) {
  double theta1 = Y[0];
  double theta2 = Y[1];
  double omega1 = Y[2];
  double omega2 = Y[3];

  double sintheta1 = sin(theta1);
  double sintheta2 = sin(theta2);

  R[0] = omega1;
  R[1] = omega2;
  R[2] = - (G) * sintheta1 / (L) - (K) * (sintheta1 - sintheta2);
  R[3] = - (G) * sintheta2 / (L) + (K) * (sintheta1 - sintheta2);
}

void Acceleration(double *pos, double *acc) {
  double theta1 = pos[0];
  double theta2 = pos[1];

  double sintheta1 = sin(theta1);
  double sintheta2 = sin(theta2);

  acc[0] = - (G) * sintheta1 / (L) - (K) * (sintheta1 - sintheta2);
  acc[1] = - (G) * sintheta2 / (L) + (K) * (sintheta1 - sintheta2);
}
