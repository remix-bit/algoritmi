// NAME + STUFF

#include <iostream>
#include <iomanip>
#include <cmath>
#include <fstream>
#include "ode_solvers.h"

#define R1 1
#define R2 2
#define K  1.2

using namespace std;

void dYdt(double, double*, double*);
void Acceleration(double*, double*);

int main() {
  const int neq  = 4;
  const int nvar = 2;

  cout << setiosflags(ios_base::scientific) << setprecision(3);

  ofstream fdata;
  fdata.open("coup.dat");
  fdata << setiosflags(ios_base::scientific) << setprecision(7);

  double theta1 = 0;
  double theta2 = M_PI / 3.0;
  double omega1 = 0;
  double omega2 = 0.05;

  double posVerlet[nvar] = {theta1, theta2};
  double velVerlet[nvar] = {omega1, omega2};
  double YRK[neq]        = {theta1, theta2, omega1, omega2};

  double t  = 0;
  double dt = 0.2;

  double tol = 0.1;
  double eps1 = fabs(YRK[0] - posVerlet[0]) / M_PI;
  double eps2 = fabs(YRK[1] - posVerlet[1]) / M_PI;

  double oldomega1 = omega1;
  double oldomega2 = omega2;
  int ip1 = 0;
  int ip2 = 0;

  int steps = 0;

  fdata << t << "  " << YRK[0] << "  " << YRK[1] << "  "
        << posVerlet[0] << "  " << posVerlet[1] << endl;

  while (eps1 < tol && eps2 < tol) {
    VerletPosStep(posVerlet, velVerlet, Acceleration, dt, nvar);
    RK4Step(t, YRK, dYdt, dt, neq);
    t += dt;
    steps++;

    fdata << t << "  " << YRK[0] << "  " << YRK[1] << "  "
          << posVerlet[0] << "  " << posVerlet[1] << endl;

    eps1 = fabs(YRK[0] - posVerlet[0]) / M_PI;
    eps2 = fabs(YRK[1] - posVerlet[1]) / M_PI;

    if (YRK[2] * oldomega1 <= 0) ip1++;
    if (YRK[3] * oldomega2 <= 0) ip2++;
    oldomega1 = YRK[2];
    oldomega2 = YRK[3];
  }

  fdata.close();

  cout << "Loop break at nstep = " << steps 
       << "       ; t    = " << t << endl;
  cout << "              eps1  = " << eps1  
       << "; eps2 = " << eps2 << endl;
  cout << "              ip1   = " << ip1   
       << "        ; ip2  = " << ip2  << endl;

  return 0;
}

void dYdt(double t, double *Y, double *R) {
  double theta1 = Y[0];
  double theta2 = Y[1];
  double omega1 = Y[2];
  double omega2 = Y[3];

  double L = (R1) * (R1) + (R2) * (R2) 
              - (2.0) * (R1) * (R2) * cos(theta1 - theta2);
  L = sqrt(L);

  double L0 = fabs((R2) - (R1));

  double sinfactor = sin(theta1) - sin(theta2);

  R[0] = omega1;
  R[1] = omega2;
  R[2] = - (K) * (- (L0 / L) + 1) * (R2) * sinfactor / (R1);
  R[3] =   (K) * (- (L0 / L) + 1) * (R1) * sinfactor / (R2);
}

void Acceleration(double *pos, double *acc) {
  double theta1 = pos[0];
  double theta2 = pos[1];

  double L = (R1) * (R1) + (R2) * (R2) 
              - (2.0) * (R1) * (R2) * cos(theta1 - theta2);
  L = sqrt(L);

  double L0 = fabs((R2) - (R1));

  double sinfactor = sin(theta1) - sin(theta2);

  acc[0] = - (K) * (- (L0 / L) + 1) * (R2) * sinfactor / (R1);
  acc[1] =   (K) * (- (L0 / L) + 1) * (R1) * sinfactor / (R2);

}
