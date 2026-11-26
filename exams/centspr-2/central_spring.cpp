#include <iostream>
#include <fstream>
#include <cmath>

#include "../../libs/ode_solvers.h"

#define K_EL 3
#define L0   1

using namespace std;

void dYdt(double, double*, double*);
void Acceleration(double*, double*);

double AngMomentum(double, double, double, double);

int main() {
  ofstream fdata;
  fdata.open("central_spring.dat");
  fdata << setiosflags(ios_base::scientific)
        << setprecision(8);

  cout << setiosflags(ios_base::scientific)
       << setprecision(5);

  // setting initial conditions (and time interval)
  double ti  = 0;
  double tf  = 200;
  double xi  = 1;
  double yi  = 0.5;
  double vxi = 0.4;
  double vyi = 0.6;

  const int neq  = 4;     // = n eqs for RK4
  const int nvar = 2;     // = n vars for Verlet
  int N          = 1200;  // = n time-steps

  double t  = ti;                // = live time
  double dt = fabs(tf - ti) / N; // = time-step size

  // evolution vector for RK4
  double Y[neq] = {xi, yi, vxi, vyi};

  // evolution vectors for Verlet
  double pos[nvar] = {xi, yi};
  double vel[nvar] = {vxi, vyi};

  // *******************************************
  //            start RK4 simulation
  // *******************************************

  double oldx;
  double oldt = ti;
  int halfrev = 0;
  fdata << t << "  " << Y[0] << "  " << Y[1] << endl;

  for (int i = 0; i < N; i++) {
    oldx = Y[0];
    RK4Step(t, Y, dYdt, dt, neq);
    t = ti + dt * (i + 1);
    fdata << t << "  " << Y[0] << "  " << Y[1] << endl;
    
    if (oldx * Y[0] <= 0) {
      halfrev++;
      if (halfrev == 1) {
        oldt = t;
      } else if (halfrev % 2 == 1) {
        cout << "[RK4] Revolution #" << setw(3) << halfrev / 2
             << ", period = " << t - oldt
             << "; L = " << AngMomentum(Y[0], Y[1], Y[2], Y[3])
             << endl;
        oldt = t;
      }
    }
  }

  fdata << endl << endl;

  // *******************************************
  //           start Verlet simulation
  // *******************************************

  halfrev = 0;
  oldt    = ti;
  t       = ti;
  fdata << t << "  " << pos[0] << "  " << pos[1] << endl;

  for (int i = 0; i < N; i++) {
    oldx = pos[0];
    VerletPosStep(pos, vel, Acceleration, dt, nvar);
    t = ti + dt * (i + 1);
    fdata << t << "  " << pos[0] << "  " << pos[1] << endl;

    if (oldx * pos[0] <= 0) {
      halfrev++;
      if (halfrev == 1) {
        oldt = t;
      } else if (halfrev % 2 == 1) {
        cout << "[PV] Revolution #" << setw(3) << halfrev / 2
             << ", period = " << t - oldt
             << "; L = " << AngMomentum(pos[0], pos[1], vel[0], vel[1])
             << endl;
        oldt = t;
      }
    }
  }

  return 0;
}

void dYdt(double t, double *Y, double *R) {
  double x  = Y[0];
  double y  = Y[1];
  double vx = Y[2];
  double vy = Y[3];

  double radius = sqrt(x*x + y*y);

  R[0] = vx;
  R[1] = vy;
  R[2] = - (K_EL) * (radius - (L0)) * x / radius;
  R[3] = - (K_EL) * (radius - (L0)) * y / radius;
}

void Acceleration(double *pos, double *acc) {
  double x = pos[0];
  double y = pos[1];

  double radius = sqrt(x*x + y*y);

  acc[0] = - (K_EL) * (radius - (L0)) * x / radius;
  acc[1] = - (K_EL) * (radius - (L0)) * y / radius;
}

// computes angular momentum given coords and vels
double AngMomentum(double x, double y, double vx, double vy) {
  return fabs(x * vy - y * vx);
}
