#include <iomanip>
#include <iostream>
#include <fstream>
#include <cmath>

#include "../../libs/ode_solvers.h"

#define KEL    6
#define L0     1
#define KELB   1
#define ALPHAB 0.1

using namespace std;

void dYdt(double, double *, double *);
void Acceleration(double*, double*);

int main() {
  ofstream fdata;
  fdata.open("coupled_spring.dat");

  fdata << setiosflags(ios_base::scientific)
        << setprecision(8);
  cout  << setiosflags(ios_base::scientific)
        << setprecision(4);

  // set initial conditions
  double ti = 0;
  double te = 30;

  double xi = 1;
  double yi = 0.5;
  double bi = 1;

  double vxi = 0;
  double vyi = 0;
  double vbi = 0;

  const int neq  = 6 + 1;
  const int nvar = 3 + 1;
  double R  = sqrt((xi - bi) * (xi - bi) + yi * yi);
  double vR = 0;

  // set simulation parameter
  int N = 800;
  double dt = (te - ti) / N;
  double t  = ti;

  // init simulation vectors
  double Y[neq] = {xi, yi, bi, vxi, vyi, vbi, R};

  double pos[nvar] = {xi, yi, bi, R};
  double vel[nvar] = {vxi, vyi, vbi, vR};

  // *******************************************
  //               start RK4
  // *******************************************

  double oldx;
  double minR;
  int xcrossings = 0;

  fdata << t << "  " << Y[0] << "  " << Y[1] << "  " << Y[6] << endl;       
  minR = Y[6];

  for (int i = 0; i < N; i++) {
    oldx = Y[0];
    RK4Step(t, Y, dYdt, dt, neq);
    t = ti + dt * (i + 1);
    fdata << t << "  " << Y[0] << "  " << Y[1] << "  " << Y[6] << endl; 

    if (oldx * Y[0] <= 0) xcrossings++;
    if (Y[6] < minR)      minR = Y[6];
  }

  fdata << endl << endl;

  cout << "Number of crossing[RK4] : " << xcrossings << endl;
  cout << "Rmin[RK4]               : " << minR << endl;

  // *******************************************
  //              start Verlet 
  // *******************************************

  t = ti;

  // oldx already inited
  // minR already inited
  xcrossings = 0;

  fdata << t << "  " << pos[0] << "  " << pos[1] << "  " << pos[3] << endl;       
  minR = pos[3];

  for (int i = 0; i < N; i++) {
    oldx = pos[0];
    VerletPosStep(pos, vel, Acceleration, dt, nvar);
    t = ti + dt * (i + 1);
    fdata << t << "  " << pos[0] << "  " << pos[1] << "  " << pos[3] << endl; 

    if (oldx * pos[0] <= 0) xcrossings++;
    if (pos[3] < minR)      minR = pos[3];
  }

  cout << "Number of crossing[Verlet] : " << xcrossings << endl;
  cout << "Rmin[Verlet]               : " << minR << endl;

  return 0;
}

void dYdt(double t, double *Y, double *r) {
  double x  = Y[0];
  double y  = Y[1];
  double b  = Y[2];
  double vx = Y[3];
  double vy = Y[4];
  double vb = Y[5];

  // compute distance between masses
  double R = sqrt((x - b) * (x - b) + y * y);
  Y[6] = R;
  r[6] = 0;

  r[0] = vx;
  r[1] = vy;
  r[2] = vb;

  r[3] = - (R - (L0)) * (KEL) * (x - b) / R;
  r[4] = - (R - (L0)) * (KEL) * y / R;
  r[5] = - b * (KELB) + b * b * (ALPHAB);
}

void Acceleration(double *pos, double *acc) {
  double x  = pos[0];
  double y  = pos[1];
  double b  = pos[2];

  // compute distance between masses
  double R = sqrt((x - b) * (x - b) + y * y);
  pos[3] = R;
  acc[3] = 0;

  acc[0] = - (R - (L0)) * (KEL) * (x - b) / R;
  acc[1] = - (R - (L0)) * (KEL) * y / R;
  acc[2] = - b * (KELB) + b * b * (ALPHAB);
}
