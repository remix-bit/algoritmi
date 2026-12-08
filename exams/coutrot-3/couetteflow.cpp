#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

#define NSTEPS 200

using namespace std;

void dYdt(double, double *, double *);
double Residual(double);
double AnSol(double);

void RK4Step(double, double*, void (*) (double, double *, double *),
             double, int);
void TriDiag(double *, double*, double *, double *, double*, int);
int Bisection(double (*)(double), double, double, double, double, double &);

int main() {
  ofstream fdata;
  fdata.open("couetteflow.dat");

  // **********************************************
  //               shooting method
  // **********************************************

  double zeroderu;
  double deruL = -1;
  double deruR = 0;
  double xtol = 1e-8;
  double ytol = -1;

  Bisection(Residual, deruL, deruR, xtol, ytol, zeroderu);

  cout << "u'(r1) with residual + bisection: " << zeroderu << endl;

  double ri = 1;  double ui = 1;
  double rf = 10; double uf = 0.6;
  
  const int neq = 2;
  double Y[neq] = {ui, zeroderu};

  double L1errshoot = 0;

  double dr = fabs(rf - ri) / (double)NSTEPS;
  double r  = ri;

  fdata << r << "  " << Y[0] << "  " << Y[1] << endl;
  L1errshoot += fabs(Y[0] - AnSol(r));    // = |u_i - u_i^ex|
  
  for (int i = 1; i <= (NSTEPS); i++) {
    RK4Step(r, Y, dYdt, dr, neq);
    r = ri + dr * (double)i;
    fdata << r << "  " << Y[0] << "  " << Y[1] << endl;
    L1errshoot += fabs(Y[0] - AnSol(r));    // = |u_i - u_i^ex|
  }

  L1errshoot /= (double)(NSTEPS + 1);

  cout << "L1 error for shooting + bisection: " << L1errshoot << endl;

  fdata << endl << endl;

  // **********************************************
  //           finite difference method
  // **********************************************

  const int Npt  = (NSTEPS) + 1;        // = number of points
  int       Nint = Npt -1;              // = number of intervals
  int       Ninc = Npt - 2;             // = number of unknowns

  //double ri = 1;  double ui = 0;
  //double rf = 10; double uf = 0.6;
  double h  = fabs(rf-ri) / Nint;
  
  double a[Npt], b[Npt], c[Npt], v[Npt];
  double R[Npt];
  double u[Npt];   // = sol

  u[0] = ui; u[Npt-1] = uf;

  for (int i = 0; i < Npt; i++) {
    R[i] = ri + i * h;
    a[i] = 1.0 - 0.5 * h / R[i]; 
    b[i] = -2.0 - h * h / (R[i] * R[i]); 
    c[i] = 1.0 + 0.5 * h / R[i];
    v[i] = 0; 
  }

  // THIS IS REALLY SUBTLE
  v[1]     -= a[1]     * ui;
  v[Npt-2] -= c[Npt-2] * uf;
  

  TriDiag(a + 1, b + 1, c + 1, v + 1, u + 1, Ninc);

  double L1errdiff = 0;

  for (int i = 0; i < Npt; i++) {
    fdata << R[i] << "  " << u[i] << endl;
    L1errdiff += fabs(u[i] - AnSol(R[i]));
  }

  L1errdiff /= Npt;

  cout << "L1 error for finite difference: " << L1errdiff << endl;
  
  fdata.close();

  return 0;
}

void dYdt(double r, double *Y, double *R) {
  double u       = Y[0];
  double deru    = Y[1];

  R[0] = deru;
  R[1] = (- deru + u / r) / r;
}

double Residual(double guessderu) {
  double ri =  1; double ui = 1;
  double rf = 10; double uf = 0.6;

  const int neq = 2;

  double Y[neq] = {ui, guessderu};

  double dr = fabs(rf - ri) / (double)NSTEPS;
  double r  = ri;
  
  for (int i = 1; i <= (NSTEPS); i++) {
    RK4Step(r, Y, dYdt, dr, neq);
    r = ri + dr * (double)i;
  }

  return Y[0] - uf;
}

double AnSol(double r) {
  double ri =  1; double ui = 1;
  double rf = 10; double uf = 0.6;

  double den = ri * ri - rf * rf;
  double a   = ri * rf * (ri * uf - rf * ui) / den;
  double b   = (ui * ri - uf * rf) / den;

  return (a / r) + b * r;
}

// LIBRARY FUNCTIONS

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

int Bisection(double (*func) (double), double a, double b,
              double xtol, double ytol, double &zero) {
  double fmid;      // = func evaluated at midpoint
                    // (zero == midpoint)
  int counter = 0;

  // check if a is a root
  double fa = func(a);
  if (std::fabs(fa) <= ytol) {
    zero = a;
    std::cout << "a = " << a
              << " is a zero: succesful bisection" << std::endl;
    return 0;
  }

  // check if b is a root
  double fb = func(b);
  if (std::fabs(fb) <= ytol) {
    zero = b;
    std::cout << "b = " << b
              << " is a zero: succesful bisection" << std::endl;
    return 0;
  }

  // check if [a,b] is a correct bracket
  // (with the update rules it is guaranteed that f(a) * f(b) > 0 always,
  // after this check)
  if (fa * fb > 0) {
    std::cout << "bracket has f(a) * f(b) > 0: unsuccesful bisection"
              << std::endl;
    return 1;
  }


  // while del > xtol, and f(zero) > ytol
  do {
    if (counter > 128) {
      std::cout << "too many iterations: unsuccesful bisection" << std::endl;
      return 1;
    }

    // applying bisection algorithm
    counter++;
    zero = 0.5 * (a + b);
    fmid = func(zero);

    // if midpoint has the same sign of b  update b
    // else                                update a
    if (fa * fmid < 0) {
      b = zero;
      fb = fmid;
    } else {  // if fmid == 0 the ytol will take care of it
      a = zero;
      fa = fmid;
    }
  } while ((std::fabs(b-a) > xtol) && (std::fabs(fmid) > ytol));

  return 0;
}
