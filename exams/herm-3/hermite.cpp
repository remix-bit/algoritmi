#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

#define NSTEPS 100

#define LAMBDA 5

using namespace std;

void dYdt(double, double *, double *);
double Residual(double);

void RK4Step(double, double*, void (*) (double, double *, double *),
             double, int);
void TriDiag(double *, double*, double *, double *, double*, int);
int Bisection(double (*)(double), double, double, double, double, double &);

double ExSol(double x) {
  double x3 = x * x * x;
  return (x * x * x3) * 32.0 - x3 * 160.0 + x * 120;
}

int main() {
  ofstream fdata;
  fdata.open("hermite.dat");

  cout << setiosflags(ios_base::scientific) << setprecision(5);
  fdata << setiosflags(ios_base::scientific) << setprecision(8);

  // **********************************************
  //               shooting method
  // **********************************************

  double zerodery;
  double deryL = -205;
  double deryR = -195;
  double xtol  = 1e-8;
  double ytol  = -1;

  Bisection(Residual, deryL, deryR, xtol, ytol, zerodery);

  cout << "y'(-1) with residual + bisection: " << zerodery << endl;

  double xL = -1;  double xR =  1;
  double yL =  8;  double yR = -8;
  
  const int neq = 2;
  double Y[neq] = {yL, zerodery};

  double dx = fabs(xR - xL) / (double)NSTEPS;
  double x  = xL;

  double L1errRK4 = 0;

  fdata << x << "  " << Y[0] << "  " << Y[1] << endl;
  L1errRK4 += fabs(Y[0] - ExSol(x));
  
  for (int i = 1; i <= (NSTEPS); i++) {
    RK4Step(x, Y, dYdt, dx, neq);
    x = xL + dx * (double)i;
    fdata << x << "  " << Y[0] << "  " << Y[1] << endl;
    L1errRK4 += fabs(Y[0] - ExSol(x));
  }

  fdata << endl << endl;

  L1errRK4 /= (NSTEPS) + 1;
  cout << "L1 norm error RK4 = " << L1errRK4 << endl;

  // **********************************************
  //           finite difference method
  // **********************************************

  const int Npt  = (NSTEPS) + 1;        // = number of points
  int       Nint = Npt -1;              // = number of intervals
  int       Ninc = Npt - 2;             // = number of unknowns

  double h  = fabs(xR - xL) / Nint;
  
  double a[Npt], b[Npt], c[Npt], v[Npt];
  double X[Npt];   // = indep variable
  double u[Npt];   // = sol

  u[0] = yL; u[Npt-1] = yR;

  for (int i = 0; i < Npt; i++) {
    X[i] = xL + i * h;
    a[i] = 1.0 + h * X[i]; 
    b[i] = 2.0 * (h * h * (LAMBDA) - 1.0); 
    c[i] = 1.0 - h * X[i];
    v[i] = 0; 
  }

  // THIS IS REALLY SUBTLE
  v[1]     -= a[1]     * yL;
  v[Npt-2] -= c[Npt-2] * yR;
  
  TriDiag(a + 1, b + 1, c + 1, v + 1, u + 1, Ninc);

  double L1errFD = 0;

  for (int i = 0; i < Npt; i++) {
    fdata << X[i] << "  " << u[i] << endl;
    L1errFD += fabs(u[i] - ExSol(X[i]));
  }

  L1errFD /= Npt;
  cout << "L1 norm error FD  = " << L1errFD << endl;

  fdata.close();

  return 0;
}

void dYdt(double x, double *Y, double *R) {
  double y       = Y[0];
  double dery    = Y[1];

  R[0] = dery;
  R[1] = (x * dery - y * (LAMBDA)) * 2.0;
}

double Residual(double guessdery) {
  double xL = -1;  double xR =  1;
  double yL =  8;  double yR = -8;
  
  const int neq = 2;
  double Y[neq] = {yL, guessdery};

  double dx = fabs(xR - xL) / (double)NSTEPS;
  double x  = xL;

  for (int i = 1; i <= (NSTEPS); i++) {
    RK4Step(x, Y, dYdt, dx, neq);
    x = xL + dx * (double)i;
  }

  return Y[0] - yR;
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
