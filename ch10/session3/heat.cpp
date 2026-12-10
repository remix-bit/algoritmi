#include <iostream>
#include <fstream>
#include <cmath>

// it's important that dx = dy always ...
#define NX 129 
#define NY 65

#define IBEG 1
#define IEND NX-2
#define JBEG 1
#define JEND NY-2

using namespace std;

double S(double x, double y) {
  return 0.0;
}

double BCphi(double x, double y) {
  double r2 = x * x + y * y;
  double rho0r2over4 = (RHO0) * r2 * 0.25;
  double rho0a2over2 = (RHO0) * (AA) * (AA) * 0.5;

  if (r2 > (AA * AA)) {
    return - rho0a2over2 * (0.5 + log(sqrt(r2) / (AA)));
  } else {
    return - rho0r2over4;
  }
}

// TODO: this has got to be modified with the Neumann boundary conditions
void ConstrainWithBC(double **phi, double *x, double *y) {
   for (int j = 0; j < NY; j++) {
    phi[0][j]    = BCphi(x[0], y[j]);
    phi[NX-1][j] = BCphi(x[NX-1], y[j]);
  }

  for (int i = 0; i < NX; i++) {
    phi[i][0]    = BCphi(x[i], y[0]);
    phi[i][NY-1] = BCphi(x[i], y[NY-1]);
  }
}

int main() {
  double xL = -1; double xR = 1;
  double yD = -1; double yU = 1;

  double omega = 2.0 / (M_PI / NX + 1);  // = parameter for SOR

  // memory allocation for solution of SOR
  double **phi;
  phi    = new double*[NX];
  phi[0] = new double[NX * NY];

  for (int i = 1; i < NX; i++) {
    phi[i] = phi[i-1] + NY;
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

  double epsilon, oldphi;
  double tol = 1e-7;
  int counter = 0;

  ofstream fdata;

  // --------------------------------------------------------
  //             solution with Gauss-Seidel method
  // --------------------------------------------------------


  // init solutions at first iteration (as zeroes)
  for (int i = IBEG; i <= IEND; i++) {
    for (int j = JBEG; j <= JEND; j++) {
      phi[i][j] = 0;
    }
  }


  // reset counter to 0 
  counter = 0;

  do {
    epsilon = 0;
    ConstrainWithBC(phi, x, y);    // we have a condition on first der

    for (int i = IBEG; i <= IEND; i++) {
      for (int j = JBEG; j <= JEND; j++) {
        oldphi = phi[i][j];
        phi[i][j] = 0.25 * (phi[i+1][j] + phi[i-1][j]
                          + phi[i][j+1] + phi[i][j-1]
                          - dx * dy * S(x[i], y[j]));
        epsilon += fabs(phi[i][j] - oldphi) * 4.0;
      }
    }
  } while (counter++ < 100000 && epsilon > tol);


  cout << "******** Gauss-Seidel method heat ********" << endl;
  cout << "iterations = " << counter << endl;
  cout << "epsilon    = " << epsilon << endl;

  fdata.open("gs_heat.dat");

  for (int j = 0; j < NY; j++) {
    for (int i = 0; i < NX; i++) {
      fdata << x[i] << "  " << y[j] << "  " << phi[i][j] << endl;
    }
    fdata << endl;
  }

  fdata.close();

  // --------------------------------------------------------
  //                solution with SOR method
  // --------------------------------------------------------
  
  // we do it only once (because they are the same always)
  ConstrainWithBC(phi, x, y);

  // init solutions at first iteration (as zeroes)
  for (int i = IBEG; i <= IEND; i++) {
    for (int j = JBEG; j <= JEND; j++) {
      phi[i][j] = 0;
    }
  }

  // reset counter to 0
  counter = 0;

  do {
    epsilon = 0;
    ConstrainWithBC(phi, x, y);    // we have a condition on first der
                                  
    for (int i = IBEG; i <= IEND; i++) {
      for (int j = JBEG; j <= JEND; j++) {
        oldphi   = phi[i][j];
        phi[i][j] = omega * 0.25 * (phi[i+1][j] + phi[i-1][j] 
                                  + phi[i][j+1] + phi[i][j-1] 
                                  - dx * dy * S(x[i], y[j]));
        phi[i][j] += oldphi * (- omega + 1.0);
        // error
        epsilon += fabs(phi[i][j] - oldphi) * 4.0;
      }
    }
  } while (counter++ < 10000 && epsilon > tol);

  cout << "******** SOR method heat ********" << endl;
  cout << "iterations = " << counter << endl;
  cout << "epsilon    = " << epsilon << endl;

  fdata.open("sor_heat.dat");

  for (int j = 0; j < NY; j++) {
    for (int i = 0; i < NX; i++) {
      fdata << x[i] << "  " << y[j] << "  " << phi[i][j] << endl;
    }
    fdata << endl;
  }

  fdata.close();

  delete[] phi[0];
  delete[] phi;
  delete[] x;
  delete[] y;

  return 0;
}
