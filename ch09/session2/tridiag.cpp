#include <iostream>
#include <cmath>

using namespace std;

void TriDiag(double **, double *, double *, int);

int main() {
  int N = 5;

  double **A;
  A    = new double [N];
  A[0] = new double [N*N];

  double *b;
  b = new double [N];

  TriDiag(A, b, N);

  return 0;
}

// let's start by being inefficient
void TriDiag(double **A, double *b, double *sol, int N) {
  double h[N];
  double p[N];

  for (int i = 1; i < N; i++) {
    
  }

}
