// One version of RGESolver::func compiled with polynomials in the place of double.
// SOURCE = "generated.cpp" or "reference.cpp", both written by extract.py; NAME = generated or reference.
#include "includes.h"
#include <cmath>
#include "polynomial.h"
#undef M_PI
#define M_PI 0.25 // the factor 1/(16 pi^2) becomes 1
#define GSL_SUCCESS 0
#define double Polynomial
namespace { // each version has its own class RGESolver
#include "class.h"
#include "members.cpp"
#include SOURCE
}
#undef double

void NAME(const Polynomial* y, Polynomial* f, bool SMEFTinSMbeta) { RGESolver::func(Polynomial(), y, f, &SMEFTinSMbeta); }
