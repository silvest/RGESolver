// The one-loop beta functions of the library (Solver/src/BetaFunction.cpp, generated) against the version written by hand from
// arXiv:1308.2627, 1310.4838 and 1312.2014 (tests/BetaFunctionReference.cpp). Both are compiled here, because RGESolver::func is private.
// From the root of the repository, with an installed RGESolver:
// c++ -std=c++17 -O2 tests/OneLoopReference.cpp $(rgesolver-config --cflags --libs) -o check-reference
#include <boost/function.hpp>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include "gslpp.h"
#define private public
#include "../Solver/src/RGESolver.h"
#undef private
#include "../Solver/src/RGESolver.cpp"
#include <cmath>
#include <random>

// The version written by hand becomes Reference::func, with the constants and the index functions of RGESolver.
struct Reference : RGESolver {
    static int func(double logmu, const double y[], double f[], void* params);
};
#define RGESolver Reference
#include "BetaFunctionReference.cpp"
#undef RGESolver

namespace {
int failures = 0;
std::mt19937_64 generator(2026);

// A whole number from -6 to 6, not zero.
double number()
{
    const int n = static_cast<int>(generator() % 12);
    return n < 6 ? n - 6 : n - 5;
}

// If all the inputs are whole numbers, 16 pi^2 1296 f is a whole number too, because 1296 is a common denominator of
// all the coefficients of the formulas. The two versions must give the same one, so that the comparison is exact.
// The rounding moves these numbers (up to 2e9) by less than 1e-6.
void compare(const std::string& point, const std::vector<double>& y, bool SMEFTinSMbeta)
{
    const double unit = 16. * M_PI * M_PI * 1296.;
    std::vector<double> generated(NX), reference(NX);
    RGESolver::func(0., y.data(), generated.data(), &SMEFTinSMbeta);
    Reference::func(0., y.data(), reference.data(), &SMEFTinSMbeta);
    for (int i = 0; i < NX; ++i) {
        const double g = generated[i] * unit, r = reference[i] * unit, whole = std::round(r);
        if (std::abs(g - whole) < 1.e-4 && std::abs(r - whole) < 1.e-4) continue;
        if (++failures <= 10)
            std::cerr << point << ", beta function " << i << " (order of RGESolver::x): generated " << generated[i]
                      << ", reference " << reference[i] << '\n';
    }
}
}

int main()
{
    std::vector<double> y(NX);
    // All the parameters different from zero, with and without the SMEFT terms in the SM beta functions.
    for (int k = 0; k < 300; ++k) {
        for (double& a : y) a = number();
        compare("random point " + std::to_string(k), y, k % 3 != 0);
    }
    // Each coefficient alone, with all the SM parameters (the first 59) different from zero.
    for (int i = 59; i < NX; ++i) {
        std::fill(y.begin(), y.end(), 0.);
        for (int j = 0; j < 59; ++j) y[j] = number();
        y[i] = 1.;
        compare("only parameter " + std::to_string(i), y, true);
    }
    if (failures) {
        std::cerr << failures << " differences\n";
        return 1;
    }
    std::cout << "The " << NX << " one-loop beta functions agree with the reference\n";
    return 0;
}
