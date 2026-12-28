// Build with an installed RGESolver. No evolution matrices are needed.
// c++ -std=c++17 tests/OneLoopTerms.cpp $(rgesolver-config --cflags --libs) -o check-terms
#include "RGESolver.h"
#include <cmath>
#include <iostream>

namespace {
int failures = 0;
constexpr double g = 0.4;

void check(const char* label, double value, double expected)
{
    if (!std::isfinite(value) || std::abs(value - expected) > 1.e-12) {
        std::cerr << label << " got " << value << ", expected " << expected << '\n';
        ++failures;
    }
}

void checkDefaultCKM(const RGESolver& s)
{
    constexpr double s13 = 0.003675, s23 = 0.042;
    check("s13", s.GetCKMAngle("s13"), s13);
    check("s23", s.GetCKMAngle("s23"), s23);
    check("|Vub|", std::hypot(s.GetCKMRealPart(0, 2), s.GetCKMImagPart(0, 2)), s13);
    check("|Vcb|", std::hypot(s.GetCKMRealPart(1, 2), s.GetCKMImagPart(1, 2)),
          s23 * std::sqrt(1. - s13*s13));
}

void clearInputs(RGESolver& s)
{
    s.SetCoefficient("g1", 0.);
    s.SetCoefficient("g2", 0.);
    s.SetCoefficient("g3", 0.);
    for (auto y : {"YuR", "YuI", "YdR", "YdI", "YeR", "YeI"})
        for (int p = 0; p < 3; ++p)
            for (int r = 0; r < 3; ++r)
                s.SetCoefficient(y, 0., p, r);
}

void evaluate(RGESolver& s)
{
    // One leading-log step with log(muF/muI) = 1. Each output starts at zero.
    s.Evolve("Approximate", 1000., 1000. * std::exp(1.));
}

void checkBeta(const char* label, double value, double expected)
{
    const double beta = 16. * std::pow(std::acos(-1.), 2) * value;
    check(label, beta, expected);
}
}

int main()
{
    {
        RGESolver s;
        checkDefaultCKM(s);
        s.GenerateSMInitialConditions(10000., "DOWN", "Numeric");
        s.Reset();
        checkDefaultCKM(s);
    }
    {
        RGESolver s;
        clearInputs(s);
        // C_uH from C_uB. Only (C_uB Y_u Y_u^dagger)_{01} contributes.
        s.SetCoefficient("g1", g);
        s.SetCoefficient("YuR", 1., 0, 0);
        s.SetCoefficient("YuI", 1., 1, 0);
        s.SetCoefficient("CuBR", 1., 0, 0);
        s.SetCoefficient("CuBI", 1., 0, 0);
        evaluate(s);
        checkBeta("CuHR", s.GetCoefficient("CuHR", 0, 1), -5.*g);
        checkBeta("CuHI", s.GetCoefficient("CuHI", 0, 1),  5.*g);
    }
    {
        RGESolver s;
        clearInputs(s);
        // (Yu Yd^dagger)_{01} = 1-i while the transposed element vanishes.
        s.SetCoefficient("YuR", 1., 0, 0);
        s.SetCoefficient("YdR", 1., 1, 0);
        s.SetCoefficient("YdI", 1., 1, 0);
        s.SetCoefficient("CHuR", 1., 0, 0);
        evaluate(s);
        checkBeta("CHudR", s.GetCoefficient("CHudR", 0, 1),  2.);
        checkBeta("CHudI", s.GetCoefficient("CHudI", 0, 1), -2.);
    }
    {
        RGESolver s;
        clearInputs(s);
        // Choose distinct p and s. Yd^dagger_{00} = i, Yd^dagger_{10} = 1.
        s.SetCoefficient("YdI", -1., 0, 0);
        s.SetCoefficient("YdR",  1., 0, 1);
        s.SetCoefficient("Cqd1R", 1., 1, 2, 0, 0);
        s.SetCoefficient("Cqd1I", 1., 1, 2, 0, 0);
        evaluate(s);
        checkBeta("Cqq1R", s.GetCoefficient("Cqq1R", 0, 1, 1, 2),  .5);
        checkBeta("Cqq1I", s.GetCoefficient("Cqq1I", 0, 1, 1, 2), -.5);
    }
    {
        RGESolver s;
        clearInputs(s);
        // C_lq^(1) from C_qe, with an imaginary charged-lepton Yukawa.
        s.SetCoefficient("YeI", 1., 0, 0);
        s.SetCoefficient("YeR", 1., 0, 1);
        s.SetCoefficient("CqeR", 1., 1, 2, 0, 0);
        s.SetCoefficient("CqeI", 1., 1, 2, 0, 0);
        evaluate(s);
        checkBeta("Clq1R", s.GetCoefficient("Clq1R", 0, 1, 1, 2), -1.);
        checkBeta("Clq1I", s.GetCoefficient("Clq1I", 0, 1, 1, 2),  1.);
    }
    {
        RGESolver s;
        clearInputs(s);
        // Both conjugate C_qe entries contribute to the real part of C_eu.
        s.SetCoefficient("YuR", 1., 0, 0);
        s.SetCoefficient("YuI", 1., 0, 1);
        s.SetCoefficient("CqeI", 1., 0, 1, 0, 0);
        evaluate(s);
        checkBeta("CeuR", s.GetCoefficient("CeuR", 0, 0, 0, 0), -4.);
    }
    {
        RGESolver s;
        clearInputs(s);
        // Gauge mixing from C_He, including both orientations of the Fierz pair.
        s.SetCoefficient("g1", g);
        for (int i = 0; i < 3; ++i) s.SetCoefficient("CHeR", 1., i, i);
        s.SetCoefficient("CHeI", 1., 1, 2);
        evaluate(s);
        checkBeta("CeeR 1111", s.GetCoefficient("CeeR", 0, 0, 0, 0), -2.*g*g/3.);
        checkBeta("CeeR 1122", s.GetCoefficient("CeeR", 0, 0, 1, 1), -g*g/3.);
        checkBeta("CeeR 1221", s.GetCoefficient("CeeR", 0, 1, 1, 0), -g*g/3.);
        checkBeta("CeeI 1123", s.GetCoefficient("CeeI", 0, 0, 1, 2), -g*g/6.);
        checkBeta("CeeI 1321", s.GetCoefficient("CeeI", 0, 2, 1, 0), -g*g/6.);
    }
    {
        RGESolver s;
        clearInputs(s);
        // Isolate the Yukawa contribution to the same Fierz projection.
        s.SetCoefficient("YeR", 1., 0, 0);
        s.SetCoefficient("CHeR", 1., 1, 1);
        s.SetCoefficient("CHeI", 1., 1, 2);
        evaluate(s);
        checkBeta("CeeR 1122 (Yukawa)", s.GetCoefficient("CeeR", 0, 0, 1, 1), .5);
        checkBeta("CeeI 1123 (Yukawa)", s.GetCoefficient("CeeI", 0, 0, 1, 2), .5);
    }
    if (!failures) std::cout << "CKM defaults and all six one-loop checks passed.\n";
    return failures ? 1 : 0;
}
