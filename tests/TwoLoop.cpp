// Build with an installed RGESolver. No evolution matrices are needed.
// c++ -std=c++17 tests/TwoLoop.cpp $(rgesolver-config --cflags --libs) -o check-two-loops
#include "RGESolver.h"
#include "RGESolverOrders.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int failures = 0;
constexpr double g1 = 0.35, g2 = 0.64, g3 = 1.1;

void check(const std::string& label, double value, double expected, double tolerance)
{
    if (!std::isfinite(value) || std::abs(value - expected) > tolerance) {
        std::cerr.precision(15);
        std::cerr << label << " got " << value << ", expected " << expected << '\n';
        ++failures;
    }
}

template <class Solver>
void setGauge(Solver& s, double a1, double a2, double a3)
{
    s.SetCoefficient("g1", a1);
    s.SetCoefficient("g2", a2);
    s.SetCoefficient("g3", a3);
    s.SetCoefficient("lambda", 0.);
    s.SetCoefficient("mh2", 0.);
    for (auto y : {"YuR", "YuI", "YdR", "YdI", "YeR", "YeI"})
        for (int p = 0; p < 3; ++p)
            for (int r = 0; r < 3; ++r)
                s.SetCoefficient(y, 0., p, r);
}

// Two-loop beta function times (16 pi^2)^2: one leading-log step with
// log(muF/muI) = 1, with two loops minus with one.
template <class Set, class Get>
double beta2(Set set, Get get)
{
    double x[2];
    for (int loops : {1, 2}) {
        RGESolver s;
        s.SetLoopOrder(loops);
        set(s);
        s.Evolve("Approximate", 1000., 1000. * std::exp(1.));
        x[loops - 1] = get(s);
    }
    return (x[1] - x[0]) * std::pow(16. * std::pow(std::acos(-1.), 2), 2);
}

// Machacek and Vaughn, Nucl. Phys. B222 (1983) 83, with g1 = g'
void checkGaugeCouplings()
{
    constexpr double yt = 0.9, yb = 0.3, ytau = 0.2;
    const auto set = [&](RGESolver& s) {
        setGauge(s, g1, g2, g3);
        s.SetCoefficient("YuR", yt, 2, 2);
        s.SetCoefficient("YdI", yb, 1, 2);
        s.SetCoefficient("YeR", ytau, 0, 1);
    };
    const double u = yt*yt, d = yb*yb, e = ytau*ytau, a1 = g1*g1, a2 = g2*g2, a3 = g3*g3;
    const double expected[] = {
        g1*a1 * (199./18.*a1 + 9./2.*a2 + 44./3.*a3 - 17./6.*u - 5./6.*d - 5./2.*e),
        g2*a2 * (3./2.*a1 + 35./6.*a2 + 12.*a3 - 3./2.*u - 3./2.*d - 1./2.*e),
        g3*a3 * (11./6.*a1 + 9./2.*a2 - 26.*a3 - 2.*u - 2.*d)};
    const std::string names[] = {"g1", "g2", "g3"};
    for (int i = 0; i < 3; ++i)
        check("two-loop beta of " + names[i],
              beta2(set, [&](RGESolver& s) { return s.GetCoefficient(names[i]); }), expected[i], 1.e-10);
}

// QCD: the scalar densities run like the inverse of a quark mass and the
// tensor current like the transversity (six flavours, MSbar, g3^4 terms).
void checkQuarkCurrents()
{
    const auto test = [](const std::string& name, double expected) {
        for (const std::string part : {"R", "I"})
            check("two-loop beta of " + name + part, beta2(
                [&](RGESolver& s) { setGauge(s, 0., 0., g3); s.SetCoefficient(name + part, 1., 0, 1, 1, 2); },
                [&](RGESolver& s) { return s.GetCoefficient(name + part, 0, 1, 1, 2); }),
                  expected * std::pow(g3, 4), 1.e-9);
    };
    test("Cledq", -108.);
    test("Clequ1", -108.);
    test("Clequ3", 172./3.);
}

template <class Solver>
void setPoint(Solver& s)
{
    setGauge(s, g1, g2, g3);
    s.SetCoefficient("lambda", 0.1);
    s.SetCoefficient("mh2", 15000.);
    s.SetCoefficient("YuR", 0.8, 2, 2);
    s.SetCoefficient("YuI", 0.03, 1, 2);
    s.SetCoefficient("YdR", 0.02, 2, 2);
    s.SetCoefficient("YeR", 0.01, 2, 2);
    const double C = 1.e-8;
    s.SetCoefficient("CHG", C);
    s.SetCoefficient("CuBR", C, 2, 2);
    s.SetCoefficient("Cqq1R", C, 2, 2, 2, 2);
    s.SetCoefficient("Clequ3I", C, 0, 0, 2, 2);
}

std::vector<double> results(const RGESolver& s, double unit = 1.e-8)
{
    return {s.GetCoefficient("g3"), s.GetCoefficient("CHG") / unit, s.GetCoefficient("CuHR", 2, 2) / unit,
            s.GetCoefficient("CuBR", 2, 2) / unit, s.GetCoefficient("CHq1R", 2, 2) / unit,
            s.GetCoefficient("Cqq1R", 2, 2, 2, 2) / unit, s.GetCoefficient("CeWI", 0, 0) / unit};
}

// Numeric evolution: numbers of this code. The ones with one loop are those
// of the version before the two-loop option.
void checkEvolution()
{
    const std::vector<double> reference[] = {
        {1.5617953749, 1.76301157056, -1.73348532439, 0.7179237286,
         -0.28748092402, 0.963758196348, 0.0979631893378},
        {1.59449069484, 1.86759101588, -2.38923505346, 0.686686358734,
         -0.300619859947, 0.950416149098, 0.10786697608}};
    for (int loops : {1, 2}) {
        RGESolver s;
        s.SetLoopOrder(loops);
        s.Reset(); // keeps the option
        setPoint(s);
        s.Evolve("Numeric", 10000., 91.2);
        const auto r = results(s);
        for (size_t i = 0; i < r.size(); ++i)
            check(std::to_string(loops) + " loop(s), result " + std::to_string(i), r[i], reference[loops - 1][i], 1.e-8);
    }

    // One loop is the default, and it comes back exactly
    std::vector<double> x[2];
    for (int i : {0, 1}) {
        RGESolver s;
        if (i == 1) {
            s.SetLoopOrder(2);
            s.SetLoopOrder(1);
        }
        setPoint(s);
        s.Evolve("Numeric", 10000., 91.2);
        x[i] = results(s);
    }
    for (size_t i = 0; i < x[0].size(); ++i)
        check("one loop again, result " + std::to_string(i), x[1][i], x[0][i], 0.);
}

// Reading point of the scheme NDR. From xi_rp = 1 to 0 the coefficients of the dipoles change by the terms of Eq. (A.10) of
// arXiv:2601.19974, CeW = 3 g2 s_dip (xi_rp - 1) Yu Clequ3 and CeB = -5 g1 s_dip (xi_rp - 1) Yu Clequ3. At order g3^2 their
// two-loop beta functions change by that times the anomalous dimensions of Yu (-8) and of Clequ3 (8/3).
// s_dip = 1: signs opposite to the printed ones; s_dip = -1: printed signs.
void checkReadingPoint()
{
    constexpr double small = 1.e-3; // for g1, g2 and Yu: other terms are of higher order in them
    const auto dipole = [&](const std::string& name, double xi_rp, double s_dip) {
        return beta2([&](RGESolver& s) {
            s.SetNDRParameters(xi_rp, s_dip);
            setGauge(s, small, small, g3);
            s.SetCoefficient("YuR", small, 2, 2);
            s.SetCoefficient("Clequ3R", 1., 0, 0, 2, 2);
        }, [&](RGESolver& s) { return s.GetCoefficient(name, 0, 0); }) / (small * small * g3 * g3);
    };
    for (double sign : {1., -1.}) {
        check("reading point, CeW", dipole("CeWR", 0., sign) - dipole("CeWR", 1., sign), sign * 16., 1.e-4);
        check("reading point, CeB", dipole("CeBR", 0., sign) - dipole("CeBR", 1., sign), -sign * 80./3., 1.e-4);
    }
}

// Separate orders: tree level + one loop is the one-loop running. Simplified order 2: the sum is the two-loop running
void checkOrders(bool simplified)
{
    RGESolver s, s2;
    s2.SetLoopOrder(2);
    for (RGESolver* p : {&s, &s2}) {
        setPoint(*p);
        p->Evolve("Numeric", 10000., 91.2);
    }
    RGESolverOrders o(simplified);
    setPoint(o);
    o.Evolve("Numeric", 10000., 91.2);
    const double tree = o.GetCoefficient(0, "CHG"), one = o.GetCoefficient(1, "CHG"), two = o.GetCoefficient(2, "CHG");
    check("order 0", tree / 1.e-8, 1., 1.e-12);
    check("orders 0 + 1", (tree + one) / 1.e-8, s.GetCoefficient("CHG") / 1.e-8, 1.e-10);
    check("sum of the orders", o.GetCoefficient(-1, "CHG") / 1.e-8, (tree + one + two) / 1.e-8, 1.e-12);
    if (simplified) check("orders 0 + 1 + 2", (tree + one + two) / 1.e-8, s2.GetCoefficient("CHG") / 1.e-8, 1.e-10);
}

// Order 2 against a known value, the one of checkQuarkCurrents: sign and normalization
void checkOrder2(bool simplified)
{
    RGESolverOrders o(simplified);
    setGauge(o, 0., 0., g3);
    o.SetCoefficient("CledqR", 1., 0, 1, 1, 2);
    o.Evolve("Approximate", 1000., 1000. * std::exp(1.));
    check("order 2 of CledqR", o.GetCoefficient(2, "CledqR", 0, 1, 1, 2) * std::pow(16. * std::pow(std::acos(-1.), 2), 2),
          -108. * std::pow(g3, 4), 1.e-8);
}

// The two definitions of the order 2 against the analytic solution, for CledqR with only g3. With a = g3^2/(16 pi^2) and t = log(mu):
// dC/dt = (c0 a + c1 a^2) C, da/dt = -2 a^2 (b0 + b1 a). Strict: linear in b1 and c1. Simplified: complete solution minus that of one loop
void checkDefinitions()
{
    constexpr double b0 = 7., b1 = 26., c0 = -8., c1 = -108.;
    const double k = 16. * std::pow(std::acos(-1.), 2), a = g3 * g3 / k;
    for (bool simplified : {true, false}) {
        RGESolverOrders o(simplified);
        o.Setepsrel(1.e-9);
        setGauge(o, 0., 0., g3);
        o.SetCoefficient("CledqR", 1., 0, 1, 1, 2);
        o.Evolve("Numeric", 10000., 91.2);
        const double x = a / (1. + 2. * b0 * a * std::log(91.2 / 10000.)); // one loop
        const double U0 = std::pow(x / a, -c0 / (2. * b0));
        const double y = std::pow(o.GetCoefficient(-1, "g3"), 2) / k; // two loops, if simplified
        const double U = std::pow(y / a, -c0 / (2. * b0)) * std::pow((b0 + b1 * y) / (b0 + b1 * a), (c0 / b0 - c1 / b1) / 2.);
        const double strict = -c0 * b1 / (2. * b0 * b0) * x * std::log(x / a) - (c1 / b0 - c0 * b1 / (b0 * b0)) / 2. * (x - a);
        check("orders 0 + 1 of CledqR, analytic", o.GetCoefficient(0, "CledqR", 0, 1, 1, 2) + o.GetCoefficient(1, "CledqR", 0, 1, 1, 2), U0, 1.e-6);
        check(std::string("order 2 of CledqR, analytic, ") + (simplified ? "simplified" : "strict"), o.GetCoefficient(2, "CledqR", 0, 1, 1, 2),
              simplified ? U - U0 : U0 * strict, simplified ? 1.e-6 : 1.e-5); // strict: 5e-6 is the error of the numerical derivative
    }
    RGESolverOrders o, p(true);
    for (RGESolverOrders* q : {&o, &p}) {
        setPoint(*q);
        q->Evolve("Numeric", 10000., 91.2);
    }
    check("simplified by default", o.GetCoefficient(2, "CHG") / 1.e-8, p.GetCoefficient(2, "CHG") / 1.e-8, 0.);
}

// The two setters do not change what the other one has given, in both call orders, before and after an evolution.
// The one-loop matching is only for dimension-6 coefficients.
void checkSetters(bool simplified)
{
    const auto refused = [](RGESolverOrders& o) {
        const double before = o.GetCoefficient(3, "g3");
        int thrown = 0;
        try { o.SetCoefficientOneLoop("g3", 0.01); } catch (const std::invalid_argument&) { ++thrown; }
        try { o.SetCoefficientOneLoop("YuR", 0.01, 2, 2); } catch (const std::invalid_argument&) { ++thrown; }
        try { o.SetCoefficientOneLoop("dg3", 0.01); } catch (const std::invalid_argument&) { ++thrown; }
        check("other parameters refused by SetCoefficientOneLoop", thrown, 3., 0.);
        check("order 3 of g3 after that", o.GetCoefficient(3, "g3"), before, 0.);
    };
    for (bool evolved : {false, true})
        for (bool treeFirst : {false, true}) {
            RGESolverOrders o(simplified);
            o.GenerateSMInitialConditions(3000., "UP", "Numeric");
            refused(o);
            o.SetCoefficient("CHG", 1.e-8);
            o.SetCoefficient("Cqq1R", 1.e-8, 0, 1, 1, 2);
            o.SetCoefficientOneLoop("CHG", 1.e-10);
            o.SetCoefficientOneLoop("Cqq1R", 1.e-10, 0, 1, 1, 2);
            if (evolved) o.Evolve("Numeric", 3000., 3000.); // no running
            refused(o);
            for (bool tree : {treeFirst, !treeFirst}) {
                if (tree) {
                    o.SetCoefficient("CHG", 2.e-8);
                    o.SetCoefficient("Cqq1R", 2.e-8, 0, 1, 1, 2);
                } else o.SetCoefficientOneLoop("CHG", 3.e-10);
            }
            check("order 0 of CHG", o.GetCoefficient(0, "CHG") / 1.e-8, 2., 1.e-12);
            check("order 3 of CHG", o.GetCoefficient(3, "CHG") / 1.e-10, 3., 1.e-10);
            check("sum of the orders of CHG", o.GetCoefficient(-1, "CHG") / 1.e-8, 2.03, 1.e-12);
            check("order 3 of Cqq1", o.GetCoefficient(3, "Cqq1R", 0, 1, 1, 2) / 1.e-10, 1., 1.e-10);
        }
}

// The one-loop matching (order 3) runs as the orders 0 + 1 and has no part in the SM parameters. Six sets of coefficients with
// the same object. g3 changed: 1 after SetCoefficientOneLoop, 2 before it, 3 between two evolutions. Between two evolutions:
// 4 SM parameters generated again, 5 a new one-loop matching, 6 the first one (only CHG, so that it does not run exactly as
// the orders 0 + 1, with the coefficients generated in the first evolution).
void checkMatching(bool simplified)
{
    const double C = 1.e-8;
    RGESolverOrders o(simplified);
    for (int set = 1; set <= 6; set++) {
        o.Reset();
        o.GenerateSMInitialConditions(10000., "UP", "Numeric");
        double strong = o.GetCoefficient(-1, "g3");
        o.SetCoefficient("CHG", C);
        if (set == 2) o.SetCoefficient("g3", strong = g3);
        if (set < 6) {
            o.SetCoefficientOneLoop("CHG", 0.01 * C);
            check("order 3 at the initial scale", o.GetCoefficient(3, "CHG") / C, 0.01, 1.e-12);
            check("g3 at the initial scale, sum of the orders", o.GetCoefficient(-1, "g3"), strong, 1.e-12);
        }
        if (set == 1 || set == 4) o.SetCoefficient("g3", g3);
        if (set > 2) {
            o.Evolve("Numeric", 10000., 1000.);
            if (set == 3) o.SetCoefficient("g3", g3);
            if (set == 4) o.GenerateSMInitialConditions(1000., "UP", "Numeric");
            if (set > 4) o.SetCoefficientOneLoop("CHG", 0.01 * (o.GetCoefficient(0, "CHG") + o.GetCoefficient(1, "CHG")));
        }
        o.Evolve("Numeric", set > 2 ? 1000. : 10000., 91.2);
        check("order 3", o.GetCoefficient(3, "CHG") / (0.01 * C), (o.GetCoefficient(0, "CHG") + o.GetCoefficient(1, "CHG")) / C, set == 6 ? 0.01 : 1.e-4);
        check("g3, order 3", o.GetCoefficient(3, "g3"), 0., 1.e-4);
    }
}

void checkScheme()
{
    RGESolver s;
    bool refused = false;
    try {
        s.SetTwoLoopScheme("unknown");
    } catch (const std::invalid_argument&) {
        refused = true;
    }
    if (!refused || s.GetTwoLoopScheme() != "NDR") {
        std::cerr << "SetTwoLoopScheme accepted an unknown scheme\n";
        ++failures;
    }
}
}

// Changes between two evolutions: the orders 0 + 1, and the order 3, against RGESolver with C and with C + C1
void checkChangesBetweenEvolutions(bool simplified)
{
    const double C = 1.e-6, C1 = 1.e-8;
    const std::string changes[] = {"SetCoefficient of an SM parameter", "SetCoefficient", "GenerateSMInitialConditions", "Setepsrel"};
    for (int k = 0; k < 4; ++k) {
        RGESolverOrders o(simplified);
        o.GenerateSMInitialConditions(10000., "UP", "Numeric");
        o.SetCoefficient("CHG", C);
        o.SetCoefficient("CHB", 2. * C);
        o.SetCoefficientOneLoop("CHG", C1);
        o.Evolve("Numeric", 10000., 1000.);
        const double shift = o.GetCoefficient(3, "CHB");
        if (k == 0) o.SetCoefficient("g3", 1.2);
        if (k == 1) o.SetCoefficient("CHB", 5. * C);
        if (k == 2) o.GenerateSMInitialConditions(1000., "UP", "Numeric");
        if (k == 3) o.Setepsrel(1.e-9);
        o.Evolve("Numeric", 1000., 91.2);
        RGESolver s[2];
        for (int i : {0, 1}) {
            s[i].GenerateSMInitialConditions(10000., "UP", "Numeric");
            s[i].SetCoefficient("CHG", C + i * C1);
            s[i].SetCoefficient("CHB", 2. * C);
            s[i].Evolve("Numeric", 10000., 1000.);
            if (k == 0) s[i].SetCoefficient("g3", 1.2);
            if (k == 1) s[i].SetCoefficient("CHB", 5. * C + i * shift);
            if (k == 2) s[i].GenerateSMInitialConditions(1000., "UP", "Numeric");
            if (k == 3) s[i].Setepsrel(1.e-9);
            s[i].Evolve("Numeric", 1000., 91.2);
        }
        for (auto name : {"CHG", "CHB", "CG"}) {
            check(changes[k] + " between two evolutions, orders 0 + 1 of " + name, (o.GetCoefficient(0, name) + o.GetCoefficient(1, name)) / C, s[0].GetCoefficient(name) / C, 1.e-12);
            check(changes[k] + " between two evolutions, order 3 of " + name, o.GetCoefficient(3, name) / C1, (s[1].GetCoefficient(name) - s[0].GetCoefficient(name)) / C1, 1.e-7);
        }
        check(changes[k] + " between two evolutions, order 3 of g3", o.GetCoefficient(3, "g3"), s[1].GetCoefficient("g3") - s[0].GetCoefficient("g3"), 1.e-12);
    }
}

int main()
{
    checkGaugeCouplings();
    checkQuarkCurrents();
    checkEvolution();
    checkReadingPoint();
    checkDefinitions();
    for (bool simplified : {true, false}) { // definition of the order 2
        checkOrders(simplified);
        checkOrder2(simplified);
        checkSetters(simplified);
        checkMatching(simplified);
        checkChangesBetweenEvolutions(simplified);
    }
    checkScheme();
    return failures != 0;
}
