#ifndef RGESolverOrders_h
#define RGESolverOrders_h

#include "RGESolver.h"
#include <algorithm>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

/**
 * @brief Running with the orders of perturbation theory separated (resummed logarithms).
 *
 * Same calls as RGESolver, without SetLoopOrder; the first argument of GetCoefficient is the order:
 *   0  tree level: coefficient at the initial scale, no running
 *   1  one-loop running: U0 C - C, all powers (alpha L)^n
 *   2  two-loop running: U1 C, all terms alpha (alpha L)^n
 *   3  one-loop matching: U0 C1, only if C1 has been given with SetCoefficientOneLoop (0 otherwise)
 *  -1  sum of all of them
 * where C(mu) = (U0 + U1) C. The orders 2 and 3 are both next-to-leading logarithm.
 *
 * There are two definitions of U1, both complete at next-to-leading logarithm. The one of an object is chosen when it is created:
 *   RGESolverOrders O;         simplified (default): U1 = U(two loops) - U(one loop), so that the orders 0 + 1 + 2 are the evolution
 *                              of RGESolver with two loops. The order 2 also contains terms beyond next-to-leading logarithm, those
 *                              with more than one insertion of the two-loop beta functions;
 *   RGESolverOrders O(false);  strict: U1 = [U(+h) - U(-h)]/2h, where h is the factor of the two-loop terms. Only the terms linear in
 *                              the two-loop beta functions, for a strict expansion by orders. One evolution more.
 *
 * There are two ways to give the coefficients at the initial scale:
 *   all together:  SetCoefficient (for instance in a fit). The two-loop running acts on the whole coefficient;
 *   by orders:     SetCoefficient for the tree-level part and SetCoefficientOneLoop for the one-loop matching, which runs
 *                  only with one loop. The difference between both, U1 C1, is beyond next-to-leading logarithm.
 *
 * The SM parameters are separated as well: they are given at low energy, so that their values at the initial scale already
 * have a two-loop part. Evolve and EvolveToBasis keep the terms of second order in the coefficients that enter through the
 * SM parameters, as RGESolver does; EvolveSMEFTOnly is linear in the coefficients.
 *
 * Both setters can be called in any order, also between two evolutions, and refer to the present scale. SetCoefficient
 * replaces the orders 0, 1 and 2 of a dimension-6 coefficient by one value, order 0, and keeps its order 3;
 * SetCoefficientOneLoop replaces the order 3 and keeps the others. An SM parameter has no matching of its own:
 * SetCoefficient replaces all its orders, and SetCoefficientOneLoop throws std::invalid_argument.
 *
 * Call Reset before the next set of coefficients.
 */
class RGESolverOrders {
public:

    /** @brief Definition of the order 2, simplified or strict: see the description of the class */
    explicit RGESolverOrders(bool simplified = true) : solvers(simplified ? 3 : 4)
    {
        S[2].SetLoopOrder(2);
        if (simplified) return;
        S[3].SetLoopOrder(2);
        S[2].twoLoopWeight = h;
        S[3].twoLoopWeight = -h;
    }
    RGESolverOrders(const RGESolverOrders&) = delete;
    RGESolverOrders& operator=(const RGESolverOrders&) = delete;

    /** @brief Arguments of RGESolver::GenerateSMInitialConditions */
    template<class... A> void GenerateSMInitialConditions(A&&... a)
    {
        ForEach([&](RGESolver& s) { s.GenerateSMInitialConditions(a...); });
        if (matching) ClearSM();
    }

    /** @brief Renormalization scheme of the two-loop part: see RGESolver::SetTwoLoopScheme */
    void SetTwoLoopScheme(const std::string& scheme)
    {
        ForEach([&](RGESolver& s) { s.SetTwoLoopScheme(scheme); });
    }

    void SetNDRParameters(double xi_rp, double s_dip = 1., double pdfY = 0.)
    {
        ForEach([&](RGESolver& s) { s.SetNDRParameters(xi_rp, s_dip, pdfY); });
    }

    /** @brief Relative and absolute errors of the numerical integration, for all the orders: see RGESolver */
    void Setepsrel(double epsrel)
    {
        ForEach([&](RGESolver& s) { s.Setepsrel(epsrel); });
    }

    void Setepsabs(double epsabs)
    {
        ForEach([&](RGESolver& s) { s.Setepsabs(epsabs); });
    }

    /**
     * @brief SM parameter, or dimension-6 coefficient without its order 3: the whole of it, or its tree-level part.
     * @details Arguments of RGESolver::SetCoefficient. The one-loop matching of the coefficient is kept.
     */
    template<class... A> void SetCoefficient(const std::string& name, double value, A... indices)
    {
        ForEach([&](RGESolver& s) { s.SetCoefficient(name, value, indices...); });
        if (matching && !IsDimension6(name)) M->SetCoefficient(name, 0., indices...);
    }

    /**
     * @brief One-loop matching contribution to a dimension-6 coefficient (optional), the order 3. Same arguments.
     * @details It replaces the present order 3 of the coefficient. Any other parameter throws std::invalid_argument and changes nothing.
     */
    template<class... A> void SetCoefficientOneLoop(const std::string& name, double value, A... indices)
    {
        if (!IsDimension6(name)) throw std::invalid_argument("RGESolverOrders::SetCoefficientOneLoop: " + name + " is not a dimension-6 coefficient");
        if (!M) M.reset(new RGESolver);
        if (!matching) ClearSM();
        matching = true;
        M->SetCoefficient(name, value, indices...);
    }

    /** @brief SM parameters and precision to their default values, and all the coefficients to zero */
    void Reset()
    {
        ForEach([](RGESolver& s) { s.Reset(); });
        if (M) M->Reset();
        matching = false;
    }

    void Evolve(std::string method, double muI, double muF)
    {
        Run([&](RGESolver& s) { s.Evolve(method, muI, muF); });
    }

    /** @brief At tree level the rotation uses the Yukawa matrices of the initial scale */
    void EvolveToBasis(std::string method, double muI, double muF, std::string basis)
    {
        Run([&](RGESolver& s) { s.EvolveToBasis(method, muI, muF, basis); });
        S[0].GoToBasis(basis);
    }

    /** @brief Evolution with stored matrices: those of RGESolver with one and two loops, or (strict) one loop, factor +h and factor -h */
    void EvolveSMEFTOnly(double muI, double muF)
    {
        Run([&](RGESolver& s) { s.EvolveSMEFTOnly(muI, muF); });
    }

    void EvolveSMOnly(std::string method, double muI, double muF)
    {
        Run([&](RGESolver& s) { s.EvolveSMOnly(method, muI, muF); });
    }

    /** @brief GetCoefficient(order, name, indices): see the description of the class */
    template<class... A> double GetCoefficient(int order, const A&... a) const
    {
        switch (order) {
            case 0: return S[0].GetCoefficient(a...);
            case 1: return S[1].GetCoefficient(a...) - S[0].GetCoefficient(a...);
            case 2: return solvers == 3 ? S[2].GetCoefficient(a...) - S[1].GetCoefficient(a...)
                                        : (S[2].GetCoefficient(a...) - S[3].GetCoefficient(a...)) / (2. * h);
            case 3: return matching ? M->GetCoefficient(a...) : 0.;
            case -1: return GetCoefficient(0, a...) + GetCoefficient(1, a...) + GetCoefficient(2, a...) + GetCoefficient(3, a...);
        }
        std::cout << "WARNING: RGESolverOrders::GetCoefficient: the order must be -1, 0, 1, 2 or 3, not " << order << std::endl;
        return 0.;
    }

private:

    /** @brief Applies f(solver) to the solvers of the orders 0 to 2. The order 3 does not change */
    template<class F> void ForEach(F f)
    {
        for (int k = 0; k < solvers; k++) f(S[k]);
    }

    static bool IsDimension6(const std::string& name) { return name.compare(0, 1, "C") == 0; }

    /** @brief No order 3 in the SM parameters (elements 0 to 58 of the array of parameters) */
    void ClearSM()
    {
        M->Init();
        std::fill(M->x, M->x + 59, 0.);
        M->Update();
    }

    /** @brief M += factor S[1]: SM parameters, their shifts (dg1, ...) and coefficients */
    void AddToM(double factor)
    {
        typedef RGESolver R;
        S[1].Init();
        M->Init();
        for (int i = 0; i < NX; i++) M->x[i] += factor * S[1].x[i];
        M->Update();
        for (auto d : {&R::dg1, &R::dg2, &R::dg3, &R::dmh2, &R::dlambda}) (*M).*d += factor * S[1].*d;
        for (auto d : {&R::dyuR, &R::dyuI, &R::dydR, &R::dydI, &R::dyeR, &R::dyeI})
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) ((*M).*d)(i, j) += factor * (S[1].*d)(i, j);
    }

    /**
     * @brief Evolves all the solvers but the first.
     * @details M has the order 3 before and after. It runs together with S[1], as C + C1, with the same SM parameters.
     */
    template<class F> void Run(F evolve)
    {
        if (matching) {
            AddToM(1.);
            M->basisAtLambda = S[1].basisAtLambda;
            M->epsrel_ = S[1].epsrel_;
            M->epsabs_ = S[1].epsabs_;
        }
        for (int k = 1; k < solvers; k++) evolve(S[k]);
        if (matching) {
            evolve(*M);
            AddToM(-1.);
        }
    }

    static constexpr double h = 0.1;
    const int solvers; // in use: 3 simplified, 4 strict
    RGESolver S[4]; // coefficients at the initial scale; one loop; two loops, or (strict) one loop + h * two loops; one loop - h * two loops
    std::unique_ptr<RGESolver> M; // order 3: one-loop matching
    bool matching = false; // M has an order 3
};

#endif
