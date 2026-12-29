#ifndef RGESolverOrders_h
#define RGESolverOrders_h

#include "RGESolver.h"
#include <algorithm>
#include <iostream>
#include <memory>

/**
 * @brief Running with the orders of perturbation theory separated (resummed logarithms).
 *
 * Same calls as RGESolver, without SetLoopOrder; the first argument of GetCoefficient is the order:
 *   0  tree level: coefficient at the initial scale, no running
 *   1  one-loop running: U0 C - C, all powers (alpha L)^n
 *   2  two-loop running: U1 C, linear in the two-loop beta functions, all terms alpha (alpha L)^n
 *   3  one-loop matching: U0 C1, only if C1 has been given with SetCoefficientOneLoop (0 otherwise)
 *  -1  sum of all of them
 * where C(mu) = (U0 + U1) C. The orders 2 and 3 are both next-to-leading logarithm.
 *
 * There are two ways to give the coefficients at the initial scale:
 *   all together:  SetCoefficient (for instance in a fit). The two-loop running acts on the whole coefficient;
 *   by orders:     SetCoefficient for the tree-level part and SetCoefficientOneLoop for the one-loop matching, which runs
 *                  only with one loop. The difference between both, U1 C1, is beyond next-to-leading logarithm.
 *
 * The SM parameters are separated as well: they are given at low energy, so that their values at the initial scale already
 * have a two-loop part. Evolve and EvolveToBasis keep the terms of second order in the coefficients that enter through the
 * SM parameters, as RGESolver does; EvolveSMEFTOnly is linear in the coefficients.
 * U1 = [U(+h) - U(-h)]/2h, where h is the factor of the two-loop terms.
 * Call Reset before the next set of coefficients.
 */
class RGESolverOrders {
public:

    RGESolverOrders()
    {
        for (int k = 2; k < 4; k++) {
            S[k].SetLoopOrder(2);
            S[k].twoLoopWeight = k == 2 ? h : -h;
        }
    }
    RGESolverOrders(const RGESolverOrders&) = delete;
    RGESolverOrders& operator=(const RGESolverOrders&) = delete;

    /** @brief Applies f(solver) to all the solvers, for any other setting: ForEach([](RGESolver& s) { s.Setepsrel(1e-5); }) */
    template<class F> void ForEach(F f)
    {
        for (auto& s : S) f(s);
        if (added) f(*M); // after an evolution M has C + C1
    }

    /** @brief Arguments of RGESolver::GenerateSMInitialConditions */
    template<class... A> void GenerateSMInitialConditions(A&&... a)
    {
        ForEach([&](RGESolver& s) { s.GenerateSMInitialConditions(a...); });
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

    /** @brief Coefficient at the initial scale: the whole of it, or its tree-level part. Arguments of RGESolver::SetCoefficient */
    template<class... A> void SetCoefficient(const A&... a)
    {
        for (auto& s : S) s.SetCoefficient(a...);
        if (added) M->SetCoefficient(a...); // after an evolution M has C + C1
    }

    /** @brief One-loop matching contribution to the coefficient at the initial scale (optional). Same arguments */
    template<class... A> void SetCoefficientOneLoop(const std::string& name, double value, A... indices)
    {
        if (!M) M.reset(new RGESolver);
        if (!matching) { // no SM parameters in the order 3; Run copies those of S[1]
            M->Init();
            std::fill(M->x, M->x + 59, 0.);
            M->Update();
        }
        M->SetCoefficient(name, value + (added ? S[1].GetCoefficient(name, indices...) : 0.), indices...);
        matching = true;
    }

    /** @brief SM parameters to their default values and all the coefficients to zero */
    void Reset()
    {
        ForEach([](RGESolver& s) { s.Reset(); });
        if (M) M->Reset();
        matching = added = false;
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

    /** @brief Evolution with stored matrices, three for each pair of scales: one loop, factor +h, factor -h */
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
            case 2: return (S[2].GetCoefficient(a...) - S[3].GetCoefficient(a...)) / (2. * h);
            case 3: return !matching ? 0. : M->GetCoefficient(a...) - (added ? S[1].GetCoefficient(a...) : 0.);
            case -1: return GetCoefficient(0, a...) + GetCoefficient(1, a...) + GetCoefficient(2, a...) + GetCoefficient(3, a...);
        }
        std::cout << "WARNING: RGESolverOrders::GetCoefficient: the order must be -1, 0, 1, 2 or 3, not " << order << std::endl;
        return 0.;
    }

private:

    /** @brief to = from for the SM parameters (elements 0 to 58 of the array of parameters), to += from for the coefficients */
    static void Copy(RGESolver& to, RGESolver& from, int first, int end)
    {
        from.Init();
        to.Init();
        for (int i = first; i < end; i++) to.x[i] = from.x[i] + (i < 59 ? 0. : to.x[i]);
        to.Update();
    }

    /** @brief Evolves all the solvers but the first. M runs C + C1, so that the order 3 is its difference with S[1] */
    template<class F> void Run(F evolve)
    {
        if (matching && !added) {
            Copy(*M, S[1], 0, 59);
            Copy(*M, S[1], 59, NX);
            M->basisAtLambda = S[1].basisAtLambda;
            added = true;
        }
        if (matching) {
            M->epsrel_ = S[1].epsrel_;
            M->epsabs_ = S[1].epsabs_;
        }
        for (int k = 1; k < 4; k++) evolve(S[k]);
        if (matching) evolve(*M);
    }

    static constexpr double h = 0.1;
    RGESolver S[4]; // coefficients at the initial scale; one loop; one loop + h * two loops; one loop - h * two loops
    std::unique_ptr<RGESolver> M; // one-loop matching
    bool matching = false, added = false;
};

#endif
