// Two-loop running: option SetLoopOrder(2) of RGESolver.
// Compiled apart from RGESolver.cpp: in the same file the compiler treats the one-loop functions differently (HEPfit fits 1 % slower).
// The option replaces the functions given to GSL by func2Loop and funcSMOnly2Loop = one-loop functions + two-loop terms.
#include "RGESolver.h"
#include "BetaFunction2Loop_NDR.cpp"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {

// Renormalization schemes. A new scheme needs one line here and its two functions: the two-loop beta functions, without the
// factor 1/(16 pi^2)^2, of all the parameters and of the SM parameters only (arguments as in BetaFunction2Loop_NDR.cpp; the ones
// that a scheme does not need are ignored).
struct Scheme {
    const char* name;
    void (*beta2)(const double* y, double* f, double xi_rp, double s_dip, double pdfY, bool smeftInSM);
    void (*beta2SM)(const double* y, double* f, double pdfY);
};
const Scheme schemes[] = {
    {"NDR", beta2loop_NDR::beta2, beta2loop_NDR::beta2SM}, // the first one is the default
};

}

void RGESolver::SetLoopOrder(int order)
{
    if (order != 1 && order != 2) {
        std::cout << "WARNING: SetLoopOrder(" << order << "): the loop order must be 1 or 2. Not changed" << std::endl;
        return;
    }
    if (order == loopOrder) return;
    loopOrder = order;
    sys.function = order == 2 ? func2Loop : func;
    sys.params = order == 2 ? static_cast<void*> (this) : static_cast<void*> (&SMEFTinSMbeta);
    sysSMOnly.function = order == 2 ? funcSMOnly2Loop : funcSMOnly;
    sysSMOnly.params = order == 2 ? this : NULL;
    cachedBasis = CachedBasis::Empty; // the matrix in memory is of the other order
}

void RGESolver::SetTwoLoopScheme(const std::string& scheme)
{
    int i = 0;
    std::string names;
    for (const Scheme& s : schemes) {
        if (scheme == s.name) {
            if (i != scheme_ && loopOrder == 2) cachedBasis = CachedBasis::Empty;
            scheme_ = i;
            return;
        }
        names += std::string(" ") + s.name;
        i++;
    }
    throw std::invalid_argument("RGESolver::SetTwoLoopScheme: scheme \"" + scheme + "\" not available. Available:" + names);
}

std::string RGESolver::GetTwoLoopScheme() const
{
    return schemes[scheme_].name;
}

void RGESolver::SetNDRParameters(double xi_rp, double s_dip, double pdfY)
{
    if (xi_rp == xi_rp_ && s_dip == s_dip_ && pdfY == pdfY_) return;
    xi_rp_ = xi_rp;
    s_dip_ = s_dip;
    pdfY_ = pdfY;
    if (loopOrder == 2) cachedBasis = CachedBasis::Empty;
}

std::string RGESolver::LoopTag() const
{
    if (loopOrder == 1) return "";
    std::string tag = "_2L";
    if (GetTwoLoopScheme() != schemes[0].name) tag += "_" + GetTwoLoopScheme();
    auto add = [&](const char* name, double value) {
        char text[64];
        std::snprintf(text, sizeof(text), "_%s%.15g", name, value);
        tag += text;
    };
    if (xi_rp_ != 1.) { // s_dip multiplies (xi_rp - 1)
        add("xi", xi_rp_);
        add("s", s_dip_);
    }
    if (pdfY_ != 0.) add("Y", pdfY_);
    if (twoLoopWeight != 1.) add("w", twoLoopWeight);
    return tag;
}

int RGESolver::func2Loop(double logmu, const double y[], double f[], void* params)
{
    const RGESolver& S = *static_cast<const RGESolver*> (params);
    bool smeftInSM = S.SMEFTinSMbeta;
    func(logmu, y, f, &smeftInSM);
    double g[dim];
    schemes[S.scheme_].beta2(y, g, S.xi_rp_, S.s_dip_, S.pdfY_, smeftInSM);
    const double k = S.twoLoopWeight / (256. * M_PI * M_PI * M_PI * M_PI);
    for (int i = 0; i < dim; i++) f[i] += k * g[i];
    return GSL_SUCCESS;
}

int RGESolver::funcSMOnly2Loop(double logmu, const double y[], double f[], void* params)
{
    const RGESolver& S = *static_cast<const RGESolver*> (params);
    funcSMOnly(logmu, y, f, NULL);
    double g[59];
    schemes[S.scheme_].beta2SM(y, g, S.pdfY_);
    const double k = S.twoLoopWeight / (256. * M_PI * M_PI * M_PI * M_PI);
    for (int i = 0; i < 59; i++) f[i] += k * g[i];
    return GSL_SUCCESS;
}
