// BetaFunction.cpp: one-loop beta functions of the SMEFT in the Warsaw basis (RGESolver::func).
// Source: arXiv:2601.19974 (Born, Fuentes-Martin, Thomsen), translated to the Warsaw basis and to the conventions of RGESolver.
// Equal to the formulas of 1308.2627, 1310.4838 and 1312.2014, written by hand in tests/BetaFunctionReference.cpp; tests/OneLoopReference.cpp compares them.
// Numbers instead of symbols, as in the source: NC = 3, Yh = 1/2, Yq = 1/6, Yu = 2/3, Yd = -1/3, Yl = -1/2, Ye = -1; for example (Yq + Yu) g1 = 5/6 g1.
// Written by tools/TwoLoop_NDR/regenerate.sh from the ancillary file of version 2. Do not edit the formulas by hand.
// The sums are sum_a C[.. a ..] M[a, r] or, with x after the name of the matrix M, sum_a M[r, a] C[.. a ..]. In C_tr231, M = 1.
//
// Notation
//   u, d, e          Yukawa matrices Yu, Yd, Ye;  U, D, E  their hermitian conjugates;  Uud = Yu^+ Yu Yd, ...;  one = unit matrix
//   tr_uU, ...       traces;  g1_2 = g1^2, ...;  mh2 = 2 lambda v^2
//   C_c              complex conjugate of the coefficient C;   X_T  transpose of the matrix X
//   C_pUu_rd         coefficient C (indices p r s t) with its index p contracted with Yu^+ Yu and its index r with Yd
//   C_tr23dD         coefficient C with its indices 2, 3 (counted from 0) contracted with Yd Yd^+: matrix in the two other indices
//   n_...            the same with all indices contracted: complex number
// Each function beta_X() writes dX/dln(mu) * 16 pi^2. Terms related by hermitian conjugation or by the flavour symmetry of X are written once
// and added by store(): numbers and hermitian coefficients + h.c.; Cll, Cqq1, Cqq3, Cuu, Cdd + (pr <-> st) + h.c.; Cee also (p <-> s).
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cstring>

namespace beta1loop {

struct Num { double r, i; };
struct Mat { double v[18]; double operator[](int k) const { return v[k]; } };        // [i j] = 3 i + j
struct Ten { double v[162]; double operator[](int k) const { return v[k]; } };       // [i j k l] = 27 i + 9 j + 3 k + l

// A = EXPR, A += EXPR, A += i EXPR for all the elements k of a matrix (M) or of a tensor (T)
#define SETM(A, EXPR) { double *__restrict a_ = (A).v; for (int k = 0; k < 18; k++) a_[k] = EXPR; }
#define ADDM(A, EXPR) { double *__restrict a_ = (A).v; for (int k = 0; k < 18; k++) a_[k] += EXPR; }
#define ADDIM(A, EXPR) { Mat b_; SETM(b_, EXPR) for (int k = 0; k < 18; k += 2) { (A).v[k] -= b_.v[k + 1]; (A).v[k + 1] += b_.v[k]; } }
#define SETT(A, EXPR) { double *__restrict a_ = (A).v; for (int k = 0; k < 162; k++) a_[k] = EXPR; }
#define ADDT(A, EXPR) { double *__restrict a_ = (A).v; for (int k = 0; k < 162; k++) a_[k] += EXPR; }
#define ADDIT(A, EXPR) { Ten b_; SETT(b_, EXPR) for (int k = 0; k < 162; k += 2) { (A).v[k] -= b_.v[k + 1]; (A).v[k + 1] += b_.v[k]; } }
template<class X> inline void zero(X &a) { std::fill(a.v, a.v + sizeof(a.v) / sizeof(double), 0.); }

static const int STR[4] = {27, 9, 3, 1};

// one complex number as a vector of two doubles (extension of gcc and clang); z w = z Re(w) + swap(z) (-Im(w), Im(w))
typedef double Cx __attribute__((vector_size(16)));
inline Cx get(const double *p) { Cx a; std::memcpy(&a, p, 16); return a; }
inline void put(double *p, Cx a) { std::memcpy(p, &a, 16); }
inline Cx both(double a) { const Cx b = {a, a}; return b; }
inline Cx alt(double a) { const Cx b = {-a, a}; return b; }
#if defined(__clang__)
inline Cx swap(Cx a) { return __builtin_shufflevector(a, a, 1, 0); }
#else
inline Cx swap(Cx a) { typedef long long Ix __attribute__((vector_size(16))); const Ix m = {1, 0}; return __builtin_shuffle(a, m); }
#endif

// slot<m>(o, x, w): o += x with its index m contracted with the matrix w: sum_a x[..a..] w[a, m]; slotT<m>: sum_a w[m, a] x[..a..]
// (for matrices slot<0>: w^T x, slotT<0>: w x, slot<1>: x w, slotT<1>: x w^T). setslot: o = ...
// S = stride of the index m, N = number of elements, T = transposed w, ADD = add to o
template<int S, int N, bool T, bool ADD> static void contract(double *o, const double *x, const double *w)
{
    Cx r[9], s[9];                                                                     // [3 e + a]
    for (int e = 0; e < 3; e++) for (int a = 0; a < 3; a++) { const double *z = w + 2 * (T ? 3 * e + a : 3 * a + e); r[3 * e + a] = both(z[0]); s[3 * e + a] = alt(z[1]); }
    for (int n = 0, l = 0; n < N / 3; n++) {
        const Cx a = get(x), b = get(x + 2 * S), c = get(x + 4 * S), ia = swap(a), ib = swap(b), ic = swap(c);
        Cx p = a * r[0], q = a * r[3], t = a * r[6];
        p += ia * s[0]; q += ia * s[3]; t += ia * s[6];
        p += b * r[1];  q += b * r[4];  t += b * r[7];
        p += ib * s[1]; q += ib * s[4]; t += ib * s[7];
        p += c * r[2];  q += c * r[5];  t += c * r[8];
        p += ic * s[2]; q += ic * s[5]; t += ic * s[8];
        if (ADD) { p += get(o); q += get(o + 2 * S); t += get(o + 4 * S); }
        put(o, p); put(o + 2 * S, q); put(o + 4 * S, t);
        const int d = ++l < S ? 2 : 4 * S + 2; if (l == S) l = 0;
        o += d; x += d;
    }
}
#define STRIDE(m, R) (m == R - 1 ? 1 : m == R - 2 ? 3 : m == R - 3 ? 9 : 27)
template<int m> inline void slot(Ten &o, const Ten &x, const Mat &w) { contract<STRIDE(m, 4), 81, false, true>(o.v, x.v, w.v); }
template<int m> inline void slotT(Ten &o, const Ten &x, const Mat &w) { contract<STRIDE(m, 4), 81, true, true>(o.v, x.v, w.v); }
template<int m> inline void slot(Mat &o, const Mat &x, const Mat &w) { contract<STRIDE(m, 2), 9, false, true>(o.v, x.v, w.v); }
template<int m> inline void slotT(Mat &o, const Mat &x, const Mat &w) { contract<STRIDE(m, 2), 9, true, true>(o.v, x.v, w.v); }
template<int m> inline void setslot(Ten &o, const Ten &x, const Mat &w) { contract<STRIDE(m, 4), 81, false, false>(o.v, x.v, w.v); }
template<int m> inline void setslotT(Ten &o, const Ten &x, const Mat &w) { contract<STRIDE(m, 4), 81, true, false>(o.v, x.v, w.v); }
template<int m> inline void setslot(Mat &o, const Mat &x, const Mat &w) { contract<STRIDE(m, 2), 9, false, false>(o.v, x.v, w.v); }
template<int m> inline void setslotT(Mat &o, const Mat &x, const Mat &w) { contract<STRIDE(m, 2), 9, true, false>(o.v, x.v, w.v); }
// trace<i, j>(o, x, w): o[c, d] = sum_ab x[..a..b..] w[a, b], a and b in the positions i < j of x; traceT: w[b, a]; trace1: w = unit matrix
template<int i, int j, bool T> static void trace_(Mat &o, const Ten &x, const Mat &w)
{
    const int c = i > 0 ? 0 : j > 1 ? 1 : 2, d = j < 3 ? 3 : i < 2 ? 2 : 1;
    Cx r[9], s[9]; for (int k = 0; k < 9; k++) r[k] = s[k] = both(0.);
    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) {
        const int l = 2 * (T ? 3 * b + a : 3 * a + b); const Cx wr = both(w.v[l]), wi = both(w.v[l + 1]); const double *t = x.v + 2 * (a * STR[i] + b * STR[j]);
        for (int p = 0; p < 3; p++) for (int q = 0; q < 3; q++) { const Cx z = get(t + 2 * (p * STR[c] + q * STR[d])); r[3 * p + q] += z * wr; s[3 * p + q] += z * wi; }
    }
    for (int k = 0; k < 9; k++) put(o.v + 2 * k, r[k] + swap(s[k]) * alt(1.));
}
template<int i, int j> static void trace1(Mat &o, const Ten &x)
{
    const int c = i > 0 ? 0 : j > 1 ? 1 : 2, d = j < 3 ? 3 : i < 2 ? 2 : 1, s = 2 * (STR[i] + STR[j]);
    for (int p = 0; p < 3; p++) for (int q = 0; q < 3; q++) { const double *t = x.v + 2 * (p * STR[c] + q * STR[d]); put(o.v + 2 * (3 * p + q), get(t) + get(t + s) + get(t + 2 * s)); }
}
template<int i, int j> inline void trace(Mat &o, const Ten &x, const Mat &w) { trace_<i, j, false>(o, x, w); }
template<int i, int j> inline void traceT(Mat &o, const Ten &x, const Mat &w) { trace_<i, j, true>(o, x, w); }
template<bool T> static Num full_(const Mat &x, const Mat &w)
{
    Num n = {0., 0.};
    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) {
        const int k = 2 * (3 * a + b), l = T ? 2 * (3 * b + a) : k; n.r += x.v[k] * w.v[l] - x.v[k + 1] * w.v[l + 1]; n.i += x.v[k] * w.v[l + 1] + x.v[k + 1] * w.v[l];
    }
    return n;
}
inline Num full(const Mat &x, const Mat &w) { return full_<false>(x, w); }           // sum_ab x[a, b] w[a, b]
inline Num fullT(const Mat &x, const Mat &w) { return full_<true>(x, w); }           // sum_ab x[a, b] w[b, a]
inline Num full1(const Mat &x) { return Num{x.v[0] + x.v[8] + x.v[16], x.v[1] + x.v[9] + x.v[17]}; }
static void transpose(Mat &o, const Mat &x) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) put(o.v + 2 * (3 * i + j), get(x.v + 2 * (3 * j + i))); }
static void dagger(Mat &o, const Mat &x) { transpose(o, x); for (int k = 1; k < 18; k += 2) o.v[k] = -o.v[k]; }
static void addz(Mat &o, double zr, double zi, const Mat &w)                         // o += (zr + i zi) w
{
    const Cx r = both(zr), s = alt(zi); for (int k = 0; k < 18; k += 2) { const Cx a = get(w.v + k); put(o.v + k, get(o.v + k) + (a * r + swap(a) * s)); }
}
static void addz1(Mat &o, double zr, double zi) { for (int k = 0; k < 18; k += 8) { o.v[k] += zr; o.v[k + 1] += zi; } }
static void outer(Ten &o, const Mat &a, const Mat &b)                                // o[i j k l] += a[i j] b[k l]
{
    for (int i = 0; i < 9; i++) {
        const Cx r = both(a.v[2 * i]), s = alt(a.v[2 * i + 1]); double *p = o.v + 18 * i;
        for (int j = 0; j < 18; j += 2) { const Cx z = get(b.v + j); put(p + j, get(p + j) + (z * r + swap(z) * s)); }
    }
}
static void outer1(Ten &o, const Mat &a)                                             // b = 1
{
    for (int i = 0; i < 9; i++) for (int j = 0; j < 9; j += 4) { double *p = o.v + 2 * (9 * i + j); put(p, get(p) + get(a.v + 2 * i)); }
}
static void outer1r(Ten &o, const Mat &b)                                            // a = 1
{
    for (int i = 0; i < 9; i += 4) for (int j = 0; j < 18; j++) o.v[18 * i + j] += b.v[j];
}
// permute<a, b, c, d>(o, x): o += x, where the indices 0, 1, 2, 3 of x are the indices a, b, c, d of o
template<int a, int b, int c, int d> static void permute(Ten &o, const Ten &x)
{
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
        double *p = o.v + 2 * (i * STR[a] + j * STR[b] + k * STR[c] + l * STR[d]); put(p, get(p) + get(x.v + 2 * (27 * i + 9 * j + 3 * k + l)));
    }
}

// ---------------------------------------------------------------- layout of the array y (RGESolver::Init) and flavour symmetries
struct Coef {
    struct Comp { int re, im; double sign; };              // positions of the real and imaginary parts in y (im < 0: zero)
    int rank, cls; std::vector<Comp> comp;                 // all the components
    std::vector<int> indep, from; std::vector<double> sg;  // independent components; components to be added to each of them, and sign of the imaginary part
    int size() const { return rank == 0 ? 1 : rank == 2 ? 9 : 81; }
};
struct Layout {
    struct Sym { int p[4]; bool conj; };                   // C[i0 i1 i2 i3] = C[i_p0 i_p1 i_p2 i_p3] (complex conjugated)
    std::vector<Coef> C; int n;
    // cls as in RGESolver: 0 number, 1 general matrix, 2 hermitian, 5 general, 6, 7, 8 four-fermion with the symmetries of Cll, Clq1, Cee
    static std::vector<Sym> symmetries(int cls)
    {
        std::vector<Sym> g(1, Sym{{0, 1, 2, 3}, false});
        auto close = [&](Sym s) {
            for (size_t k = 0; k < g.size(); k++) {
                Sym t; t.conj = g[k].conj != s.conj; for (int i = 0; i < 4; i++) t.p[i] = g[k].p[s.p[i]];
                bool is = false; for (auto &u : g) is |= u.conj == t.conj && std::equal(u.p, u.p + 4, t.p);
                if (!is) g.push_back(t);
            }
        };
        if (cls == 2 || cls > 5) close(Sym{{1, 0, 3, 2}, true});
        for (int k = 0; k < 2; k++) { if (cls == 6 || cls == 8) close(Sym{{2, 3, 0, 1}, false}); if (cls == 8) close(Sym{{2, 1, 0, 3}, false}); }
        return g;
    }
    void add(int cls)
    {
        Coef c; c.cls = cls; c.rank = cls == 0 ? 0 : cls < 3 ? 2 : 4; const int N = c.size(); c.comp.resize(N);
        if (cls == 0) { c.comp[0] = Coef::Comp{n++, -1, 0.}; C.push_back(c); return; }
        const std::vector<Sym> g = symmetries(cls); std::vector<int> rep(N), self(N, 0); std::vector<char> cj(N, 0); int nr = 0, ni = 0;
        for (int k = 0; k < N; k++) {
            int x[4] = {0, 0, 0, 0}; if (c.rank == 2) { x[0] = k / 3; x[1] = k % 3; } else for (int i = 0; i < 4; i++) x[i] = k / STR[i] % 3;
            rep[k] = k;
            for (auto &s : g) {
                int q = 0; for (int i = 0; i < c.rank; i++) q = 3 * q + x[s.p[i]];
                if (q == k && s.conj) self[k] = 1;
                if (q < rep[k]) { rep[k] = q; cj[k] = s.conj; }
            }
            if (rep[k] == k) { c.indep.push_back(k); nr++; ni += !self[k]; }
        }
        int a = n, b = n + nr;
        for (int k : c.indep) c.comp[k] = Coef::Comp{a++, self[k] ? -1 : b++, 1.};
        for (int k = 0; k < N; k++) if (rep[k] != k) { c.comp[k] = c.comp[rep[k]]; if (cj[k]) c.comp[k].sign = -1.; }
        n += nr + ni;
        for (int k : c.indep) for (auto &s : g) { int q = 0; for (int i = 0; i < c.rank; i++) q = 3 * q + k / STR[s.p[i] + 4 - c.rank] % 3; c.from.push_back(q); c.sg.push_back(s.conj ? -1. : 1.); }
        C.push_back(c);
    }
    Layout() : n(0) { for (const char *c = "0000011100000000000000011111111111222222216667786677777777777755555"; *c; c++) add(*c - '0'); if (n != 2558) throw std::logic_error("BetaFunction: wrong number of parameters"); }
};
static const Layout &layout() { static const Layout l; return l; }
enum { ig2, ig1, ig3, ilambda, imh2, iYu, iYd, iYe, iCG, iCGtilde, iCW, iCWtilde, iCH, iCHbox, iCHD, iCHG, iCHB, iCHW, iCHWB, iCHGtilde, iCHBtilde, iCHWtilde, iCHWtildeB, iCuH, iCdH, iCeH, iCeW, iCeB, iCuG, iCuW, iCuB, iCdG, iCdW, iCdB, iCHl1, iCHl3, iCHe, iCHq1, iCHq3, iCHu, iCHd, iCHud, iCll, iCqq1, iCqq3, iClq1, iClq3, iCee, iCuu, iCdd, iCeu, iCed, iCud1, iCud8, iCle, iClu, iCld, iCqe, iCqu1, iCqu8, iCqd1, iCqd8, iCledq, iCquqd1, iCquqd8, iClequ1, iClequ3 };                                           // coefficients in the order of y

template<class X> static void load(X &a, const double *y, int c, bool conj)
{
    const Coef &C = layout().C[c]; const int N = C.size(); const double s = conj ? -1. : 1.;
    for (int k = 0; k < N; k++) { const Coef::Comp &p = C.comp[k]; a.v[2 * k] = y[p.re]; a.v[2 * k + 1] = p.im < 0 ? 0. : s * p.sign * y[p.im]; }
}
// f (+)= sum of b over the symmetries of the coefficient
template<class X> static void store(double *f, int c, const X &b, bool add = false)
{
    const Coef &C = layout().C[c]; const int g = (int)(C.from.size() / C.indep.size()); const int *q = C.from.data(); const double *s = C.sg.data();
    for (int k : C.indep) {
        double r = 0., i = 0.; for (int j = 0; j < g; j++, q++, s++) { r += b.v[2 * *q]; i += *s * b.v[2 * *q + 1]; }
        const Coef::Comp &p = C.comp[k]; f[p.re] = r + (add ? f[p.re] : 0.); if (p.im >= 0) f[p.im] = i + (add ? f[p.im] : 0.);
    }
}

// ---------------------------------------------------------------- the beta functions
struct Work {
    struct { double g1, g2, g3, lambda, mh2, g1_2, g1_3, g1_4, g2_2, g2_3, g2_4, g3_2,
        g3_3, lambda_2, mh2_2, tr_dD, tr_eE, tr_uU, tr_dDdD, tr_eEeE, tr_uUuU, CG, CGtilde, CH,
        CHB, CHBtilde, CHD, CHG, CHGtilde, CHW, CHWB, CHWtilde, CHWtildeB, CHbox, CW, CWtilde; } c;
    Mat one, D, E, U, d, e, u, Dd, Ee, Uu, dD, dU, eE,
        uD, uU, DdD, DdU, EeE, UuD, UuU, dDd, dUu, eEe, uDd, uUu,
        dDdD, eEeE, uUuU, U_T, d_T, dU_T, e_T, u_T;
    Mat CuH, CuH_c, CdH, CdH_c, CeH, CeH_c, CeW, CeB, CuG, CuW, CuB, CdG,
        CdW, CdB, CHl1, CHl3, CHe, CHq1, CHq3, CHu, CHd, CHud, CHud_c, CuH_c_T,
        Clequ1_c_tr01E, Clequ1_c_tr01E_T, Cqu1_tr03ux, Cqu1_tr03ux_T, Cqu8_tr03ux, Cqu8_tr03ux_T, Cquqd1_c_tr03D, Cquqd1_c_tr23D, Cquqd1_c_tr23D_T, Cquqd8_c_tr03D, CdH_c_T, Cledq_tr01ex,
        Cqd1_tr03dx, Cqd1_tr03dx_T, Cqd8_tr03dx, Cqd8_tr03dx_T, Cquqd1_c_tr01U, Cquqd1_c_tr01U_T, Cquqd1_c_tr12Ux, Cquqd1_c_tr12Ux_T, Cquqd8_c_tr12Ux, Cquqd8_c_tr12Ux_T, CHud_c_T, CeH_c_T,
        Cle_tr03ex, Cle_tr03ex_T, Cledq_c_tr23d, Cledq_c_tr23d_T, Clequ1_c_tr23U, Clequ1_c_tr23U_T, Clequ1_tr01ex, Clequ1_tr01eEex, Cqu1_tr12U, Cqu1_tr12UuU, Cqu8_tr12U, Cqu8_tr12UuU,
        Cquqd1_tr03dx, Cquqd1_tr03dx_T, Cquqd1_tr03dDdx, Cquqd1_tr03dDdx_T, Cquqd1_tr23dx, Cquqd1_tr23dDdx, Cquqd8_tr03dx, Cquqd8_tr03dx_T, Cquqd8_tr03dDdx, Cquqd8_tr03dDdx_T, Cledq_c_tr01E, Cledq_c_tr01E_T,
        Cledq_c_tr01EeE, Cledq_c_tr01EeE_T, Cqd1_tr12D, Cqd1_tr12DdD, Cqd8_tr12D, Cqd8_tr12DdD, Cquqd1_tr01ux, Cquqd1_tr01uUux, Cquqd1_tr12u, Cquqd1_tr12uUu, Cquqd8_tr12u, Cquqd8_tr12uUu,
        Cle_tr12E, Cle_tr12EeE, Cledq_tr23Dx, Cledq_tr23DdDx, Clequ1_tr23ux, Clequ1_tr23uUux, Clequ3_tr23ux, Clequ3_tr01ex, Cld_tr231, Cld_tr23dDx, Cle_tr231, Cle_tr23eEx,
        Cll_tr121, Cll_tr12Ee, Cll_tr231, Cll_tr23Eex, Clq1_tr231, Clq1_tr23Ddx, Clq1_tr23Uux, Clu_tr231, Clu_tr23uUx, Clq3_tr231, Clq3_tr23Ddx, Clq3_tr23Uux,
        Ced_tr231, Ced_tr23dDx, Cee_tr231, Cee_tr23eEx, Ceu_tr231, Ceu_tr23uUx, Cle_tr011, Cle_tr01Eex, Cqe_tr011, Cqe_tr01Ddx, Cqe_tr01Uux, Clq1_tr011,
        Clq1_tr01Eex, Cqd1_tr231, Cqd1_tr23dDx, Cqe_tr231, Cqe_tr23eEx, Cqq1_tr121, Cqq1_tr12Dd, Cqq1_tr12Uu, Cqq1_tr231, Cqq1_tr23Ddx, Cqq1_tr23Uux, Cqq3_tr121,
        Cqq3_tr12Dd, Cqq3_tr12Uu, Cqu1_tr231, Cqu1_tr23uUx, Clq3_tr011, Clq3_tr01Eex, Cqq3_tr231, Cqq3_tr23Ddx, Cqq3_tr23Uux, Ceu_tr011, Ceu_tr01eEx, Clu_tr011,
        Clu_tr01Eex, Cqu1_tr011, Cqu1_tr01Ddx, Cqu1_tr01Uux, Cud1_tr231, Cud1_tr23dDx, Cuu_tr121, Cuu_tr12uU, Cuu_tr231, Cuu_tr23uUx, Cdd_tr121, Cdd_tr12dD,
        Cdd_tr231, Cdd_tr23dDx, Ced_tr011, Ced_tr01eEx, Cld_tr011, Cld_tr01Eex, Cqd1_tr011, Cqd1_tr01Ddx, Cqd1_tr01Uux, Cud1_tr011, Cud1_tr01uUx, Cud1_tr12uD,
        Cud8_tr12uD, CHl3_T, Cll_tr121_T, Clq3_tr231_T, Cqd8_tr231, Cqu8_tr231, Cqd8_tr231_T, Cqq1_tr121_T, Cqq3_tr121_T, Cqu8_tr231_T, Cqu8_tr011, Cud8_tr231,
        Cqu8_tr011_T, Cud8_tr231_T, Cuu_tr121_T, Cqd8_tr011, Cud8_tr011, Cdd_tr121_T, Cqd8_tr011_T, Cud8_tr011_T, Cledq_tr01ex_T, CuB_T, CuG_T, CuW_T,
        CHd_rd, CHe_re, CHl1_pex, CHq1_pdx, CHq1_pux, CHq3_pDdx, CHq3_pUux, CHu_ru, CdH_c_T_pDx;
    Ten Cll, Cqq1, Cqq3, Clq1, Clq3, Cee, Cuu, Cdd, Ceu, Ced, Cud1, Cud8,
        Cle, Clu, Cld, Cqe, Cqu1, Cqu8, Cqd1, Cqd8, Cledq, Cledq_c, Cquqd1, Cquqd1_c,
        Cquqd8, Cquqd8_c, Clequ1, Clequ1_c, Clequ3, Cdd_td, Cdd_pDx_td, Ced_td, Ced_pEx, Ceu_sUx, Ceu_pEx_sUx, Cld_rE,
        Cle_sEx, Cle_pex, Cledq_tD, Cledq_sDx, Clequ1_tu, Clequ1_sux, Clequ3_tu, Clequ3_sux, Cll_sex, Clq1_tD, Clq1_rE, Clq3_rE,
        Clu_sUx, Clu_rE_sUx, Cqd1_sDx, Cqd8_sDx, Cqd8_rD, Cqd8_sDx_td, Cqe_sEx, Cqe_pdx, Cqe_pux, Cqe_rU_sEx, Cqq1_tU, Cqq1_sdx,
        Cqq1_rU, Cqq1_rD_sdx, Cqq3_tU, Cqq3_sdx, Cqq3_rU, Cqq3_rD_sdx, Cqu1_sUx, Cqu1_rU, Cqu8_sUx, Cqu8_rU, Cqu8_pdx, Cqu8_sUx_tu,
        Cqu8_pux_rU, Cquqd1_td, Cquqd1_sux, Cquqd1_ru, Cquqd1_pdx_sux, Cquqd8_td, Cquqd8_sdx, Cquqd8_sux, Cquqd8_ru, Cquqd8_ru_td, Cquqd8_pdx_sux, Cud1_pUx,
        Cud1_pUx_sDx, Cud8_sDx, Cud8_pUx_sDx, Cuu_pUx, Cuu_pUx_tu;
    Num n_CHl3_01Eex, n_CHl3_011, n_CHq3_01Ddx, n_CHq3_01Uux, n_CHq3_011, n_CHud_01dUx, n_CdH_01dx, n_CeH_01ex, n_CuH_01ux, n_CdH_01dDdx, n_CeH_01eEex, n_CuH_01uUux,
        n_CHd_01dDx, n_CHd_011, n_CHe_01eEx, n_CHe_011, n_CHl1_01Eex, n_CHl1_011, n_CHq1_01Ddx, n_CHq1_01Uux, n_CHq1_011, n_CHu_01uUx, n_CHu_011, n_CdG_01dx,
        n_CuG_01ux, n_CdB_01dx, n_CeB_01ex, n_CuB_01ux, n_CdW_01dx, n_CeW_01ex, n_CuW_01ux, n_CHud_c_01uD, n_CdH_c_01D, n_CeH_c_01E, n_CuH_c_01U;

void setSM(const double *y)                                                                 // couplings, products of Yukawa matrices and traces
{
    c.g2 = y[0]; c.g1 = y[1]; c.g3 = y[2]; c.lambda = y[3]; c.mh2 = y[4];
    c.g1_2 = c.g1*c.g1;
    c.g1_3 = c.g1*c.g1*c.g1;
    c.g1_4 = c.g1*c.g1*c.g1*c.g1;
    c.g2_2 = c.g2*c.g2;
    c.g2_3 = c.g2*c.g2*c.g2;
    c.g2_4 = c.g2*c.g2*c.g2*c.g2;
    c.g3_2 = c.g3*c.g3;
    c.g3_3 = c.g3*c.g3*c.g3;
    c.lambda_2 = c.lambda*c.lambda;
    c.mh2_2 = c.mh2*c.mh2;
    zero(one); one.v[0] = one.v[8] = one.v[16] = 1.;
    load(u, y, iYu, false); dagger(U, u);
    load(d, y, iYd, false); dagger(D, d);
    load(e, y, iYe, false); dagger(E, e);
    setslot<1>(Dd, D, d);
    setslot<1>(Ee, E, e);
    setslot<1>(Uu, U, u);
    setslot<1>(dD, d, D);
    setslot<1>(dU, d, U);
    setslot<1>(eE, e, E);
    setslot<1>(uD, u, D);
    setslot<1>(uU, u, U);
    setslot<1>(DdD, Dd, D);
    setslot<1>(DdU, Dd, U);
    setslot<1>(EeE, Ee, E);
    setslot<1>(UuD, Uu, D);
    setslot<1>(UuU, Uu, U);
    setslot<1>(dDd, dD, d);
    setslot<1>(dUu, dU, u);
    setslot<1>(eEe, eE, e);
    setslot<1>(uDd, uD, d);
    setslot<1>(uUu, uU, u);
    setslot<1>(dDdD, dDd, D);
    setslot<1>(eEeE, eEe, E);
    setslot<1>(uUuU, uUu, U);
    transpose(U_T, U);
    transpose(d_T, d);
    transpose(dU_T, dU);
    transpose(e_T, e);
    transpose(u_T, u);
    c.tr_dD = dD.v[0] + dD.v[8] + dD.v[16];
    c.tr_eE = eE.v[0] + eE.v[8] + eE.v[16];
    c.tr_uU = uU.v[0] + uU.v[8] + uU.v[16];
    c.tr_dDdD = dDdD.v[0] + dDdD.v[8] + dDdD.v[16];
    c.tr_eEeE = eEeE.v[0] + eEeE.v[8] + eEeE.v[16];
    c.tr_uUuU = uUuU.v[0] + uUuU.v[8] + uUuU.v[16];
}
void setC(const double *y)                                                                   // coefficients and the products used more than once
{
    c.CG = y[layout().C[iCG].comp[0].re];
    c.CGtilde = y[layout().C[iCGtilde].comp[0].re];
    c.CH = y[layout().C[iCH].comp[0].re];
    c.CHB = y[layout().C[iCHB].comp[0].re];
    c.CHBtilde = y[layout().C[iCHBtilde].comp[0].re];
    c.CHD = y[layout().C[iCHD].comp[0].re];
    c.CHG = y[layout().C[iCHG].comp[0].re];
    c.CHGtilde = y[layout().C[iCHGtilde].comp[0].re];
    c.CHW = y[layout().C[iCHW].comp[0].re];
    c.CHWB = y[layout().C[iCHWB].comp[0].re];
    c.CHWtilde = y[layout().C[iCHWtilde].comp[0].re];
    c.CHWtildeB = y[layout().C[iCHWtildeB].comp[0].re];
    c.CHbox = y[layout().C[iCHbox].comp[0].re];
    c.CW = y[layout().C[iCW].comp[0].re];
    c.CWtilde = y[layout().C[iCWtilde].comp[0].re];
    load(CuH, y, iCuH, false);
    load(CuH_c, y, iCuH, true);
    load(CdH, y, iCdH, false);
    load(CdH_c, y, iCdH, true);
    load(CeH, y, iCeH, false);
    load(CeH_c, y, iCeH, true);
    load(CeW, y, iCeW, false);
    load(CeB, y, iCeB, false);
    load(CuG, y, iCuG, false);
    load(CuW, y, iCuW, false);
    load(CuB, y, iCuB, false);
    load(CdG, y, iCdG, false);
    load(CdW, y, iCdW, false);
    load(CdB, y, iCdB, false);
    load(CHl1, y, iCHl1, false);
    load(CHl3, y, iCHl3, false);
    load(CHe, y, iCHe, false);
    load(CHq1, y, iCHq1, false);
    load(CHq3, y, iCHq3, false);
    load(CHu, y, iCHu, false);
    load(CHd, y, iCHd, false);
    load(CHud, y, iCHud, false);
    load(CHud_c, y, iCHud, true);
    load(Cll, y, iCll, false);
    load(Cqq1, y, iCqq1, false);
    load(Cqq3, y, iCqq3, false);
    load(Clq1, y, iClq1, false);
    load(Clq3, y, iClq3, false);
    load(Cee, y, iCee, false);
    load(Cuu, y, iCuu, false);
    load(Cdd, y, iCdd, false);
    load(Ceu, y, iCeu, false);
    load(Ced, y, iCed, false);
    load(Cud1, y, iCud1, false);
    load(Cud8, y, iCud8, false);
    load(Cle, y, iCle, false);
    load(Clu, y, iClu, false);
    load(Cld, y, iCld, false);
    load(Cqe, y, iCqe, false);
    load(Cqu1, y, iCqu1, false);
    load(Cqu8, y, iCqu8, false);
    load(Cqd1, y, iCqd1, false);
    load(Cqd8, y, iCqd8, false);
    load(Cledq, y, iCledq, false);
    load(Cledq_c, y, iCledq, true);
    load(Cquqd1, y, iCquqd1, false);
    load(Cquqd1_c, y, iCquqd1, true);
    load(Cquqd8, y, iCquqd8, false);
    load(Cquqd8_c, y, iCquqd8, true);
    load(Clequ1, y, iClequ1, false);
    load(Clequ1_c, y, iClequ1, true);
    load(Clequ3, y, iClequ3, false);
    trace<0, 1>(Clequ1_c_tr01E, Clequ1_c, E);
    traceT<0, 3>(Cqu1_tr03ux, Cqu1, u);
    traceT<0, 3>(Cqu8_tr03ux, Cqu8, u);
    trace<0, 3>(Cquqd1_c_tr03D, Cquqd1_c, D);
    trace<2, 3>(Cquqd1_c_tr23D, Cquqd1_c, D);
    trace<0, 3>(Cquqd8_c_tr03D, Cquqd8_c, D);
    traceT<0, 1>(Cledq_tr01ex, Cledq, e);
    traceT<0, 3>(Cqd1_tr03dx, Cqd1, d);
    traceT<0, 3>(Cqd8_tr03dx, Cqd8, d);
    trace<0, 1>(Cquqd1_c_tr01U, Cquqd1_c, U);
    traceT<1, 2>(Cquqd1_c_tr12Ux, Cquqd1_c, U);
    traceT<1, 2>(Cquqd8_c_tr12Ux, Cquqd8_c, U);
    traceT<0, 3>(Cle_tr03ex, Cle, e);
    trace<2, 3>(Cledq_c_tr23d, Cledq_c, d);
    trace<2, 3>(Clequ1_c_tr23U, Clequ1_c, U);
    traceT<0, 1>(Clequ1_tr01ex, Clequ1, e);
    traceT<0, 1>(Clequ1_tr01eEex, Clequ1, eEe);
    trace<1, 2>(Cqu1_tr12U, Cqu1, U);
    trace<1, 2>(Cqu1_tr12UuU, Cqu1, UuU);
    trace<1, 2>(Cqu8_tr12U, Cqu8, U);
    trace<1, 2>(Cqu8_tr12UuU, Cqu8, UuU);
    traceT<0, 3>(Cquqd1_tr03dx, Cquqd1, d);
    traceT<0, 3>(Cquqd1_tr03dDdx, Cquqd1, dDd);
    traceT<2, 3>(Cquqd1_tr23dx, Cquqd1, d);
    traceT<2, 3>(Cquqd1_tr23dDdx, Cquqd1, dDd);
    traceT<0, 3>(Cquqd8_tr03dx, Cquqd8, d);
    traceT<0, 3>(Cquqd8_tr03dDdx, Cquqd8, dDd);
    trace<0, 1>(Cledq_c_tr01E, Cledq_c, E);
    trace<0, 1>(Cledq_c_tr01EeE, Cledq_c, EeE);
    trace<1, 2>(Cqd1_tr12D, Cqd1, D);
    trace<1, 2>(Cqd1_tr12DdD, Cqd1, DdD);
    trace<1, 2>(Cqd8_tr12D, Cqd8, D);
    trace<1, 2>(Cqd8_tr12DdD, Cqd8, DdD);
    traceT<0, 1>(Cquqd1_tr01ux, Cquqd1, u);
    traceT<0, 1>(Cquqd1_tr01uUux, Cquqd1, uUu);
    trace<1, 2>(Cquqd1_tr12u, Cquqd1, u);
    trace<1, 2>(Cquqd1_tr12uUu, Cquqd1, uUu);
    trace<1, 2>(Cquqd8_tr12u, Cquqd8, u);
    trace<1, 2>(Cquqd8_tr12uUu, Cquqd8, uUu);
    trace<1, 2>(Cle_tr12E, Cle, E);
    trace<1, 2>(Cle_tr12EeE, Cle, EeE);
    traceT<2, 3>(Cledq_tr23Dx, Cledq, D);
    traceT<2, 3>(Cledq_tr23DdDx, Cledq, DdD);
    traceT<2, 3>(Clequ1_tr23ux, Clequ1, u);
    traceT<2, 3>(Clequ1_tr23uUux, Clequ1, uUu);
    traceT<2, 3>(Clequ3_tr23ux, Clequ3, u);
    traceT<0, 1>(Clequ3_tr01ex, Clequ3, e);
    trace1<2, 3>(Cld_tr231, Cld);
    traceT<2, 3>(Cld_tr23dDx, Cld, dD);
    trace1<2, 3>(Cle_tr231, Cle);
    traceT<2, 3>(Cle_tr23eEx, Cle, eE);
    trace1<1, 2>(Cll_tr121, Cll);
    trace<1, 2>(Cll_tr12Ee, Cll, Ee);
    trace1<2, 3>(Cll_tr231, Cll);
    traceT<2, 3>(Cll_tr23Eex, Cll, Ee);
    trace1<2, 3>(Clq1_tr231, Clq1);
    traceT<2, 3>(Clq1_tr23Ddx, Clq1, Dd);
    traceT<2, 3>(Clq1_tr23Uux, Clq1, Uu);
    trace1<2, 3>(Clu_tr231, Clu);
    traceT<2, 3>(Clu_tr23uUx, Clu, uU);
    trace1<2, 3>(Clq3_tr231, Clq3);
    traceT<2, 3>(Clq3_tr23Ddx, Clq3, Dd);
    traceT<2, 3>(Clq3_tr23Uux, Clq3, Uu);
    trace1<2, 3>(Ced_tr231, Ced);
    traceT<2, 3>(Ced_tr23dDx, Ced, dD);
    trace1<2, 3>(Cee_tr231, Cee);
    traceT<2, 3>(Cee_tr23eEx, Cee, eE);
    trace1<2, 3>(Ceu_tr231, Ceu);
    traceT<2, 3>(Ceu_tr23uUx, Ceu, uU);
    trace1<0, 1>(Cle_tr011, Cle);
    traceT<0, 1>(Cle_tr01Eex, Cle, Ee);
    trace1<0, 1>(Cqe_tr011, Cqe);
    traceT<0, 1>(Cqe_tr01Ddx, Cqe, Dd);
    traceT<0, 1>(Cqe_tr01Uux, Cqe, Uu);
    trace1<0, 1>(Clq1_tr011, Clq1);
    traceT<0, 1>(Clq1_tr01Eex, Clq1, Ee);
    trace1<2, 3>(Cqd1_tr231, Cqd1);
    traceT<2, 3>(Cqd1_tr23dDx, Cqd1, dD);
    trace1<2, 3>(Cqe_tr231, Cqe);
    traceT<2, 3>(Cqe_tr23eEx, Cqe, eE);
    trace1<1, 2>(Cqq1_tr121, Cqq1);
    trace<1, 2>(Cqq1_tr12Dd, Cqq1, Dd);
    trace<1, 2>(Cqq1_tr12Uu, Cqq1, Uu);
    trace1<2, 3>(Cqq1_tr231, Cqq1);
    traceT<2, 3>(Cqq1_tr23Ddx, Cqq1, Dd);
    traceT<2, 3>(Cqq1_tr23Uux, Cqq1, Uu);
    trace1<1, 2>(Cqq3_tr121, Cqq3);
    trace<1, 2>(Cqq3_tr12Dd, Cqq3, Dd);
    trace<1, 2>(Cqq3_tr12Uu, Cqq3, Uu);
    trace1<2, 3>(Cqu1_tr231, Cqu1);
    traceT<2, 3>(Cqu1_tr23uUx, Cqu1, uU);
    trace1<0, 1>(Clq3_tr011, Clq3);
    traceT<0, 1>(Clq3_tr01Eex, Clq3, Ee);
    trace1<2, 3>(Cqq3_tr231, Cqq3);
    traceT<2, 3>(Cqq3_tr23Ddx, Cqq3, Dd);
    traceT<2, 3>(Cqq3_tr23Uux, Cqq3, Uu);
    trace1<0, 1>(Ceu_tr011, Ceu);
    traceT<0, 1>(Ceu_tr01eEx, Ceu, eE);
    trace1<0, 1>(Clu_tr011, Clu);
    traceT<0, 1>(Clu_tr01Eex, Clu, Ee);
    trace1<0, 1>(Cqu1_tr011, Cqu1);
    traceT<0, 1>(Cqu1_tr01Ddx, Cqu1, Dd);
    traceT<0, 1>(Cqu1_tr01Uux, Cqu1, Uu);
    trace1<2, 3>(Cud1_tr231, Cud1);
    traceT<2, 3>(Cud1_tr23dDx, Cud1, dD);
    trace1<1, 2>(Cuu_tr121, Cuu);
    trace<1, 2>(Cuu_tr12uU, Cuu, uU);
    trace1<2, 3>(Cuu_tr231, Cuu);
    traceT<2, 3>(Cuu_tr23uUx, Cuu, uU);
    trace1<1, 2>(Cdd_tr121, Cdd);
    trace<1, 2>(Cdd_tr12dD, Cdd, dD);
    trace1<2, 3>(Cdd_tr231, Cdd);
    traceT<2, 3>(Cdd_tr23dDx, Cdd, dD);
    trace1<0, 1>(Ced_tr011, Ced);
    traceT<0, 1>(Ced_tr01eEx, Ced, eE);
    trace1<0, 1>(Cld_tr011, Cld);
    traceT<0, 1>(Cld_tr01Eex, Cld, Ee);
    trace1<0, 1>(Cqd1_tr011, Cqd1);
    traceT<0, 1>(Cqd1_tr01Ddx, Cqd1, Dd);
    traceT<0, 1>(Cqd1_tr01Uux, Cqd1, Uu);
    trace1<0, 1>(Cud1_tr011, Cud1);
    traceT<0, 1>(Cud1_tr01uUx, Cud1, uU);
    trace<1, 2>(Cud1_tr12uD, Cud1, uD);
    trace<1, 2>(Cud8_tr12uD, Cud8, uD);
    trace1<2, 3>(Cqd8_tr231, Cqd8);
    trace1<2, 3>(Cqu8_tr231, Cqu8);
    trace1<0, 1>(Cqu8_tr011, Cqu8);
    trace1<2, 3>(Cud8_tr231, Cud8);
    trace1<0, 1>(Cqd8_tr011, Cqd8);
    trace1<0, 1>(Cud8_tr011, Cud8);
    transpose(CuH_c_T, CuH_c);
    transpose(Clequ1_c_tr01E_T, Clequ1_c_tr01E);
    transpose(Cqu1_tr03ux_T, Cqu1_tr03ux);
    transpose(Cqu8_tr03ux_T, Cqu8_tr03ux);
    transpose(Cquqd1_c_tr23D_T, Cquqd1_c_tr23D);
    transpose(CdH_c_T, CdH_c);
    transpose(Cqd1_tr03dx_T, Cqd1_tr03dx);
    transpose(Cqd8_tr03dx_T, Cqd8_tr03dx);
    transpose(Cquqd1_c_tr01U_T, Cquqd1_c_tr01U);
    transpose(Cquqd1_c_tr12Ux_T, Cquqd1_c_tr12Ux);
    transpose(Cquqd8_c_tr12Ux_T, Cquqd8_c_tr12Ux);
    transpose(CHud_c_T, CHud_c);
    transpose(CeH_c_T, CeH_c);
    transpose(Cle_tr03ex_T, Cle_tr03ex);
    transpose(Cledq_c_tr23d_T, Cledq_c_tr23d);
    transpose(Clequ1_c_tr23U_T, Clequ1_c_tr23U);
    transpose(Cquqd1_tr03dx_T, Cquqd1_tr03dx);
    transpose(Cquqd1_tr03dDdx_T, Cquqd1_tr03dDdx);
    transpose(Cquqd8_tr03dx_T, Cquqd8_tr03dx);
    transpose(Cquqd8_tr03dDdx_T, Cquqd8_tr03dDdx);
    transpose(Cledq_c_tr01E_T, Cledq_c_tr01E);
    transpose(Cledq_c_tr01EeE_T, Cledq_c_tr01EeE);
    transpose(CHl3_T, CHl3);
    transpose(Cll_tr121_T, Cll_tr121);
    transpose(Clq3_tr231_T, Clq3_tr231);
    transpose(Cqd8_tr231_T, Cqd8_tr231);
    transpose(Cqq1_tr121_T, Cqq1_tr121);
    transpose(Cqq3_tr121_T, Cqq3_tr121);
    transpose(Cqu8_tr231_T, Cqu8_tr231);
    transpose(Cqu8_tr011_T, Cqu8_tr011);
    transpose(Cud8_tr231_T, Cud8_tr231);
    transpose(Cuu_tr121_T, Cuu_tr121);
    transpose(Cdd_tr121_T, Cdd_tr121);
    transpose(Cqd8_tr011_T, Cqd8_tr011);
    transpose(Cud8_tr011_T, Cud8_tr011);
    transpose(Cledq_tr01ex_T, Cledq_tr01ex);
    transpose(CuB_T, CuB);
    transpose(CuG_T, CuG);
    transpose(CuW_T, CuW);
    n_CHl3_01Eex = fullT(CHl3, Ee);
    n_CHl3_011 = full1(CHl3);
    n_CHq3_01Ddx = fullT(CHq3, Dd);
    n_CHq3_01Uux = fullT(CHq3, Uu);
    n_CHq3_011 = full1(CHq3);
    n_CHud_01dUx = fullT(CHud, dU);
    n_CdH_01dx = fullT(CdH, d);
    n_CeH_01ex = fullT(CeH, e);
    n_CuH_01ux = fullT(CuH, u);
    n_CdH_01dDdx = fullT(CdH, dDd);
    n_CeH_01eEex = fullT(CeH, eEe);
    n_CuH_01uUux = fullT(CuH, uUu);
    n_CHd_01dDx = fullT(CHd, dD);
    n_CHd_011 = full1(CHd);
    n_CHe_01eEx = fullT(CHe, eE);
    n_CHe_011 = full1(CHe);
    n_CHl1_01Eex = fullT(CHl1, Ee);
    n_CHl1_011 = full1(CHl1);
    n_CHq1_01Ddx = fullT(CHq1, Dd);
    n_CHq1_01Uux = fullT(CHq1, Uu);
    n_CHq1_011 = full1(CHq1);
    n_CHu_01uUx = fullT(CHu, uU);
    n_CHu_011 = full1(CHu);
    n_CdG_01dx = fullT(CdG, d);
    n_CuG_01ux = fullT(CuG, u);
    n_CdB_01dx = fullT(CdB, d);
    n_CeB_01ex = fullT(CeB, e);
    n_CuB_01ux = fullT(CuB, u);
    n_CdW_01dx = fullT(CdW, d);
    n_CeW_01ex = fullT(CeW, e);
    n_CuW_01ux = fullT(CuW, u);
    n_CHud_c_01uD = full(CHud_c, uD);
    n_CdH_c_01D = full(CdH_c, D);
    n_CeH_c_01E = full(CeH_c, E);
    n_CuH_c_01U = full(CuH_c, U);
    setslot<1>(CHd_rd, CHd, d);
    setslot<1>(CHe_re, CHe, e);
    setslotT<0>(CHl1_pex, CHl1, e);
    setslotT<0>(CHq1_pdx, CHq1, d);
    setslotT<0>(CHq1_pux, CHq1, u);
    setslotT<0>(CHq3_pDdx, CHq3, Dd);
    setslotT<0>(CHq3_pUux, CHq3, Uu);
    setslot<1>(CHu_ru, CHu, u);
    setslotT<0>(CdH_c_T_pDx, CdH_c_T, D);
    setslot<3>(Cdd_td, Cdd, d);
    setslotT<0>(Cdd_pDx_td, Cdd_td, D);
    setslot<3>(Ced_td, Ced, d);
    setslotT<0>(Ced_pEx, Ced, E);
    setslotT<2>(Ceu_sUx, Ceu, U);
    setslotT<0>(Ceu_pEx_sUx, Ceu_sUx, E);
    setslot<1>(Cld_rE, Cld, E);
    setslotT<2>(Cle_sEx, Cle, E);
    setslotT<0>(Cle_pex, Cle, e);
    setslot<3>(Cledq_tD, Cledq, D);
    setslotT<2>(Cledq_sDx, Cledq, D);
    setslot<3>(Clequ1_tu, Clequ1, u);
    setslotT<2>(Clequ1_sux, Clequ1, u);
    setslot<3>(Clequ3_tu, Clequ3, u);
    setslotT<2>(Clequ3_sux, Clequ3, u);
    setslotT<2>(Cll_sex, Cll, e);
    setslot<3>(Clq1_tD, Clq1, D);
    setslot<1>(Clq1_rE, Clq1, E);
    setslot<1>(Clq3_rE, Clq3, E);
    setslotT<2>(Clu_sUx, Clu, U);
    setslot<1>(Clu_rE_sUx, Clu_sUx, E);
    setslotT<2>(Cqd1_sDx, Cqd1, D);
    setslotT<2>(Cqd8_sDx, Cqd8, D);
    setslot<1>(Cqd8_rD, Cqd8, D);
    setslot<3>(Cqd8_sDx_td, Cqd8_sDx, d);
    setslotT<2>(Cqe_sEx, Cqe, E);
    setslotT<0>(Cqe_pdx, Cqe, d);
    setslotT<0>(Cqe_pux, Cqe, u);
    setslot<1>(Cqe_rU_sEx, Cqe_sEx, U);
    setslot<3>(Cqq1_tU, Cqq1, U);
    setslotT<2>(Cqq1_sdx, Cqq1, d);
    setslot<1>(Cqq1_rU, Cqq1, U);
    setslot<1>(Cqq1_rD_sdx, Cqq1_sdx, D);
    setslot<3>(Cqq3_tU, Cqq3, U);
    setslotT<2>(Cqq3_sdx, Cqq3, d);
    setslot<1>(Cqq3_rU, Cqq3, U);
    setslot<1>(Cqq3_rD_sdx, Cqq3_sdx, D);
    setslotT<2>(Cqu1_sUx, Cqu1, U);
    setslot<1>(Cqu1_rU, Cqu1, U);
    setslotT<2>(Cqu8_sUx, Cqu8, U);
    setslot<1>(Cqu8_rU, Cqu8, U);
    setslotT<0>(Cqu8_pdx, Cqu8, d);
    setslot<3>(Cqu8_sUx_tu, Cqu8_sUx, u);
    setslotT<0>(Cqu8_pux_rU, Cqu8_rU, u);
    setslot<3>(Cquqd1_td, Cquqd1, d);
    setslotT<2>(Cquqd1_sux, Cquqd1, u);
    setslot<1>(Cquqd1_ru, Cquqd1, u);
    setslotT<0>(Cquqd1_pdx_sux, Cquqd1_sux, d);
    setslot<3>(Cquqd8_td, Cquqd8, d);
    setslotT<2>(Cquqd8_sdx, Cquqd8, d);
    setslotT<2>(Cquqd8_sux, Cquqd8, u);
    setslot<1>(Cquqd8_ru, Cquqd8, u);
    setslot<3>(Cquqd8_ru_td, Cquqd8_ru, d);
    setslotT<0>(Cquqd8_pdx_sux, Cquqd8_sux, d);
    setslotT<0>(Cud1_pUx, Cud1, U);
    setslotT<2>(Cud1_pUx_sDx, Cud1_pUx, D);
    setslotT<2>(Cud8_sDx, Cud8, D);
    setslotT<0>(Cud8_pUx_sDx, Cud8_sDx, U);
    setslotT<0>(Cuu_pUx, Cuu, U);
    setslot<3>(Cuu_pUx_tu, Cuu_pUx, u);
}
void beta_g2(double *f)
{
    const double g2_3 = c.g2_3;
    f[layout().C[ig2].comp[0].re] = 2.*(-19./12.*g2_3);
}
void beta_g1(double *f)
{
    const double g1_3 = c.g1_3;
    f[layout().C[ig1].comp[0].re] = 2.*(41./12.*g1_3);
}
void beta_g3(double *f)
{
    const double g3_3 = c.g3_3;
    f[layout().C[ig3].comp[0].re] = 2.*(-7./2.*g3_3);
}
void beta_lambda(double *f)
{
    const double g1_2 = c.g1_2, g1_4 = c.g1_4, g2_2 = c.g2_2, g2_4 = c.g2_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[ilambda].comp[0].re] = 2.*(3./8.*g1_2*g2_2 - 3./2.*g1_2*lambda + 3./16.*g1_4 - 9./2.*g2_2*lambda + 9./16.*g2_4 + 6.*lambda*tr_dD + 2.*lambda*tr_eE + 6.*lambda*tr_uU + 12.*lambda_2 - 3.*tr_dDdD - tr_eEeE - 3.*tr_uUuU);
}
void beta_mh2(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, lambda = c.lambda, mh2 = c.mh2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[imh2].comp[0].re] = 2.*(-3./4.*g1_2*mh2 - 9./4.*g2_2*mh2 + 6.*lambda*mh2 + 3.*mh2*tr_dD + mh2*tr_eE + 3.*mh2*tr_uU);
}
void beta_Yu(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a;
    zero(a);
    addz(a, -17./12.*g1_2 - 9./4.*g2_2 - 8.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU, 0., u);
    addz(a, -3./2., 0., uDd);
    addz(a, 3./2., 0., uUu);
    store(f, iYu, a);
}
void beta_Yd(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a;
    zero(a);
    addz(a, -5./12.*g1_2 - 9./4.*g2_2 - 8.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU, 0., d);
    addz(a, 3./2., 0., dDd);
    addz(a, -3./2., 0., dUu);
    store(f, iYd, a);
}
void beta_Ye(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a;
    zero(a);
    addz(a, -15./4.*g1_2 - 9./4.*g2_2 + 3.*tr_dD + tr_eE + 3.*tr_uU, 0., e);
    addz(a, 3./2., 0., eEe);
    store(f, iYe, a);
}
void beta_g2_dim6(double *f)
{
    const double CHW = c.CHW, g2 = c.g2, mh2 = c.mh2;
    f[layout().C[ig2].comp[0].re] += 2.*(-2.*g2*mh2*CHW);
}
void beta_g1_dim6(double *f)
{
    const double CHB = c.CHB, g1 = c.g1, mh2 = c.mh2;
    f[layout().C[ig1].comp[0].re] += 2.*(-2.*g1*mh2*CHB);
}
void beta_g3_dim6(double *f)
{
    const double CHG = c.CHG, g3 = c.g3, mh2 = c.mh2;
    f[layout().C[ig3].comp[0].re] += 2.*(-2.*g3*mh2*CHG);
}
void beta_lambda_dim6(double *f)
{
    const double CH = c.CH, CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, lambda = c.lambda, mh2 = c.mh2;
    f[layout().C[ilambda].comp[0].re] += 2.*(6.*mh2*CH + 3./2.*g1_2*mh2*CHB + (3./4.*g1_2*mh2 - 3./4.*g2_2*mh2 + 6.*lambda*mh2)*CHD + 9./2.*g2_2*mh2*CHW + 3./2.*g1*g2*mh2*CHWB + (5./3.*g2_2*mh2 - 16.*lambda*mh2)*CHbox - 2.*mh2*n_CHl3_01Eex.r + 2./3.*g2_2*mh2*n_CHl3_011.r - 6.*mh2*n_CHq3_01Ddx.r - 6.*mh2*n_CHq3_01Uux.r + 2.*g2_2*mh2*n_CHq3_011.r + 6.*mh2*n_CHud_01dUx.r + 3.*mh2*n_CdH_01dx.r + mh2*n_CeH_01ex.r + 3.*mh2*n_CuH_01ux.r);
}
void beta_mh2_dim6(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, mh2_2 = c.mh2_2;
    f[layout().C[imh2].comp[0].re] += 2.*(mh2_2*CHD - 2.*mh2_2*CHbox);
}
void beta_Yu_dim6(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, mh2 = c.mh2;
    Mat a; Mat m;
    SETM(a, -mh2*CHq1_pux[k] + mh2*CHu_ru[k] + 3.*mh2*CuH_c_T[k] - mh2*Clequ1_c_tr01E_T[k] - 2.*mh2*Cqu1_tr03ux_T[k] - 8./3.*mh2*Cqu8_tr03ux_T[k] + 1./2.*mh2*Cquqd1_c_tr03D[k] + 3.*mh2*Cquqd1_c_tr23D_T[k] + 2./3.*mh2*Cquqd8_c_tr03D[k])
    SETM(m, 3.*mh2*u[k])
    slotT<0>(a, CHq3, m);
    SETM(m, -mh2*d[k])
    slot<1>(a, CHud, m);
    addz(a, 1./2.*mh2*CHD - mh2*CHbox, 0., u);
    store(f, iYu, a, true);
}
void beta_Yd_dim6(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, mh2 = c.mh2;
    Mat a; Mat m;
    SETM(a, -mh2*CHd_rd[k] + mh2*CHq1_pdx[k] + 3.*mh2*CdH_c_T[k] + mh2*Cledq_tr01ex[k] - 2.*mh2*Cqd1_tr03dx_T[k] - 8./3.*mh2*Cqd8_tr03dx_T[k] + 3.*mh2*Cquqd1_c_tr01U_T[k] + 1./2.*mh2*Cquqd1_c_tr12Ux_T[k] + 2./3.*mh2*Cquqd8_c_tr12Ux_T[k])
    SETM(m, 3.*mh2*d[k])
    slotT<0>(a, CHq3, m);
    SETM(m, -mh2*u[k])
    slot<1>(a, CHud_c_T, m);
    addz(a, 1./2.*mh2*CHD - mh2*CHbox, 0., d);
    store(f, iYd, a, true);
}
void beta_Ye_dim6(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, mh2 = c.mh2;
    Mat a; Mat m;
    SETM(a, -mh2*CHe_re[k] + mh2*CHl1_pex[k] + 3.*mh2*CeH_c_T[k] - 2.*mh2*Cle_tr03ex_T[k] + 3.*mh2*Cledq_c_tr23d_T[k] - 3.*mh2*Clequ1_c_tr23U_T[k])
    SETM(m, 3.*mh2*e[k])
    slotT<0>(a, CHl3, m);
    addz(a, 1./2.*mh2*CHD - mh2*CHbox, 0., e);
    store(f, iYe, a, true);
}
void beta_CG(double *f)
{
    const double CG = c.CG, g3_2 = c.g3_2;
    f[layout().C[iCG].comp[0].re] = 2.*(15./2.*g3_2*CG);
}
void beta_CGtilde(double *f)
{
    const double CGtilde = c.CGtilde, g3_2 = c.g3_2;
    f[layout().C[iCGtilde].comp[0].re] = 2.*(15./2.*g3_2*CGtilde);
}
void beta_CW(double *f)
{
    const double CW = c.CW, g2_2 = c.g2_2;
    f[layout().C[iCW].comp[0].re] = 2.*(29./4.*g2_2*CW);
}
void beta_CWtilde(double *f)
{
    const double CWtilde = c.CWtilde, g2_2 = c.g2_2;
    f[layout().C[iCWtilde].comp[0].re] = 2.*(29./4.*g2_2*CWtilde);
}
void beta_CH(double *f)
{
    const double CH = c.CH, CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCH].comp[0].re] = 2.*((-9./4.*g1_2 - 27./4.*g2_2 + 54.*lambda + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*CH + (-3./2.*g1_2*g2_2 + 6.*g1_2*lambda - 3./2.*g1_4)*CHB + (-3./4.*g1_2*g2_2 + 3.*g1_2*lambda - 3./8.*g1_4 - 3.*g2_2*lambda - 3./8.*g2_4 + 24.*lambda_2)*CHD + (-3./2.*g1_2*g2_2 + 18.*g2_2*lambda - 9./2.*g2_4)*CHW + (6.*g1*g2*lambda - 3./2.*g1*g2_3 - 3./2.*g1_3*g2)*CHWB + (20./3.*g2_2*lambda - 80.*lambda_2)*CHbox - 8.*lambda*n_CHl3_01Eex.r + 8./3.*g2_2*lambda*n_CHl3_011.r - 24.*lambda*n_CHq3_01Ddx.r - 24.*lambda*n_CHq3_01Uux.r + 8.*g2_2*lambda*n_CHq3_011.r + 24.*lambda*n_CHud_01dUx.r - 12.*n_CdH_01dDdx.r + 12.*lambda*n_CdH_01dx.r - 4.*n_CeH_01eEex.r + 4.*lambda*n_CeH_01ex.r - 12.*n_CuH_01uUux.r + 12.*lambda*n_CuH_01ux.r);
}
void beta_CHbox(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, g2_2 = c.g2_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHbox].comp[0].re] = 2.*(5./6.*g1_2*CHD + (-2./3.*g1_2 - 2.*g2_2 + 12.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*CHbox + 3.*n_CHd_01dDx.r - 1./3.*g1_2*n_CHd_011.r + n_CHe_01eEx.r - 1./3.*g1_2*n_CHe_011.r - n_CHl1_01Eex.r - 1./3.*g1_2*n_CHl1_011.r - 3.*n_CHl3_01Eex.r + g2_2*n_CHl3_011.r - 3.*n_CHq1_01Ddx.r + 3.*n_CHq1_01Uux.r + 1./3.*g1_2*n_CHq1_011.r - 9.*n_CHq3_01Ddx.r - 9.*n_CHq3_01Uux.r + 3.*g2_2*n_CHq3_011.r - 3.*n_CHu_01uUx.r + 2./3.*g1_2*n_CHu_011.r + 6.*n_CHud_01dUx.r);
}
void beta_CHD(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, g2_2 = c.g2_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHD].comp[0].re] = 2.*((-5./12.*g1_2 + 9./4.*g2_2 + 6.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*CHD + 10./3.*g1_2*CHbox + 12.*n_CHd_01dDx.r - 4./3.*g1_2*n_CHd_011.r + 4.*n_CHe_01eEx.r - 4./3.*g1_2*n_CHe_011.r - 4.*n_CHl1_01Eex.r - 4./3.*g1_2*n_CHl1_011.r - 12.*n_CHq1_01Ddx.r + 12.*n_CHq1_01Uux.r + 4./3.*g1_2*n_CHq1_011.r - 12.*n_CHu_01uUx.r + 8./3.*g1_2*n_CHu_011.r - 12.*n_CHud_01dUx.r);
}
void beta_CHG(double *f)
{
    const double CHG = c.CHG, g1_2 = c.g1_2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHG].comp[0].re] = 2.*((-3./4.*g1_2 - 9./4.*g2_2 - 7.*g3_2 + 6.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHG - 2.*g3*n_CdG_01dx.r - 2.*g3*n_CuG_01ux.r);
}
void beta_CHB(double *f)
{
    const double CHB = c.CHB, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHB].comp[0].re] = 2.*((85./12.*g1_2 - 9./4.*g2_2 + 6.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHB + 3./2.*g1*g2*CHWB + g1*n_CdB_01dx.r + 3.*g1*n_CeB_01ex.r - 5.*g1*n_CuB_01ux.r);
}
void beta_CHW(double *f)
{
    const double CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHW].comp[0].re] = 2.*((-3./4.*g1_2 - 53./12.*g2_2 + 6.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHW + 1./2.*g1*g2*CHWB - 15./2.*g2_3*CW - 3.*g2*n_CdW_01dx.r - g2*n_CeW_01ex.r - 3.*g2*n_CuW_01ux.r);
}
void beta_CHWB(double *f)
{
    const double CHB = c.CHB, CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHWB].comp[0].re] = 2.*(g1*g2*CHB + g1*g2*CHW + (19./6.*g1_2 + 2./3.*g2_2 + 2.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHWB + 3./2.*g1*g2_2*CW - 3.*g2*n_CdB_01dx.r + g1*n_CdW_01dx.r - g2*n_CeB_01ex.r + 3.*g1*n_CeW_01ex.r + 3.*g2*n_CuB_01ux.r + 5.*g1*n_CuW_01ux.r);
}
void beta_CHGtilde(double *f)
{
    const double CHGtilde = c.CHGtilde, g1_2 = c.g1_2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHGtilde].comp[0].re] = 2.*((-3./4.*g1_2 - 9./4.*g2_2 - 7.*g3_2 + 6.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHGtilde - 2.*g3*n_CdG_01dx.i - 2.*g3*n_CuG_01ux.i);
}
void beta_CHBtilde(double *f)
{
    const double CHBtilde = c.CHBtilde, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHBtilde].comp[0].re] = 2.*((85./12.*g1_2 - 9./4.*g2_2 + 6.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHBtilde + 3./2.*g1*g2*CHWtildeB + g1*n_CdB_01dx.i + 3.*g1*n_CeB_01ex.i - 5.*g1*n_CuB_01ux.i);
}
void beta_CHWtilde(double *f)
{
    const double CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHWtilde].comp[0].re] = 2.*((-3./4.*g1_2 - 53./12.*g2_2 + 6.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHWtilde + 1./2.*g1*g2*CHWtildeB - 15./2.*g2_3*CWtilde - 3.*g2*n_CdW_01dx.i - g2*n_CeW_01ex.i - 3.*g2*n_CuW_01ux.i);
}
void beta_CHWtildeB(double *f)
{
    const double CHBtilde = c.CHBtilde, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCHWtildeB].comp[0].re] = 2.*(g1*g2*CHBtilde + g1*g2*CHWtilde + (19./6.*g1_2 + 2./3.*g2_2 + 2.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHWtildeB + 3./2.*g1*g2_2*CWtilde - 3.*g2*n_CdB_01dx.i + g1*n_CdW_01dx.i - g2*n_CeB_01ex.i + 3.*g1*n_CeW_01ex.i + 3.*g2*n_CuB_01ux.i + 5.*g1*n_CuW_01ux.i);
}
void beta_CuH(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (3.*g1*g2_2 - 5.*g1_3)*CuB[k] + (-35./12.*g1_2 - 27./4.*g2_2 - 8.*g3_2 + 24.*lambda + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*CuH[k] + (5.*g1_2*g2 - 9.*g2_3)*CuW[k] - 4.*lambda*Clequ1_tr01ex[k] + 4.*Clequ1_tr01eEex[k] - 8.*lambda*Cqu1_tr12U[k] + 8.*Cqu1_tr12UuU[k] - 32./3.*lambda*Cqu8_tr12U[k] + 32./3.*Cqu8_tr12UuU[k] + 2.*lambda*Cquqd1_tr03dx_T[k] - 2.*Cquqd1_tr03dDdx_T[k] + 12.*lambda*Cquqd1_tr23dx[k] - 12.*Cquqd1_tr23dDdx[k] + 8./3.*lambda*Cquqd8_tr03dx_T[k] - 8./3.*Cquqd8_tr03dDdx_T[k])
    SETM(m, (4.*g1_2 - 4.*lambda)*U[k] - 2.*UuU[k])
    slot<1>(a, CHq1, m);
    SETM(m, 6.*DdU[k] + (-4.*g1_2 + 12.*lambda)*U[k])
    slot<1>(a, CHq3, m);
    SETM(m, (g1_2 - 3.*g2_2 + 4.*lambda)*U[k] + 2.*UuU[k])
    slotT<0>(a, CHu, m);
    SETM(m, (3.*g2_2 - 4.*lambda)*D[k] - 2.*DdD[k])
    slotT<0>(a, CHud_c_T, m);
    SETM(m, -2.*U[k])
    slot<1>(a, CdH_c_T_pDx, m);
    SETM(m, -3./2.*Dd[k] + 11./2.*Uu[k])
    slotT<0>(a, CuH, m);
    SETM(m, -12.*g2*Dd[k] + 3.*g2*Uu[k])
    slotT<0>(a, CuW, m);
    { Mat x;
      SETM(x, -CdH[k] - 6.*g2*CdW[k])
      slot<1>(a, x, dU); }
    { Mat x;
      SETM(x, -5.*g1*CuB[k] - 16.*g3*CuG[k] + 5.*CuH[k] - 3.*g2*CuW[k])
      slot<1>(a, x, uU); }
    { Mat x;
      SETM(x, -5.*g1*CuB[k] - 16.*g3*CuG[k])
      slotT<0>(a, x, Uu); }
    addz(a, 17./3.*g1_2*CHB + (3./2.*g1_2 - 3./2.*g2_2 + 2.*lambda)*CHD + 32.*g3_2*CHG + 9.*g2_2*CHW - g1*g2*CHWB + (10./3.*g2_2 - 4.*lambda)*CHbox - 4.*n_CHl3_01Eex.r + 4./3.*g2_2*n_CHl3_011.r - 12.*n_CHq3_01Ddx.r - 12.*n_CHq3_01Uux.r + 4.*g2_2*n_CHq3_011.r + 6.*n_CHud_01dUx.r + 6.*n_CuH_01ux.r + 6.*n_CHud_c_01uD.r + 6.*n_CdH_c_01D.r + 2.*n_CeH_c_01E.r, 17./3.*g1_2*CHBtilde + 32.*g3_2*CHGtilde + 9.*g2_2*CHWtilde - g1*g2*CHWtildeB - 4.*n_CHl3_01Eex.i + 4./3.*g2_2*n_CHl3_011.i - 12.*n_CHq3_01Ddx.i - 12.*n_CHq3_01Uux.i + 4.*g2_2*n_CHq3_011.i + 6.*n_CHud_01dUx.i + 6.*n_CuH_01ux.i + 6.*n_CHud_c_01uD.i + 6.*n_CdH_c_01D.i + 2.*n_CeH_c_01E.i, U);
    addz(a, CHD - 6.*CHbox, 0., UuU);
    store(f, iCuH, a);
}
void beta_CdH(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (-3.*g1*g2_2 + g1_3)*CdB[k] + (-23./12.*g1_2 - 27./4.*g2_2 - 8.*g3_2 + 24.*lambda + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*CdH[k] + (g1_2*g2 - 9.*g2_3)*CdW[k] + 4.*lambda*Cledq_c_tr01E_T[k] - 4.*Cledq_c_tr01EeE_T[k] - 8.*lambda*Cqd1_tr12D[k] + 8.*Cqd1_tr12DdD[k] - 32./3.*lambda*Cqd8_tr12D[k] + 32./3.*Cqd8_tr12DdD[k] + 12.*lambda*Cquqd1_tr01ux[k] - 12.*Cquqd1_tr01uUux[k] + 2.*lambda*Cquqd1_tr12u[k] - 2.*Cquqd1_tr12uUu[k] + 8./3.*lambda*Cquqd8_tr12u[k] - 8./3.*Cquqd8_tr12uUu[k])
    SETM(m, (g1_2 + 3.*g2_2 - 4.*lambda)*D[k] - 2.*DdD[k])
    slotT<0>(a, CHd, m);
    SETM(m, (-2.*g1_2 + 4.*lambda)*D[k] + 2.*DdD[k])
    slot<1>(a, CHq1, m);
    SETM(m, (-2.*g1_2 + 12.*lambda)*D[k] + 6.*UuD[k])
    slot<1>(a, CHq3, m);
    SETM(m, (3.*g2_2 - 4.*lambda)*U[k] - 2.*UuU[k])
    slotT<0>(a, CHud, m);
    SETM(m, 11./2.*Dd[k] - 3./2.*Uu[k])
    slotT<0>(a, CdH, m);
    SETM(m, 3.*g2*Dd[k] - 12.*g2*Uu[k])
    slotT<0>(a, CdW, m);
    { Mat x;
      SETM(x, g1*CdB[k] - 16.*g3*CdG[k] + 5.*CdH[k] - 3.*g2*CdW[k])
      slot<1>(a, x, dD); }
    { Mat x;
      SETM(x, g1*CdB[k] - 16.*g3*CdG[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, -CuH[k] - 6.*g2*CuW[k])
      slot<1>(a, x, uD); }
    { Mat x;
      SETM(m, -2.*U[k])
      setslotT<0>(x, CuH_c_T, m);
      slot<1>(a, x, D); }
    addz(a, 5./3.*g1_2*CHB + (3./2.*g1_2 - 3./2.*g2_2 + 2.*lambda)*CHD + 32.*g3_2*CHG + 9.*g2_2*CHW + g1*g2*CHWB + (10./3.*g2_2 - 4.*lambda)*CHbox - 4.*n_CHl3_01Eex.r + 4./3.*g2_2*n_CHl3_011.r - 12.*n_CHq3_01Ddx.r - 12.*n_CHq3_01Uux.r + 4.*g2_2*n_CHq3_011.r + 6.*n_CHud_01dUx.r + 6.*n_CdH_01dx.r + 2.*n_CeH_01ex.r + 6.*n_CHud_c_01uD.r + 6.*n_CuH_c_01U.r, 5./3.*g1_2*CHBtilde + 32.*g3_2*CHGtilde + 9.*g2_2*CHWtilde + g1*g2*CHWtildeB - 4.*n_CHl3_01Eex.i + 4./3.*g2_2*n_CHl3_011.i - 12.*n_CHq3_01Ddx.i - 12.*n_CHq3_01Uux.i + 4.*g2_2*n_CHq3_011.i + 6.*n_CHud_01dUx.i + 6.*n_CdH_01dx.i + 2.*n_CeH_01ex.i + 6.*n_CHud_c_01uD.i + 6.*n_CuH_c_01U.i, D);
    addz(a, CHD - 6.*CHbox, 0., DdD);
    store(f, iCdH, a);
}
void beta_CeH(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (-3.*g1*g2_2 + 9.*g1_3)*CeB[k] + (-21./4.*g1_2 - 27./4.*g2_2 + 24.*lambda + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*CeH[k] + (9.*g1_2*g2 - 9.*g2_3)*CeW[k] - 8.*lambda*Cle_tr12E[k] + 8.*Cle_tr12EeE[k] + 12.*lambda*Cledq_tr23Dx[k] - 12.*Cledq_tr23DdDx[k] - 12.*lambda*Clequ1_tr23ux[k] + 12.*Clequ1_tr23uUux[k])
    SETM(m, (-3.*g1_2 + 3.*g2_2 - 4.*lambda)*E[k] - 2.*EeE[k])
    slotT<0>(a, CHe, m);
    SETM(m, (-6.*g1_2 + 4.*lambda)*E[k] + 2.*EeE[k])
    slot<1>(a, CHl1, m);
    SETM(m, (-6.*g1_2 + 12.*lambda)*E[k])
    slot<1>(a, CHl3, m);
    { Mat x;
      SETM(x, 9.*g1*CeB[k] + 5.*CeH[k] - 3.*g2*CeW[k])
      slot<1>(a, x, eE); }
    { Mat x;
      SETM(x, 9.*g1*CeB[k] + 11./2.*CeH[k] + 3.*g2*CeW[k])
      slotT<0>(a, x, Ee); }
    addz(a, 15.*g1_2*CHB + (3./2.*g1_2 - 3./2.*g2_2 + 2.*lambda)*CHD + 9.*g2_2*CHW - 3.*g1*g2*CHWB + (10./3.*g2_2 - 4.*lambda)*CHbox - 4.*n_CHl3_01Eex.r + 4./3.*g2_2*n_CHl3_011.r - 12.*n_CHq3_01Ddx.r - 12.*n_CHq3_01Uux.r + 4.*g2_2*n_CHq3_011.r + 6.*n_CHud_01dUx.r + 6.*n_CdH_01dx.r + 2.*n_CeH_01ex.r + 6.*n_CHud_c_01uD.r + 6.*n_CuH_c_01U.r, 15.*g1_2*CHBtilde + 9.*g2_2*CHWtilde - 3.*g1*g2*CHWtildeB - 4.*n_CHl3_01Eex.i + 4./3.*g2_2*n_CHl3_011.i - 12.*n_CHq3_01Ddx.i - 12.*n_CHq3_01Uux.i + 4.*g2_2*n_CHq3_011.i + 6.*n_CHud_01dUx.i + 6.*n_CdH_01dx.i + 2.*n_CeH_01ex.i + 6.*n_CHud_c_01uD.i + 6.*n_CuH_c_01U.i, E);
    addz(a, CHD - 6.*CHbox, 0., EeE);
    store(f, iCeH, a);
}
void beta_CeW(double *f)
{
    const double CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, -1./2.*g1*g2*CeB[k] + (1./4.*g1_2 - 11./12.*g2_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CeW[k] - 6.*g2*Clequ3_tr23ux[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(a, CeW, m);
    SETM(m, 2.*eE[k])
    slot<1>(a, CeW, m);
    addz(a, -g2*CHW + 3./2.*g1*CHWB, -g2*CHWtilde + 3./2.*g1*CHWtildeB, E);
    store(f, iCeW, a);
}
void beta_CeB(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHWB = c.CHWB, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (151./12.*g1_2 - 9./4.*g2_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CeB[k] - 3./2.*g1*g2*CeW[k] + 10.*g1*Clequ3_tr23ux[k])
    SETM(m, 5./2.*Ee[k])
    slotT<0>(a, CeB, m);
    SETM(m, 2.*eE[k])
    slot<1>(a, CeB, m);
    addz(a, 3.*g1*CHB - 3./2.*g2*CHWB, 3.*g1*CHBtilde - 3./2.*g2*CHWtildeB, E);
    store(f, iCeB, a);
}
void beta_CuG(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHG = c.CHG, CHGtilde = c.CHGtilde, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, 10./3.*g1*g3*CuB[k] + (-19./36.*g1_2 - 9./4.*g2_2 - 17./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CuG[k] + 6.*g2*g3*CuW[k] - g3*Cquqd1_tr03dx_T[k] + 1./6.*g3*Cquqd8_tr03dx_T[k])
    SETM(m, -dU[k])
    slot<1>(a, CdG, m);
    SETM(m, -3./2.*Dd[k] + 5./2.*Uu[k])
    slotT<0>(a, CuG, m);
    SETM(m, 2.*uU[k])
    slot<1>(a, CuG, m);
    addz(a, 9.*g3_2*CG - 4.*g3*CHG, 9.*g3_2*CGtilde - 4.*g3*CHGtilde, U);
    store(f, iCuG, a);
}
void beta_CuW(double *f)
{
    const double CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, -1./6.*g1*g2*CuB[k] + 8./3.*g2*g3*CuG[k] + (-19./36.*g1_2 - 11./12.*g2_2 + 8./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CuW[k] - 2.*g2*Clequ3_tr01ex[k] + 1./4.*g2*Cquqd1_tr03dx_T[k] + 1./3.*g2*Cquqd8_tr03dx_T[k])
    SETM(m, -dU[k])
    slot<1>(a, CdW, m);
    SETM(m, 5./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(a, CuW, m);
    SETM(m, 2.*uU[k])
    slot<1>(a, CuW, m);
    addz(a, -g2*CHW + 5./6.*g1*CHWB, -g2*CHWtilde + 5./6.*g1*CHWtildeB, U);
    store(f, iCuW, a);
}
void beta_CuB(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHWB = c.CHWB, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (313./36.*g1_2 - 9./4.*g2_2 + 8./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CuB[k] + 40./9.*g1*g3*CuG[k] - 1./2.*g1*g2*CuW[k] - 6.*g1*Clequ3_tr01ex[k] + 1./12.*g1*Cquqd1_tr03dx_T[k] + 1./9.*g1*Cquqd8_tr03dx_T[k])
    SETM(m, -dU[k])
    slot<1>(a, CdB, m);
    SETM(m, -3./2.*Dd[k] + 5./2.*Uu[k])
    slotT<0>(a, CuB, m);
    SETM(m, 2.*uU[k])
    slot<1>(a, CuB, m);
    addz(a, -5./3.*g1*CHB + 3./2.*g2*CHWB, -5./3.*g1*CHBtilde + 3./2.*g2*CHWtildeB, U);
    store(f, iCuB, a);
}
void beta_CdG(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHG = c.CHG, CHGtilde = c.CHGtilde, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, -2./3.*g1*g3*CdB[k] + (-31./36.*g1_2 - 9./4.*g2_2 - 17./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CdG[k] + 6.*g2*g3*CdW[k] - g3*Cquqd1_tr12u[k] + 1./6.*g3*Cquqd8_tr12u[k])
    SETM(m, 5./2.*Dd[k] - 3./2.*Uu[k])
    slotT<0>(a, CdG, m);
    SETM(m, 2.*dD[k])
    slot<1>(a, CdG, m);
    SETM(m, -uD[k])
    slot<1>(a, CuG, m);
    addz(a, 9.*g3_2*CG - 4.*g3*CHG, 9.*g3_2*CGtilde - 4.*g3*CHGtilde, D);
    store(f, iCdG, a);
}
void beta_CdW(double *f)
{
    const double CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, 5./6.*g1*g2*CdB[k] + 8./3.*g2*g3*CdG[k] + (-31./36.*g1_2 - 11./12.*g2_2 + 8./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CdW[k] + 1./4.*g2*Cquqd1_tr12u[k] + 1./3.*g2*Cquqd8_tr12u[k])
    SETM(m, 1./2.*Dd[k] + 5./2.*Uu[k])
    slotT<0>(a, CdW, m);
    SETM(m, 2.*dD[k])
    slot<1>(a, CdW, m);
    SETM(m, -uD[k])
    slot<1>(a, CuW, m);
    addz(a, -g2*CHW + 1./6.*g1*CHWB, -g2*CHWtilde + 1./6.*g1*CHWtildeB, D);
    store(f, iCdW, a);
}
void beta_CdB(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHWB = c.CHWB, CHWtildeB = c.CHWtildeB, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (253./36.*g1_2 - 9./4.*g2_2 + 8./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CdB[k] - 8./9.*g1*g3*CdG[k] + 5./2.*g1*g2*CdW[k] - 5./12.*g1*Cquqd1_tr12u[k] - 5./9.*g1*Cquqd8_tr12u[k])
    SETM(m, 5./2.*Dd[k] - 3./2.*Uu[k])
    slotT<0>(a, CdB, m);
    SETM(m, 2.*dD[k])
    slot<1>(a, CdB, m);
    SETM(m, -uD[k])
    slot<1>(a, CuB, m);
    addz(a, 1./3.*g1*CHB - 3./2.*g2*CHWB, 1./3.*g1*CHBtilde - 3./2.*g2*CHWtildeB, D);
    store(f, iCdB, a);
}
void beta_CHl1(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (1./6.*g1_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHl1[k] - 1./3.*g1_2*Cld_tr231[k] + 3.*Cld_tr23dDx[k] - 1./3.*g1_2*Cle_tr231[k] + Cle_tr23eEx[k] - 1./3.*g1_2*Cll_tr121[k] - Cll_tr12Ee[k] - 2./3.*g1_2*Cll_tr231[k] - 2.*Cll_tr23Eex[k] + 1./3.*g1_2*Clq1_tr231[k] - 3.*Clq1_tr23Ddx[k] + 3.*Clq1_tr23Uux[k] + 2./3.*g1_2*Clu_tr231[k] - 3.*Clu_tr23uUx[k])
    SETM(m, -1./2.*E[k])
    slotT<0>(a, CHe_re, m);
    { Mat x;
      SETM(x, 2.*CHl1[k] + 9./2.*CHl3[k])
      slotT<0>(a, x, Ee); }
    addz1(a, -1./12.*g1_2*CHD - 1./12.*g1_2*CHbox + 1./3.*g1_2*n_CHd_011.r + 1./3.*g1_2*n_CHe_011.r + 1./3.*g1_2*n_CHl1_011.r - 1./3.*g1_2*n_CHq1_011.r - 2./3.*g1_2*n_CHu_011.r, 1./3.*g1_2*n_CHd_011.i + 1./3.*g1_2*n_CHe_011.i + 1./3.*g1_2*n_CHl1_011.i - 1./3.*g1_2*n_CHq1_011.i - 2./3.*g1_2*n_CHu_011.i);
    addz(a, -1./4.*CHD - 1./4.*CHbox, 0., Ee);
    store(f, iCHl1, a);
}
void beta_CHl3(double *f)
{
    const double CHbox = c.CHbox, g2_2 = c.g2_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a;
    SETM(a, (-17./6.*g2_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHl3[k] + 1./3.*g2_2*Cll_tr121[k] - Cll_tr12Ee[k] + g2_2*Clq3_tr231[k] - 3.*Clq3_tr23Ddx[k] - 3.*Clq3_tr23Uux[k])
    { Mat x;
      SETM(x, 3./2.*CHl1[k] + CHl3[k])
      slotT<0>(a, x, Ee); }
    addz1(a, 1./12.*g2_2*CHbox + 1./3.*g2_2*n_CHl3_011.r + g2_2*n_CHq3_011.r, 1./3.*g2_2*n_CHl3_011.i + g2_2*n_CHq3_011.i);
    addz(a, -1./4.*CHbox, 0., Ee);
    store(f, iCHl3, a);
}
void beta_CHe(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (1./6.*g1_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHe[k] - 1./3.*g1_2*Ced_tr231[k] + 3.*Ced_tr23dDx[k] - 4./3.*g1_2*Cee_tr231[k] + 4.*Cee_tr23eEx[k] + 2./3.*g1_2*Ceu_tr231[k] - 3.*Ceu_tr23uUx[k] - 1./3.*g1_2*Cle_tr011[k] - Cle_tr01Eex[k] + 1./3.*g1_2*Cqe_tr011[k] - 3.*Cqe_tr01Ddx[k] + 3.*Cqe_tr01Uux[k])
    SETM(m, 4.*eE[k])
    slotT<0>(a, CHe, m);
    SETM(m, -E[k])
    slot<1>(a, CHl1_pex, m);
    addz1(a, -1./6.*g1_2*CHD - 1./6.*g1_2*CHbox + 2./3.*g1_2*n_CHd_011.r + 2./3.*g1_2*n_CHe_011.r + 2./3.*g1_2*n_CHl1_011.r - 2./3.*g1_2*n_CHq1_011.r - 4./3.*g1_2*n_CHu_011.r, 2./3.*g1_2*n_CHd_011.i + 2./3.*g1_2*n_CHe_011.i + 2./3.*g1_2*n_CHl1_011.i - 2./3.*g1_2*n_CHq1_011.i - 4./3.*g1_2*n_CHu_011.i);
    addz(a, 1./2.*CHD + 1./2.*CHbox, 0., eE);
    store(f, iCHe, a);
}
void beta_CHq1(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (1./6.*g1_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHq1[k] + 9./2.*CHq3_pDdx[k] - 9./2.*CHq3_pUux[k] - 1./3.*g1_2*Clq1_tr011[k] - Clq1_tr01Eex[k] - 1./3.*g1_2*Cqd1_tr231[k] + 3.*Cqd1_tr23dDx[k] - 1./3.*g1_2*Cqe_tr231[k] + Cqe_tr23eEx[k] + 1./9.*g1_2*Cqq1_tr121[k] - Cqq1_tr12Dd[k] + Cqq1_tr12Uu[k] + 2./3.*g1_2*Cqq1_tr231[k] - 6.*Cqq1_tr23Ddx[k] + 6.*Cqq1_tr23Uux[k] + 1./3.*g1_2*Cqq3_tr121[k] - 3.*Cqq3_tr12Dd[k] + 3.*Cqq3_tr12Uu[k] + 2./3.*g1_2*Cqu1_tr231[k] - 3.*Cqu1_tr23uUx[k])
    SETM(m, -1./2.*D[k])
    slotT<0>(a, CHd_rd, m);
    SETM(m, 2.*Dd[k] + 2.*Uu[k])
    slotT<0>(a, CHq1, m);
    SETM(m, -1./2.*U[k])
    slotT<0>(a, CHu_ru, m);
    addz1(a, 1./36.*g1_2*CHD + 1./36.*g1_2*CHbox - 1./9.*g1_2*n_CHd_011.r - 1./9.*g1_2*n_CHe_011.r - 1./9.*g1_2*n_CHl1_011.r + 1./9.*g1_2*n_CHq1_011.r + 2./9.*g1_2*n_CHu_011.r, -1./9.*g1_2*n_CHd_011.i - 1./9.*g1_2*n_CHe_011.i - 1./9.*g1_2*n_CHl1_011.i + 1./9.*g1_2*n_CHq1_011.i + 2./9.*g1_2*n_CHu_011.i);
    addz(a, -1./4.*CHD - 1./4.*CHbox, 0., Dd);
    addz(a, 1./4.*CHD + 1./4.*CHbox, 0., Uu);
    store(f, iCHq1, a);
}
void beta_CHq3(double *f)
{
    const double CHbox = c.CHbox, g2_2 = c.g2_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (-17./6.*g2_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHq3[k] + CHq3_pDdx[k] + CHq3_pUux[k] + 1./3.*g2_2*Clq3_tr011[k] - Clq3_tr01Eex[k] + 1./3.*g2_2*Cqq1_tr121[k] - Cqq1_tr12Dd[k] - Cqq1_tr12Uu[k] - 1./3.*g2_2*Cqq3_tr121[k] + Cqq3_tr12Dd[k] + Cqq3_tr12Uu[k] + 2.*g2_2*Cqq3_tr231[k] - 6.*Cqq3_tr23Ddx[k] - 6.*Cqq3_tr23Uux[k])
    SETM(m, 3./2.*Dd[k] - 3./2.*Uu[k])
    slotT<0>(a, CHq1, m);
    addz1(a, 1./12.*g2_2*CHbox + 1./3.*g2_2*n_CHl3_011.r + g2_2*n_CHq3_011.r, 1./3.*g2_2*n_CHl3_011.i + g2_2*n_CHq3_011.i);
    addz(a, -1./4.*CHbox, 0., Dd);
    addz(a, -1./4.*CHbox, 0., Uu);
    store(f, iCHq3, a);
}
void beta_CHu(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (1./6.*g1_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHu[k] - 1./3.*g1_2*Ceu_tr011[k] + Ceu_tr01eEx[k] - 1./3.*g1_2*Clu_tr011[k] - Clu_tr01Eex[k] + 1./3.*g1_2*Cqu1_tr011[k] - 3.*Cqu1_tr01Ddx[k] + 3.*Cqu1_tr01Uux[k] - 1./3.*g1_2*Cud1_tr231[k] + 3.*Cud1_tr23dDx[k] + 4./9.*g1_2*Cuu_tr121[k] - 2.*Cuu_tr12uU[k] + 4./3.*g1_2*Cuu_tr231[k] - 6.*Cuu_tr23uUx[k])
    SETM(m, -U[k])
    slot<1>(a, CHq1_pux, m);
    SETM(m, 4.*uU[k])
    slotT<0>(a, CHu, m);
    slot<1>(a, CHud, dU);
    addz1(a, 1./9.*g1_2*CHD + 1./9.*g1_2*CHbox - 4./9.*g1_2*n_CHd_011.r - 4./9.*g1_2*n_CHe_011.r - 4./9.*g1_2*n_CHl1_011.r + 4./9.*g1_2*n_CHq1_011.r + 8./9.*g1_2*n_CHu_011.r, -4./9.*g1_2*n_CHd_011.i - 4./9.*g1_2*n_CHe_011.i - 4./9.*g1_2*n_CHl1_011.i + 4./9.*g1_2*n_CHq1_011.i + 8./9.*g1_2*n_CHu_011.i);
    addz(a, -1./2.*CHD - 1./2.*CHbox, 0., uU);
    store(f, iCHu, a);
}
void beta_CHd(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (1./6.*g1_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHd[k] - 2./9.*g1_2*Cdd_tr121[k] + 2.*Cdd_tr12dD[k] - 2./3.*g1_2*Cdd_tr231[k] + 6.*Cdd_tr23dDx[k] - 1./3.*g1_2*Ced_tr011[k] + Ced_tr01eEx[k] - 1./3.*g1_2*Cld_tr011[k] - Cld_tr01Eex[k] + 1./3.*g1_2*Cqd1_tr011[k] - 3.*Cqd1_tr01Ddx[k] + 3.*Cqd1_tr01Uux[k] + 2./3.*g1_2*Cud1_tr011[k] - 3.*Cud1_tr01uUx[k])
    SETM(m, 4.*dD[k])
    slotT<0>(a, CHd, m);
    SETM(m, -D[k])
    slot<1>(a, CHq1_pdx, m);
    SETM(m, -dU[k])
    slotT<0>(a, CHud, m);
    addz1(a, -1./18.*g1_2*CHD - 1./18.*g1_2*CHbox + 2./9.*g1_2*n_CHd_011.r + 2./9.*g1_2*n_CHe_011.r + 2./9.*g1_2*n_CHl1_011.r - 2./9.*g1_2*n_CHq1_011.r - 4./9.*g1_2*n_CHu_011.r, 2./9.*g1_2*n_CHd_011.i + 2./9.*g1_2*n_CHe_011.i + 2./9.*g1_2*n_CHl1_011.i - 2./9.*g1_2*n_CHq1_011.i - 4./9.*g1_2*n_CHu_011.i);
    addz(a, 1./2.*CHD + 1./2.*CHbox, 0., dD);
    store(f, iCHd, a);
}
void beta_CHud(double *f)
{
    const double CHD = c.CHD, CHbox = c.CHbox, g1_2 = c.g1_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (-3.*g1_2 + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*CHud[k] + 4.*Cud1_tr12uD[k] + 16./3.*Cud8_tr12uD[k])
    SETM(m, -2.*uD[k])
    slotT<0>(a, CHd, m);
    SETM(m, 2.*uD[k])
    slot<1>(a, CHu, m);
    SETM(m, 3.*uU[k])
    slotT<0>(a, CHud, m);
    SETM(m, 3.*dD[k])
    slot<1>(a, CHud, m);
    addz(a, -CHD + 2.*CHbox, 0., uD);
    store(f, iCHud, a);
}
void beta_Cll(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (3./4.*g1_2 - 3./4.*g2_2)*Cll[k])
    SETM(m, -1./4.*e[k])
    slot<3>(b, Cle_sEx, m);
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Cll, m);
    SETM(a, -1./4.*CHl1[k] + 1./4.*CHl3[k])
    outer(b, a, Ee);
    SETM(a, -1./12.*g1_2*CHl1[k] - 1./12.*g2_2*CHl3[k] + 1./6.*g1_2*Cld_tr231[k] + 1./6.*g1_2*Cle_tr231[k] + (1./6.*g1_2 - 1./6.*g2_2)*Cll_tr121[k] + 1./3.*g1_2*Cll_tr231[k] - 1./6.*g1_2*Clq1_tr231[k] - 1./2.*g2_2*Clq3_tr231[k] - 1./3.*g1_2*Clu_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, -1./2.*CHl3_T[k])
    outer(s, Ee, a);
    SETM(a, 1./6.*g2_2*CHl3_T[k] + 1./3.*g2_2*Cll_tr121_T[k] + g2_2*Clq3_tr231_T[k])
    outer1r(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, 3./2.*g2_2*Cll[k])
    permute<0, 3, 2, 1>(b, s);
    store(f, iCll, b);
}
void beta_Cqq1(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 1./24.*Cqd8_sDx_td[k] + (1./12.*g1_2 - 1./2.*g3_2)*Cqq1[k] + 9./4.*g2_2*Cqq3[k] + 1./24.*Cqu8_sUx_tu[k] + 1./48.*Cquqd8_ru_td[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqq1, m);
    SETM(m, -1./4.*u[k])
    slot<3>(b, Cqu1_sUx, m);
    { Ten x;
      SETT(x, -1./4.*Cqd1_sDx[k] - 1./8.*Cquqd1_ru[k])
      slot<3>(b, x, d); }
    SETM(a, 1./4.*CHq1[k])
    outer(b, a, Uu);
    SETM(a, -1./4.*CHq1[k])
    outer(b, a, Dd);
    SETM(a, 1./36.*g1_2*CHq1[k] - 1./18.*g1_2*Clq1_tr011[k] - 1./18.*g1_2*Cqd1_tr231[k] - 1./36.*g3_2*Cqd8_tr231[k] - 1./18.*g1_2*Cqe_tr231[k] + (1./54.*g1_2 - 1./9.*g3_2)*Cqq1_tr121[k] + 1./9.*g1_2*Cqq1_tr231[k] + (1./18.*g1_2 - 1./3.*g3_2)*Cqq3_tr121[k] + 1./9.*g1_2*Cqu1_tr231[k] - 1./36.*g3_2*Cqu8_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 1./24.*g3_2*Cqd8_tr231_T[k] + 1./6.*g3_2*Cqq1_tr121_T[k] + 1./2.*g3_2*Cqq3_tr121_T[k] + 1./24.*g3_2*Cqu8_tr231_T[k])
    outer1r(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./16.*Cqd8_sDx_td[k] + 3./4.*g3_2*Cqq1[k] + 9./4.*g3_2*Cqq3[k] - 1./16.*Cqu8_sUx_tu[k] + 1./16.*Cquqd8_ru_td[k])
    permute<0, 3, 2, 1>(b, s);
    store(f, iCqq1, b);
}
void beta_Cqq3(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 3./4.*g2_2*Cqq1[k] + (1./12.*g1_2 - 3./2.*g2_2 - 1./2.*g3_2)*Cqq3[k] - 1./48.*Cquqd8_ru_td[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqq3, m);
    SETM(m, 1./8.*u[k])
    slot<1>(b, Cquqd1_td, m);
    SETM(a, -1./4.*CHq3[k])
    outer(b, a, Uu);
    SETM(a, -1./4.*CHq3[k])
    outer(b, a, Dd);
    SETM(a, 1./12.*g2_2*CHq3[k] + 1./6.*g2_2*Clq3_tr011[k] + 1./6.*g2_2*Cqq1_tr121[k] - 1./6.*g2_2*Cqq3_tr121[k] + g2_2*Cqq3_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 1./24.*g3_2*Cqd8_tr231_T[k] + 1./6.*g3_2*Cqq1_tr121_T[k] + 1./2.*g3_2*Cqq3_tr121_T[k] + 1./24.*g3_2*Cqu8_tr231_T[k])
    outer1r(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./16.*Cqd8_sDx_td[k] + 3./4.*g3_2*Cqq1[k] - 3./4.*g3_2*Cqq3[k] - 1./16.*Cqu8_sUx_tu[k] - 1./16.*Cquqd8_ru_td[k])
    permute<0, 3, 2, 1>(b, s);
    store(f, iCqq3, b);
}
void beta_Clq1(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -1./2.*g1_2*Clq1[k] + 9./2.*g2_2*Clq3[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Clq1, m);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<2>(b, Clq1, m);
    { Ten x;
      SETM(m, -1./2.*d[k])
      setslot<3>(x, Cld, m);
      slotT<2>(b, x, D); }
    { Ten x;
      SETT(x, 1./4.*Cledq_sDx[k] + 1./4.*Clequ1_tu[k] - 3.*Clequ3_tu[k])
      slot<1>(b, x, e); }
    { Ten x;
      SETM(m, -1./2.*U[k])
      setslotT<2>(x, Clu, m);
      slot<3>(b, x, u); }
    SETM(a, -1./2.*CHq1[k])
    outer(b, Ee, a);
    SETM(a, -1./6.*g1_2*CHq1[k] + 1./3.*g1_2*Clq1_tr011[k] + 1./3.*g1_2*Cqd1_tr231[k] + 1./3.*g1_2*Cqe_tr231[k] - 1./9.*g1_2*Cqq1_tr121[k] - 2./3.*g1_2*Cqq1_tr231[k] - 1./3.*g1_2*Cqq3_tr121[k] - 2./3.*g1_2*Cqu1_tr231[k])
    outer1r(b, a);
    SETM(a, 1./2.*CHl1[k])
    outer(b, a, Uu);
    SETM(a, -1./2.*CHl1[k])
    outer(b, a, Dd);
    SETM(a, 1./18.*g1_2*CHl1[k] - 1./9.*g1_2*Cld_tr231[k] - 1./9.*g1_2*Cle_tr231[k] - 1./9.*g1_2*Cll_tr121[k] - 2./9.*g1_2*Cll_tr231[k] + 1./9.*g1_2*Clq1_tr231[k] + 2./9.*g1_2*Clu_tr231[k])
    outer1(b, a);
    SETM(m, -1./2.*e[k])
    setslot<3>(s, Cqe_sEx, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iClq1, b);
}
void beta_Clq3(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2;
    Mat a; Mat m;
    Ten b;
    SETT(b, 3./2.*g2_2*Clq1[k] + (-1./2.*g1_2 - 3.*g2_2)*Clq3[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Clq3, m);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<2>(b, Clq3, m);
    { Ten x;
      SETT(x, 1./4.*Cledq_sDx[k] - 1./4.*Clequ1_tu[k] + 3.*Clequ3_tu[k])
      slot<1>(b, x, e); }
    SETM(a, -1./2.*CHq3[k])
    outer(b, Ee, a);
    SETM(a, 1./6.*g2_2*CHq3[k] + 1./3.*g2_2*Clq3_tr011[k] + 1./3.*g2_2*Cqq1_tr121[k] - 1./3.*g2_2*Cqq3_tr121[k] + 2.*g2_2*Cqq3_tr231[k])
    outer1r(b, a);
    SETM(a, -1./2.*CHl3[k])
    outer(b, a, Uu);
    SETM(a, -1./2.*CHl3[k])
    outer(b, a, Dd);
    SETM(a, 1./6.*g2_2*CHl3[k] + 1./3.*g2_2*Cll_tr121[k] + g2_2*Clq3_tr231[k])
    outer1(b, a);
    store(f, iClq3, b);
}
void beta_Cee(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    SETT(b, 3./2.*g1_2*Cee[k])
    SETM(m, 1./2.*eE[k])
    slotT<0>(b, Cee, m);
    SETM(m, -1./4.*E[k])
    slot<1>(b, Cle_pex, m);
    SETM(a, 1./4.*CHe[k])
    outer(b, a, eE);
    SETM(a, -1./12.*g1_2*CHe[k] + 1./6.*g1_2*Ced_tr231[k] + 2./3.*g1_2*Cee_tr231[k] - 1./3.*g1_2*Ceu_tr231[k] + 1./6.*g1_2*Cle_tr011[k] - 1./6.*g1_2*Cqe_tr011[k])
    outer1(b, a);
    store(f, iCee, b);
}
void beta_Cuu(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 1./12.*Cqu8_pux_rU[k] + (4./3.*g1_2 - 1./2.*g3_2)*Cuu[k])
    SETM(m, -1./2.*u[k])
    slotT<0>(b, Cqu1_rU, m);
    slotT<0>(b, Cuu, uU);
    SETM(a, -1./2.*CHu[k])
    outer(b, a, uU);
    SETM(a, 1./9.*g1_2*CHu[k] - 2./9.*g1_2*Ceu_tr011[k] - 2./9.*g1_2*Clu_tr011[k] + 2./9.*g1_2*Cqu1_tr011[k] - 1./18.*g3_2*Cqu8_tr011[k] - 2./9.*g1_2*Cud1_tr231[k] - 1./36.*g3_2*Cud8_tr231[k] + (8./27.*g1_2 - 1./9.*g3_2)*Cuu_tr121[k] + 8./9.*g1_2*Cuu_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 1./6.*g3_2*Cqu8_tr011_T[k] + 1./12.*g3_2*Cud8_tr231_T[k] + 1./3.*g3_2*Cuu_tr121_T[k])
    outer1r(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./4.*Cqu8_pux_rU[k] + 3./2.*g3_2*Cuu[k])
    permute<0, 3, 2, 1>(b, s);
    store(f, iCuu, b);
}
void beta_Cdd(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (1./3.*g1_2 - 1./2.*g3_2)*Cdd[k])
    slotT<0>(b, Cdd, dD);
    { Ten x;
      SETT(x, 1./12.*Cqd8_rD[k])
      SETM(m, -1./2.*D[k])
      slot<1>(x, Cqd1, m);
      slotT<0>(b, x, d); }
    SETM(a, 1./2.*CHd[k])
    outer(b, a, dD);
    SETM(a, -1./18.*g1_2*CHd[k] + (2./27.*g1_2 - 1./9.*g3_2)*Cdd_tr121[k] + 2./9.*g1_2*Cdd_tr231[k] + 1./9.*g1_2*Ced_tr011[k] + 1./9.*g1_2*Cld_tr011[k] - 1./9.*g1_2*Cqd1_tr011[k] - 1./18.*g3_2*Cqd8_tr011[k] - 2./9.*g1_2*Cud1_tr011[k] - 1./36.*g3_2*Cud8_tr011[k])
    outer1(b, a);
    zero(s);
    SETM(a, 1./3.*g3_2*Cdd_tr121_T[k] + 1./6.*g3_2*Cqd8_tr011_T[k] + 1./12.*g3_2*Cud8_tr011_T[k])
    outer1r(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, 3./2.*g3_2*Cdd[k])
    SETM(m, -1./4.*d[k])
    slotT<0>(s, Cqd8_rD, m);
    permute<0, 3, 2, 1>(b, s);
    store(f, iCdd, b);
}
void beta_Ceu(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -4.*g1_2*Ceu[k])
    slotT<0>(b, Ceu, eE);
    slotT<2>(b, Ceu, uU);
    { Ten x;
      SETT(x, Clequ1_sux[k] - 12.*Clequ3_sux[k])
      SETM(m, -E[k])
      slot<1>(x, Clu, m);
      slotT<0>(b, x, e); }
    SETM(a, CHu[k])
    outer(b, eE, a);
    SETM(a, -1./3.*g1_2*CHu[k] + 2./3.*g1_2*Ceu_tr011[k] + 2./3.*g1_2*Clu_tr011[k] - 2./3.*g1_2*Cqu1_tr011[k] + 2./3.*g1_2*Cud1_tr231[k] - 8./9.*g1_2*Cuu_tr121[k] - 8./3.*g1_2*Cuu_tr231[k])
    outer1r(b, a);
    SETM(a, -CHe[k])
    outer(b, a, uU);
    SETM(a, 2./9.*g1_2*CHe[k] - 4./9.*g1_2*Ced_tr231[k] - 16./9.*g1_2*Cee_tr231[k] + 8./9.*g1_2*Ceu_tr231[k] - 4./9.*g1_2*Cle_tr011[k] + 4./9.*g1_2*Cqe_tr011[k])
    outer1(b, a);
    SETM(m, -U[k])
    setslot<1>(s, Cqe_pux, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iCeu, b);
}
void beta_Ced(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 2.*g1_2*Ced[k])
    slotT<0>(b, Ced, eE);
    slotT<2>(b, Ced, dD);
    { Ten x;
      SETT(x, -Cld_rE[k] + Cledq_tD[k])
      slotT<0>(b, x, e); }
    SETM(a, CHd[k])
    outer(b, eE, a);
    SETM(a, -1./3.*g1_2*CHd[k] + 4./9.*g1_2*Cdd_tr121[k] + 4./3.*g1_2*Cdd_tr231[k] + 2./3.*g1_2*Ced_tr011[k] + 2./3.*g1_2*Cld_tr011[k] - 2./3.*g1_2*Cqd1_tr011[k] - 4./3.*g1_2*Cud1_tr011[k])
    outer1r(b, a);
    SETM(a, CHe[k])
    outer(b, a, dD);
    SETM(a, -1./9.*g1_2*CHe[k] + 2./9.*g1_2*Ced_tr231[k] + 8./9.*g1_2*Cee_tr231[k] - 4./9.*g1_2*Ceu_tr231[k] + 2./9.*g1_2*Cle_tr011[k] - 2./9.*g1_2*Cqe_tr011[k])
    outer1(b, a);
    SETM(m, -D[k])
    setslot<1>(s, Cqe_pdx, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iCed, b);
}
void beta_Cud1(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -4./3.*g1_2*Cud1[k] + 4./3.*g3_2*Cud8[k])
    slotT<0>(b, Cud1, uU);
    slotT<2>(b, Cud1, dD);
    { Ten x;
      SETM(m, -U[k])
      setslot<1>(x, Cqd1, m);
      SETM(m, -d[k])
      slotT<2>(x, Cquqd1, m);
      slotT<0>(b, x, u); }
    SETM(a, -CHd[k])
    outer(b, uU, a);
    SETM(a, 2./9.*g1_2*CHd[k] - 8./27.*g1_2*Cdd_tr121[k] - 8./9.*g1_2*Cdd_tr231[k] - 4./9.*g1_2*Ced_tr011[k] - 4./9.*g1_2*Cld_tr011[k] + 4./9.*g1_2*Cqd1_tr011[k] + 8./9.*g1_2*Cud1_tr011[k])
    outer1r(b, a);
    SETM(a, CHu[k])
    outer(b, a, dD);
    SETM(a, -1./9.*g1_2*CHu[k] + 2./9.*g1_2*Ceu_tr011[k] + 2./9.*g1_2*Clu_tr011[k] - 2./9.*g1_2*Cqu1_tr011[k] + 2./9.*g1_2*Cud1_tr231[k] - 8./27.*g1_2*Cuu_tr121[k] - 8./9.*g1_2*Cuu_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 2./3.*CHud[k])
    outer(s, a, dU_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, 1./3.*Cquqd1_pdx_sux[k] + 4./9.*Cquqd8_pdx_sux[k])
    permute<2, 1, 0, 3>(b, s);
    { Ten x;
      SETM(m, -D[k])
      setslot<1>(x, Cqu1, m);
      setslotT<0>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCud1, b);
}
void beta_Cud8(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 6.*g3_2*Cud1[k] + (-4./3.*g1_2 - 2.*g3_2)*Cud8[k])
    slotT<0>(b, Cud8, uU);
    slotT<2>(b, Cud8, dD);
    { Ten x;
      SETT(x, -Cquqd8_sdx[k])
      SETM(m, -U[k])
      slot<1>(x, Cqd8, m);
      slotT<0>(b, x, u); }
    SETM(a, 4./3.*g3_2*Cdd_tr121[k] + 2./3.*g3_2*Cqd8_tr011[k] + 1./3.*g3_2*Cud8_tr011[k])
    outer1r(b, a);
    SETM(a, 2./3.*g3_2*Cqu8_tr011[k] + 1./3.*g3_2*Cud8_tr231[k] + 4./3.*g3_2*Cuu_tr121[k])
    outer1(b, a);
    zero(s);
    SETM(a, 4.*CHud[k])
    outer(s, a, dU_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, 2.*Cquqd1_pdx_sux[k] - 1./3.*Cquqd8_pdx_sux[k])
    permute<2, 1, 0, 3>(b, s);
    SETM(m, -D[k])
    setslot<1>(s, Cqu8_pdx, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iCud8, b);
}
void beta_Cle(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -3.*g1_2*Cle[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Cle, m);
    slotT<2>(b, Cle, eE);
    SETM(m, -2.*E[k])
    slot<3>(b, Cll_sex, m);
    { Ten x;
      SETM(m, -2.*E[k])
      setslotT<0>(x, Cee, m);
      slot<1>(b, x, e); }
    SETM(a, -1./2.*CHe[k])
    outer(b, Ee, a);
    SETM(a, -1./6.*g1_2*CHe[k] + 1./3.*g1_2*Ced_tr231[k] + 4./3.*g1_2*Cee_tr231[k] - 2./3.*g1_2*Ceu_tr231[k] + 1./3.*g1_2*Cle_tr011[k] - 1./3.*g1_2*Cqe_tr011[k])
    outer1r(b, a);
    SETM(a, CHl1[k])
    outer(b, a, eE);
    SETM(a, -1./3.*g1_2*CHl1[k] + 2./3.*g1_2*Cld_tr231[k] + 2./3.*g1_2*Cle_tr231[k] + 2./3.*g1_2*Cll_tr121[k] + 4./3.*g1_2*Cll_tr231[k] - 2./3.*g1_2*Clq1_tr231[k] - 4./3.*g1_2*Clu_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 2.*Cle_tr03ex[k])
    outer(s, E, a);
    SETM(a, -3.*Cledq_tr23Dx[k] + 3.*Clequ1_tr23ux[k])
    outer(s, a, e_T);
    permute<0, 3, 1, 2>(b, s);
    SETM(m, -E[k])
    setslot<1>(s, Cll_sex, m);
    permute<0, 3, 2, 1>(b, s);
    setslotT<0>(s, Cle_sEx, e);
    permute<2, 1, 0, 3>(b, s);
    store(f, iCle, b);
}
void beta_Clu(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    SETT(b, 2.*g1_2*Clu[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Clu, m);
    slotT<2>(b, Clu, uU);
    { Ten x;
      SETT(x, -1./2.*Clequ1_sux[k] - 6.*Clequ3_sux[k])
      SETM(m, -1./2.*E[k])
      slotT<0>(x, Ceu, m);
      slot<1>(b, x, e); }
    { Ten x;
      SETM(m, -u[k])
      setslotT<2>(x, Clq1, m);
      slot<3>(b, x, U); }
    SETM(a, -1./2.*CHu[k])
    outer(b, Ee, a);
    SETM(a, -1./6.*g1_2*CHu[k] + 1./3.*g1_2*Ceu_tr011[k] + 1./3.*g1_2*Clu_tr011[k] - 1./3.*g1_2*Cqu1_tr011[k] + 1./3.*g1_2*Cud1_tr231[k] - 4./9.*g1_2*Cuu_tr121[k] - 4./3.*g1_2*Cuu_tr231[k])
    outer1r(b, a);
    SETM(a, -CHl1[k])
    outer(b, a, uU);
    SETM(a, 2./9.*g1_2*CHl1[k] - 4./9.*g1_2*Cld_tr231[k] - 4./9.*g1_2*Cle_tr231[k] - 4./9.*g1_2*Cll_tr121[k] - 8./9.*g1_2*Cll_tr231[k] + 4./9.*g1_2*Clq1_tr231[k] + 8./9.*g1_2*Clu_tr231[k])
    outer1(b, a);
    store(f, iClu, b);
}
void beta_Cld(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    SETT(b, -g1_2*Cld[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Cld, m);
    slotT<2>(b, Cld, dD);
    SETM(m, -d[k])
    slotT<2>(b, Clq1_tD, m);
    { Ten x;
      SETT(x, -1./2.*Ced_pEx[k] - 1./2.*Cledq_tD[k])
      slot<1>(b, x, e); }
    SETM(a, -1./2.*CHd[k])
    outer(b, Ee, a);
    SETM(a, -1./6.*g1_2*CHd[k] + 2./9.*g1_2*Cdd_tr121[k] + 2./3.*g1_2*Cdd_tr231[k] + 1./3.*g1_2*Ced_tr011[k] + 1./3.*g1_2*Cld_tr011[k] - 1./3.*g1_2*Cqd1_tr011[k] - 2./3.*g1_2*Cud1_tr011[k])
    outer1r(b, a);
    SETM(a, CHl1[k])
    outer(b, a, dD);
    SETM(a, -1./9.*g1_2*CHl1[k] + 2./9.*g1_2*Cld_tr231[k] + 2./9.*g1_2*Cle_tr231[k] + 2./9.*g1_2*Cll_tr121[k] + 4./9.*g1_2*Cll_tr231[k] - 2./9.*g1_2*Clq1_tr231[k] - 4./9.*g1_2*Clu_tr231[k])
    outer1(b, a);
    store(f, iCld, b);
}
void beta_Cqe(double *f)
{
    const double g1_2 = c.g1_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, g1_2*Cqe[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqe, m);
    slotT<2>(b, Cqe, eE);
    SETM(a, 1./2.*CHe[k])
    outer(b, Uu, a);
    SETM(a, -1./2.*CHe[k])
    outer(b, Dd, a);
    SETM(a, 1./18.*g1_2*CHe[k] - 1./9.*g1_2*Ced_tr231[k] - 4./9.*g1_2*Cee_tr231[k] + 2./9.*g1_2*Ceu_tr231[k] - 1./9.*g1_2*Cle_tr011[k] + 1./9.*g1_2*Cqe_tr011[k])
    outer1r(b, a);
    SETM(a, CHq1[k])
    outer(b, a, eE);
    SETM(a, -1./3.*g1_2*CHq1[k] + 2./3.*g1_2*Clq1_tr011[k] + 2./3.*g1_2*Cqd1_tr231[k] + 2./3.*g1_2*Cqe_tr231[k] - 2./9.*g1_2*Cqq1_tr121[k] - 4./3.*g1_2*Cqq1_tr231[k] - 2./3.*g1_2*Cqq3_tr121[k] - 4./3.*g1_2*Cqu1_tr231[k])
    outer1(b, a);
    SETM(m, -1./2.*D[k])
    setslotT<2>(s, Ced_td, m);
    { Ten x;
      SETM(m, -1./2.*u[k])
      setslot<3>(x, Ceu, m);
      slotT<2>(s, x, U); }
    { Ten x;
      SETT(x, -1./2.*Cledq_sDx[k] - 1./2.*Clequ1_tu[k] - 6.*Clequ3_tu[k] - Clq1_rE[k])
      slotT<0>(s, x, e); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqe, b);
}
void beta_Cqu1(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -2./3.*g1_2*Cqu1[k] - 4./3.*g3_2*Cqu8[k])
    SETM(m, -2.*u[k])
    slotT<2>(b, Cqq1_tU, m);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqu1, m);
    slotT<2>(b, Cqu1, uU);
    SETM(m, -u[k])
    slot<1>(b, Cuu_pUx, m);
    SETM(a, 1./2.*CHu[k])
    outer(b, Uu, a);
    SETM(a, -1./2.*CHu[k])
    outer(b, Dd, a);
    SETM(a, 1./18.*g1_2*CHu[k] - 1./9.*g1_2*Ceu_tr011[k] - 1./9.*g1_2*Clu_tr011[k] + 1./9.*g1_2*Cqu1_tr011[k] - 1./9.*g1_2*Cud1_tr231[k] + 4./27.*g1_2*Cuu_tr121[k] + 4./9.*g1_2*Cuu_tr231[k])
    outer1r(b, a);
    SETM(a, -CHq1[k])
    outer(b, a, uU);
    SETM(a, 2./9.*g1_2*CHq1[k] - 4./9.*g1_2*Clq1_tr011[k] - 4./9.*g1_2*Cqd1_tr231[k] - 4./9.*g1_2*Cqe_tr231[k] + 4./27.*g1_2*Cqq1_tr121[k] + 8./9.*g1_2*Cqq1_tr231[k] + 4./9.*g1_2*Cqq3_tr121[k] + 8./9.*g1_2*Cqu1_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 2./3.*Cqu1_tr03ux[k] + 8./9.*Cqu8_tr03ux[k])
    outer(s, U, a);
    SETM(a, 1./3.*Clequ1_tr01ex[k] - 1./6.*Cquqd1_tr03dx_T[k] - Cquqd1_tr23dx[k] - 2./9.*Cquqd8_tr03dx_T[k])
    outer(s, a, u_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./3.*Cuu_pUx_tu[k])
    { Ten x;
      SETT(x, -1./3.*Cqq1_rU[k] - Cqq3_rU[k] + 1./3.*Cquqd1_td[k] + 4./9.*Cquqd8_td[k])
      slotT<2>(s, x, u); }
    permute<0, 3, 2, 1>(b, s);
    { Ten x;
      SETT(x, 1./3.*Cqu1_sUx[k] + 4./9.*Cqu8_sUx[k])
      setslotT<0>(s, x, u); }
    permute<2, 1, 0, 3>(b, s);
    SETM(m, 1./2.*u[k])
    setslotT<0>(s, Cquqd1_td, m);
    { Ten x;
      SETM(m, -1./2.*D[k])
      setslotT<2>(x, Cud1, m);
      slot<3>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqu1, b);
}
void beta_Cqu8(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -6.*g3_2*Cqu1[k] + (-2./3.*g1_2 - 7.*g3_2)*Cqu8[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqu8, m);
    slotT<2>(b, Cqu8, uU);
    SETM(a, 2./3.*g3_2*Cqu8_tr011[k] + 1./3.*g3_2*Cud8_tr231[k] + 4./3.*g3_2*Cuu_tr121[k])
    outer1r(b, a);
    SETM(a, 1./3.*g3_2*Cqd8_tr231[k] + 4./3.*g3_2*Cqq1_tr121[k] + 4.*g3_2*Cqq3_tr121[k] + 1./3.*g3_2*Cqu8_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, 4.*Cqu1_tr03ux[k] + 16./3.*Cqu8_tr03ux[k])
    outer(s, U, a);
    SETM(a, 2.*Clequ1_tr01ex[k] - Cquqd1_tr03dx_T[k] - 6.*Cquqd1_tr23dx[k] - 4./3.*Cquqd8_tr03dx_T[k])
    outer(s, a, u_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -2.*Cuu_pUx_tu[k])
    { Ten x;
      SETT(x, -2.*Cqq1_rU[k] - 6.*Cqq3_rU[k] + 2.*Cquqd1_td[k] - 1./3.*Cquqd8_td[k])
      slotT<2>(s, x, u); }
    permute<0, 3, 2, 1>(b, s);
    { Ten x;
      SETT(x, 2.*Cqu1_sUx[k] - 1./3.*Cqu8_sUx[k])
      setslotT<0>(s, x, u); }
    permute<2, 1, 0, 3>(b, s);
    SETM(m, 1./2.*u[k])
    setslotT<0>(s, Cquqd8_td, m);
    { Ten x;
      SETM(m, -1./2.*d[k])
      setslot<3>(x, Cud8, m);
      slotT<2>(s, x, D); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqu8, b);
}
void beta_Cqd1(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 1./3.*g1_2*Cqd1[k] - 4./3.*g3_2*Cqd8[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqd1, m);
    slotT<2>(b, Cqd1, dD);
    SETM(m, -1./2.*u[k])
    slot<1>(b, Cud1_pUx, m);
    { Ten x;
      SETM(m, -D[k])
      setslotT<0>(x, Cdd, m);
      slot<1>(b, x, d); }
    { Ten x;
      SETT(x, 1./2.*Cquqd1_ru[k])
      SETM(m, -2.*D[k])
      slot<3>(x, Cqq1, m);
      slotT<2>(b, x, d); }
    SETM(a, 1./2.*CHd[k])
    outer(b, Uu, a);
    SETM(a, -1./2.*CHd[k])
    outer(b, Dd, a);
    SETM(a, 1./18.*g1_2*CHd[k] - 2./27.*g1_2*Cdd_tr121[k] - 2./9.*g1_2*Cdd_tr231[k] - 1./9.*g1_2*Ced_tr011[k] - 1./9.*g1_2*Cld_tr011[k] + 1./9.*g1_2*Cqd1_tr011[k] + 2./9.*g1_2*Cud1_tr011[k])
    outer1r(b, a);
    SETM(a, CHq1[k])
    outer(b, a, dD);
    SETM(a, -1./9.*g1_2*CHq1[k] + 2./9.*g1_2*Clq1_tr011[k] + 2./9.*g1_2*Cqd1_tr231[k] + 2./9.*g1_2*Cqe_tr231[k] - 2./27.*g1_2*Cqq1_tr121[k] - 4./9.*g1_2*Cqq1_tr231[k] - 2./9.*g1_2*Cqq3_tr121[k] - 4./9.*g1_2*Cqu1_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, -1./3.*Cledq_tr01ex_T[k] + 2./3.*Cqd1_tr03dx[k] + 8./9.*Cqd8_tr03dx[k])
    outer(s, D, a);
    SETM(a, -Cquqd1_tr01ux[k] - 1./6.*Cquqd1_tr12u[k] - 2./9.*Cquqd8_tr12u[k])
    outer(s, a, d_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./3.*Cdd_pDx_td[k] - 1./3.*Cqq1_rD_sdx[k] - Cqq3_rD_sdx[k])
    permute<0, 3, 2, 1>(b, s);
    { Ten x;
      SETT(x, 1./3.*Cqd1_sDx[k] + 4./9.*Cqd8_sDx[k] + 1./3.*Cquqd1_ru[k] + 4./9.*Cquqd8_ru[k])
      setslotT<0>(s, x, d); }
    permute<2, 1, 0, 3>(b, s);
    store(f, iCqd1, b);
}
void beta_Cqd8(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -6.*g3_2*Cqd1[k] + (1./3.*g1_2 - 7.*g3_2)*Cqd8[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cqd8, m);
    slotT<2>(b, Cqd8, dD);
    { Ten x;
      SETT(x, 1./2.*Cquqd8_sdx[k])
      SETM(m, -1./2.*U[k])
      slotT<0>(x, Cud8, m);
      slot<1>(b, x, u); }
    SETM(a, 4./3.*g3_2*Cdd_tr121[k] + 2./3.*g3_2*Cqd8_tr011[k] + 1./3.*g3_2*Cud8_tr011[k])
    outer1r(b, a);
    SETM(a, 1./3.*g3_2*Cqd8_tr231[k] + 4./3.*g3_2*Cqq1_tr121[k] + 4.*g3_2*Cqq3_tr121[k] + 1./3.*g3_2*Cqu8_tr231[k])
    outer1(b, a);
    zero(s);
    SETM(a, -2.*Cledq_tr01ex_T[k] + 4.*Cqd1_tr03dx[k] + 16./3.*Cqd8_tr03dx[k])
    outer(s, D, a);
    SETM(a, -6.*Cquqd1_tr01ux[k] - Cquqd1_tr12u[k] - 4./3.*Cquqd8_tr12u[k])
    outer(s, a, d_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -2.*Cdd_pDx_td[k] - 2.*Cqq1_rD_sdx[k] - 6.*Cqq3_rD_sdx[k])
    permute<0, 3, 2, 1>(b, s);
    { Ten x;
      SETT(x, 2.*Cqd1_sDx[k] - 1./3.*Cqd8_sDx[k] + 2.*Cquqd1_ru[k] - 1./3.*Cquqd8_ru[k])
      setslotT<0>(s, x, d); }
    permute<2, 1, 0, 3>(b, s);
    store(f, iCqd8, b);
}
void beta_Cledq(double *f)
{
    const double g1_2 = c.g1_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-8./3.*g1_2 - 8.*g3_2)*Cledq[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Cledq, m);
    slot<1>(b, Cledq, eE);
    slotT<2>(b, Cledq, dD);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slot<3>(b, Cledq, m);
    { Ten x;
      SETT(x, 2.*Ced_pEx[k] - 2.*Cld_rE[k])
      slot<3>(b, x, d); }
    { Ten x;
      SETT(x, 2.*Clequ1_tu[k] + 2.*Clq1_rE[k] + 6.*Clq3_rE[k])
      slotT<2>(b, x, d); }
    SETM(a, 2.*Cledq_tr01ex[k] - 4.*Cqd1_tr03dx_T[k] - 16./3.*Cqd8_tr03dx_T[k] + 6.*Cquqd1_c_tr01U_T[k] + Cquqd1_c_tr12Ux_T[k] + 4./3.*Cquqd8_c_tr12Ux_T[k])
    outer(b, E, a);
    SETM(a, -4.*Cle_tr12E[k] + 6.*Cledq_tr23Dx[k] - 6.*Clequ1_tr23ux[k])
    outer(b, a, d);
    SETM(m, -2.*E[k])
    setslotT<2>(s, Cqe_pdx, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iCledq, b);
}
void beta_Cquqd1(double *f)
{
    const double g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-11./18.*g1_2 - 3./2.*g2_2 - 16.*g3_2)*Cquqd1[k] + 16./9.*g3_2*Cquqd8[k] - 4.*Cud1_pUx_sDx[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cquqd1, m);
    slot<1>(b, Cquqd1, uU);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<2>(b, Cquqd1, m);
    slot<3>(b, Cquqd1, dD);
    { Ten x;
      SETT(x, -8.*Cqq1_rU[k] + 24.*Cqq3_rU[k])
      slot<3>(b, x, D); }
    SETM(a, 10./3.*g1*CdB[k] - 6.*g2*CdW[k] + 2.*Cledq_c_tr01E_T[k] - 4.*Cqd1_tr12D[k] - 16./3.*Cqd8_tr12D[k] + 6.*Cquqd1_tr01ux[k] + Cquqd1_tr12u[k] + 4./3.*Cquqd8_tr12u[k])
    outer(b, U, a);
    SETM(a, -2./3.*g1*CuB[k] - 6.*g2*CuW[k] - 2.*Clequ1_tr01ex[k] - 4.*Cqu1_tr12U[k] - 16./3.*Cqu8_tr12U[k] + Cquqd1_tr03dx_T[k] + 6.*Cquqd1_tr23dx[k] + 4./3.*Cquqd8_tr03dx_T[k])
    outer(b, a, D);
    zero(s);
    SETM(a, 4./9.*g1*CuB_T[k] - 64./9.*g3*CuG_T[k] + 4.*g2*CuW_T[k])
    outer(s, D, a);
    SETM(a, -20./9.*g1*CdB[k] - 64./9.*g3*CdG[k] + 4.*g2*CdW[k])
    outer(s, a, U_T);
    permute<0, 3, 1, 2>(b, s);
    { Ten x;
      SETT(x, 8./3.*Cqq1_tU[k] - 8.*Cqq3_tU[k] + 4./3.*Cqu1_sUx[k] + 16./9.*Cqu8_sUx[k])
      setslot<1>(s, x, D); }
    permute<0, 3, 2, 1>(b, s);
    SETT(s, (5./27.*g1_2 + g2_2 - 64./9.*g3_2)*Cquqd1[k] + (20./81.*g1_2 + 4./3.*g2_2 - 112./27.*g3_2)*Cquqd8[k] + 4./3.*Cud1_pUx_sDx[k] + 16./9.*Cud8_pUx_sDx[k])
    { Ten x;
      SETT(x, 4./3.*Cqd1_sDx[k] + 16./9.*Cqd8_sDx[k])
      slot<1>(s, x, U); }
    permute<2, 1, 0, 3>(b, s);
    store(f, iCquqd1, b);
}
void beta_Cquqd8(double *f)
{
    const double g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 8.*g3_2*Cquqd1[k] + (-11./18.*g1_2 - 3./2.*g2_2 + 16./3.*g3_2)*Cquqd8[k] - 4.*Cud8_pUx_sDx[k])
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<0>(b, Cquqd8, m);
    slot<1>(b, Cquqd8, uU);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<2>(b, Cquqd8, m);
    slot<3>(b, Cquqd8, dD);
    SETM(a, 8.*g3*CdG[k])
    outer(b, U, a);
    SETM(a, 8.*g3*CuG[k])
    outer(b, a, D);
    zero(s);
    SETM(a, 8./3.*g1*CuB_T[k] + 16./3.*g3*CuG_T[k] + 24.*g2*CuW_T[k])
    outer(s, D, a);
    SETM(a, -40./3.*g1*CdB[k] + 16./3.*g3*CdG[k] + 24.*g2*CdW[k])
    outer(s, a, U_T);
    permute<0, 3, 1, 2>(b, s);
    { Ten x;
      SETT(x, 16.*Cqq1_tU[k] - 48.*Cqq3_tU[k] + 8.*Cqu1_sUx[k] - 4./3.*Cqu8_sUx[k])
      setslot<1>(s, x, D); }
    permute<0, 3, 2, 1>(b, s);
    SETT(s, (10./9.*g1_2 + 6.*g2_2 + 16./3.*g3_2)*Cquqd1[k] + (-5./27.*g1_2 - g2_2 - 44./9.*g3_2)*Cquqd8[k] + 8.*Cud1_pUx_sDx[k] - 4./3.*Cud8_pUx_sDx[k])
    { Ten x;
      SETT(x, 8.*Cqd1_sDx[k] - 4./3.*Cqd8_sDx[k])
      slot<1>(s, x, U); }
    permute<2, 1, 0, 3>(b, s);
    store(f, iCquqd8, b);
}
void beta_Clequ1(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 2.*Ceu_pEx_sUx[k] + (-11./3.*g1_2 - 8.*g3_2)*Clequ1[k] + (30.*g1_2 + 18.*g2_2)*Clequ3[k] - 2.*Clu_rE_sUx[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Clequ1, m);
    slot<1>(b, Clequ1, eE);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<2>(b, Clequ1, m);
    slot<3>(b, Clequ1, uU);
    { Ten x;
      SETT(x, 2.*Cledq_sDx[k] + 2.*Clq1_rE[k] - 6.*Clq3_rE[k])
      slot<3>(b, x, U); }
    SETM(a, 2.*Clequ1_tr01ex[k] + 4.*Cqu1_tr12U[k] + 16./3.*Cqu8_tr12U[k] - Cquqd1_tr03dx_T[k] - 6.*Cquqd1_tr23dx[k] - 4./3.*Cquqd8_tr03dx_T[k])
    outer(b, E, a);
    SETM(a, 4.*Cle_tr12E[k] - 6.*Cledq_tr23Dx[k] + 6.*Clequ1_tr23ux[k])
    outer(b, a, U);
    SETT(s, -2.*Cqe_rU_sEx[k])
    permute<2, 3, 0, 1>(b, s);
    store(f, iClequ1, b);
}
void beta_Clequ3(double *f)
{
    const double g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g3_2 = c.g3_2;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, -1./2.*Ceu_pEx_sUx[k] + (5./8.*g1_2 + 3./8.*g2_2)*Clequ1[k] + (2./9.*g1_2 - 3.*g2_2 + 8./3.*g3_2)*Clequ3[k] - 1./2.*Clu_rE_sUx[k])
    SETM(m, 1./2.*Ee[k])
    slotT<0>(b, Clequ3, m);
    slot<1>(b, Clequ3, eE);
    SETM(m, 1./2.*Dd[k] + 1./2.*Uu[k])
    slotT<2>(b, Clequ3, m);
    slot<3>(b, Clequ3, uU);
    { Ten x;
      SETT(x, -1./2.*Clq1_rE[k] + 3./2.*Clq3_rE[k])
      slot<3>(b, x, U); }
    SETM(a, -3./2.*g1*CuB[k] - 3./2.*g2*CuW[k])
    outer(b, E, a);
    SETM(a, 5./6.*g1*CeB[k] - 3./2.*g2*CeW[k])
    outer(b, a, U);
    SETT(s, -1./2.*Cqe_rU_sEx[k])
    permute<2, 3, 0, 1>(b, s);
    store(f, iClequ3, b);
}
void betaSM(double *f)
{
    beta_g2(f);
    beta_g1(f);
    beta_g3(f);
    beta_lambda(f);
    beta_mh2(f);
    beta_Yu(f);
    beta_Yd(f);
    beta_Ye(f);
}
void betaSM_dim6(double *f)
{
    beta_g2_dim6(f);
    beta_g1_dim6(f);
    beta_g3_dim6(f);
    beta_lambda_dim6(f);
    beta_mh2_dim6(f);
    beta_Yu_dim6(f);
    beta_Yd_dim6(f);
    beta_Ye_dim6(f);
}
void betaC(double *f)
{
    beta_CG(f);
    beta_CGtilde(f);
    beta_CW(f);
    beta_CWtilde(f);
    beta_CH(f);
    beta_CHbox(f);
    beta_CHD(f);
    beta_CHG(f);
    beta_CHB(f);
    beta_CHW(f);
    beta_CHWB(f);
    beta_CHGtilde(f);
    beta_CHBtilde(f);
    beta_CHWtilde(f);
    beta_CHWtildeB(f);
    beta_CuH(f);
    beta_CdH(f);
    beta_CeH(f);
    beta_CeW(f);
    beta_CeB(f);
    beta_CuG(f);
    beta_CuW(f);
    beta_CuB(f);
    beta_CdG(f);
    beta_CdW(f);
    beta_CdB(f);
    beta_CHl1(f);
    beta_CHl3(f);
    beta_CHe(f);
    beta_CHq1(f);
    beta_CHq3(f);
    beta_CHu(f);
    beta_CHd(f);
    beta_CHud(f);
    beta_Cll(f);
    beta_Cqq1(f);
    beta_Cqq3(f);
    beta_Clq1(f);
    beta_Clq3(f);
    beta_Cee(f);
    beta_Cuu(f);
    beta_Cdd(f);
    beta_Ceu(f);
    beta_Ced(f);
    beta_Cud1(f);
    beta_Cud8(f);
    beta_Cle(f);
    beta_Clu(f);
    beta_Cld(f);
    beta_Cqe(f);
    beta_Cqu1(f);
    beta_Cqu8(f);
    beta_Cqd1(f);
    beta_Cqd8(f);
    beta_Cledq(f);
    beta_Cquqd1(f);
    beta_Cquqd8(f);
    beta_Clequ1(f);
    beta_Clequ3(f);
}
};

// ----------------------------------------------------------------
static Work &work() { static thread_local std::vector<Work> w(1); return w[0]; }           // one per thread

} // namespace beta1loop

int RGESolver::func(double logmu, const double y[], double f[], void* params)
{
    //the parameter SMEFTinSMbeta governs the inclusion of SMEFT effects in the running of SM parameters.
    const bool SMEFTinSMbeta = *(bool *)params;
    beta1loop::Work &w = beta1loop::work();
    w.setSM(y);
    w.setC(y);
    w.betaSM(f);
    if (SMEFTinSMbeta) w.betaSM_dim6(f);
    w.betaC(f);
    const double loop_factor = 1. / (16. * M_PI * M_PI);
    for (int i = 0; i < NX; i++) f[i] *= loop_factor;
    return GSL_SUCCESS;
}
