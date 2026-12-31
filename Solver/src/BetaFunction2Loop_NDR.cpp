// BetaFunction2Loop_NDR.cpp: two-loop beta functions of the SMEFT in the Warsaw basis, conventions and array layout of RGESolver::func.
// Source: arXiv:2601.19974 (Born, Fuentes-Martin, Thomsen), translated to the Warsaw basis and to the conventions of RGESolver.
// Written by tools/TwoLoop_NDR/regenerate.sh from the ancillary file of version 2. Do not edit the formulas by hand.
// The scheme choices and the open questions about the source are in tools/TwoLoop_NDR/README.md.
//
// Notation
//   u, d, e          Yukawa matrices Yu, Yd, Ye;  U, D, E  their hermitian conjugates;  Uud = Yu^+ Yu Yd, ...;  one = unit matrix
//   tr_uU, ...       traces;  g1_2 = g1^2, ...;  mh2 = 2 lambda v^2
//   C_c              complex conjugate of the coefficient C;   X_T  transpose of the matrix X
//   C_pUu_rd         coefficient C (indices p r s t) with its index p contracted with Yu^+ Yu and its index r with Yd
//   C_tr23dD         coefficient C with its indices 2, 3 (counted from 0) contracted with Yd Yd^+: matrix in the two other indices
//   n_...            the same with all indices contracted: complex number
// Each function beta_X() writes dX/dln(mu) * (16 pi^2)^2. Terms related by hermitian conjugation or by the flavour symmetry of X are written once
// and added by store(): numbers and hermitian coefficients + h.c.; Cll, Cqq1, Cqq3, Cuu, Cdd + (pr <-> st) + h.c.; Cee also (p <-> s).
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cstring>

namespace beta2loop_NDR {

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
    Layout() : n(0) { for (const char *c = "0000011100000000000000011111111111222222216667786677777777777755555"; *c; c++) add(*c - '0'); if (n != 2558) throw std::logic_error("BetaFunction2Loop_NDR: wrong number of parameters"); }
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
    struct { double g1, g2, g3, lambda, mh2, xdip, pdfY, g1_2, g1_3, g1_4, g1_5, g1_6,
        g2_2, g2_3, g2_4, g2_5, g2_6, g2_7, g3_2, g3_3, g3_4, g3_5, lambda_2, lambda_3,
        mh2_2, tr_dD, tr_eE, tr_uU, tr_dDdD, tr_dUuD, tr_eEeE, tr_uUuU, tr_dDdDdD, tr_dDdUuD, tr_dUuUuD, tr_eEeEeE,
        tr_uUuUuU, CG, CGtilde, CH, CHB, CHBtilde, CHD, CHG, CHGtilde, CHW, CHWB, CHWtilde,
        CHWtildeB, CHbox, CW, CWtilde; } c;
    Mat one, D, E, U, d, e, u, Dd, Ee, Uu, dD, dU, eE,
        uD, uU, DdD, DdU, EeE, UuD, UuU, dDd, dUu, eEe, uDd, uUu,
        DdDd, DdUu, EeEe, UuDd, UuUu, dDdD, dDdU, dUuD, dUuU, eEeE, uDdD, uDdU,
        uUuD, uUuU, DdDdD, DdDdU, DdUuD, DdUuU, EeEeE, UuDdD, UuDdU, UuUuD, UuUuU, dDdDd,
        dDdUu, dUuDd, dUuUu, eEeEe, uDdDd, uDdUu, uUuDd, uUuUu, DdDdDd, EeEeEe, UuDdDd, UuUuDd,
        UuUuUu, dDdDdD, dDdUuD, dUuUuD, eEeEeE, uUuUuU, Dd_T, DdU_T, Ee_T, U_T, Uu_T, UuU_T,
        d_T, dD_T, dDd_T, dDdU_T, dU_T, dUu_T, dUuU_T, e_T, eEe_T, u_T, uDd_T, uU_T,
        uUu_T;
    Mat CuH, CuH_c, CdH, CdH_c, CeH, CeH_c, CeW, CeW_c, CeB, CeB_c, CuG, CuG_c,
        CuW, CuW_c, CuB, CuB_c, CdG, CdG_c, CdW, CdW_c, CdB, CdB_c, CHl1, CHl3,
        CHe, CHq1, CHq3, CHu, CHd, CHud, CHud_c, Cle_tr03eEex, Cle_tr03ex, Cll_tr03Eex, Cll_tr031, Cqd1_tr03dDdx,
        Cqd1_tr03dx, Cqd8_tr03dDdx, Cqd8_tr03dx, Cqq1_tr03Ddx, Cqq1_tr03Uux, Cqq1_tr031, Cqq3_tr03Ddx, Cqq3_tr03Uux, Cqq3_tr031, Cqu1_tr03uUux, Cqu1_tr03ux, Cqu8_tr03uUux,
        Cqu8_tr03ux, Cud1_tr03dUx, Cud8_tr03dUx, CuB_c_T, CuG_c_T, CuH_c_T, CuW_c_T, Clequ1_c_tr01E, Clequ1_c_tr01E_T, Clequ1_c_tr01EeE, Clequ1_c_tr01EeE_T, Clequ3_c_tr01E,
        Clequ3_c_tr01E_T, Cqu1_tr03ux_T, Cqu1_tr03uDdx, Cqu1_tr03uDdx_T, Cqu1_tr03uUux_T, Cqu8_tr03ux_T, Cqu8_tr03uDdx, Cqu8_tr03uDdx_T, Cqu8_tr03uUux_T, Cquqd1_c_tr03D, Cquqd1_c_tr03DdD, Cquqd1_c_tr03UuD,
        Cquqd1_c_tr23D, Cquqd1_c_tr23D_T, Cquqd1_c_tr23DdD, Cquqd1_c_tr23DdD_T, Cquqd1_c_tr23UuD, Cquqd1_c_tr23UuD_T, Cquqd8_c_tr03D, Cquqd8_c_tr03DdD, Cquqd8_c_tr03UuD, Clq1_tr011, Clq1_tr01Eex, Clq3_tr011,
        Clq3_tr01Eex, Cqd1_tr231, Cqd1_tr23dDx, Cqd8_tr231, Cqe_tr231, Cqe_tr23eEx, Cqq1_tr121, Cqq1_tr12Dd, Cqq1_tr231, Cqq1_tr23Ddx, Cqq1_tr23Uux, Cqq3_tr121,
        Cqq3_tr12Dd, Cqq3_tr231, Cqq3_tr23Ddx, Cqq3_tr23Uux, Cqu1_tr231, Cqu1_tr23uUx, Cqu8_tr231, Ceu_tr011, Ceu_tr01eEx, Clequ1_tr01ex, Clu_tr011, Clu_tr01Eex,
        Cqu1_tr011, Cqu1_tr01Ddx, Cqu1_tr01Uux, Cqu1_tr12U, Cqu8_tr011, Cqu8_tr12U, Cquqd1_tr03dx, Cquqd1_tr03dx_T, Cquqd1_tr23dx, Cquqd8_tr03dx, Cquqd8_tr03dx_T, Cud1_tr231,
        Cud1_tr23dDx, Cud8_tr231, Cuu_tr121, Cuu_tr231, Cuu_tr23uUx, CdB_c_T, CdG_c_T, CdW_c_T, Cledq_tr01ex, Cqd1_tr03dx_T, Cqd8_tr03dx_T, Cquqd1_c_tr01U,
        Cquqd1_c_tr01U_T, Cquqd1_c_tr12Ux, Cquqd1_c_tr12Ux_T, Cquqd8_c_tr12Ux, Cquqd8_c_tr12Ux_T, CHud_c_T, Cud1_tr12uD, Cud8_tr12uD, Cledq_c_tr01E, Cledq_c_tr01E_T, Cqd1_tr12D, Cqd8_tr12D,
        Cquqd1_tr01ux, Cquqd1_tr12u, Cquqd8_tr12u, CdH_c_T, Cledq_tr01eEex, Cqd1_tr03dDdx_T, Cqd1_tr03dUux, Cqd1_tr03dUux_T, Cqd8_tr03dDdx_T, Cqd8_tr03dUux, Cqd8_tr03dUux_T, Cquqd1_c_tr01DdU,
        Cquqd1_c_tr01DdU_T, Cquqd1_c_tr01UuU, Cquqd1_c_tr01UuU_T, Cquqd1_c_tr12DdUx, Cquqd1_c_tr12DdUx_T, Cquqd1_c_tr12UuUx, Cquqd1_c_tr12UuUx_T, Cquqd8_c_tr12DdUx, Cquqd8_c_tr12DdUx_T, Cquqd8_c_tr12UuUx, Cquqd8_c_tr12UuUx_T, Cdd_tr121,
        Cdd_tr231, Cdd_tr23dDx, Ced_tr011, Ced_tr01eEx, Cld_tr011, Cld_tr01Eex, Cqd1_tr011, Cqd1_tr01Ddx, Cqd1_tr01Uux, Cqd8_tr011, Cud1_tr011, Cud1_tr01uUx,
        Cud8_tr011, Cqq1_tr12Uu, Cqq3_tr12Uu, Cud1_tr03dUx_T, Cud8_tr03dUx_T, CeB_c_T, CeH_c_T, CeW_c_T, Cle_tr03ex_T, Cle_tr03eEex_T, Cledq_c_tr23d, Cledq_c_tr23d_T,
        Cledq_c_tr23dDd, Cledq_c_tr23dDd_T, Cledq_c_tr23dUu, Cledq_c_tr23dUu_T, Clequ1_c_tr23DdU, Clequ1_c_tr23DdU_T, Clequ1_c_tr23U, Clequ1_c_tr23U_T, Clequ1_c_tr23UuU, Clequ1_c_tr23UuU_T, Clequ3_c_tr23U, Clequ3_c_tr23U_T,
        Ced_tr231, Ced_tr23dDx, Cee_tr231, Cee_tr23eEx, Ceu_tr231, Ceu_tr23uUx, Cle_tr011, Cle_tr01Eex, Cle_tr12E, Clequ1_tr23ux, Cqe_tr011, Cqe_tr01Ddx,
        Cqe_tr01Uux, Cld_tr231, Cld_tr23dDx, Cle_tr231, Cle_tr23eEx, Cledq_tr23Dx, Cll_tr121, Cll_tr231, Cll_tr23Eex, Clq1_tr231, Clq1_tr23Ddx, Clq1_tr23Uux,
        Clq3_tr231, Clq3_tr23Ddx, Clq3_tr23Uux, Clu_tr231, Clu_tr23uUx, Cdd_tr03dDx, Cdd_tr031, Cee_tr01eEx, Cee_tr011, Cuu_tr03uUx, Cuu_tr031, Clequ3_tr01ex,
        Clequ1_tr01eEex, Clequ1_tr01eEeEex, Clequ3_tr01eEex, Cqu1_tr12DdDdU, Cqu1_tr12DdU, Cqu1_tr12DdUuU, Cqu1_tr12UuDdU, Cqu1_tr12UuU, Cqu1_tr12UuUuU, Cqu8_tr12DdDdU, Cqu8_tr12DdU, Cqu8_tr12DdUuU,
        Cqu8_tr12UuDdU, Cqu8_tr12UuU, Cqu8_tr12UuUuU, Cquqd1_tr03dDdx, Cquqd1_tr03dDdx_T, Cquqd1_tr03dDdDdx, Cquqd1_tr03dDdDdx_T, Cquqd1_tr03dDdUux, Cquqd1_tr03dDdUux_T, Cquqd1_tr03dUux, Cquqd1_tr03dUux_T, Cquqd1_tr03dUuDdx,
        Cquqd1_tr03dUuDdx_T, Cquqd1_tr03dUuUux, Cquqd1_tr03dUuUux_T, Cquqd1_tr23dDdx, Cquqd1_tr23dDdDdx, Cquqd1_tr23dDdUux, Cquqd1_tr23dUux, Cquqd1_tr23dUuDdx, Cquqd1_tr23dUuUux, Cquqd8_tr03dDdx, Cquqd8_tr03dDdx_T, Cquqd8_tr03dDdDdx,
        Cquqd8_tr03dDdDdx_T, Cquqd8_tr03dDdUux, Cquqd8_tr03dDdUux_T, Cquqd8_tr03dUux, Cquqd8_tr03dUux_T, Cquqd8_tr03dUuDdx, Cquqd8_tr03dUuDdx_T, Cquqd8_tr03dUuUux, Cquqd8_tr03dUuUux_T, Cqd1_tr12DdD, Cqd1_tr12UuD, Cqd8_tr12DdD,
        Cqd8_tr12UuD, Cquqd1_tr01uDdx, Cquqd1_tr12uDd, Cquqd8_tr12uDd, Ceu_tr01eEeEx, Clu_tr01EeEex, Cqu1_tr01DdDdx, Cqu1_tr01UuUux, Cqu8_tr01Ddx, Cqu8_tr01Uux, Cud1_tr23dDdDx, Cud8_tr23dDx,
        Cuu_tr12uU, Cuu_tr12uUuU, Clq1_tr01EeEex, Clq3_tr01EeEex, Cqd1_tr23dDdDx, Cqd8_tr23dDx, Cqe_tr23eEeEx, Cqq1_tr12DdDd, Cqq1_tr12DdUu, Cqq1_tr12UuDd, Cqq1_tr12UuUu, Cqq1_tr23DdDdx,
        Cqq3_tr12DdDd, Cqq3_tr12DdUu, Cqq3_tr12UuDd, Cqq3_tr12UuUu, Cqq3_tr23DdDdx, Cqq3_tr23DdUux, Cqq3_tr23UuDdx, Cqq3_tr23UuUux, Cqu1_tr23uUuUx, Cqu8_tr23uUx, Cud1_tr03dDdUx, Cud1_tr03dDdUx_T,
        Cud1_tr03dUuUx, Cud1_tr03dUuUx_T, Cud8_tr03dDdUx, Cud8_tr03dDdUx_T, Cud8_tr03dUuUx, Cud8_tr03dUuUx_T, Cledq_c_tr01EeE, Cledq_c_tr01EeE_T, Cledq_c_tr01EeEeE, Cledq_c_tr01EeEeE_T, Cqd1_tr12DdDdD, Cqd1_tr12DdUuD,
        Cqd1_tr12UuDdD, Cqd1_tr12UuUuD, Cqd8_tr12DdDdD, Cqd8_tr12DdUuD, Cqd8_tr12UuDdD, Cqd8_tr12UuUuD, Cquqd1_tr01uDdDdx, Cquqd1_tr01uDdUux, Cquqd1_tr01uUux, Cquqd1_tr01uUuDdx, Cquqd1_tr01uUuUux, Cquqd1_tr12uDdDd,
        Cquqd1_tr12uDdUu, Cquqd1_tr12uUu, Cquqd1_tr12uUuDd, Cquqd1_tr12uUuUu, Cquqd8_tr12uDdDd, Cquqd8_tr12uDdUu, Cquqd8_tr12uUu, Cquqd8_tr12uUuDd, Cquqd8_tr12uUuUu, Cdd_tr12dD, Cdd_tr12dDdD, Ced_tr01eEeEx,
        Cld_tr01EeEex, Cqd1_tr01DdDdx, Cqd1_tr01UuUux, Cqd8_tr01Ddx, Cqd8_tr01Uux, Cud1_tr01uUuUx, Cud8_tr01uUx, Cqq1_tr23UuUux, Cud1_tr12uDdD, Cud1_tr12uUuD, Cud8_tr12uDdD, Cud8_tr12uUuD,
        Cle_tr12EeE, Cle_tr12EeEeE, Cledq_tr23DdDx, Cledq_tr23DdDdDx, Cledq_tr23DdUuDx, Cledq_tr23UuDx, Cledq_tr23UuDdDx, Clequ1_tr23uDdx, Clequ1_tr23uDdUux, Clequ1_tr23uUux, Clequ1_tr23uUuDdx, Clequ1_tr23uUuUux,
        Clequ3_tr23ux, Clequ3_tr23uDdx, Clequ3_tr23uUux, Ced_tr23dDdDx, Cee_tr23eEeEx, Ceu_tr23uUuUx, Cle_tr01EeEex, Cqe_tr01DdDdx, Cqe_tr01UuUux, Cll_tr12Ee, Cld_tr23dDdDx, Cle_tr23eEeEx,
        Cll_tr12EeEe, Clq1_tr23DdDdx, Clq1_tr23UuUux, Clq3_tr23DdDdx, Clq3_tr23DdUux, Clq3_tr23UuDdx, Clq3_tr23UuUux, Clu_tr23uUuUx, Cquqd8_tr23dx, Cquqd8_tr23dUux, Cquqd8_c_tr01U, Cquqd8_c_tr01U_T,
        Cquqd8_tr01ux, Cquqd8_tr01uDdx, Cquqd8_c_tr23D, Cquqd8_c_tr23D_T, Cld_tr23dUuDx, Cll_tr23EeEex, Clu_tr23uDdUx, Ced_tr23dUuDx, Ceu_tr23uDdUx, Cqd1_tr23dUuDx, Cqd8_tr23dDdDx, Cqd8_tr23dUuDx,
        Cqu1_tr23uDdUx, Cqu8_tr23uDdUx, Cqu8_tr23uUuUx, Cquqd8_tr01uUux, Cquqd8_tr23dDdx, Cqu8_tr01UuUux, Cud1_tr23dUuDx, Cuu_tr12uDdU, Cuu_tr23uDdUx, Cuu_tr23uUuUx, Cdd_tr12dUuD, Cdd_tr23dDdDx,
        Cdd_tr23dUuDx, Cqd8_tr01DdDdx, Cud1_tr01uDdUx, Clequ3_c_tr01EeE, Clequ3_c_tr01EeE_T, CHl3_T, CHl1_T, Cll_tr12Ee_T, Clq3_tr23Ddx_T, Clq3_tr23Uux_T, CeB_T, CeW_T,
        Cledq_tr23Dx_T, Clequ1_tr23ux_T, Cld_tr231_T, Cle_tr231_T, Cll_tr121_T, Cll_tr231_T, Clq1_tr231_T, Clq3_tr231_T, Clu_tr231_T, Clequ3_tr23ux_T, CHq1_T, CHq3_T,
        CdG_T, CuG_T, Clq1_tr011_T, Clq3_tr011_T, Cqd1_tr231_T, Cqd8_tr231_T, Cqd8_tr23dDx_T, Cqe_tr231_T, Cqq1_tr121_T, Cqq1_tr12Dd_T, Cqq1_tr12Uu_T, Cqq1_tr231_T,
        Cqq3_tr121_T, Cqq3_tr12Dd_T, Cqq3_tr12Uu_T, Cqq3_tr231_T, Cqu1_tr231_T, Cqu8_tr231_T, Cqu8_tr23uUx_T, CdB_T, CdW_T, Cdd_tr121_T, Cquqd1_tr01ux_T, Cquqd1_tr12u_T,
        Cquqd8_tr01ux_T, Cquqd8_tr12u_T, CuB_T, CuW_T, Clequ1_tr01ex_T, Cqu8_tr011_T, Cquqd1_tr23dx_T, Cquqd8_tr23dx_T, Cuu_tr121_T, Cledq_tr01ex_T, Cqd8_tr011_T, CHu_T,
        Ceu_tr011_T, Clu_tr011_T, Cqu1_tr011_T, Cqu8_tr01Ddx_T, Cqu8_tr01Uux_T, Cud1_tr231_T, Cud8_tr231_T, Cud8_tr23dDx_T, Cuu_tr12uU_T, Cuu_tr231_T, CHud_T, Cqu1_tr12U_T,
        Cqu8_tr12U_T, CHd_T, Cdd_tr12dD_T, Cdd_tr231_T, Ced_tr011_T, Cld_tr011_T, Cqd1_tr011_T, Cqd8_tr01Ddx_T, Cqd8_tr01Uux_T, Cud1_tr011_T, Cud8_tr011_T, Cud8_tr01uUx_T,
        Cqd1_tr12D_T, Cqd8_tr12D_T, CHe_T, Ced_tr231_T, Ced_tr23dDx_T, Cee_tr231_T, Cee_tr23eEx_T, Ceu_tr231_T, Cle_tr011_T, Cle_tr01Eex_T, Cqe_tr011_T, Cqe_tr01Ddx_T,
        Cld_tr23dDx_T, Cle_tr23eEx_T, Cll_tr23Eex_T, Clq1_tr23Ddx_T, Cqu1_tr01Uux_T, Cuu_tr23uUx_T, Cud1_tr12uD_T, Cud8_tr12uD_T, Cqq1_tr23Uux_T, Cqq3_tr23Uux_T, Cqu1_tr23uUx_T, Cledq_tr01eEex_T,
        Cdd_tr23dDx_T, Ced_tr01eEx_T, Cld_tr01Eex_T, Cqd1_tr01Ddx_T, Clq1_tr01Eex_T, Clq3_tr01Eex_T, Cqd1_tr23dDx_T, Cqe_tr23eEx_T, Cqq1_tr23Ddx_T, Cqq3_tr23Ddx_T, Clequ3_tr01ex_T, CHd_rdD,
        CHd_rdU, CHd_pDx, CHd_pDdDx, CHd_pUuDx, CHd_pdDx, CHd_T_rdDx, CHd_T_pd, CHd_T_pdU, CHe_reE, CHe_pEx, CHe_pEeEx, CHe_peEx,
        CHl1_rE, CHl1_rEeE, CHl1_pEex, CHl1_pEeEex, CHl1_T_rEex, CHl3_rE, CHl3_rEeE, CHl3_pEex, CHl3_pEeEex, CHl3_T_rEex, CHq1_rD, CHq1_rDd,
        CHq1_rDdD, CHq1_rDdU, CHq1_rU, CHq1_rUu, CHq1_rUuD, CHq1_rUuU, CHq1_pDdx, CHq1_pUux, CHq1_pdx, CHq1_T_rdx, CHq1_T_rux, CHq1_T_pU,
        CHq3_rD, CHq3_rDdD, CHq3_rDdU, CHq3_rU, CHq3_rUuD, CHq3_rUuU, CHq3_pDdx, CHq3_pUux, CHq3_pdx, CHq3_pux, CHq3_T_rdx, CHq3_T_rux,
        CHq3_T_pU, CHu_ruD, CHu_pDdUx, CHu_pUx, CHu_pUuUx, CHu_puUx, CHu_pUx_ruU, CHu_T_rUx, CHu_T_rdUx, CHu_T_ruUx, CHu_T_pu, CHud_rdD,
        CHud_rdU, CHud_pDdUx, CHud_pUx, CHud_pUuUx, CHud_pdUx, CHud_puUx, CHud_T_ruUx, CHud_T_pd, CHud_T_pdDd, CHud_c_rDx, CHud_c_T_ruU, CHud_c_T_pDx,
        CHud_c_T_pDdDx, CHud_c_T_pUuDx, CdB_rd, CdB_rdD, CdB_rdU, CdB_pDdx, CdB_pUux, CdB_pdx, CdB_c_T_rD, CdB_c_T_pDx, CdB_c_T_pUuDx_rD, CdG_rd,
        CdG_rdD, CdG_rdU, CdG_pDdx, CdG_pUux, CdG_pdx, CdG_T_pd, CdG_c_T_pDx, CdH_pDdx, CdH_c_T_pDx, CdW_rd, CdW_rdD, CdW_rdU,
        CdW_pDdx, CdW_pUux, CdW_pdx, CdW_c_T_pDx, CeB_re, CeB_reE, CeB_pEex, CeB_pex, CeH_pEex, CeW_re, CeW_reE, CeW_pEex,
        CeW_pex, CuB_ru, CuB_ruD, CuB_ruU, CuB_pDdx, CuB_pUux, CuB_pux, CuB_T_rUux, CuB_c_T_rD, CuB_c_T_pDdUx, CuB_c_T_pUx, CuG_ru,
        CuG_ruD, CuG_ruU, CuG_pDdx, CuG_pUux, CuG_pux, CuG_T_rUux, CuG_T_pu, CuG_c_T_rD, CuG_c_T_pUx, CuH_ruD, CuH_pUux, CuW_ru,
        CuW_ruD, CuW_ruU, CuW_pDdx, CuW_pux, CuW_c_T_rU, CuW_c_T_pUx, CuW_c_T_pDdUx_rU, Cdd_tr121_rd, Cdd_tr121_pDx, Cdd_tr121_T_rDx, Cdd_tr231_pDx, Ced_tr231_pEx,
        Cee_tr231_pEx, Ceu_tr011_pUx, Ceu_tr231_pEx, Cld_tr011_pDx, Cld_tr231_rE, Cle_tr011_pEx, Cle_tr03ex_rEx, Cle_tr03ex_T_pEx, Cle_tr12E_re, Cle_tr12E_reE, Cle_tr12E_pex, Cle_tr231_rE,
        Cledq_tr01ex_rD, Cledq_tr01ex_pDx, Cledq_tr01ex_T_ruDx, Cledq_tr01ex_T_pUu, Cledq_tr23Dx_re, Cledq_tr23Dx_reE, Cledq_tr23Dx_pex, Clequ1_tr01ex_ru, Clequ1_tr01ex_ruD, Clequ1_tr01ex_ruU, Clequ1_tr01ex_pDdx, Clequ1_tr01ex_pux,
        Clequ1_tr23ux_re, Clequ1_tr23ux_pEex, Clequ1_tr23ux_pex, Clequ1_c_tr01E_T_pUx, Clequ3_tr01ex_ru, Clequ3_tr23ux_re, Clequ3_c_tr01E_T_pUx, Cll_tr121_rE, Clq3_tr011_rD, Clq3_tr011_rU, Clq3_tr231_rE, Clu_tr011_pUx,
        Cqd1_tr011_pDx, Cqd1_tr01Ddx_pDx, Cqd1_tr03dx_T_rU, Cqd1_tr03dx_T_pDx, Cqd1_tr12D_rdD, Cqd1_tr12D_pdx, Cqd1_tr231_rD, Cqd1_tr231_rU, Cqd8_tr011_pDx, Cqd8_tr011_T_pd, Cqd8_tr03dx_T_pDx, Cqd8_tr12D_pdx,
        Cqd8_tr231_rD, Cqd8_tr231_rU, Cqe_tr011_pEx, Cqe_tr231_rD, Cqq1_tr121_rD, Cqq1_tr121_rU, Cqq1_tr121_pux_rU, Cqq1_tr12Uu_rD, Cqq1_tr231_rD, Cqq1_tr231_rU, Cqq3_tr121_rD, Cqq3_tr121_rU,
        Cqq3_tr12Dd_rU, Cqq3_tr12Uu_rD, Cqq3_tr23Ddx_rD, Cqu1_tr011_pUx, Cqu1_tr03ux_rUx, Cqu1_tr03ux_T_rD, Cqu1_tr03ux_T_pUx, Cqu1_tr12U_ru, Cqu1_tr12U_ruD, Cqu1_tr12U_ruU, Cqu1_tr12U_pux, Cqu1_tr231_rD,
        Cqu8_tr011_pUx, Cqu8_tr011_pUx_ru, Cqu8_tr011_T_rUx, Cqu8_tr03ux_rUx, Cqu8_tr03ux_T_pUx, Cqu8_tr12U_ruD, Cqu8_tr12U_ruU, Cqu8_tr12U_pux, Cqu8_tr231_rD, Cqu8_tr231_rU, Cquqd1_tr01ux_rd, Cquqd1_tr01ux_rdU,
        Cquqd1_tr01ux_pUux, Cquqd1_tr01ux_pdx, Cquqd1_tr03dx_T_ru, Cquqd1_tr03dx_T_ruD, Cquqd1_tr03dx_T_pDdx, Cquqd1_tr03dx_T_pux, Cquqd1_tr12u_rd, Cquqd1_tr12u_rdU, Cquqd1_tr12u_pUux, Cquqd1_tr12u_pdx, Cquqd1_tr23dx_ru, Cquqd1_tr23dx_ruD,
        Cquqd1_tr23dx_pDdx, Cquqd1_tr23dx_pux, Cquqd1_c_tr01U_T_pDx, Cquqd1_c_tr03D_rD, Cquqd1_c_tr03D_pUx, Cquqd1_c_tr12Ux_T_pDx, Cquqd1_c_tr23D_T_rD, Cquqd1_c_tr23D_T_pUx, Cquqd8_tr01ux_rd, Cquqd8_tr03dx_T_ru, Cquqd8_tr03dx_T_ruD, Cquqd8_tr03dx_T_pDdx,
        Cquqd8_tr03dx_T_pux, Cquqd8_tr12u_rd, Cquqd8_tr12u_rdU, Cquqd8_tr12u_pUux, Cquqd8_tr12u_pdx, Cquqd8_tr23dx_ru, Cquqd8_c_tr03D_pUx, Cquqd8_c_tr12Ux_T_rD, Cud1_tr011_pDx, Cud1_tr03dUx_T_pDx, Cud1_tr12uD_pUx, Cud1_tr231_pUx,
        Cud8_tr011_pDx, Cud8_tr03dUx_T_pDx, Cud8_tr12uD_pUx, Cud8_tr231_pUx, Cuu_tr121_pUx, Cuu_tr121_pUx_ru, Cuu_tr121_T_rUx, Cuu_tr231_pUx;
    Ten Cll, Cqq1, Cqq3, Clq1, Clq3, Cee, Cuu, Cdd, Ceu, Ced, Cud1, Cud8,
        Cle, Clu, Cld, Cqe, Cqu1, Cqu8, Cqd1, Cqd8, Cledq, Cledq_c, Cquqd1, Cquqd1_c,
        Cquqd8, Cquqd8_c, Clequ1, Clequ1_c, Clequ3, Clequ3_c, Cdd_tdU, Cdd_rd, Cdd_rdD, Cdd_rdU, Cdd_pdDx, Cdd_sDx_tdU,
        Cdd_pDx_rd, Cdd_pDx_rdD, Cdd_puDx_tdU, Cdd_pDx_sDx_tdU, Ced_td, Ced_tdU, Ced_pEx, Ced_pEeEx, Ced_peEx, Ced_sDx_td, Ced_pEx_td, Ced_re_sDx_td,
        Ced_pEx_re_sDx_td, Cee_re, Cee_pEx_re, Ceu_sUx, Ceu_pEx, Ceu_peEx, Ceu_pEx_sUx, Ceu_pEeEx_sUx, Cld_td, Cld_tdU, Cld_rE, Cld_pEex,
        Cld_sDx_td, Cld_rE_sdDx, Cle_te, Cle_seEx, Cle_pex, Cle_peEex, Cle_sEx_te, Cle_rE_sEx_te, Cledq_tU, Cledq_sDx, Cledq_sdDx, Cledq_reE,
        Cledq_pEex, Cledq_sDx_tU, Cledq_suDx_tU, Cledq_c_sd, Clequ1_tu, Clequ1_tuU, Clequ1_reE, Clequ1_pEex, Clequ1_pex, Clequ3_tu, Clequ3_tuU, Clequ3_reE,
        Clequ3_pEex, Clequ3_c_sU, Cll_sex, Cll_pEex, Cll_sex_tE, Clq1_tDd, Clq1_tU, Clq1_tUu, Clq1_rE, Clq1_rEeE, Clq1_pEex, Clq1_rE_tU,
        Clq3_rE, Clq3_rEeE, Clq3_pEex, Clq3_rE_sDdx, Clu_tu, Clu_sUx, Clu_sdUx, Clu_suUx, Clu_rE, Clu_sUx_tu, Clu_rE_sUx, Clu_rEeE_sUx,
        Cqd1_tdD, Cqd1_sDx, Cqd1_sDdDx, Cqd1_sUuDx, Cqd1_sdDx, Cqd1_rD, Cqd1_rU, Cqd1_sDx_td, Cqd1_sDx_tdU, Cqd1_rU_sDx, Cqd1_rUu_sDx, Cqd1_pDdx_rD,
        Cqd8_tdD, Cqd8_tdU, Cqd8_sDx, Cqd8_sDdDx, Cqd8_sUuDx, Cqd8_sdDx, Cqd8_rU, Cqd8_pDdx, Cqd8_pUux, Cqd8_pdDdx, Cqd8_sDx_td, Cqd8_sDx_tdU,
        Cqd8_rU_sDx, Cqd8_rUu_sDx, Cqd8_pDdx_sDx, Cqd8_pDdx_rD, Cqd8_pDdx_rDd, Cqd8_pUux_sDx, Cqd8_pdx_sdDx, Cqd8_rD_sDx_td, Cqe_te, Cqe_teE, Cqe_sEeEx, Cqe_pDdx,
        Cqe_pUux, Cqe_pdx, Cqe_pux, Cqe_sEx_te, Cqe_rU_sEeEx, Cqe_rD_sEx_te, Cqq1_tD, Cqq1_tU, Cqq1_tUu, Cqq1_sDdx, Cqq1_sUux, Cqq1_rD,
        Cqq1_rDdD, Cqq1_rU, Cqq1_pDdx, Cqq1_pUux, Cqq1_sdx_tD, Cqq1_sdx_tU, Cqq1_sux_tU, Cqq1_pDdx_tDd, Cqq1_rD_sdx_tU, Cqq1_pux_rD_sdx_tU, Cqq3_tD, Cqq3_tU,
        Cqq3_tUu, Cqq3_sDdx, Cqq3_sUux, Cqq3_sux, Cqq3_rD, Cqq3_rDdD, Cqq3_pDdx, Cqq3_sdx_tD, Cqq3_sdx_tU, Cqq3_sux_tU, Cqq3_pDdx_rU, Cqq3_pUux_rD,
        Cqq3_rD_sdx_tU, Cqq3_pux_rD_sdx_tU, Cqu1_sDdUx, Cqu1_sUx, Cqu1_sUuUx, Cqu1_suUx, Cqu1_rD, Cqu1_rU, Cqu1_pDdx, Cqu1_pUux, Cqu1_sUx_tu, Cqu1_sUx_tuD,
        Cqu1_sUx_tuU, Cqu8_tuD, Cqu8_sDdUx, Cqu8_sUx, Cqu8_sUuUx, Cqu8_suUx, Cqu8_rD, Cqu8_rU, Cqu8_pDdx, Cqu8_pUux, Cqu8_sUx_tu, Cqu8_sUx_tuD,
        Cqu8_sUx_tuU, Cqu8_sdUx_tuD, Cqu8_pDdx_sUx, Cqu8_pUux_sUx, Cqu8_rU_sUx_tu, Cquqd1_td, Cquqd1_tdD, Cquqd1_tdU, Cquqd1_sDdx, Cquqd1_sUux, Cquqd1_sdx, Cquqd1_sux,
        Cquqd1_ru, Cquqd1_ruU, Cquqd1_ruUu, Cquqd1_pDdx, Cquqd1_pUux, Cquqd1_pdx, Cquqd1_sux_tdU, Cquqd1_ru_tdU, Cquqd1_ruD_tdU, Cquqd1_ruD_sdx, Cquqd1_c_tDx, Cquqd1_c_pU,
        Cquqd1_c_sU_tDx, Cquqd1_c_rUx_sU_tDx, Cquqd1_c_pD_rUx_sU_tDx, Cquqd8_td, Cquqd8_tdD, Cquqd8_tdDd, Cquqd8_tdU, Cquqd8_tdUu, Cquqd8_sDdx, Cquqd8_sUux, Cquqd8_sdx, Cquqd8_sux,
        Cquqd8_ru, Cquqd8_ruDd, Cquqd8_ruU, Cquqd8_ruUu, Cquqd8_pDdx, Cquqd8_pUux, Cquqd8_pux, Cquqd8_sux_tdU, Cquqd8_ru_tdU, Cquqd8_ruD_td, Cquqd8_ruD_tdU, Cquqd8_ruD_sdx,
        Cquqd8_pux_ru_tdU, Cquqd8_c_tDx, Cquqd8_c_sD_tDx, Cquqd8_c_sU_tDx, Cquqd8_c_rUx_sD_tDx, Cquqd8_c_rUx_sU_tDx, Cquqd8_c_pD_rUx_sU_tDx, Cquqd8_c_pU_rUx_sD_tDx, Cud1_sDx, Cud1_sdDx, Cud1_pDdUx, Cud1_pUx,
        Cud1_pUuUx, Cud1_pdUx, Cud1_pUx_sDx, Cud1_pdUx_suDx, Cud8_tdD, Cud8_sDx, Cud8_sdDx, Cud8_suDx, Cud8_ruD, Cud8_pUx, Cud8_pUx_sDx, Cud8_pdUx_suDx,
        Cud8_pdUx_ruD, Cuu_sUx, Cuu_sdUx, Cuu_ru, Cuu_ruU, Cuu_puUx, Cuu_ruD_sUx, Cuu_ruD_sdUx, Cuu_pUx_ru, Cuu_pUx_ruU, Cuu_pUx_ruD_sUx;
    Num n_CdW_01dx, n_CeW_01ex, n_CuW_01ux, n_CdB_01dx, n_CeB_01ex, n_CuB_01ux, n_CdG_01dx, n_CuG_01ux, n_CHd_01dDx, n_CHd_01dDdDx, n_CHd_01dUuDx, n_CHd_011,
        n_CHe_01eEx, n_CHe_01eEeEx, n_CHe_011, n_CHl1_01Eex, n_CHl1_01EeEex, n_CHl1_011, n_CHl3_01Eex, n_CHl3_01EeEex, n_CHl3_011, n_CHq1_01Ddx, n_CHq1_01DdDdx, n_CHq1_01Uux,
        n_CHq1_01UuUux, n_CHq1_011, n_CHq3_01Ddx, n_CHq3_01DdDdx, n_CHq3_01UuDdx, n_CHq3_01Uux, n_CHq3_01UuUux, n_CHq3_011, n_CHu_01uDdUx, n_CHu_01uUx, n_CHu_01uUuUx, n_CHu_011,
        n_CHud_01dUx, n_CHud_01dDdUx, n_CHud_01dUuUx, n_CdB_01dDdx, n_CdB_01dUux, n_CdG_01dDdx, n_CdG_01dUux, n_CdH_01dDdx, n_CdH_01dx, n_CdH_01dUux, n_CdW_01dDdx, n_CdW_01dUux,
        n_CeB_01eEex, n_CeH_01eEex, n_CeH_01ex, n_CeW_01eEex, n_Cle_03eEex_12E, n_Cle_03ex_12E, n_Cll_03Eex_12Ee, n_Cll_031_12Ee, n_Cll_031_121, n_Cqd1_03dDdx_12D, n_Cqd1_03dx_12D, n_Cqd8_03dDdx_12D,
        n_Cqd8_03dx_12D, n_Cqq1_03Ddx_12Dd, n_Cqq1_03Ddx_12Uu, n_Cqq1_03Uux_12Uu, n_Cqq1_031_12Dd, n_Cqq1_031_12Uu, n_Cqq1_031_121, n_Cqq3_03Ddx_12Dd, n_Cqq3_03Ddx_12Uu, n_Cqq3_03Uux_12Uu, n_Cqq3_031_12Dd, n_Cqq3_031_12Uu,
        n_Cqq3_031_121, n_Cqu1_03uUux_12U, n_Cqu1_03ux_12U, n_Cqu8_03uUux_12U, n_Cqu8_03ux_12U, n_CuB_01uDdx, n_CuB_01uUux, n_CuG_01uDdx, n_CuG_01uUux, n_CuH_01uDdx, n_CuH_01uUux, n_CuH_01ux,
        n_CuW_01uDdx, n_CuW_01uUux, n_Cud1_03dUx_12uD, n_Cud8_03dUx_12uD, n_Clequ1_01ex_23ux, n_Cquqd1_03dx_12u, n_Cquqd1_01ux_23dx, n_Cquqd8_03dx_12u, n_CHud_c_01uD, n_CdB_c_01D, n_CdG_c_01D, n_CdW_c_01D,
        n_CeB_c_01E, n_CeW_c_01E, n_CuB_c_01U, n_CuG_c_01U, n_CuW_c_01U, n_Cledq_c_01E_23d, n_Cledq_01ex_23Dx, n_CHl3_01EeEeEex, n_CHq3_01DdDdDdx, n_CHq3_01UuDdDdx, n_CHq3_01UuUuDdx, n_CHq3_01UuUuUux,
        n_CdB_01dDdDdx, n_CdG_01dDdDdx, n_CdH_01dDdDdx, n_CdH_01dUuDdx, n_CdH_01dDdUux, n_CdH_01dUuUux, n_CdW_01dDdDdx, n_CdW_01dDdUux, n_CdW_01dUuUux, n_CeB_01eEeEex, n_CeH_01eEeEex, n_CeW_01eEeEex,
        n_Cle_03eEex_12EeE, n_Cqd1_03dDdx_12DdD, n_Cqd8_03dDdx_12DdD, n_Cqu1_03uUux_12UuU, n_Cqu8_03uUux_12UuU, n_CuB_01uUuUux, n_CuG_01uUuUux, n_CuH_01uDdDdx, n_CuH_01uUuDdx, n_CuH_01uDdUux, n_CuH_01uUuUux, n_CuW_01uDdDdx,
        n_CuW_01uUuDdx, n_CuW_01uUuUux, n_Cdd_03dDx_12dD, n_Cdd_031_12dD, n_Cdd_031_121, n_Cee_01eEx_23eEx, n_Cee_011_23eEx, n_Cee_011_231, n_Cuu_03uUx_12uU, n_Cuu_031_12uU, n_Cuu_031_121, n_Clequ3_01ex_23ux,
        n_CdH_c_01D, n_CeH_c_01E, n_CuH_c_01U, n_CHq3_01DdUux, n_Cqu1_03ux_12UuU, n_Cqu8_03ux_12UuU, n_CHud_c_01uDdD, n_CHud_c_01uUuD, n_CdB_c_01DdD, n_CdB_c_01UuD, n_CdG_c_01DdD, n_CdG_c_01UuD,
        n_CdH_c_01DdD, n_CdH_c_01UuD, n_CdW_c_01DdD, n_CdW_c_01UuD, n_CeB_c_01EeE, n_CeH_c_01EeE, n_CeW_c_01EeE, n_Clequ1_c_01E_23UuU, n_Clequ1_c_01E_23U, n_Cquqd1_c_03D_12UuUx, n_Cquqd1_c_03D_12Ux, n_Cquqd1_c_01UuU_23D,
        n_Cquqd1_c_01U_23D, n_Cquqd8_c_03D_12UuUx, n_Cquqd8_c_03D_12Ux, n_CuB_c_01DdU, n_CuB_c_01UuU, n_CuG_c_01DdU, n_CuG_c_01UuU, n_CuH_c_01DdU, n_CuH_c_01UuU, n_CuW_c_01DdU, n_CuW_c_01UuU, n_Cle_03ex_12EeE,
        n_Cledq_01ex_23DdDx, n_Cqd1_03dx_12DdD, n_Cqd8_03dx_12DdD, n_Cquqd1_c_03DdD_12Ux, n_Cquqd1_c_01U_23DdD, n_Cquqd8_c_03DdD_12Ux, n_Cledq_c_01EeE_23d, n_Clequ1_c_01EeE_23U, n_Clq3_01Eex_231, n_Clq3_011_231, n_Ced_01eEx_231, n_Ced_011_231,
        n_Ceu_01eEx_231, n_Ceu_011_231, n_Cle_011_23eEx, n_Cle_011_231, n_Cqe_011_23eEx, n_Cqe_011_231, n_Cqd8_01Ddx_231, n_Cqd8_01Uux_231, n_Cqd8_011_231, n_Cqu8_01Ddx_231, n_Cqu8_01Uux_231, n_Cqu8_011_231,
        n_Cqu8_011_23uUx, n_Cud8_01uUx_231, n_Cud8_011_231, n_Cqd8_011_23dDx, n_Cud8_011_23dDx;

void setSM(const double *y, double xdip, double pdfY)                                       // couplings, products of Yukawa matrices and traces
{
    c.g2 = y[0]; c.g1 = y[1]; c.g3 = y[2]; c.lambda = y[3]; c.mh2 = y[4]; c.xdip = xdip; c.pdfY = pdfY;
    c.g1_2 = c.g1*c.g1;
    c.g1_3 = c.g1*c.g1*c.g1;
    c.g1_4 = c.g1*c.g1*c.g1*c.g1;
    c.g1_5 = c.g1*c.g1*c.g1*c.g1*c.g1;
    c.g1_6 = c.g1*c.g1*c.g1*c.g1*c.g1*c.g1;
    c.g2_2 = c.g2*c.g2;
    c.g2_3 = c.g2*c.g2*c.g2;
    c.g2_4 = c.g2*c.g2*c.g2*c.g2;
    c.g2_5 = c.g2*c.g2*c.g2*c.g2*c.g2;
    c.g2_6 = c.g2*c.g2*c.g2*c.g2*c.g2*c.g2;
    c.g2_7 = c.g2*c.g2*c.g2*c.g2*c.g2*c.g2*c.g2;
    c.g3_2 = c.g3*c.g3;
    c.g3_3 = c.g3*c.g3*c.g3;
    c.g3_4 = c.g3*c.g3*c.g3*c.g3;
    c.g3_5 = c.g3*c.g3*c.g3*c.g3*c.g3;
    c.lambda_2 = c.lambda*c.lambda;
    c.lambda_3 = c.lambda*c.lambda*c.lambda;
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
    setslot<1>(DdDd, DdD, d);
    setslot<1>(DdUu, DdU, u);
    setslot<1>(EeEe, EeE, e);
    setslot<1>(UuDd, UuD, d);
    setslot<1>(UuUu, UuU, u);
    setslot<1>(dDdD, dDd, D);
    setslot<1>(dDdU, dDd, U);
    setslot<1>(dUuD, dUu, D);
    setslot<1>(dUuU, dUu, U);
    setslot<1>(eEeE, eEe, E);
    setslot<1>(uDdD, uDd, D);
    setslot<1>(uDdU, uDd, U);
    setslot<1>(uUuD, uUu, D);
    setslot<1>(uUuU, uUu, U);
    setslot<1>(DdDdD, DdDd, D);
    setslot<1>(DdDdU, DdDd, U);
    setslot<1>(DdUuD, DdUu, D);
    setslot<1>(DdUuU, DdUu, U);
    setslot<1>(EeEeE, EeEe, E);
    setslot<1>(UuDdD, UuDd, D);
    setslot<1>(UuDdU, UuDd, U);
    setslot<1>(UuUuD, UuUu, D);
    setslot<1>(UuUuU, UuUu, U);
    setslot<1>(dDdDd, dDdD, d);
    setslot<1>(dDdUu, dDdU, u);
    setslot<1>(dUuDd, dUuD, d);
    setslot<1>(dUuUu, dUuU, u);
    setslot<1>(eEeEe, eEeE, e);
    setslot<1>(uDdDd, uDdD, d);
    setslot<1>(uDdUu, uDdU, u);
    setslot<1>(uUuDd, uUuD, d);
    setslot<1>(uUuUu, uUuU, u);
    setslot<1>(DdDdDd, DdDdD, d);
    setslot<1>(EeEeEe, EeEeE, e);
    setslot<1>(UuDdDd, UuDdD, d);
    setslot<1>(UuUuDd, UuUuD, d);
    setslot<1>(UuUuUu, UuUuU, u);
    setslot<1>(dDdDdD, dDdDd, D);
    setslot<1>(dDdUuD, dDdUu, D);
    setslot<1>(dUuUuD, dUuUu, D);
    setslot<1>(eEeEeE, eEeEe, E);
    setslot<1>(uUuUuU, uUuUu, U);
    transpose(Dd_T, Dd);
    transpose(DdU_T, DdU);
    transpose(Ee_T, Ee);
    transpose(U_T, U);
    transpose(Uu_T, Uu);
    transpose(UuU_T, UuU);
    transpose(d_T, d);
    transpose(dD_T, dD);
    transpose(dDd_T, dDd);
    transpose(dDdU_T, dDdU);
    transpose(dU_T, dU);
    transpose(dUu_T, dUu);
    transpose(dUuU_T, dUuU);
    transpose(e_T, e);
    transpose(eEe_T, eEe);
    transpose(u_T, u);
    transpose(uDd_T, uDd);
    transpose(uU_T, uU);
    transpose(uUu_T, uUu);
    c.tr_dD = dD.v[0] + dD.v[8] + dD.v[16];
    c.tr_eE = eE.v[0] + eE.v[8] + eE.v[16];
    c.tr_uU = uU.v[0] + uU.v[8] + uU.v[16];
    c.tr_dDdD = dDdD.v[0] + dDdD.v[8] + dDdD.v[16];
    c.tr_dUuD = dUuD.v[0] + dUuD.v[8] + dUuD.v[16];
    c.tr_eEeE = eEeE.v[0] + eEeE.v[8] + eEeE.v[16];
    c.tr_uUuU = uUuU.v[0] + uUuU.v[8] + uUuU.v[16];
    c.tr_dDdDdD = dDdDdD.v[0] + dDdDdD.v[8] + dDdDdD.v[16];
    c.tr_dDdUuD = dDdUuD.v[0] + dDdUuD.v[8] + dDdUuD.v[16];
    c.tr_dUuUuD = dUuUuD.v[0] + dUuUuD.v[8] + dUuUuD.v[16];
    c.tr_eEeEeE = eEeEeE.v[0] + eEeEeE.v[8] + eEeEeE.v[16];
    c.tr_uUuUuU = uUuUuU.v[0] + uUuUuU.v[8] + uUuUuU.v[16];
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
    load(CeW_c, y, iCeW, true);
    load(CeB, y, iCeB, false);
    load(CeB_c, y, iCeB, true);
    load(CuG, y, iCuG, false);
    load(CuG_c, y, iCuG, true);
    load(CuW, y, iCuW, false);
    load(CuW_c, y, iCuW, true);
    load(CuB, y, iCuB, false);
    load(CuB_c, y, iCuB, true);
    load(CdG, y, iCdG, false);
    load(CdG_c, y, iCdG, true);
    load(CdW, y, iCdW, false);
    load(CdW_c, y, iCdW, true);
    load(CdB, y, iCdB, false);
    load(CdB_c, y, iCdB, true);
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
    load(Clequ3_c, y, iClequ3, true);
    traceT<0, 3>(Cle_tr03eEex, Cle, eEe);
    traceT<0, 3>(Cle_tr03ex, Cle, e);
    traceT<0, 3>(Cll_tr03Eex, Cll, Ee);
    trace1<0, 3>(Cll_tr031, Cll);
    traceT<0, 3>(Cqd1_tr03dDdx, Cqd1, dDd);
    traceT<0, 3>(Cqd1_tr03dx, Cqd1, d);
    traceT<0, 3>(Cqd8_tr03dDdx, Cqd8, dDd);
    traceT<0, 3>(Cqd8_tr03dx, Cqd8, d);
    traceT<0, 3>(Cqq1_tr03Ddx, Cqq1, Dd);
    traceT<0, 3>(Cqq1_tr03Uux, Cqq1, Uu);
    trace1<0, 3>(Cqq1_tr031, Cqq1);
    traceT<0, 3>(Cqq3_tr03Ddx, Cqq3, Dd);
    traceT<0, 3>(Cqq3_tr03Uux, Cqq3, Uu);
    trace1<0, 3>(Cqq3_tr031, Cqq3);
    traceT<0, 3>(Cqu1_tr03uUux, Cqu1, uUu);
    traceT<0, 3>(Cqu1_tr03ux, Cqu1, u);
    traceT<0, 3>(Cqu8_tr03uUux, Cqu8, uUu);
    traceT<0, 3>(Cqu8_tr03ux, Cqu8, u);
    traceT<0, 3>(Cud1_tr03dUx, Cud1, dU);
    traceT<0, 3>(Cud8_tr03dUx, Cud8, dU);
    trace<0, 1>(Clequ1_c_tr01E, Clequ1_c, E);
    trace<0, 1>(Clequ1_c_tr01EeE, Clequ1_c, EeE);
    trace<0, 1>(Clequ3_c_tr01E, Clequ3_c, E);
    traceT<0, 3>(Cqu1_tr03uDdx, Cqu1, uDd);
    traceT<0, 3>(Cqu8_tr03uDdx, Cqu8, uDd);
    trace<0, 3>(Cquqd1_c_tr03D, Cquqd1_c, D);
    trace<0, 3>(Cquqd1_c_tr03DdD, Cquqd1_c, DdD);
    trace<0, 3>(Cquqd1_c_tr03UuD, Cquqd1_c, UuD);
    trace<2, 3>(Cquqd1_c_tr23D, Cquqd1_c, D);
    trace<2, 3>(Cquqd1_c_tr23DdD, Cquqd1_c, DdD);
    trace<2, 3>(Cquqd1_c_tr23UuD, Cquqd1_c, UuD);
    trace<0, 3>(Cquqd8_c_tr03D, Cquqd8_c, D);
    trace<0, 3>(Cquqd8_c_tr03DdD, Cquqd8_c, DdD);
    trace<0, 3>(Cquqd8_c_tr03UuD, Cquqd8_c, UuD);
    trace1<0, 1>(Clq1_tr011, Clq1);
    traceT<0, 1>(Clq1_tr01Eex, Clq1, Ee);
    trace1<0, 1>(Clq3_tr011, Clq3);
    traceT<0, 1>(Clq3_tr01Eex, Clq3, Ee);
    trace1<2, 3>(Cqd1_tr231, Cqd1);
    traceT<2, 3>(Cqd1_tr23dDx, Cqd1, dD);
    trace1<2, 3>(Cqd8_tr231, Cqd8);
    trace1<2, 3>(Cqe_tr231, Cqe);
    traceT<2, 3>(Cqe_tr23eEx, Cqe, eE);
    trace1<1, 2>(Cqq1_tr121, Cqq1);
    trace<1, 2>(Cqq1_tr12Dd, Cqq1, Dd);
    trace1<2, 3>(Cqq1_tr231, Cqq1);
    traceT<2, 3>(Cqq1_tr23Ddx, Cqq1, Dd);
    traceT<2, 3>(Cqq1_tr23Uux, Cqq1, Uu);
    trace1<1, 2>(Cqq3_tr121, Cqq3);
    trace<1, 2>(Cqq3_tr12Dd, Cqq3, Dd);
    trace1<2, 3>(Cqq3_tr231, Cqq3);
    traceT<2, 3>(Cqq3_tr23Ddx, Cqq3, Dd);
    traceT<2, 3>(Cqq3_tr23Uux, Cqq3, Uu);
    trace1<2, 3>(Cqu1_tr231, Cqu1);
    traceT<2, 3>(Cqu1_tr23uUx, Cqu1, uU);
    trace1<2, 3>(Cqu8_tr231, Cqu8);
    trace1<0, 1>(Ceu_tr011, Ceu);
    traceT<0, 1>(Ceu_tr01eEx, Ceu, eE);
    traceT<0, 1>(Clequ1_tr01ex, Clequ1, e);
    trace1<0, 1>(Clu_tr011, Clu);
    traceT<0, 1>(Clu_tr01Eex, Clu, Ee);
    trace1<0, 1>(Cqu1_tr011, Cqu1);
    traceT<0, 1>(Cqu1_tr01Ddx, Cqu1, Dd);
    traceT<0, 1>(Cqu1_tr01Uux, Cqu1, Uu);
    trace<1, 2>(Cqu1_tr12U, Cqu1, U);
    trace1<0, 1>(Cqu8_tr011, Cqu8);
    trace<1, 2>(Cqu8_tr12U, Cqu8, U);
    traceT<0, 3>(Cquqd1_tr03dx, Cquqd1, d);
    traceT<2, 3>(Cquqd1_tr23dx, Cquqd1, d);
    traceT<0, 3>(Cquqd8_tr03dx, Cquqd8, d);
    trace1<2, 3>(Cud1_tr231, Cud1);
    traceT<2, 3>(Cud1_tr23dDx, Cud1, dD);
    trace1<2, 3>(Cud8_tr231, Cud8);
    trace1<1, 2>(Cuu_tr121, Cuu);
    trace1<2, 3>(Cuu_tr231, Cuu);
    traceT<2, 3>(Cuu_tr23uUx, Cuu, uU);
    traceT<0, 1>(Cledq_tr01ex, Cledq, e);
    trace<0, 1>(Cquqd1_c_tr01U, Cquqd1_c, U);
    traceT<1, 2>(Cquqd1_c_tr12Ux, Cquqd1_c, U);
    traceT<1, 2>(Cquqd8_c_tr12Ux, Cquqd8_c, U);
    trace<1, 2>(Cud1_tr12uD, Cud1, uD);
    trace<1, 2>(Cud8_tr12uD, Cud8, uD);
    trace<0, 1>(Cledq_c_tr01E, Cledq_c, E);
    trace<1, 2>(Cqd1_tr12D, Cqd1, D);
    trace<1, 2>(Cqd8_tr12D, Cqd8, D);
    traceT<0, 1>(Cquqd1_tr01ux, Cquqd1, u);
    trace<1, 2>(Cquqd1_tr12u, Cquqd1, u);
    trace<1, 2>(Cquqd8_tr12u, Cquqd8, u);
    traceT<0, 1>(Cledq_tr01eEex, Cledq, eEe);
    traceT<0, 3>(Cqd1_tr03dUux, Cqd1, dUu);
    traceT<0, 3>(Cqd8_tr03dUux, Cqd8, dUu);
    trace<0, 1>(Cquqd1_c_tr01DdU, Cquqd1_c, DdU);
    trace<0, 1>(Cquqd1_c_tr01UuU, Cquqd1_c, UuU);
    traceT<1, 2>(Cquqd1_c_tr12DdUx, Cquqd1_c, DdU);
    traceT<1, 2>(Cquqd1_c_tr12UuUx, Cquqd1_c, UuU);
    traceT<1, 2>(Cquqd8_c_tr12DdUx, Cquqd8_c, DdU);
    traceT<1, 2>(Cquqd8_c_tr12UuUx, Cquqd8_c, UuU);
    trace1<1, 2>(Cdd_tr121, Cdd);
    trace1<2, 3>(Cdd_tr231, Cdd);
    traceT<2, 3>(Cdd_tr23dDx, Cdd, dD);
    trace1<0, 1>(Ced_tr011, Ced);
    traceT<0, 1>(Ced_tr01eEx, Ced, eE);
    trace1<0, 1>(Cld_tr011, Cld);
    traceT<0, 1>(Cld_tr01Eex, Cld, Ee);
    trace1<0, 1>(Cqd1_tr011, Cqd1);
    traceT<0, 1>(Cqd1_tr01Ddx, Cqd1, Dd);
    traceT<0, 1>(Cqd1_tr01Uux, Cqd1, Uu);
    trace1<0, 1>(Cqd8_tr011, Cqd8);
    trace1<0, 1>(Cud1_tr011, Cud1);
    traceT<0, 1>(Cud1_tr01uUx, Cud1, uU);
    trace1<0, 1>(Cud8_tr011, Cud8);
    trace<1, 2>(Cqq1_tr12Uu, Cqq1, Uu);
    trace<1, 2>(Cqq3_tr12Uu, Cqq3, Uu);
    trace<2, 3>(Cledq_c_tr23d, Cledq_c, d);
    trace<2, 3>(Cledq_c_tr23dDd, Cledq_c, dDd);
    trace<2, 3>(Cledq_c_tr23dUu, Cledq_c, dUu);
    trace<2, 3>(Clequ1_c_tr23DdU, Clequ1_c, DdU);
    trace<2, 3>(Clequ1_c_tr23U, Clequ1_c, U);
    trace<2, 3>(Clequ1_c_tr23UuU, Clequ1_c, UuU);
    trace<2, 3>(Clequ3_c_tr23U, Clequ3_c, U);
    trace1<2, 3>(Ced_tr231, Ced);
    traceT<2, 3>(Ced_tr23dDx, Ced, dD);
    trace1<2, 3>(Cee_tr231, Cee);
    traceT<2, 3>(Cee_tr23eEx, Cee, eE);
    trace1<2, 3>(Ceu_tr231, Ceu);
    traceT<2, 3>(Ceu_tr23uUx, Ceu, uU);
    trace1<0, 1>(Cle_tr011, Cle);
    traceT<0, 1>(Cle_tr01Eex, Cle, Ee);
    trace<1, 2>(Cle_tr12E, Cle, E);
    traceT<2, 3>(Clequ1_tr23ux, Clequ1, u);
    trace1<0, 1>(Cqe_tr011, Cqe);
    traceT<0, 1>(Cqe_tr01Ddx, Cqe, Dd);
    traceT<0, 1>(Cqe_tr01Uux, Cqe, Uu);
    trace1<2, 3>(Cld_tr231, Cld);
    traceT<2, 3>(Cld_tr23dDx, Cld, dD);
    trace1<2, 3>(Cle_tr231, Cle);
    traceT<2, 3>(Cle_tr23eEx, Cle, eE);
    traceT<2, 3>(Cledq_tr23Dx, Cledq, D);
    trace1<1, 2>(Cll_tr121, Cll);
    trace1<2, 3>(Cll_tr231, Cll);
    traceT<2, 3>(Cll_tr23Eex, Cll, Ee);
    trace1<2, 3>(Clq1_tr231, Clq1);
    traceT<2, 3>(Clq1_tr23Ddx, Clq1, Dd);
    traceT<2, 3>(Clq1_tr23Uux, Clq1, Uu);
    trace1<2, 3>(Clq3_tr231, Clq3);
    traceT<2, 3>(Clq3_tr23Ddx, Clq3, Dd);
    traceT<2, 3>(Clq3_tr23Uux, Clq3, Uu);
    trace1<2, 3>(Clu_tr231, Clu);
    traceT<2, 3>(Clu_tr23uUx, Clu, uU);
    traceT<0, 3>(Cdd_tr03dDx, Cdd, dD);
    trace1<0, 3>(Cdd_tr031, Cdd);
    traceT<0, 1>(Cee_tr01eEx, Cee, eE);
    trace1<0, 1>(Cee_tr011, Cee);
    traceT<0, 3>(Cuu_tr03uUx, Cuu, uU);
    trace1<0, 3>(Cuu_tr031, Cuu);
    traceT<0, 1>(Clequ3_tr01ex, Clequ3, e);
    traceT<0, 1>(Clequ1_tr01eEex, Clequ1, eEe);
    traceT<0, 1>(Clequ1_tr01eEeEex, Clequ1, eEeEe);
    traceT<0, 1>(Clequ3_tr01eEex, Clequ3, eEe);
    trace<1, 2>(Cqu1_tr12DdDdU, Cqu1, DdDdU);
    trace<1, 2>(Cqu1_tr12DdU, Cqu1, DdU);
    trace<1, 2>(Cqu1_tr12DdUuU, Cqu1, DdUuU);
    trace<1, 2>(Cqu1_tr12UuDdU, Cqu1, UuDdU);
    trace<1, 2>(Cqu1_tr12UuU, Cqu1, UuU);
    trace<1, 2>(Cqu1_tr12UuUuU, Cqu1, UuUuU);
    trace<1, 2>(Cqu8_tr12DdDdU, Cqu8, DdDdU);
    trace<1, 2>(Cqu8_tr12DdU, Cqu8, DdU);
    trace<1, 2>(Cqu8_tr12DdUuU, Cqu8, DdUuU);
    trace<1, 2>(Cqu8_tr12UuDdU, Cqu8, UuDdU);
    trace<1, 2>(Cqu8_tr12UuU, Cqu8, UuU);
    trace<1, 2>(Cqu8_tr12UuUuU, Cqu8, UuUuU);
    traceT<0, 3>(Cquqd1_tr03dDdx, Cquqd1, dDd);
    traceT<0, 3>(Cquqd1_tr03dDdDdx, Cquqd1, dDdDd);
    traceT<0, 3>(Cquqd1_tr03dDdUux, Cquqd1, dDdUu);
    traceT<0, 3>(Cquqd1_tr03dUux, Cquqd1, dUu);
    traceT<0, 3>(Cquqd1_tr03dUuDdx, Cquqd1, dUuDd);
    traceT<0, 3>(Cquqd1_tr03dUuUux, Cquqd1, dUuUu);
    traceT<2, 3>(Cquqd1_tr23dDdx, Cquqd1, dDd);
    traceT<2, 3>(Cquqd1_tr23dDdDdx, Cquqd1, dDdDd);
    traceT<2, 3>(Cquqd1_tr23dDdUux, Cquqd1, dDdUu);
    traceT<2, 3>(Cquqd1_tr23dUux, Cquqd1, dUu);
    traceT<2, 3>(Cquqd1_tr23dUuDdx, Cquqd1, dUuDd);
    traceT<2, 3>(Cquqd1_tr23dUuUux, Cquqd1, dUuUu);
    traceT<0, 3>(Cquqd8_tr03dDdx, Cquqd8, dDd);
    traceT<0, 3>(Cquqd8_tr03dDdDdx, Cquqd8, dDdDd);
    traceT<0, 3>(Cquqd8_tr03dDdUux, Cquqd8, dDdUu);
    traceT<0, 3>(Cquqd8_tr03dUux, Cquqd8, dUu);
    traceT<0, 3>(Cquqd8_tr03dUuDdx, Cquqd8, dUuDd);
    traceT<0, 3>(Cquqd8_tr03dUuUux, Cquqd8, dUuUu);
    trace<1, 2>(Cqd1_tr12DdD, Cqd1, DdD);
    trace<1, 2>(Cqd1_tr12UuD, Cqd1, UuD);
    trace<1, 2>(Cqd8_tr12DdD, Cqd8, DdD);
    trace<1, 2>(Cqd8_tr12UuD, Cqd8, UuD);
    traceT<0, 1>(Cquqd1_tr01uDdx, Cquqd1, uDd);
    trace<1, 2>(Cquqd1_tr12uDd, Cquqd1, uDd);
    trace<1, 2>(Cquqd8_tr12uDd, Cquqd8, uDd);
    traceT<0, 1>(Ceu_tr01eEeEx, Ceu, eEeE);
    traceT<0, 1>(Clu_tr01EeEex, Clu, EeEe);
    traceT<0, 1>(Cqu1_tr01DdDdx, Cqu1, DdDd);
    traceT<0, 1>(Cqu1_tr01UuUux, Cqu1, UuUu);
    traceT<0, 1>(Cqu8_tr01Ddx, Cqu8, Dd);
    traceT<0, 1>(Cqu8_tr01Uux, Cqu8, Uu);
    traceT<2, 3>(Cud1_tr23dDdDx, Cud1, dDdD);
    traceT<2, 3>(Cud8_tr23dDx, Cud8, dD);
    trace<1, 2>(Cuu_tr12uU, Cuu, uU);
    trace<1, 2>(Cuu_tr12uUuU, Cuu, uUuU);
    traceT<0, 1>(Clq1_tr01EeEex, Clq1, EeEe);
    traceT<0, 1>(Clq3_tr01EeEex, Clq3, EeEe);
    traceT<2, 3>(Cqd1_tr23dDdDx, Cqd1, dDdD);
    traceT<2, 3>(Cqd8_tr23dDx, Cqd8, dD);
    traceT<2, 3>(Cqe_tr23eEeEx, Cqe, eEeE);
    trace<1, 2>(Cqq1_tr12DdDd, Cqq1, DdDd);
    trace<1, 2>(Cqq1_tr12DdUu, Cqq1, DdUu);
    trace<1, 2>(Cqq1_tr12UuDd, Cqq1, UuDd);
    trace<1, 2>(Cqq1_tr12UuUu, Cqq1, UuUu);
    traceT<2, 3>(Cqq1_tr23DdDdx, Cqq1, DdDd);
    trace<1, 2>(Cqq3_tr12DdDd, Cqq3, DdDd);
    trace<1, 2>(Cqq3_tr12DdUu, Cqq3, DdUu);
    trace<1, 2>(Cqq3_tr12UuDd, Cqq3, UuDd);
    trace<1, 2>(Cqq3_tr12UuUu, Cqq3, UuUu);
    traceT<2, 3>(Cqq3_tr23DdDdx, Cqq3, DdDd);
    traceT<2, 3>(Cqq3_tr23DdUux, Cqq3, DdUu);
    traceT<2, 3>(Cqq3_tr23UuDdx, Cqq3, UuDd);
    traceT<2, 3>(Cqq3_tr23UuUux, Cqq3, UuUu);
    traceT<2, 3>(Cqu1_tr23uUuUx, Cqu1, uUuU);
    traceT<2, 3>(Cqu8_tr23uUx, Cqu8, uU);
    traceT<0, 3>(Cud1_tr03dDdUx, Cud1, dDdU);
    traceT<0, 3>(Cud1_tr03dUuUx, Cud1, dUuU);
    traceT<0, 3>(Cud8_tr03dDdUx, Cud8, dDdU);
    traceT<0, 3>(Cud8_tr03dUuUx, Cud8, dUuU);
    trace<0, 1>(Cledq_c_tr01EeE, Cledq_c, EeE);
    trace<0, 1>(Cledq_c_tr01EeEeE, Cledq_c, EeEeE);
    trace<1, 2>(Cqd1_tr12DdDdD, Cqd1, DdDdD);
    trace<1, 2>(Cqd1_tr12DdUuD, Cqd1, DdUuD);
    trace<1, 2>(Cqd1_tr12UuDdD, Cqd1, UuDdD);
    trace<1, 2>(Cqd1_tr12UuUuD, Cqd1, UuUuD);
    trace<1, 2>(Cqd8_tr12DdDdD, Cqd8, DdDdD);
    trace<1, 2>(Cqd8_tr12DdUuD, Cqd8, DdUuD);
    trace<1, 2>(Cqd8_tr12UuDdD, Cqd8, UuDdD);
    trace<1, 2>(Cqd8_tr12UuUuD, Cqd8, UuUuD);
    traceT<0, 1>(Cquqd1_tr01uDdDdx, Cquqd1, uDdDd);
    traceT<0, 1>(Cquqd1_tr01uDdUux, Cquqd1, uDdUu);
    traceT<0, 1>(Cquqd1_tr01uUux, Cquqd1, uUu);
    traceT<0, 1>(Cquqd1_tr01uUuDdx, Cquqd1, uUuDd);
    traceT<0, 1>(Cquqd1_tr01uUuUux, Cquqd1, uUuUu);
    trace<1, 2>(Cquqd1_tr12uDdDd, Cquqd1, uDdDd);
    trace<1, 2>(Cquqd1_tr12uDdUu, Cquqd1, uDdUu);
    trace<1, 2>(Cquqd1_tr12uUu, Cquqd1, uUu);
    trace<1, 2>(Cquqd1_tr12uUuDd, Cquqd1, uUuDd);
    trace<1, 2>(Cquqd1_tr12uUuUu, Cquqd1, uUuUu);
    trace<1, 2>(Cquqd8_tr12uDdDd, Cquqd8, uDdDd);
    trace<1, 2>(Cquqd8_tr12uDdUu, Cquqd8, uDdUu);
    trace<1, 2>(Cquqd8_tr12uUu, Cquqd8, uUu);
    trace<1, 2>(Cquqd8_tr12uUuDd, Cquqd8, uUuDd);
    trace<1, 2>(Cquqd8_tr12uUuUu, Cquqd8, uUuUu);
    trace<1, 2>(Cdd_tr12dD, Cdd, dD);
    trace<1, 2>(Cdd_tr12dDdD, Cdd, dDdD);
    traceT<0, 1>(Ced_tr01eEeEx, Ced, eEeE);
    traceT<0, 1>(Cld_tr01EeEex, Cld, EeEe);
    traceT<0, 1>(Cqd1_tr01DdDdx, Cqd1, DdDd);
    traceT<0, 1>(Cqd1_tr01UuUux, Cqd1, UuUu);
    traceT<0, 1>(Cqd8_tr01Ddx, Cqd8, Dd);
    traceT<0, 1>(Cqd8_tr01Uux, Cqd8, Uu);
    traceT<0, 1>(Cud1_tr01uUuUx, Cud1, uUuU);
    traceT<0, 1>(Cud8_tr01uUx, Cud8, uU);
    traceT<2, 3>(Cqq1_tr23UuUux, Cqq1, UuUu);
    trace<1, 2>(Cud1_tr12uDdD, Cud1, uDdD);
    trace<1, 2>(Cud1_tr12uUuD, Cud1, uUuD);
    trace<1, 2>(Cud8_tr12uDdD, Cud8, uDdD);
    trace<1, 2>(Cud8_tr12uUuD, Cud8, uUuD);
    trace<1, 2>(Cle_tr12EeE, Cle, EeE);
    trace<1, 2>(Cle_tr12EeEeE, Cle, EeEeE);
    traceT<2, 3>(Cledq_tr23DdDx, Cledq, DdD);
    traceT<2, 3>(Cledq_tr23DdDdDx, Cledq, DdDdD);
    traceT<2, 3>(Cledq_tr23DdUuDx, Cledq, DdUuD);
    traceT<2, 3>(Cledq_tr23UuDx, Cledq, UuD);
    traceT<2, 3>(Cledq_tr23UuDdDx, Cledq, UuDdD);
    traceT<2, 3>(Clequ1_tr23uDdx, Clequ1, uDd);
    traceT<2, 3>(Clequ1_tr23uDdUux, Clequ1, uDdUu);
    traceT<2, 3>(Clequ1_tr23uUux, Clequ1, uUu);
    traceT<2, 3>(Clequ1_tr23uUuDdx, Clequ1, uUuDd);
    traceT<2, 3>(Clequ1_tr23uUuUux, Clequ1, uUuUu);
    traceT<2, 3>(Clequ3_tr23ux, Clequ3, u);
    traceT<2, 3>(Clequ3_tr23uDdx, Clequ3, uDd);
    traceT<2, 3>(Clequ3_tr23uUux, Clequ3, uUu);
    traceT<2, 3>(Ced_tr23dDdDx, Ced, dDdD);
    traceT<2, 3>(Cee_tr23eEeEx, Cee, eEeE);
    traceT<2, 3>(Ceu_tr23uUuUx, Ceu, uUuU);
    traceT<0, 1>(Cle_tr01EeEex, Cle, EeEe);
    traceT<0, 1>(Cqe_tr01DdDdx, Cqe, DdDd);
    traceT<0, 1>(Cqe_tr01UuUux, Cqe, UuUu);
    trace<1, 2>(Cll_tr12Ee, Cll, Ee);
    traceT<2, 3>(Cld_tr23dDdDx, Cld, dDdD);
    traceT<2, 3>(Cle_tr23eEeEx, Cle, eEeE);
    trace<1, 2>(Cll_tr12EeEe, Cll, EeEe);
    traceT<2, 3>(Clq1_tr23DdDdx, Clq1, DdDd);
    traceT<2, 3>(Clq1_tr23UuUux, Clq1, UuUu);
    traceT<2, 3>(Clq3_tr23DdDdx, Clq3, DdDd);
    traceT<2, 3>(Clq3_tr23DdUux, Clq3, DdUu);
    traceT<2, 3>(Clq3_tr23UuDdx, Clq3, UuDd);
    traceT<2, 3>(Clq3_tr23UuUux, Clq3, UuUu);
    traceT<2, 3>(Clu_tr23uUuUx, Clu, uUuU);
    traceT<2, 3>(Cquqd8_tr23dx, Cquqd8, d);
    traceT<2, 3>(Cquqd8_tr23dUux, Cquqd8, dUu);
    trace<0, 1>(Cquqd8_c_tr01U, Cquqd8_c, U);
    traceT<0, 1>(Cquqd8_tr01ux, Cquqd8, u);
    traceT<0, 1>(Cquqd8_tr01uDdx, Cquqd8, uDd);
    trace<2, 3>(Cquqd8_c_tr23D, Cquqd8_c, D);
    traceT<2, 3>(Cld_tr23dUuDx, Cld, dUuD);
    traceT<2, 3>(Cll_tr23EeEex, Cll, EeEe);
    traceT<2, 3>(Clu_tr23uDdUx, Clu, uDdU);
    traceT<2, 3>(Ced_tr23dUuDx, Ced, dUuD);
    traceT<2, 3>(Ceu_tr23uDdUx, Ceu, uDdU);
    traceT<2, 3>(Cqd1_tr23dUuDx, Cqd1, dUuD);
    traceT<2, 3>(Cqd8_tr23dDdDx, Cqd8, dDdD);
    traceT<2, 3>(Cqd8_tr23dUuDx, Cqd8, dUuD);
    traceT<2, 3>(Cqu1_tr23uDdUx, Cqu1, uDdU);
    traceT<2, 3>(Cqu8_tr23uDdUx, Cqu8, uDdU);
    traceT<2, 3>(Cqu8_tr23uUuUx, Cqu8, uUuU);
    traceT<0, 1>(Cquqd8_tr01uUux, Cquqd8, uUu);
    traceT<2, 3>(Cquqd8_tr23dDdx, Cquqd8, dDd);
    traceT<0, 1>(Cqu8_tr01UuUux, Cqu8, UuUu);
    traceT<2, 3>(Cud1_tr23dUuDx, Cud1, dUuD);
    trace<1, 2>(Cuu_tr12uDdU, Cuu, uDdU);
    traceT<2, 3>(Cuu_tr23uDdUx, Cuu, uDdU);
    traceT<2, 3>(Cuu_tr23uUuUx, Cuu, uUuU);
    trace<1, 2>(Cdd_tr12dUuD, Cdd, dUuD);
    traceT<2, 3>(Cdd_tr23dDdDx, Cdd, dDdD);
    traceT<2, 3>(Cdd_tr23dUuDx, Cdd, dUuD);
    traceT<0, 1>(Cqd8_tr01DdDdx, Cqd8, DdDd);
    traceT<0, 1>(Cud1_tr01uDdUx, Cud1, uDdU);
    trace<0, 1>(Clequ3_c_tr01EeE, Clequ3_c, EeE);
    transpose(CuB_c_T, CuB_c);
    transpose(CuG_c_T, CuG_c);
    transpose(CuH_c_T, CuH_c);
    transpose(CuW_c_T, CuW_c);
    transpose(Clequ1_c_tr01E_T, Clequ1_c_tr01E);
    transpose(Clequ1_c_tr01EeE_T, Clequ1_c_tr01EeE);
    transpose(Clequ3_c_tr01E_T, Clequ3_c_tr01E);
    transpose(Cqu1_tr03ux_T, Cqu1_tr03ux);
    transpose(Cqu1_tr03uDdx_T, Cqu1_tr03uDdx);
    transpose(Cqu1_tr03uUux_T, Cqu1_tr03uUux);
    transpose(Cqu8_tr03ux_T, Cqu8_tr03ux);
    transpose(Cqu8_tr03uDdx_T, Cqu8_tr03uDdx);
    transpose(Cqu8_tr03uUux_T, Cqu8_tr03uUux);
    transpose(Cquqd1_c_tr23D_T, Cquqd1_c_tr23D);
    transpose(Cquqd1_c_tr23DdD_T, Cquqd1_c_tr23DdD);
    transpose(Cquqd1_c_tr23UuD_T, Cquqd1_c_tr23UuD);
    transpose(Cquqd1_tr03dx_T, Cquqd1_tr03dx);
    transpose(Cquqd8_tr03dx_T, Cquqd8_tr03dx);
    transpose(CdB_c_T, CdB_c);
    transpose(CdG_c_T, CdG_c);
    transpose(CdW_c_T, CdW_c);
    transpose(Cqd1_tr03dx_T, Cqd1_tr03dx);
    transpose(Cqd8_tr03dx_T, Cqd8_tr03dx);
    transpose(Cquqd1_c_tr01U_T, Cquqd1_c_tr01U);
    transpose(Cquqd1_c_tr12Ux_T, Cquqd1_c_tr12Ux);
    transpose(Cquqd8_c_tr12Ux_T, Cquqd8_c_tr12Ux);
    transpose(CHud_c_T, CHud_c);
    transpose(Cledq_c_tr01E_T, Cledq_c_tr01E);
    transpose(CdH_c_T, CdH_c);
    transpose(Cqd1_tr03dDdx_T, Cqd1_tr03dDdx);
    transpose(Cqd1_tr03dUux_T, Cqd1_tr03dUux);
    transpose(Cqd8_tr03dDdx_T, Cqd8_tr03dDdx);
    transpose(Cqd8_tr03dUux_T, Cqd8_tr03dUux);
    transpose(Cquqd1_c_tr01DdU_T, Cquqd1_c_tr01DdU);
    transpose(Cquqd1_c_tr01UuU_T, Cquqd1_c_tr01UuU);
    transpose(Cquqd1_c_tr12DdUx_T, Cquqd1_c_tr12DdUx);
    transpose(Cquqd1_c_tr12UuUx_T, Cquqd1_c_tr12UuUx);
    transpose(Cquqd8_c_tr12DdUx_T, Cquqd8_c_tr12DdUx);
    transpose(Cquqd8_c_tr12UuUx_T, Cquqd8_c_tr12UuUx);
    transpose(Cud1_tr03dUx_T, Cud1_tr03dUx);
    transpose(Cud8_tr03dUx_T, Cud8_tr03dUx);
    transpose(CeB_c_T, CeB_c);
    transpose(CeH_c_T, CeH_c);
    transpose(CeW_c_T, CeW_c);
    transpose(Cle_tr03ex_T, Cle_tr03ex);
    transpose(Cle_tr03eEex_T, Cle_tr03eEex);
    transpose(Cledq_c_tr23d_T, Cledq_c_tr23d);
    transpose(Cledq_c_tr23dDd_T, Cledq_c_tr23dDd);
    transpose(Cledq_c_tr23dUu_T, Cledq_c_tr23dUu);
    transpose(Clequ1_c_tr23DdU_T, Clequ1_c_tr23DdU);
    transpose(Clequ1_c_tr23U_T, Clequ1_c_tr23U);
    transpose(Clequ1_c_tr23UuU_T, Clequ1_c_tr23UuU);
    transpose(Clequ3_c_tr23U_T, Clequ3_c_tr23U);
    transpose(Cquqd1_tr03dDdx_T, Cquqd1_tr03dDdx);
    transpose(Cquqd1_tr03dDdDdx_T, Cquqd1_tr03dDdDdx);
    transpose(Cquqd1_tr03dDdUux_T, Cquqd1_tr03dDdUux);
    transpose(Cquqd1_tr03dUux_T, Cquqd1_tr03dUux);
    transpose(Cquqd1_tr03dUuDdx_T, Cquqd1_tr03dUuDdx);
    transpose(Cquqd1_tr03dUuUux_T, Cquqd1_tr03dUuUux);
    transpose(Cquqd8_tr03dDdx_T, Cquqd8_tr03dDdx);
    transpose(Cquqd8_tr03dDdDdx_T, Cquqd8_tr03dDdDdx);
    transpose(Cquqd8_tr03dDdUux_T, Cquqd8_tr03dDdUux);
    transpose(Cquqd8_tr03dUux_T, Cquqd8_tr03dUux);
    transpose(Cquqd8_tr03dUuDdx_T, Cquqd8_tr03dUuDdx);
    transpose(Cquqd8_tr03dUuUux_T, Cquqd8_tr03dUuUux);
    transpose(Cud1_tr03dDdUx_T, Cud1_tr03dDdUx);
    transpose(Cud1_tr03dUuUx_T, Cud1_tr03dUuUx);
    transpose(Cud8_tr03dDdUx_T, Cud8_tr03dDdUx);
    transpose(Cud8_tr03dUuUx_T, Cud8_tr03dUuUx);
    transpose(Cledq_c_tr01EeE_T, Cledq_c_tr01EeE);
    transpose(Cledq_c_tr01EeEeE_T, Cledq_c_tr01EeEeE);
    transpose(Cquqd8_c_tr01U_T, Cquqd8_c_tr01U);
    transpose(Cquqd8_c_tr23D_T, Cquqd8_c_tr23D);
    transpose(Clequ3_c_tr01EeE_T, Clequ3_c_tr01EeE);
    transpose(CHl3_T, CHl3);
    transpose(CHl1_T, CHl1);
    transpose(Cll_tr12Ee_T, Cll_tr12Ee);
    transpose(Clq3_tr23Ddx_T, Clq3_tr23Ddx);
    transpose(Clq3_tr23Uux_T, Clq3_tr23Uux);
    transpose(CeB_T, CeB);
    transpose(CeW_T, CeW);
    transpose(Cledq_tr23Dx_T, Cledq_tr23Dx);
    transpose(Clequ1_tr23ux_T, Clequ1_tr23ux);
    transpose(Cld_tr231_T, Cld_tr231);
    transpose(Cle_tr231_T, Cle_tr231);
    transpose(Cll_tr121_T, Cll_tr121);
    transpose(Cll_tr231_T, Cll_tr231);
    transpose(Clq1_tr231_T, Clq1_tr231);
    transpose(Clq3_tr231_T, Clq3_tr231);
    transpose(Clu_tr231_T, Clu_tr231);
    transpose(Clequ3_tr23ux_T, Clequ3_tr23ux);
    transpose(CHq1_T, CHq1);
    transpose(CHq3_T, CHq3);
    transpose(CdG_T, CdG);
    transpose(CuG_T, CuG);
    transpose(Clq1_tr011_T, Clq1_tr011);
    transpose(Clq3_tr011_T, Clq3_tr011);
    transpose(Cqd1_tr231_T, Cqd1_tr231);
    transpose(Cqd8_tr231_T, Cqd8_tr231);
    transpose(Cqd8_tr23dDx_T, Cqd8_tr23dDx);
    transpose(Cqe_tr231_T, Cqe_tr231);
    transpose(Cqq1_tr121_T, Cqq1_tr121);
    transpose(Cqq1_tr12Dd_T, Cqq1_tr12Dd);
    transpose(Cqq1_tr12Uu_T, Cqq1_tr12Uu);
    transpose(Cqq1_tr231_T, Cqq1_tr231);
    transpose(Cqq3_tr121_T, Cqq3_tr121);
    transpose(Cqq3_tr12Dd_T, Cqq3_tr12Dd);
    transpose(Cqq3_tr12Uu_T, Cqq3_tr12Uu);
    transpose(Cqq3_tr231_T, Cqq3_tr231);
    transpose(Cqu1_tr231_T, Cqu1_tr231);
    transpose(Cqu8_tr231_T, Cqu8_tr231);
    transpose(Cqu8_tr23uUx_T, Cqu8_tr23uUx);
    transpose(CdB_T, CdB);
    transpose(CdW_T, CdW);
    transpose(Cdd_tr121_T, Cdd_tr121);
    transpose(Cquqd1_tr01ux_T, Cquqd1_tr01ux);
    transpose(Cquqd1_tr12u_T, Cquqd1_tr12u);
    transpose(Cquqd8_tr01ux_T, Cquqd8_tr01ux);
    transpose(Cquqd8_tr12u_T, Cquqd8_tr12u);
    transpose(CuB_T, CuB);
    transpose(CuW_T, CuW);
    transpose(Clequ1_tr01ex_T, Clequ1_tr01ex);
    transpose(Cqu8_tr011_T, Cqu8_tr011);
    transpose(Cquqd1_tr23dx_T, Cquqd1_tr23dx);
    transpose(Cquqd8_tr23dx_T, Cquqd8_tr23dx);
    transpose(Cuu_tr121_T, Cuu_tr121);
    transpose(Cledq_tr01ex_T, Cledq_tr01ex);
    transpose(Cqd8_tr011_T, Cqd8_tr011);
    transpose(CHu_T, CHu);
    transpose(Ceu_tr011_T, Ceu_tr011);
    transpose(Clu_tr011_T, Clu_tr011);
    transpose(Cqu1_tr011_T, Cqu1_tr011);
    transpose(Cqu8_tr01Ddx_T, Cqu8_tr01Ddx);
    transpose(Cqu8_tr01Uux_T, Cqu8_tr01Uux);
    transpose(Cud1_tr231_T, Cud1_tr231);
    transpose(Cud8_tr231_T, Cud8_tr231);
    transpose(Cud8_tr23dDx_T, Cud8_tr23dDx);
    transpose(Cuu_tr12uU_T, Cuu_tr12uU);
    transpose(Cuu_tr231_T, Cuu_tr231);
    transpose(CHud_T, CHud);
    transpose(Cqu1_tr12U_T, Cqu1_tr12U);
    transpose(Cqu8_tr12U_T, Cqu8_tr12U);
    transpose(CHd_T, CHd);
    transpose(Cdd_tr12dD_T, Cdd_tr12dD);
    transpose(Cdd_tr231_T, Cdd_tr231);
    transpose(Ced_tr011_T, Ced_tr011);
    transpose(Cld_tr011_T, Cld_tr011);
    transpose(Cqd1_tr011_T, Cqd1_tr011);
    transpose(Cqd8_tr01Ddx_T, Cqd8_tr01Ddx);
    transpose(Cqd8_tr01Uux_T, Cqd8_tr01Uux);
    transpose(Cud1_tr011_T, Cud1_tr011);
    transpose(Cud8_tr011_T, Cud8_tr011);
    transpose(Cud8_tr01uUx_T, Cud8_tr01uUx);
    transpose(Cqd1_tr12D_T, Cqd1_tr12D);
    transpose(Cqd8_tr12D_T, Cqd8_tr12D);
    transpose(CHe_T, CHe);
    transpose(Ced_tr231_T, Ced_tr231);
    transpose(Ced_tr23dDx_T, Ced_tr23dDx);
    transpose(Cee_tr231_T, Cee_tr231);
    transpose(Cee_tr23eEx_T, Cee_tr23eEx);
    transpose(Ceu_tr231_T, Ceu_tr231);
    transpose(Cle_tr011_T, Cle_tr011);
    transpose(Cle_tr01Eex_T, Cle_tr01Eex);
    transpose(Cqe_tr011_T, Cqe_tr011);
    transpose(Cqe_tr01Ddx_T, Cqe_tr01Ddx);
    transpose(Cld_tr23dDx_T, Cld_tr23dDx);
    transpose(Cle_tr23eEx_T, Cle_tr23eEx);
    transpose(Cll_tr23Eex_T, Cll_tr23Eex);
    transpose(Clq1_tr23Ddx_T, Clq1_tr23Ddx);
    transpose(Cqu1_tr01Uux_T, Cqu1_tr01Uux);
    transpose(Cuu_tr23uUx_T, Cuu_tr23uUx);
    transpose(Cud1_tr12uD_T, Cud1_tr12uD);
    transpose(Cud8_tr12uD_T, Cud8_tr12uD);
    transpose(Cqq1_tr23Uux_T, Cqq1_tr23Uux);
    transpose(Cqq3_tr23Uux_T, Cqq3_tr23Uux);
    transpose(Cqu1_tr23uUx_T, Cqu1_tr23uUx);
    transpose(Cledq_tr01eEex_T, Cledq_tr01eEex);
    transpose(Cdd_tr23dDx_T, Cdd_tr23dDx);
    transpose(Ced_tr01eEx_T, Ced_tr01eEx);
    transpose(Cld_tr01Eex_T, Cld_tr01Eex);
    transpose(Cqd1_tr01Ddx_T, Cqd1_tr01Ddx);
    transpose(Clq1_tr01Eex_T, Clq1_tr01Eex);
    transpose(Clq3_tr01Eex_T, Clq3_tr01Eex);
    transpose(Cqd1_tr23dDx_T, Cqd1_tr23dDx);
    transpose(Cqe_tr23eEx_T, Cqe_tr23eEx);
    transpose(Cqq1_tr23Ddx_T, Cqq1_tr23Ddx);
    transpose(Cqq3_tr23Ddx_T, Cqq3_tr23Ddx);
    transpose(Clequ3_tr01ex_T, Clequ3_tr01ex);
    n_CdW_01dx = fullT(CdW, d);
    n_CeW_01ex = fullT(CeW, e);
    n_CuW_01ux = fullT(CuW, u);
    n_CdB_01dx = fullT(CdB, d);
    n_CeB_01ex = fullT(CeB, e);
    n_CuB_01ux = fullT(CuB, u);
    n_CdG_01dx = fullT(CdG, d);
    n_CuG_01ux = fullT(CuG, u);
    n_CHd_01dDx = fullT(CHd, dD);
    n_CHd_01dDdDx = fullT(CHd, dDdD);
    n_CHd_01dUuDx = fullT(CHd, dUuD);
    n_CHd_011 = full1(CHd);
    n_CHe_01eEx = fullT(CHe, eE);
    n_CHe_01eEeEx = fullT(CHe, eEeE);
    n_CHe_011 = full1(CHe);
    n_CHl1_01Eex = fullT(CHl1, Ee);
    n_CHl1_01EeEex = fullT(CHl1, EeEe);
    n_CHl1_011 = full1(CHl1);
    n_CHl3_01Eex = fullT(CHl3, Ee);
    n_CHl3_01EeEex = fullT(CHl3, EeEe);
    n_CHl3_011 = full1(CHl3);
    n_CHq1_01Ddx = fullT(CHq1, Dd);
    n_CHq1_01DdDdx = fullT(CHq1, DdDd);
    n_CHq1_01Uux = fullT(CHq1, Uu);
    n_CHq1_01UuUux = fullT(CHq1, UuUu);
    n_CHq1_011 = full1(CHq1);
    n_CHq3_01Ddx = fullT(CHq3, Dd);
    n_CHq3_01DdDdx = fullT(CHq3, DdDd);
    n_CHq3_01UuDdx = fullT(CHq3, UuDd);
    n_CHq3_01Uux = fullT(CHq3, Uu);
    n_CHq3_01UuUux = fullT(CHq3, UuUu);
    n_CHq3_011 = full1(CHq3);
    n_CHu_01uDdUx = fullT(CHu, uDdU);
    n_CHu_01uUx = fullT(CHu, uU);
    n_CHu_01uUuUx = fullT(CHu, uUuU);
    n_CHu_011 = full1(CHu);
    n_CHud_01dUx = fullT(CHud, dU);
    n_CHud_01dDdUx = fullT(CHud, dDdU);
    n_CHud_01dUuUx = fullT(CHud, dUuU);
    n_CdB_01dDdx = fullT(CdB, dDd);
    n_CdB_01dUux = fullT(CdB, dUu);
    n_CdG_01dDdx = fullT(CdG, dDd);
    n_CdG_01dUux = fullT(CdG, dUu);
    n_CdH_01dDdx = fullT(CdH, dDd);
    n_CdH_01dx = fullT(CdH, d);
    n_CdH_01dUux = fullT(CdH, dUu);
    n_CdW_01dDdx = fullT(CdW, dDd);
    n_CdW_01dUux = fullT(CdW, dUu);
    n_CeB_01eEex = fullT(CeB, eEe);
    n_CeH_01eEex = fullT(CeH, eEe);
    n_CeH_01ex = fullT(CeH, e);
    n_CeW_01eEex = fullT(CeW, eEe);
    n_Cle_03eEex_12E = full(Cle_tr03eEex, E);
    n_Cle_03ex_12E = full(Cle_tr03ex, E);
    n_Cll_03Eex_12Ee = full(Cll_tr03Eex, Ee);
    n_Cll_031_12Ee = full(Cll_tr031, Ee);
    n_Cll_031_121 = full1(Cll_tr031);
    n_Cqd1_03dDdx_12D = full(Cqd1_tr03dDdx, D);
    n_Cqd1_03dx_12D = full(Cqd1_tr03dx, D);
    n_Cqd8_03dDdx_12D = full(Cqd8_tr03dDdx, D);
    n_Cqd8_03dx_12D = full(Cqd8_tr03dx, D);
    n_Cqq1_03Ddx_12Dd = full(Cqq1_tr03Ddx, Dd);
    n_Cqq1_03Ddx_12Uu = full(Cqq1_tr03Ddx, Uu);
    n_Cqq1_03Uux_12Uu = full(Cqq1_tr03Uux, Uu);
    n_Cqq1_031_12Dd = full(Cqq1_tr031, Dd);
    n_Cqq1_031_12Uu = full(Cqq1_tr031, Uu);
    n_Cqq1_031_121 = full1(Cqq1_tr031);
    n_Cqq3_03Ddx_12Dd = full(Cqq3_tr03Ddx, Dd);
    n_Cqq3_03Ddx_12Uu = full(Cqq3_tr03Ddx, Uu);
    n_Cqq3_03Uux_12Uu = full(Cqq3_tr03Uux, Uu);
    n_Cqq3_031_12Dd = full(Cqq3_tr031, Dd);
    n_Cqq3_031_12Uu = full(Cqq3_tr031, Uu);
    n_Cqq3_031_121 = full1(Cqq3_tr031);
    n_Cqu1_03uUux_12U = full(Cqu1_tr03uUux, U);
    n_Cqu1_03ux_12U = full(Cqu1_tr03ux, U);
    n_Cqu8_03uUux_12U = full(Cqu8_tr03uUux, U);
    n_Cqu8_03ux_12U = full(Cqu8_tr03ux, U);
    n_CuB_01uDdx = fullT(CuB, uDd);
    n_CuB_01uUux = fullT(CuB, uUu);
    n_CuG_01uDdx = fullT(CuG, uDd);
    n_CuG_01uUux = fullT(CuG, uUu);
    n_CuH_01uDdx = fullT(CuH, uDd);
    n_CuH_01uUux = fullT(CuH, uUu);
    n_CuH_01ux = fullT(CuH, u);
    n_CuW_01uDdx = fullT(CuW, uDd);
    n_CuW_01uUux = fullT(CuW, uUu);
    n_Cud1_03dUx_12uD = full(Cud1_tr03dUx, uD);
    n_Cud8_03dUx_12uD = full(Cud8_tr03dUx, uD);
    n_Clequ1_01ex_23ux = fullT(Clequ1_tr01ex, u);
    n_Cquqd1_03dx_12u = full(Cquqd1_tr03dx, u);
    n_Cquqd1_01ux_23dx = fullT(Cquqd1_tr01ux, d);
    n_Cquqd8_03dx_12u = full(Cquqd8_tr03dx, u);
    n_CHud_c_01uD = full(CHud_c, uD);
    n_CdB_c_01D = full(CdB_c, D);
    n_CdG_c_01D = full(CdG_c, D);
    n_CdW_c_01D = full(CdW_c, D);
    n_CeB_c_01E = full(CeB_c, E);
    n_CeW_c_01E = full(CeW_c, E);
    n_CuB_c_01U = full(CuB_c, U);
    n_CuG_c_01U = full(CuG_c, U);
    n_CuW_c_01U = full(CuW_c, U);
    n_Cledq_c_01E_23d = full(Cledq_c_tr01E, d);
    n_Cledq_01ex_23Dx = fullT(Cledq_tr01ex, D);
    n_CHl3_01EeEeEex = fullT(CHl3, EeEeEe);
    n_CHq3_01DdDdDdx = fullT(CHq3, DdDdDd);
    n_CHq3_01UuDdDdx = fullT(CHq3, UuDdDd);
    n_CHq3_01UuUuDdx = fullT(CHq3, UuUuDd);
    n_CHq3_01UuUuUux = fullT(CHq3, UuUuUu);
    n_CdB_01dDdDdx = fullT(CdB, dDdDd);
    n_CdG_01dDdDdx = fullT(CdG, dDdDd);
    n_CdH_01dDdDdx = fullT(CdH, dDdDd);
    n_CdH_01dUuDdx = fullT(CdH, dUuDd);
    n_CdH_01dDdUux = fullT(CdH, dDdUu);
    n_CdH_01dUuUux = fullT(CdH, dUuUu);
    n_CdW_01dDdDdx = fullT(CdW, dDdDd);
    n_CdW_01dDdUux = fullT(CdW, dDdUu);
    n_CdW_01dUuUux = fullT(CdW, dUuUu);
    n_CeB_01eEeEex = fullT(CeB, eEeEe);
    n_CeH_01eEeEex = fullT(CeH, eEeEe);
    n_CeW_01eEeEex = fullT(CeW, eEeEe);
    n_Cle_03eEex_12EeE = full(Cle_tr03eEex, EeE);
    n_Cqd1_03dDdx_12DdD = full(Cqd1_tr03dDdx, DdD);
    n_Cqd8_03dDdx_12DdD = full(Cqd8_tr03dDdx, DdD);
    n_Cqu1_03uUux_12UuU = full(Cqu1_tr03uUux, UuU);
    n_Cqu8_03uUux_12UuU = full(Cqu8_tr03uUux, UuU);
    n_CuB_01uUuUux = fullT(CuB, uUuUu);
    n_CuG_01uUuUux = fullT(CuG, uUuUu);
    n_CuH_01uDdDdx = fullT(CuH, uDdDd);
    n_CuH_01uUuDdx = fullT(CuH, uUuDd);
    n_CuH_01uDdUux = fullT(CuH, uDdUu);
    n_CuH_01uUuUux = fullT(CuH, uUuUu);
    n_CuW_01uDdDdx = fullT(CuW, uDdDd);
    n_CuW_01uUuDdx = fullT(CuW, uUuDd);
    n_CuW_01uUuUux = fullT(CuW, uUuUu);
    n_Cdd_03dDx_12dD = full(Cdd_tr03dDx, dD);
    n_Cdd_031_12dD = full(Cdd_tr031, dD);
    n_Cdd_031_121 = full1(Cdd_tr031);
    n_Cee_01eEx_23eEx = fullT(Cee_tr01eEx, eE);
    n_Cee_011_23eEx = fullT(Cee_tr011, eE);
    n_Cee_011_231 = full1(Cee_tr011);
    n_Cuu_03uUx_12uU = full(Cuu_tr03uUx, uU);
    n_Cuu_031_12uU = full(Cuu_tr031, uU);
    n_Cuu_031_121 = full1(Cuu_tr031);
    n_Clequ3_01ex_23ux = fullT(Clequ3_tr01ex, u);
    n_CdH_c_01D = full(CdH_c, D);
    n_CeH_c_01E = full(CeH_c, E);
    n_CuH_c_01U = full(CuH_c, U);
    n_CHq3_01DdUux = fullT(CHq3, DdUu);
    n_Cqu1_03ux_12UuU = full(Cqu1_tr03ux, UuU);
    n_Cqu8_03ux_12UuU = full(Cqu8_tr03ux, UuU);
    n_CHud_c_01uDdD = full(CHud_c, uDdD);
    n_CHud_c_01uUuD = full(CHud_c, uUuD);
    n_CdB_c_01DdD = full(CdB_c, DdD);
    n_CdB_c_01UuD = full(CdB_c, UuD);
    n_CdG_c_01DdD = full(CdG_c, DdD);
    n_CdG_c_01UuD = full(CdG_c, UuD);
    n_CdH_c_01DdD = full(CdH_c, DdD);
    n_CdH_c_01UuD = full(CdH_c, UuD);
    n_CdW_c_01DdD = full(CdW_c, DdD);
    n_CdW_c_01UuD = full(CdW_c, UuD);
    n_CeB_c_01EeE = full(CeB_c, EeE);
    n_CeH_c_01EeE = full(CeH_c, EeE);
    n_CeW_c_01EeE = full(CeW_c, EeE);
    n_Clequ1_c_01E_23UuU = full(Clequ1_c_tr01E, UuU);
    n_Clequ1_c_01E_23U = full(Clequ1_c_tr01E, U);
    n_Cquqd1_c_03D_12UuUx = fullT(Cquqd1_c_tr03D, UuU);
    n_Cquqd1_c_03D_12Ux = fullT(Cquqd1_c_tr03D, U);
    n_Cquqd1_c_01UuU_23D = full(Cquqd1_c_tr01UuU, D);
    n_Cquqd1_c_01U_23D = full(Cquqd1_c_tr01U, D);
    n_Cquqd8_c_03D_12UuUx = fullT(Cquqd8_c_tr03D, UuU);
    n_Cquqd8_c_03D_12Ux = fullT(Cquqd8_c_tr03D, U);
    n_CuB_c_01DdU = full(CuB_c, DdU);
    n_CuB_c_01UuU = full(CuB_c, UuU);
    n_CuG_c_01DdU = full(CuG_c, DdU);
    n_CuG_c_01UuU = full(CuG_c, UuU);
    n_CuH_c_01DdU = full(CuH_c, DdU);
    n_CuH_c_01UuU = full(CuH_c, UuU);
    n_CuW_c_01DdU = full(CuW_c, DdU);
    n_CuW_c_01UuU = full(CuW_c, UuU);
    n_Cle_03ex_12EeE = full(Cle_tr03ex, EeE);
    n_Cledq_01ex_23DdDx = fullT(Cledq_tr01ex, DdD);
    n_Cqd1_03dx_12DdD = full(Cqd1_tr03dx, DdD);
    n_Cqd8_03dx_12DdD = full(Cqd8_tr03dx, DdD);
    n_Cquqd1_c_03DdD_12Ux = fullT(Cquqd1_c_tr03DdD, U);
    n_Cquqd1_c_01U_23DdD = full(Cquqd1_c_tr01U, DdD);
    n_Cquqd8_c_03DdD_12Ux = fullT(Cquqd8_c_tr03DdD, U);
    n_Cledq_c_01EeE_23d = full(Cledq_c_tr01EeE, d);
    n_Clequ1_c_01EeE_23U = full(Clequ1_c_tr01EeE, U);
    n_Clq3_01Eex_231 = full1(Clq3_tr01Eex);
    n_Clq3_011_231 = full1(Clq3_tr011);
    n_Ced_01eEx_231 = full1(Ced_tr01eEx);
    n_Ced_011_231 = full1(Ced_tr011);
    n_Ceu_01eEx_231 = full1(Ceu_tr01eEx);
    n_Ceu_011_231 = full1(Ceu_tr011);
    n_Cle_011_23eEx = fullT(Cle_tr011, eE);
    n_Cle_011_231 = full1(Cle_tr011);
    n_Cqe_011_23eEx = fullT(Cqe_tr011, eE);
    n_Cqe_011_231 = full1(Cqe_tr011);
    n_Cqd8_01Ddx_231 = full1(Cqd8_tr01Ddx);
    n_Cqd8_01Uux_231 = full1(Cqd8_tr01Uux);
    n_Cqd8_011_231 = full1(Cqd8_tr011);
    n_Cqu8_01Ddx_231 = full1(Cqu8_tr01Ddx);
    n_Cqu8_01Uux_231 = full1(Cqu8_tr01Uux);
    n_Cqu8_011_231 = full1(Cqu8_tr011);
    n_Cqu8_011_23uUx = fullT(Cqu8_tr011, uU);
    n_Cud8_01uUx_231 = full1(Cud8_tr01uUx);
    n_Cud8_011_231 = full1(Cud8_tr011);
    n_Cqd8_011_23dDx = fullT(Cqd8_tr011, dD);
    n_Cud8_011_23dDx = fullT(Cud8_tr011, dD);
    setslot<1>(CHd_rdD, CHd, dD);
    setslot<1>(CHd_rdU, CHd, dU);
    setslotT<0>(CHd_pDx, CHd, D);
    setslotT<0>(CHd_pDdDx, CHd, DdD);
    setslotT<0>(CHd_pUuDx, CHd, UuD);
    setslotT<0>(CHd_pdDx, CHd, dD);
    setslotT<1>(CHd_T_rdDx, CHd_T, dD);
    setslot<0>(CHd_T_pd, CHd_T, d);
    setslot<0>(CHd_T_pdU, CHd_T, dU);
    setslot<1>(CHe_reE, CHe, eE);
    setslotT<0>(CHe_pEx, CHe, E);
    setslotT<0>(CHe_pEeEx, CHe, EeE);
    setslotT<0>(CHe_peEx, CHe, eE);
    setslot<1>(CHl1_rE, CHl1, E);
    setslot<1>(CHl1_rEeE, CHl1, EeE);
    setslotT<0>(CHl1_pEex, CHl1, Ee);
    setslotT<0>(CHl1_pEeEex, CHl1, EeEe);
    setslotT<1>(CHl1_T_rEex, CHl1_T, Ee);
    setslot<1>(CHl3_rE, CHl3, E);
    setslot<1>(CHl3_rEeE, CHl3, EeE);
    setslotT<0>(CHl3_pEex, CHl3, Ee);
    setslotT<0>(CHl3_pEeEex, CHl3, EeEe);
    setslotT<1>(CHl3_T_rEex, CHl3_T, Ee);
    setslot<1>(CHq1_rD, CHq1, D);
    setslot<1>(CHq1_rDd, CHq1, Dd);
    setslot<1>(CHq1_rDdD, CHq1, DdD);
    setslot<1>(CHq1_rDdU, CHq1, DdU);
    setslot<1>(CHq1_rU, CHq1, U);
    setslot<1>(CHq1_rUu, CHq1, Uu);
    setslot<1>(CHq1_rUuD, CHq1, UuD);
    setslot<1>(CHq1_rUuU, CHq1, UuU);
    setslotT<0>(CHq1_pDdx, CHq1, Dd);
    setslotT<0>(CHq1_pUux, CHq1, Uu);
    setslotT<0>(CHq1_pdx, CHq1, d);
    setslotT<1>(CHq1_T_rdx, CHq1_T, d);
    setslotT<1>(CHq1_T_rux, CHq1_T, u);
    setslot<0>(CHq1_T_pU, CHq1_T, U);
    setslot<1>(CHq3_rD, CHq3, D);
    setslot<1>(CHq3_rDdD, CHq3, DdD);
    setslot<1>(CHq3_rDdU, CHq3, DdU);
    setslot<1>(CHq3_rU, CHq3, U);
    setslot<1>(CHq3_rUuD, CHq3, UuD);
    setslot<1>(CHq3_rUuU, CHq3, UuU);
    setslotT<0>(CHq3_pDdx, CHq3, Dd);
    setslotT<0>(CHq3_pUux, CHq3, Uu);
    setslotT<0>(CHq3_pdx, CHq3, d);
    setslotT<0>(CHq3_pux, CHq3, u);
    setslotT<1>(CHq3_T_rdx, CHq3_T, d);
    setslotT<1>(CHq3_T_rux, CHq3_T, u);
    setslot<0>(CHq3_T_pU, CHq3_T, U);
    setslot<1>(CHu_ruD, CHu, uD);
    setslotT<0>(CHu_pDdUx, CHu, DdU);
    setslotT<0>(CHu_pUx, CHu, U);
    setslotT<0>(CHu_pUuUx, CHu, UuU);
    setslotT<0>(CHu_puUx, CHu, uU);
    setslot<1>(CHu_pUx_ruU, CHu_pUx, uU);
    setslotT<1>(CHu_T_rUx, CHu_T, U);
    setslotT<1>(CHu_T_rdUx, CHu_T, dU);
    setslotT<1>(CHu_T_ruUx, CHu_T, uU);
    setslot<0>(CHu_T_pu, CHu_T, u);
    setslot<1>(CHud_rdD, CHud, dD);
    setslot<1>(CHud_rdU, CHud, dU);
    setslotT<0>(CHud_pDdUx, CHud, DdU);
    setslotT<0>(CHud_pUx, CHud, U);
    setslotT<0>(CHud_pUuUx, CHud, UuU);
    setslotT<0>(CHud_pdUx, CHud, dU);
    setslotT<0>(CHud_puUx, CHud, uU);
    setslotT<1>(CHud_T_ruUx, CHud_T, uU);
    setslot<0>(CHud_T_pd, CHud_T, d);
    setslot<0>(CHud_T_pdDd, CHud_T, dDd);
    setslotT<1>(CHud_c_rDx, CHud_c, D);
    setslot<1>(CHud_c_T_ruU, CHud_c_T, uU);
    setslotT<0>(CHud_c_T_pDx, CHud_c_T, D);
    setslotT<0>(CHud_c_T_pDdDx, CHud_c_T, DdD);
    setslotT<0>(CHud_c_T_pUuDx, CHud_c_T, UuD);
    setslot<1>(CdB_rd, CdB, d);
    setslot<1>(CdB_rdD, CdB, dD);
    setslot<1>(CdB_rdU, CdB, dU);
    setslotT<0>(CdB_pDdx, CdB, Dd);
    setslotT<0>(CdB_pUux, CdB, Uu);
    setslotT<0>(CdB_pdx, CdB, d);
    setslot<1>(CdB_c_T_rD, CdB_c_T, D);
    setslotT<0>(CdB_c_T_pDx, CdB_c_T, D);
    setslotT<0>(CdB_c_T_pUuDx_rD, CdB_c_T_rD, UuD);
    setslot<1>(CdG_rd, CdG, d);
    setslot<1>(CdG_rdD, CdG, dD);
    setslot<1>(CdG_rdU, CdG, dU);
    setslotT<0>(CdG_pDdx, CdG, Dd);
    setslotT<0>(CdG_pUux, CdG, Uu);
    setslotT<0>(CdG_pdx, CdG, d);
    setslot<0>(CdG_T_pd, CdG_T, d);
    setslotT<0>(CdG_c_T_pDx, CdG_c_T, D);
    setslotT<0>(CdH_pDdx, CdH, Dd);
    setslotT<0>(CdH_c_T_pDx, CdH_c_T, D);
    setslot<1>(CdW_rd, CdW, d);
    setslot<1>(CdW_rdD, CdW, dD);
    setslot<1>(CdW_rdU, CdW, dU);
    setslotT<0>(CdW_pDdx, CdW, Dd);
    setslotT<0>(CdW_pUux, CdW, Uu);
    setslotT<0>(CdW_pdx, CdW, d);
    setslotT<0>(CdW_c_T_pDx, CdW_c_T, D);
    setslot<1>(CeB_re, CeB, e);
    setslot<1>(CeB_reE, CeB, eE);
    setslotT<0>(CeB_pEex, CeB, Ee);
    setslotT<0>(CeB_pex, CeB, e);
    setslotT<0>(CeH_pEex, CeH, Ee);
    setslot<1>(CeW_re, CeW, e);
    setslot<1>(CeW_reE, CeW, eE);
    setslotT<0>(CeW_pEex, CeW, Ee);
    setslotT<0>(CeW_pex, CeW, e);
    setslot<1>(CuB_ru, CuB, u);
    setslot<1>(CuB_ruD, CuB, uD);
    setslot<1>(CuB_ruU, CuB, uU);
    setslotT<0>(CuB_pDdx, CuB, Dd);
    setslotT<0>(CuB_pUux, CuB, Uu);
    setslotT<0>(CuB_pux, CuB, u);
    setslotT<1>(CuB_T_rUux, CuB_T, Uu);
    setslot<1>(CuB_c_T_rD, CuB_c_T, D);
    setslotT<0>(CuB_c_T_pDdUx, CuB_c_T, DdU);
    setslotT<0>(CuB_c_T_pUx, CuB_c_T, U);
    setslot<1>(CuG_ru, CuG, u);
    setslot<1>(CuG_ruD, CuG, uD);
    setslot<1>(CuG_ruU, CuG, uU);
    setslotT<0>(CuG_pDdx, CuG, Dd);
    setslotT<0>(CuG_pUux, CuG, Uu);
    setslotT<0>(CuG_pux, CuG, u);
    setslotT<1>(CuG_T_rUux, CuG_T, Uu);
    setslot<0>(CuG_T_pu, CuG_T, u);
    setslot<1>(CuG_c_T_rD, CuG_c_T, D);
    setslotT<0>(CuG_c_T_pUx, CuG_c_T, U);
    setslot<1>(CuH_ruD, CuH, uD);
    setslotT<0>(CuH_pUux, CuH, Uu);
    setslot<1>(CuW_ru, CuW, u);
    setslot<1>(CuW_ruD, CuW, uD);
    setslot<1>(CuW_ruU, CuW, uU);
    setslotT<0>(CuW_pDdx, CuW, Dd);
    setslotT<0>(CuW_pux, CuW, u);
    setslot<1>(CuW_c_T_rU, CuW_c_T, U);
    setslotT<0>(CuW_c_T_pUx, CuW_c_T, U);
    setslotT<0>(CuW_c_T_pDdUx_rU, CuW_c_T_rU, DdU);
    setslot<1>(Cdd_tr121_rd, Cdd_tr121, d);
    setslotT<0>(Cdd_tr121_pDx, Cdd_tr121, D);
    setslotT<1>(Cdd_tr121_T_rDx, Cdd_tr121_T, D);
    setslotT<0>(Cdd_tr231_pDx, Cdd_tr231, D);
    setslotT<0>(Ced_tr231_pEx, Ced_tr231, E);
    setslotT<0>(Cee_tr231_pEx, Cee_tr231, E);
    setslotT<0>(Ceu_tr011_pUx, Ceu_tr011, U);
    setslotT<0>(Ceu_tr231_pEx, Ceu_tr231, E);
    setslotT<0>(Cld_tr011_pDx, Cld_tr011, D);
    setslot<1>(Cld_tr231_rE, Cld_tr231, E);
    setslotT<0>(Cle_tr011_pEx, Cle_tr011, E);
    setslotT<1>(Cle_tr03ex_rEx, Cle_tr03ex, E);
    setslotT<0>(Cle_tr03ex_T_pEx, Cle_tr03ex_T, E);
    setslot<1>(Cle_tr12E_re, Cle_tr12E, e);
    setslot<1>(Cle_tr12E_reE, Cle_tr12E, eE);
    setslotT<0>(Cle_tr12E_pex, Cle_tr12E, e);
    setslot<1>(Cle_tr231_rE, Cle_tr231, E);
    setslot<1>(Cledq_tr01ex_rD, Cledq_tr01ex, D);
    setslotT<0>(Cledq_tr01ex_pDx, Cledq_tr01ex, D);
    setslotT<1>(Cledq_tr01ex_T_ruDx, Cledq_tr01ex_T, uD);
    setslot<0>(Cledq_tr01ex_T_pUu, Cledq_tr01ex_T, Uu);
    setslot<1>(Cledq_tr23Dx_re, Cledq_tr23Dx, e);
    setslot<1>(Cledq_tr23Dx_reE, Cledq_tr23Dx, eE);
    setslotT<0>(Cledq_tr23Dx_pex, Cledq_tr23Dx, e);
    setslot<1>(Clequ1_tr01ex_ru, Clequ1_tr01ex, u);
    setslot<1>(Clequ1_tr01ex_ruD, Clequ1_tr01ex, uD);
    setslot<1>(Clequ1_tr01ex_ruU, Clequ1_tr01ex, uU);
    setslotT<0>(Clequ1_tr01ex_pDdx, Clequ1_tr01ex, Dd);
    setslotT<0>(Clequ1_tr01ex_pux, Clequ1_tr01ex, u);
    setslot<1>(Clequ1_tr23ux_re, Clequ1_tr23ux, e);
    setslotT<0>(Clequ1_tr23ux_pEex, Clequ1_tr23ux, Ee);
    setslotT<0>(Clequ1_tr23ux_pex, Clequ1_tr23ux, e);
    setslotT<0>(Clequ1_c_tr01E_T_pUx, Clequ1_c_tr01E_T, U);
    setslot<1>(Clequ3_tr01ex_ru, Clequ3_tr01ex, u);
    setslot<1>(Clequ3_tr23ux_re, Clequ3_tr23ux, e);
    setslotT<0>(Clequ3_c_tr01E_T_pUx, Clequ3_c_tr01E_T, U);
    setslot<1>(Cll_tr121_rE, Cll_tr121, E);
    setslot<1>(Clq3_tr011_rD, Clq3_tr011, D);
    setslot<1>(Clq3_tr011_rU, Clq3_tr011, U);
    setslot<1>(Clq3_tr231_rE, Clq3_tr231, E);
    setslotT<0>(Clu_tr011_pUx, Clu_tr011, U);
    setslotT<0>(Cqd1_tr011_pDx, Cqd1_tr011, D);
    setslotT<0>(Cqd1_tr01Ddx_pDx, Cqd1_tr01Ddx, D);
    setslot<1>(Cqd1_tr03dx_T_rU, Cqd1_tr03dx_T, U);
    setslotT<0>(Cqd1_tr03dx_T_pDx, Cqd1_tr03dx_T, D);
    setslot<1>(Cqd1_tr12D_rdD, Cqd1_tr12D, dD);
    setslotT<0>(Cqd1_tr12D_pdx, Cqd1_tr12D, d);
    setslot<1>(Cqd1_tr231_rD, Cqd1_tr231, D);
    setslot<1>(Cqd1_tr231_rU, Cqd1_tr231, U);
    setslotT<0>(Cqd8_tr011_pDx, Cqd8_tr011, D);
    setslot<0>(Cqd8_tr011_T_pd, Cqd8_tr011_T, d);
    setslotT<0>(Cqd8_tr03dx_T_pDx, Cqd8_tr03dx_T, D);
    setslotT<0>(Cqd8_tr12D_pdx, Cqd8_tr12D, d);
    setslot<1>(Cqd8_tr231_rD, Cqd8_tr231, D);
    setslot<1>(Cqd8_tr231_rU, Cqd8_tr231, U);
    setslotT<0>(Cqe_tr011_pEx, Cqe_tr011, E);
    setslot<1>(Cqe_tr231_rD, Cqe_tr231, D);
    setslot<1>(Cqq1_tr121_rD, Cqq1_tr121, D);
    setslot<1>(Cqq1_tr121_rU, Cqq1_tr121, U);
    setslotT<0>(Cqq1_tr121_pux_rU, Cqq1_tr121_rU, u);
    setslot<1>(Cqq1_tr12Uu_rD, Cqq1_tr12Uu, D);
    setslot<1>(Cqq1_tr231_rD, Cqq1_tr231, D);
    setslot<1>(Cqq1_tr231_rU, Cqq1_tr231, U);
    setslot<1>(Cqq3_tr121_rD, Cqq3_tr121, D);
    setslot<1>(Cqq3_tr121_rU, Cqq3_tr121, U);
    setslot<1>(Cqq3_tr12Dd_rU, Cqq3_tr12Dd, U);
    setslot<1>(Cqq3_tr12Uu_rD, Cqq3_tr12Uu, D);
    setslot<1>(Cqq3_tr23Ddx_rD, Cqq3_tr23Ddx, D);
    setslotT<0>(Cqu1_tr011_pUx, Cqu1_tr011, U);
    setslotT<1>(Cqu1_tr03ux_rUx, Cqu1_tr03ux, U);
    setslot<1>(Cqu1_tr03ux_T_rD, Cqu1_tr03ux_T, D);
    setslotT<0>(Cqu1_tr03ux_T_pUx, Cqu1_tr03ux_T, U);
    setslot<1>(Cqu1_tr12U_ru, Cqu1_tr12U, u);
    setslot<1>(Cqu1_tr12U_ruD, Cqu1_tr12U, uD);
    setslot<1>(Cqu1_tr12U_ruU, Cqu1_tr12U, uU);
    setslotT<0>(Cqu1_tr12U_pux, Cqu1_tr12U, u);
    setslot<1>(Cqu1_tr231_rD, Cqu1_tr231, D);
    setslotT<0>(Cqu8_tr011_pUx, Cqu8_tr011, U);
    setslot<1>(Cqu8_tr011_pUx_ru, Cqu8_tr011_pUx, u);
    setslotT<1>(Cqu8_tr011_T_rUx, Cqu8_tr011_T, U);
    setslotT<1>(Cqu8_tr03ux_rUx, Cqu8_tr03ux, U);
    setslotT<0>(Cqu8_tr03ux_T_pUx, Cqu8_tr03ux_T, U);
    setslot<1>(Cqu8_tr12U_ruD, Cqu8_tr12U, uD);
    setslot<1>(Cqu8_tr12U_ruU, Cqu8_tr12U, uU);
    setslotT<0>(Cqu8_tr12U_pux, Cqu8_tr12U, u);
    setslot<1>(Cqu8_tr231_rD, Cqu8_tr231, D);
    setslot<1>(Cqu8_tr231_rU, Cqu8_tr231, U);
    setslot<1>(Cquqd1_tr01ux_rd, Cquqd1_tr01ux, d);
    setslot<1>(Cquqd1_tr01ux_rdU, Cquqd1_tr01ux, dU);
    setslotT<0>(Cquqd1_tr01ux_pUux, Cquqd1_tr01ux, Uu);
    setslotT<0>(Cquqd1_tr01ux_pdx, Cquqd1_tr01ux, d);
    setslot<1>(Cquqd1_tr03dx_T_ru, Cquqd1_tr03dx_T, u);
    setslot<1>(Cquqd1_tr03dx_T_ruD, Cquqd1_tr03dx_T, uD);
    setslotT<0>(Cquqd1_tr03dx_T_pDdx, Cquqd1_tr03dx_T, Dd);
    setslotT<0>(Cquqd1_tr03dx_T_pux, Cquqd1_tr03dx_T, u);
    setslot<1>(Cquqd1_tr12u_rd, Cquqd1_tr12u, d);
    setslot<1>(Cquqd1_tr12u_rdU, Cquqd1_tr12u, dU);
    setslotT<0>(Cquqd1_tr12u_pUux, Cquqd1_tr12u, Uu);
    setslotT<0>(Cquqd1_tr12u_pdx, Cquqd1_tr12u, d);
    setslot<1>(Cquqd1_tr23dx_ru, Cquqd1_tr23dx, u);
    setslot<1>(Cquqd1_tr23dx_ruD, Cquqd1_tr23dx, uD);
    setslotT<0>(Cquqd1_tr23dx_pDdx, Cquqd1_tr23dx, Dd);
    setslotT<0>(Cquqd1_tr23dx_pux, Cquqd1_tr23dx, u);
    setslotT<0>(Cquqd1_c_tr01U_T_pDx, Cquqd1_c_tr01U_T, D);
    setslot<1>(Cquqd1_c_tr03D_rD, Cquqd1_c_tr03D, D);
    setslotT<0>(Cquqd1_c_tr03D_pUx, Cquqd1_c_tr03D, U);
    setslotT<0>(Cquqd1_c_tr12Ux_T_pDx, Cquqd1_c_tr12Ux_T, D);
    setslot<1>(Cquqd1_c_tr23D_T_rD, Cquqd1_c_tr23D_T, D);
    setslotT<0>(Cquqd1_c_tr23D_T_pUx, Cquqd1_c_tr23D_T, U);
    setslot<1>(Cquqd8_tr01ux_rd, Cquqd8_tr01ux, d);
    setslot<1>(Cquqd8_tr03dx_T_ru, Cquqd8_tr03dx_T, u);
    setslot<1>(Cquqd8_tr03dx_T_ruD, Cquqd8_tr03dx_T, uD);
    setslotT<0>(Cquqd8_tr03dx_T_pDdx, Cquqd8_tr03dx_T, Dd);
    setslotT<0>(Cquqd8_tr03dx_T_pux, Cquqd8_tr03dx_T, u);
    setslot<1>(Cquqd8_tr12u_rd, Cquqd8_tr12u, d);
    setslot<1>(Cquqd8_tr12u_rdU, Cquqd8_tr12u, dU);
    setslotT<0>(Cquqd8_tr12u_pUux, Cquqd8_tr12u, Uu);
    setslotT<0>(Cquqd8_tr12u_pdx, Cquqd8_tr12u, d);
    setslot<1>(Cquqd8_tr23dx_ru, Cquqd8_tr23dx, u);
    setslotT<0>(Cquqd8_c_tr03D_pUx, Cquqd8_c_tr03D, U);
    setslot<1>(Cquqd8_c_tr12Ux_T_rD, Cquqd8_c_tr12Ux_T, D);
    setslotT<0>(Cud1_tr011_pDx, Cud1_tr011, D);
    setslotT<0>(Cud1_tr03dUx_T_pDx, Cud1_tr03dUx_T, D);
    setslotT<0>(Cud1_tr12uD_pUx, Cud1_tr12uD, U);
    setslotT<0>(Cud1_tr231_pUx, Cud1_tr231, U);
    setslotT<0>(Cud8_tr011_pDx, Cud8_tr011, D);
    setslotT<0>(Cud8_tr03dUx_T_pDx, Cud8_tr03dUx_T, D);
    setslotT<0>(Cud8_tr12uD_pUx, Cud8_tr12uD, U);
    setslotT<0>(Cud8_tr231_pUx, Cud8_tr231, U);
    setslotT<0>(Cuu_tr121_pUx, Cuu_tr121, U);
    setslot<1>(Cuu_tr121_pUx_ru, Cuu_tr121_pUx, u);
    setslotT<1>(Cuu_tr121_T_rUx, Cuu_tr121_T, U);
    setslotT<0>(Cuu_tr231_pUx, Cuu_tr231, U);
    setslot<3>(Cdd_tdU, Cdd, dU);
    setslot<1>(Cdd_rd, Cdd, d);
    setslot<1>(Cdd_rdD, Cdd, dD);
    setslot<1>(Cdd_rdU, Cdd, dU);
    setslotT<0>(Cdd_pdDx, Cdd, dD);
    setslotT<2>(Cdd_sDx_tdU, Cdd_tdU, D);
    setslotT<0>(Cdd_pDx_rd, Cdd_rd, D);
    setslotT<0>(Cdd_pDx_rdD, Cdd_rdD, D);
    setslotT<0>(Cdd_puDx_tdU, Cdd_tdU, uD);
    setslotT<0>(Cdd_pDx_sDx_tdU, Cdd_sDx_tdU, D);
    setslot<3>(Ced_td, Ced, d);
    setslot<3>(Ced_tdU, Ced, dU);
    setslotT<0>(Ced_pEx, Ced, E);
    setslotT<0>(Ced_pEeEx, Ced, EeE);
    setslotT<0>(Ced_peEx, Ced, eE);
    setslotT<2>(Ced_sDx_td, Ced_td, D);
    setslot<3>(Ced_pEx_td, Ced_pEx, d);
    setslot<1>(Ced_re_sDx_td, Ced_sDx_td, e);
    setslotT<0>(Ced_pEx_re_sDx_td, Ced_re_sDx_td, E);
    setslot<1>(Cee_re, Cee, e);
    setslotT<0>(Cee_pEx_re, Cee_re, E);
    setslotT<2>(Ceu_sUx, Ceu, U);
    setslotT<0>(Ceu_pEx, Ceu, E);
    setslotT<0>(Ceu_peEx, Ceu, eE);
    setslotT<2>(Ceu_pEx_sUx, Ceu_pEx, U);
    setslotT<0>(Ceu_pEeEx_sUx, Ceu_sUx, EeE);
    setslot<3>(Cld_td, Cld, d);
    setslot<3>(Cld_tdU, Cld, dU);
    setslot<1>(Cld_rE, Cld, E);
    setslotT<0>(Cld_pEex, Cld, Ee);
    setslotT<2>(Cld_sDx_td, Cld_td, D);
    setslotT<2>(Cld_rE_sdDx, Cld_rE, dD);
    setslot<3>(Cle_te, Cle, e);
    setslotT<2>(Cle_seEx, Cle, eE);
    setslotT<0>(Cle_pex, Cle, e);
    setslotT<0>(Cle_peEex, Cle, eEe);
    setslotT<2>(Cle_sEx_te, Cle_te, E);
    setslot<1>(Cle_rE_sEx_te, Cle_sEx_te, E);
    setslot<3>(Cledq_tU, Cledq, U);
    setslotT<2>(Cledq_sDx, Cledq, D);
    setslotT<2>(Cledq_sdDx, Cledq, dD);
    setslot<1>(Cledq_reE, Cledq, eE);
    setslotT<0>(Cledq_pEex, Cledq, Ee);
    setslot<3>(Cledq_sDx_tU, Cledq_sDx, U);
    setslotT<2>(Cledq_suDx_tU, Cledq_tU, uD);
    setslot<2>(Cledq_c_sd, Cledq_c, d);
    setslot<3>(Clequ1_tu, Clequ1, u);
    setslot<3>(Clequ1_tuU, Clequ1, uU);
    setslot<1>(Clequ1_reE, Clequ1, eE);
    setslotT<0>(Clequ1_pEex, Clequ1, Ee);
    setslotT<0>(Clequ1_pex, Clequ1, e);
    setslot<3>(Clequ3_tu, Clequ3, u);
    setslot<3>(Clequ3_tuU, Clequ3, uU);
    setslot<1>(Clequ3_reE, Clequ3, eE);
    setslotT<0>(Clequ3_pEex, Clequ3, Ee);
    setslot<2>(Clequ3_c_sU, Clequ3_c, U);
    setslotT<2>(Cll_sex, Cll, e);
    setslotT<0>(Cll_pEex, Cll, Ee);
    setslot<3>(Cll_sex_tE, Cll_sex, E);
    setslot<3>(Clq1_tDd, Clq1, Dd);
    setslot<3>(Clq1_tU, Clq1, U);
    setslot<3>(Clq1_tUu, Clq1, Uu);
    setslot<1>(Clq1_rE, Clq1, E);
    setslot<1>(Clq1_rEeE, Clq1, EeE);
    setslotT<0>(Clq1_pEex, Clq1, Ee);
    setslot<3>(Clq1_rE_tU, Clq1_rE, U);
    setslot<1>(Clq3_rE, Clq3, E);
    setslot<1>(Clq3_rEeE, Clq3, EeE);
    setslotT<0>(Clq3_pEex, Clq3, Ee);
    setslotT<2>(Clq3_rE_sDdx, Clq3_rE, Dd);
    setslot<3>(Clu_tu, Clu, u);
    setslotT<2>(Clu_sUx, Clu, U);
    setslotT<2>(Clu_sdUx, Clu, dU);
    setslotT<2>(Clu_suUx, Clu, uU);
    setslot<1>(Clu_rE, Clu, E);
    setslot<3>(Clu_sUx_tu, Clu_sUx, u);
    setslotT<2>(Clu_rE_sUx, Clu_rE, U);
    setslot<1>(Clu_rEeE_sUx, Clu_sUx, EeE);
    setslot<3>(Cqd1_tdD, Cqd1, dD);
    setslotT<2>(Cqd1_sDx, Cqd1, D);
    setslotT<2>(Cqd1_sDdDx, Cqd1, DdD);
    setslotT<2>(Cqd1_sUuDx, Cqd1, UuD);
    setslotT<2>(Cqd1_sdDx, Cqd1, dD);
    setslot<1>(Cqd1_rD, Cqd1, D);
    setslot<1>(Cqd1_rU, Cqd1, U);
    setslot<3>(Cqd1_sDx_td, Cqd1_sDx, d);
    setslot<3>(Cqd1_sDx_tdU, Cqd1_sDx, dU);
    setslotT<2>(Cqd1_rU_sDx, Cqd1_rU, D);
    setslot<1>(Cqd1_rUu_sDx, Cqd1_sDx, Uu);
    setslotT<0>(Cqd1_pDdx_rD, Cqd1_rD, Dd);
    setslot<3>(Cqd8_tdD, Cqd8, dD);
    setslot<3>(Cqd8_tdU, Cqd8, dU);
    setslotT<2>(Cqd8_sDx, Cqd8, D);
    setslotT<2>(Cqd8_sDdDx, Cqd8, DdD);
    setslotT<2>(Cqd8_sUuDx, Cqd8, UuD);
    setslotT<2>(Cqd8_sdDx, Cqd8, dD);
    setslot<1>(Cqd8_rU, Cqd8, U);
    setslotT<0>(Cqd8_pDdx, Cqd8, Dd);
    setslotT<0>(Cqd8_pUux, Cqd8, Uu);
    setslotT<0>(Cqd8_pdDdx, Cqd8, dDd);
    setslot<3>(Cqd8_sDx_td, Cqd8_sDx, d);
    setslot<3>(Cqd8_sDx_tdU, Cqd8_sDx, dU);
    setslotT<2>(Cqd8_rU_sDx, Cqd8_rU, D);
    setslot<1>(Cqd8_rUu_sDx, Cqd8_sDx, Uu);
    setslotT<2>(Cqd8_pDdx_sDx, Cqd8_pDdx, D);
    setslot<1>(Cqd8_pDdx_rD, Cqd8_pDdx, D);
    setslot<1>(Cqd8_pDdx_rDd, Cqd8_pDdx, Dd);
    setslotT<2>(Cqd8_pUux_sDx, Cqd8_pUux, D);
    setslotT<0>(Cqd8_pdx_sdDx, Cqd8_sdDx, d);
    setslot<1>(Cqd8_rD_sDx_td, Cqd8_sDx_td, D);
    setslot<3>(Cqe_te, Cqe, e);
    setslot<3>(Cqe_teE, Cqe, eE);
    setslotT<2>(Cqe_sEeEx, Cqe, EeE);
    setslotT<0>(Cqe_pDdx, Cqe, Dd);
    setslotT<0>(Cqe_pUux, Cqe, Uu);
    setslotT<0>(Cqe_pdx, Cqe, d);
    setslotT<0>(Cqe_pux, Cqe, u);
    setslotT<2>(Cqe_sEx_te, Cqe_te, E);
    setslot<1>(Cqe_rU_sEeEx, Cqe_sEeEx, U);
    setslot<1>(Cqe_rD_sEx_te, Cqe_sEx_te, D);
    setslot<3>(Cqq1_tD, Cqq1, D);
    setslot<3>(Cqq1_tU, Cqq1, U);
    setslot<3>(Cqq1_tUu, Cqq1, Uu);
    setslotT<2>(Cqq1_sDdx, Cqq1, Dd);
    setslotT<2>(Cqq1_sUux, Cqq1, Uu);
    setslot<1>(Cqq1_rD, Cqq1, D);
    setslot<1>(Cqq1_rDdD, Cqq1, DdD);
    setslot<1>(Cqq1_rU, Cqq1, U);
    setslotT<0>(Cqq1_pDdx, Cqq1, Dd);
    setslotT<0>(Cqq1_pUux, Cqq1, Uu);
    setslotT<2>(Cqq1_sdx_tD, Cqq1_tD, d);
    setslotT<2>(Cqq1_sdx_tU, Cqq1_tU, d);
    setslotT<2>(Cqq1_sux_tU, Cqq1_tU, u);
    setslot<3>(Cqq1_pDdx_tDd, Cqq1_pDdx, Dd);
    setslot<1>(Cqq1_rD_sdx_tU, Cqq1_sdx_tU, D);
    setslotT<0>(Cqq1_pux_rD_sdx_tU, Cqq1_rD_sdx_tU, u);
    setslot<3>(Cqq3_tD, Cqq3, D);
    setslot<3>(Cqq3_tU, Cqq3, U);
    setslot<3>(Cqq3_tUu, Cqq3, Uu);
    setslotT<2>(Cqq3_sDdx, Cqq3, Dd);
    setslotT<2>(Cqq3_sUux, Cqq3, Uu);
    setslotT<2>(Cqq3_sux, Cqq3, u);
    setslot<1>(Cqq3_rD, Cqq3, D);
    setslot<1>(Cqq3_rDdD, Cqq3, DdD);
    setslotT<0>(Cqq3_pDdx, Cqq3, Dd);
    setslotT<2>(Cqq3_sdx_tD, Cqq3_tD, d);
    setslotT<2>(Cqq3_sdx_tU, Cqq3_tU, d);
    setslot<3>(Cqq3_sux_tU, Cqq3_sux, U);
    setslot<1>(Cqq3_pDdx_rU, Cqq3_pDdx, U);
    setslotT<0>(Cqq3_pUux_rD, Cqq3_rD, Uu);
    setslot<1>(Cqq3_rD_sdx_tU, Cqq3_sdx_tU, D);
    setslotT<0>(Cqq3_pux_rD_sdx_tU, Cqq3_rD_sdx_tU, u);
    setslotT<2>(Cqu1_sDdUx, Cqu1, DdU);
    setslotT<2>(Cqu1_sUx, Cqu1, U);
    setslotT<2>(Cqu1_sUuUx, Cqu1, UuU);
    setslotT<2>(Cqu1_suUx, Cqu1, uU);
    setslot<1>(Cqu1_rD, Cqu1, D);
    setslot<1>(Cqu1_rU, Cqu1, U);
    setslotT<0>(Cqu1_pDdx, Cqu1, Dd);
    setslotT<0>(Cqu1_pUux, Cqu1, Uu);
    setslot<3>(Cqu1_sUx_tu, Cqu1_sUx, u);
    setslot<3>(Cqu1_sUx_tuD, Cqu1_sUx, uD);
    setslot<3>(Cqu1_sUx_tuU, Cqu1_sUx, uU);
    setslot<3>(Cqu8_tuD, Cqu8, uD);
    setslotT<2>(Cqu8_sDdUx, Cqu8, DdU);
    setslotT<2>(Cqu8_sUx, Cqu8, U);
    setslotT<2>(Cqu8_sUuUx, Cqu8, UuU);
    setslotT<2>(Cqu8_suUx, Cqu8, uU);
    setslot<1>(Cqu8_rD, Cqu8, D);
    setslot<1>(Cqu8_rU, Cqu8, U);
    setslotT<0>(Cqu8_pDdx, Cqu8, Dd);
    setslotT<0>(Cqu8_pUux, Cqu8, Uu);
    setslot<3>(Cqu8_sUx_tu, Cqu8_sUx, u);
    setslot<3>(Cqu8_sUx_tuD, Cqu8_sUx, uD);
    setslot<3>(Cqu8_sUx_tuU, Cqu8_sUx, uU);
    setslotT<2>(Cqu8_sdUx_tuD, Cqu8_tuD, dU);
    setslotT<2>(Cqu8_pDdx_sUx, Cqu8_pDdx, U);
    setslotT<2>(Cqu8_pUux_sUx, Cqu8_pUux, U);
    setslot<1>(Cqu8_rU_sUx_tu, Cqu8_sUx_tu, U);
    setslot<3>(Cquqd1_td, Cquqd1, d);
    setslot<3>(Cquqd1_tdD, Cquqd1, dD);
    setslot<3>(Cquqd1_tdU, Cquqd1, dU);
    setslotT<2>(Cquqd1_sDdx, Cquqd1, Dd);
    setslotT<2>(Cquqd1_sUux, Cquqd1, Uu);
    setslotT<2>(Cquqd1_sdx, Cquqd1, d);
    setslotT<2>(Cquqd1_sux, Cquqd1, u);
    setslot<1>(Cquqd1_ru, Cquqd1, u);
    setslot<1>(Cquqd1_ruU, Cquqd1, uU);
    setslot<1>(Cquqd1_ruUu, Cquqd1, uUu);
    setslotT<0>(Cquqd1_pDdx, Cquqd1, Dd);
    setslotT<0>(Cquqd1_pUux, Cquqd1, Uu);
    setslotT<0>(Cquqd1_pdx, Cquqd1, d);
    setslot<3>(Cquqd1_sux_tdU, Cquqd1_sux, dU);
    setslot<3>(Cquqd1_ru_tdU, Cquqd1_ru, dU);
    setslot<1>(Cquqd1_ruD_tdU, Cquqd1_tdU, uD);
    setslot<1>(Cquqd1_ruD_sdx, Cquqd1_sdx, uD);
    setslotT<3>(Cquqd1_c_tDx, Cquqd1_c, D);
    setslot<0>(Cquqd1_c_pU, Cquqd1_c, U);
    setslot<2>(Cquqd1_c_sU_tDx, Cquqd1_c_tDx, U);
    setslotT<1>(Cquqd1_c_rUx_sU_tDx, Cquqd1_c_sU_tDx, U);
    setslot<0>(Cquqd1_c_pD_rUx_sU_tDx, Cquqd1_c_rUx_sU_tDx, D);
    setslot<3>(Cquqd8_td, Cquqd8, d);
    setslot<3>(Cquqd8_tdD, Cquqd8, dD);
    setslot<3>(Cquqd8_tdDd, Cquqd8, dDd);
    setslot<3>(Cquqd8_tdU, Cquqd8, dU);
    setslot<3>(Cquqd8_tdUu, Cquqd8, dUu);
    setslotT<2>(Cquqd8_sDdx, Cquqd8, Dd);
    setslotT<2>(Cquqd8_sUux, Cquqd8, Uu);
    setslotT<2>(Cquqd8_sdx, Cquqd8, d);
    setslotT<2>(Cquqd8_sux, Cquqd8, u);
    setslot<1>(Cquqd8_ru, Cquqd8, u);
    setslot<1>(Cquqd8_ruDd, Cquqd8, uDd);
    setslot<1>(Cquqd8_ruU, Cquqd8, uU);
    setslot<1>(Cquqd8_ruUu, Cquqd8, uUu);
    setslotT<0>(Cquqd8_pDdx, Cquqd8, Dd);
    setslotT<0>(Cquqd8_pUux, Cquqd8, Uu);
    setslotT<0>(Cquqd8_pux, Cquqd8, u);
    setslot<3>(Cquqd8_sux_tdU, Cquqd8_sux, dU);
    setslot<3>(Cquqd8_ru_tdU, Cquqd8_ru, dU);
    setslot<1>(Cquqd8_ruD_td, Cquqd8_td, uD);
    setslot<1>(Cquqd8_ruD_tdU, Cquqd8_tdU, uD);
    setslot<1>(Cquqd8_ruD_sdx, Cquqd8_sdx, uD);
    setslotT<0>(Cquqd8_pux_ru_tdU, Cquqd8_ru_tdU, u);
    setslotT<3>(Cquqd8_c_tDx, Cquqd8_c, D);
    setslot<2>(Cquqd8_c_sD_tDx, Cquqd8_c_tDx, D);
    setslot<2>(Cquqd8_c_sU_tDx, Cquqd8_c_tDx, U);
    setslotT<1>(Cquqd8_c_rUx_sD_tDx, Cquqd8_c_sD_tDx, U);
    setslotT<1>(Cquqd8_c_rUx_sU_tDx, Cquqd8_c_sU_tDx, U);
    setslot<0>(Cquqd8_c_pD_rUx_sU_tDx, Cquqd8_c_rUx_sU_tDx, D);
    setslot<0>(Cquqd8_c_pU_rUx_sD_tDx, Cquqd8_c_rUx_sD_tDx, U);
    setslotT<2>(Cud1_sDx, Cud1, D);
    setslotT<2>(Cud1_sdDx, Cud1, dD);
    setslotT<0>(Cud1_pDdUx, Cud1, DdU);
    setslotT<0>(Cud1_pUx, Cud1, U);
    setslotT<0>(Cud1_pUuUx, Cud1, UuU);
    setslotT<0>(Cud1_pdUx, Cud1, dU);
    setslotT<2>(Cud1_pUx_sDx, Cud1_pUx, D);
    setslotT<2>(Cud1_pdUx_suDx, Cud1_pdUx, uD);
    setslot<3>(Cud8_tdD, Cud8, dD);
    setslotT<2>(Cud8_sDx, Cud8, D);
    setslotT<2>(Cud8_sdDx, Cud8, dD);
    setslotT<2>(Cud8_suDx, Cud8, uD);
    setslot<1>(Cud8_ruD, Cud8, uD);
    setslotT<0>(Cud8_pUx, Cud8, U);
    setslotT<2>(Cud8_pUx_sDx, Cud8_pUx, D);
    setslotT<0>(Cud8_pdUx_suDx, Cud8_suDx, dU);
    setslotT<0>(Cud8_pdUx_ruD, Cud8_ruD, dU);
    setslotT<2>(Cuu_sUx, Cuu, U);
    setslotT<2>(Cuu_sdUx, Cuu, dU);
    setslot<1>(Cuu_ru, Cuu, u);
    setslot<1>(Cuu_ruU, Cuu, uU);
    setslotT<0>(Cuu_puUx, Cuu, uU);
    setslot<1>(Cuu_ruD_sUx, Cuu_sUx, uD);
    setslot<1>(Cuu_ruD_sdUx, Cuu_sdUx, uD);
    setslotT<0>(Cuu_pUx_ru, Cuu_ru, U);
    setslotT<0>(Cuu_pUx_ruU, Cuu_ruU, U);
    setslotT<0>(Cuu_pUx_ruD_sUx, Cuu_ruD_sUx, U);
}
void beta_g2(double *f)
{
    const double g1_2 = c.g1_2, g2_3 = c.g2_3, g2_5 = c.g2_5, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[ig2].comp[0].re] = 2.*(3./4.*g1_2*g2_3 + 6.*g2_3*g3_2 - 3./4.*g2_3*tr_dD - 1./4.*g2_3*tr_eE - 3./4.*g2_3*tr_uU + 35./12.*g2_5);
}
void beta_g1(double *f)
{
    const double g1_3 = c.g1_3, g1_5 = c.g1_5, g2_2 = c.g2_2, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[ig1].comp[0].re] = 2.*(9./4.*g1_3*g2_2 + 22./3.*g1_3*g3_2 - 5./12.*g1_3*tr_dD - 5./4.*g1_3*tr_eE - 17./12.*g1_3*tr_uU + 199./36.*g1_5);
}
void beta_g3(double *f)
{
    const double g1_2 = c.g1_2, g2_2 = c.g2_2, g3_3 = c.g3_3, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_uU = c.tr_uU;
    f[layout().C[ig3].comp[0].re] = 2.*(11./12.*g1_2*g3_3 + 9./4.*g2_2*g3_3 - g3_3*tr_dD - g3_3*tr_uU - 13.*g3_5);
}
void beta_lambda(double *f)
{
    const double g1_2 = c.g1_2, g1_4 = c.g1_4, g1_6 = c.g1_6, g2_2 = c.g2_2, g2_4 = c.g2_4, g2_6 = c.g2_6, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, lambda_3 = c.lambda_3, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dDdDdD = c.tr_dDdDdD, tr_dDdUuD = c.tr_dDdUuD, tr_dUuD = c.tr_dUuD, tr_dUuUuD = c.tr_dUuUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_eEeEeE = c.tr_eEeEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, tr_uUuUuU = c.tr_uUuUuU;
    f[layout().C[ilambda].comp[0].re] = 2.*(9./4.*g1_2*g2_2*tr_dD + 11./4.*g1_2*g2_2*tr_eE + 21./4.*g1_2*g2_2*tr_uU + 39./8.*g1_2*g2_2*lambda - 289./96.*g1_2*g2_4 + 25./12.*g1_2*lambda*tr_dD + 25./4.*g1_2*lambda*tr_eE + 85./12.*g1_2*lambda*tr_uU + 18.*g1_2*lambda_2 + 2./3.*g1_2*tr_dDdD - 2.*g1_2*tr_eEeE - 4./3.*g1_2*tr_uUuU - 559./96.*g1_4*g2_2 + 629./48.*g1_4*lambda + 5./8.*g1_4*tr_dD - 25./8.*g1_4*tr_eE - 19./8.*g1_4*tr_uU - 379./96.*g1_6 + 45./4.*g2_2*lambda*tr_dD + 15./4.*g2_2*lambda*tr_eE + 45./4.*g2_2*lambda*tr_uU + 54.*g2_2*lambda_2 - 73./16.*g2_4*lambda - 9./8.*g2_4*tr_dD - 3./8.*g2_4*tr_eE - 9./8.*g2_4*tr_uU + 305./32.*g2_6 + 40.*g3_2*lambda*tr_dD + 40.*g3_2*lambda*tr_uU - 16.*g3_2*tr_dDdD - 16.*g3_2*tr_uUuU - 3./2.*lambda*tr_dDdD - 21.*lambda*tr_dUuD - 1./2.*lambda*tr_eEeE - 3./2.*lambda*tr_uUuU - 72.*lambda_2*tr_dD - 24.*lambda_2*tr_eE - 72.*lambda_2*tr_uU - 156.*lambda_3 + 15.*tr_dDdDdD - 3.*tr_dDdUuD - 3.*tr_dUuUuD + 5.*tr_eEeEeE + 15.*tr_uUuUuU);
}
void beta_mh2(double *f)
{
    const double g1_2 = c.g1_2, g1_4 = c.g1_4, g2_2 = c.g2_2, g2_4 = c.g2_4, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, mh2 = c.mh2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[imh2].comp[0].re] = 2.*(15./16.*g1_2*g2_2*mh2 + 12.*g1_2*lambda*mh2 + 25./24.*g1_2*mh2*tr_dD + 25./8.*g1_2*mh2*tr_eE + 85./24.*g1_2*mh2*tr_uU + 557./96.*g1_4*mh2 + 36.*g2_2*lambda*mh2 + 45./8.*g2_2*mh2*tr_dD + 15./8.*g2_2*mh2*tr_eE + 45./8.*g2_2*mh2*tr_uU - 145./32.*g2_4*mh2 + 20.*g3_2*mh2*tr_dD + 20.*g3_2*mh2*tr_uU - 36.*lambda*mh2*tr_dD - 12.*lambda*mh2*tr_eE - 36.*lambda*mh2*tr_uU - 30.*lambda_2*mh2 - 27./4.*mh2*tr_dDdD - 21./2.*mh2*tr_dUuD - 9./4.*mh2*tr_eEeE - 27./4.*mh2*tr_uUuU);
}
void beta_Yu(double *f)
{
    const double g1_2 = c.g1_2, g1_4 = c.g1_4, g2_2 = c.g2_2, g2_4 = c.g2_4, g3_2 = c.g3_2, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a;
    zero(a);
    addz(a, -3./4.*g1_2*g2_2 + 19./9.*g1_2*g3_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 1187./216.*g1_4 + 9.*g2_2*g3_2 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 108.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU, 0., u);
    addz(a, -43./48.*g1_2 + 9./16.*g2_2 - 16.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU, 0., uDd);
    addz(a, 11./4., 0., uDdDd);
    addz(a, -1./4., 0., uDdUu);
    addz(a, 223./48.*g1_2 + 135./16.*g2_2 + 16.*g3_2 - 12.*lambda - 27./4.*tr_dD - 9./4.*tr_eE - 27./4.*tr_uU, 0., uUu);
    addz(a, -1., 0., uUuDd);
    addz(a, 3./2., 0., uUuUu);
    store(f, iYu, a);
}
void beta_Yd(double *f)
{
    const double g1_2 = c.g1_2, g1_4 = c.g1_4, g2_2 = c.g2_2, g2_4 = c.g2_4, g3_2 = c.g3_2, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a;
    zero(a);
    addz(a, -9./4.*g1_2*g2_2 + 31./9.*g1_2*g3_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU - 127./216.*g1_4 + 9.*g2_2*g3_2 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 108.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU, 0., d);
    addz(a, 187./48.*g1_2 + 135./16.*g2_2 + 16.*g3_2 - 12.*lambda - 27./4.*tr_dD - 9./4.*tr_eE - 27./4.*tr_uU, 0., dDd);
    addz(a, 3./2., 0., dDdDd);
    addz(a, -1., 0., dDdUu);
    addz(a, -79./48.*g1_2 + 9./16.*g2_2 - 16.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU, 0., dUu);
    addz(a, -1./4., 0., dUuDd);
    addz(a, 11./4., 0., dUuUu);
    store(f, iYd, a);
}
void beta_Ye(double *f)
{
    const double g1_2 = c.g1_2, g1_4 = c.g1_4, g2_2 = c.g2_2, g2_4 = c.g2_4, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a;
    zero(a);
    addz(a, 9./4.*g1_2*g2_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 457./24.*g1_4 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU, 0., e);
    addz(a, 129./16.*g1_2 + 135./16.*g2_2 - 12.*lambda - 27./4.*tr_dD - 9./4.*tr_eE - 27./4.*tr_uU, 0., eEe);
    addz(a, 3./2., 0., eEeEe);
    store(f, iYe, a);
}
void beta_g2_dim6(double *f)
{
    const double CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, mh2 = c.mh2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[ig2].comp[0].re] += 2.*((-4.*g1_2*g2*mh2 + 12.*g2*mh2*tr_dD + 4.*g2*mh2*tr_eE + 12.*g2*mh2*tr_uU - 11.*g2_3*mh2)*CHW + 1./2.*g1*g2_2*mh2*CHWB + 57./2.*g2_4*mh2*CW + 3.*g2_2*mh2*n_CdW_01dx.r + g2_2*mh2*n_CeW_01ex.r + 3.*g2_2*mh2*n_CuW_01ux.r);
}
void beta_g1_dim6(double *f)
{
    const double CHB = c.CHB, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, mh2 = c.mh2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[ig1].comp[0].re] += 2.*((-12.*g1*g2_2*mh2 + 12.*g1*mh2*tr_dD + 4.*g1*mh2*tr_eE + 12.*g1*mh2*tr_uU - 3.*g1_3*mh2)*CHB + 3./2.*g1_2*g2*mh2*CHWB - g1_2*mh2*n_CdB_01dx.r - 3.*g1_2*mh2*n_CeB_01ex.r + 5.*g1_2*mh2*n_CuB_01ux.r);
}
void beta_g3_dim6(double *f)
{
    const double CHG = c.CHG, g1_2 = c.g1_2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, mh2 = c.mh2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[ig3].comp[0].re] += 2.*((-4.*g1_2*g3*mh2 - 12.*g2_2*g3*mh2 + 12.*g3*mh2*tr_dD + 4.*g3*mh2*tr_eE + 12.*g3*mh2*tr_uU)*CHG + 2.*g3_2*mh2*n_CdG_01dx.r + 2.*g3_2*mh2*n_CuG_01ux.r);
}
void beta_lambda_dim6(double *f)
{
    const double CH = c.CH, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, mh2 = c.mh2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[ilambda].comp[0].re] += 2.*((12.*g1_2*mh2 + 36.*g2_2*mh2 - 120.*lambda*mh2 - 36.*mh2*tr_dD - 12.*mh2*tr_eE - 36.*mh2*tr_uU)*CH + (-163./24.*g1_2*g2_2*mh2 - 21.*g1_2*lambda*mh2 - 25./12.*g1_2*mh2*tr_dD - 25./4.*g1_2*mh2*tr_eE - 85./12.*g1_2*mh2*tr_uU - 683./24.*g1_4*mh2)*CHB + (-5209./864.*g1_2*g2_2*mh2 + 9./4.*g1_2*lambda*mh2 - 9./4.*g1_2*mh2*tr_dD - 3./4.*g1_2*mh2*tr_eE - 9./4.*g1_2*mh2*tr_uU - 1283./192.*g1_4*mh2 + 159./4.*g2_2*lambda*mh2 + 9./2.*g2_2*mh2*tr_dD + 3./2.*g2_2*mh2*tr_eE + 9./2.*g2_2*mh2*tr_uU + 241./192.*g2_4*mh2 - 45.*lambda*mh2*tr_dD - 15.*lambda*mh2*tr_eE - 45.*lambda*mh2*tr_uU - 141.*lambda_2*mh2 - 15.*mh2*tr_dUuD)*CHD + (-40.*g3_2*mh2*tr_dD - 40.*g3_2*mh2*tr_uU)*CHG + (-65./8.*g1_2*g2_2*mh2 - 87.*g2_2*lambda*mh2 - 45./4.*g2_2*mh2*tr_dD - 15./4.*g2_2*mh2*tr_eE - 45./4.*g2_2*mh2*tr_uU + 401./24.*g2_4*mh2)*CHW + (23.*g1*g2*lambda*mh2 + 55./4.*g1*g2*mh2*tr_dD + 41./4.*g1*g2*mh2*tr_eE + 89./4.*g1*g2*mh2*tr_uU - 15.*g1*g2_3*mh2 - 557./12.*g1_3*g2*mh2)*CHWB + (-859./216.*g1_2*g2_2*mh2 - 33.*g1_2*lambda*mh2 - 217./48.*g1_4*mh2 - 365./3.*g2_2*lambda*mh2 - 19./2.*g2_2*mh2*tr_dD - 19./6.*g2_2*mh2*tr_eE - 19./2.*g2_2*mh2*tr_uU + 107./48.*g2_4*mh2 + 120.*lambda*mh2*tr_dD + 40.*lambda*mh2*tr_eE + 120.*lambda*mh2*tr_uU + 548.*lambda_2*mh2 + 9./4.*mh2*tr_dDdD + 33./2.*mh2*tr_dUuD + 3./4.*mh2*tr_eEeE + 9./4.*mh2*tr_uUuU)*CHbox + (-21./8.*g1_2*g2_3*mh2 - 27.*g2_3*lambda*mh2 + 9.*g2_3*mh2*tr_dD + 3.*g2_3*mh2*tr_eE + 9.*g2_3*mh2*tr_uU + 125./24.*g2_5*mh2)*CW + (-5./4.*g1_2*mh2 + 23./12.*g2_2*mh2 + 4.*lambda*mh2)*n_CHd_01dDx.r - 12.*mh2*n_CHd_01dDdDx.r + 3./2.*mh2*n_CHd_01dUuDx.r + (23./27.*g1_2*g2_2*mh2 + 4./3.*g1_2*lambda*mh2 + 5./6.*g1_4*mh2)*n_CHd_011.r + (21./4.*g1_2*mh2 + 23./36.*g2_2*mh2 + 4./3.*lambda*mh2)*n_CHe_01eEx.r - 4.*mh2*n_CHe_01eEeEx.r + (23./27.*g1_2*g2_2*mh2 + 4./3.*g1_2*lambda*mh2 + 5./6.*g1_4*mh2)*n_CHe_011.r + (15./2.*g1_2*mh2 + 17./18.*g2_2*mh2 - 4./3.*lambda*mh2)*n_CHl1_01Eex.r + 7./2.*mh2*n_CHl1_01EeEex.r + (23./27.*g1_2*g2_2*mh2 + 4./3.*g1_2*lambda*mh2 + 5./6.*g1_4*mh2)*n_CHl1_011.r + (-7.*g1_2*mh2 - 32./3.*g2_2*mh2 - 2.*lambda*mh2)*n_CHl3_01Eex.r + 14.*mh2*n_CHl3_01EeEex.r + (-1./12.*g1_2*g2_2*mh2 - 22./3.*g2_2*lambda*mh2 + 9./4.*g2_4*mh2)*n_CHl3_011.r + (11./2.*g1_2*mh2 + 17./6.*g2_2*mh2 - 4.*lambda*mh2)*n_CHq1_01Ddx.r + 21./2.*mh2*n_CHq1_01DdDdx.r + (-14.*g1_2*mh2 - 17./6.*g2_2*mh2 + 4.*lambda*mh2)*n_CHq1_01Uux.r - 21./2.*mh2*n_CHq1_01UuUux.r + (-23./27.*g1_2*g2_2*mh2 - 4./3.*g1_2*lambda*mh2 - 5./6.*g1_4*mh2)*n_CHq1_011.r + (8./3.*g1_2*mh2 - 32.*g2_2*mh2 - 40.*g3_2*mh2 - 6.*lambda*mh2)*n_CHq3_01Ddx.r + 42.*mh2*n_CHq3_01DdDdx.r + 33.*mh2*n_CHq3_01UuDdx.r + (-35./6.*g1_2*mh2 - 32.*g2_2*mh2 - 40.*g3_2*mh2 - 6.*lambda*mh2)*n_CHq3_01Uux.r + 42.*mh2*n_CHq3_01UuUux.r + (-19./12.*g1_2*g2_2*mh2 + 8.*g2_2*g3_2*mh2 - 22.*g2_2*lambda*mh2 + 27./4.*g2_4*mh2)*n_CHq3_011.r - 3./2.*mh2*n_CHu_01uDdUx.r + (-29./4.*g1_2*mh2 - 23./12.*g2_2*mh2 - 4.*lambda*mh2)*n_CHu_01uUx.r + 12.*mh2*n_CHu_01uUuUx.r + (-46./27.*g1_2*g2_2*mh2 - 8./3.*g1_2*lambda*mh2 - 5./3.*g1_4*mh2)*n_CHu_011.r + (59./6.*g1_2*mh2 - 29./3.*g2_2*mh2 + 40.*g3_2*mh2 + 2.*lambda*mh2)*n_CHud_01dUx.r - 24.*mh2*n_CHud_01dDdUx.r - 24.*mh2*n_CHud_01dUuUx.r - 10.*g1*mh2*n_CdB_01dDdx.r + (16./3.*g1*g2_2*mh2 - 2.*g1*lambda*mh2 - 3./2.*g1_3*mh2)*n_CdB_01dx.r - 39./2.*g1*mh2*n_CdB_01dUux.r - 56.*g3*mh2*n_CdG_01dDdx.r + (32./3.*g2_2*g3*mh2 + 32.*g3*lambda*mh2)*n_CdG_01dx.r - 48.*g3*mh2*n_CdG_01dUux.r - 45./2.*mh2*n_CdH_01dDdx.r + (25./24.*g1_2*mh2 + 81./8.*g2_2*mh2 + 20.*g3_2*mh2 - 60.*lambda*mh2)*n_CdH_01dx.r - 15.*mh2*n_CdH_01dUux.r - 3./2.*g2*mh2*n_CdW_01dDdx.r + (-5./2.*g1_2*g2*mh2 + 18.*g2*lambda*mh2 + 2.*g2_3*mh2)*n_CdW_01dx.r + 21.*g2*mh2*n_CdW_01dUux.r + 6.*g1*mh2*n_CeB_01eEex.r + (-6.*g1*lambda*mh2 - 9./2.*g1_3*mh2)*n_CeB_01ex.r - 15./2.*mh2*n_CeH_01eEex.r + (25./8.*g1_2*mh2 + 27./8.*g2_2*mh2 - 20.*lambda*mh2)*n_CeH_01ex.r - 1./2.*g2*mh2*n_CeW_01eEex.r + (-15./2.*g1_2*g2*mh2 + 6.*g2*lambda*mh2 + 2./3.*g2_3*mh2)*n_CeW_01ex.r + 4.*mh2*n_Cle_03eEex_12E.r - 4.*lambda*mh2*n_Cle_03ex_12E.r + 2.*mh2*n_Cll_03Eex_12Ee.r - 4./3.*g2_2*mh2*n_Cll_031_12Ee.r + 2./9.*g2_4*mh2*n_Cll_031_121.r + 12.*mh2*n_Cqd1_03dDdx_12D.r - 12.*lambda*mh2*n_Cqd1_03dx_12D.r + 16.*mh2*n_Cqd8_03dDdx_12D.r - 16.*lambda*mh2*n_Cqd8_03dx_12D.r + 6.*mh2*n_Cqq1_03Ddx_12Dd.r + 12.*mh2*n_Cqq1_03Ddx_12Uu.r + 6.*mh2*n_Cqq1_03Uux_12Uu.r - 4.*g2_2*mh2*n_Cqq1_031_12Dd.r - 4.*g2_2*mh2*n_Cqq1_031_12Uu.r + 2./3.*g2_4*mh2*n_Cqq1_031_121.r - 6.*mh2*n_Cqq3_03Ddx_12Dd.r - 12.*mh2*n_Cqq3_03Ddx_12Uu.r - 6.*mh2*n_Cqq3_03Uux_12Uu.r + 4.*g2_2*mh2*n_Cqq3_031_12Dd.r + 4.*g2_2*mh2*n_Cqq3_031_12Uu.r - 2./3.*g2_4*mh2*n_Cqq3_031_121.r + 12.*mh2*n_Cqu1_03uUux_12U.r - 12.*lambda*mh2*n_Cqu1_03ux_12U.r + 16.*mh2*n_Cqu8_03uUux_12U.r - 16.*lambda*mh2*n_Cqu8_03ux_12U.r + 15./2.*g1*mh2*n_CuB_01uDdx.r - 4.*g1*mh2*n_CuB_01uUux.r + (-8./3.*g1*g2_2*mh2 + 10.*g1*lambda*mh2 + 15./2.*g1_3*mh2)*n_CuB_01ux.r - 48.*g3*mh2*n_CuG_01uDdx.r - 56.*g3*mh2*n_CuG_01uUux.r + (32./3.*g2_2*g3*mh2 + 32.*g3*lambda*mh2)*n_CuG_01ux.r - 15.*mh2*n_CuH_01uDdx.r - 45./2.*mh2*n_CuH_01uUux.r + (85./24.*g1_2*mh2 + 81./8.*g2_2*mh2 + 20.*g3_2*mh2 - 60.*lambda*mh2)*n_CuH_01ux.r + 21.*g2*mh2*n_CuW_01uDdx.r - 3./2.*g2*mh2*n_CuW_01uUux.r + (-25./2.*g1_2*g2*mh2 + 18.*g2*lambda*mh2 + 2.*g2_3*mh2)*n_CuW_01ux.r + 12.*mh2*n_Cud1_03dUx_12uD.r + 16.*mh2*n_Cud8_03dUx_12uD.r);
}
void beta_mh2_dim6(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, lambda = c.lambda, mh2_2 = c.mh2_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[imh2].comp[0].re] += 2.*(-5./2.*g1_2*mh2_2*CHB + (3./2.*g1_2*mh2_2 + 6.*g2_2*mh2_2 - 10.*lambda*mh2_2 - 15./2.*mh2_2*tr_dD - 5./2.*mh2_2*tr_eE - 15./2.*mh2_2*tr_uU)*CHD - 15./2.*g2_2*mh2_2*CHW + 9./2.*g1*g2*mh2_2*CHWB + (-9./2.*g1_2*mh2_2 - 27./2.*g2_2*mh2_2 + 40.*lambda*mh2_2 + 15.*mh2_2*tr_dD + 5.*mh2_2*tr_eE + 15.*mh2_2*tr_uU)*CHbox - 15./4.*g2_3*mh2_2*CW + mh2_2*n_CHd_01dDx.r + 1./3.*g1_2*mh2_2*n_CHd_011.r + 1./3.*mh2_2*n_CHe_01eEx.r + 1./3.*g1_2*mh2_2*n_CHe_011.r - 1./3.*mh2_2*n_CHl1_01Eex.r + 1./3.*g1_2*mh2_2*n_CHl1_011.r - mh2_2*n_CHl3_01Eex.r - g2_2*mh2_2*n_CHl3_011.r - mh2_2*n_CHq1_01Ddx.r + mh2_2*n_CHq1_01Uux.r - 1./3.*g1_2*mh2_2*n_CHq1_011.r - 3.*mh2_2*n_CHq3_01Ddx.r - 3.*mh2_2*n_CHq3_01Uux.r - 3.*g2_2*mh2_2*n_CHq3_011.r - mh2_2*n_CHu_01uUx.r - 2./3.*g1_2*mh2_2*n_CHu_011.r + 2.*mh2_2*n_CHud_01dUx.r - 1./2.*g1*mh2_2*n_CdB_01dx.r + 8.*g3*mh2_2*n_CdG_01dx.r - 9.*mh2_2*n_CdH_01dx.r + 9./2.*g2*mh2_2*n_CdW_01dx.r - 3./2.*g1*mh2_2*n_CeB_01ex.r - 3.*mh2_2*n_CeH_01ex.r + 3./2.*g2*mh2_2*n_CeW_01ex.r - mh2_2*n_Cle_03ex_12E.r - 3.*mh2_2*n_Cqd1_03dx_12D.r - 4.*mh2_2*n_Cqd8_03dx_12D.r - 3.*mh2_2*n_Cqu1_03ux_12U.r - 4.*mh2_2*n_Cqu8_03ux_12U.r + 5./2.*g1*mh2_2*n_CuB_01ux.r + 8.*g3*mh2_2*n_CuG_01ux.r - 9.*mh2_2*n_CuH_01ux.r + 9./2.*g2*mh2_2*n_CuW_01ux.r);
}
void beta_Yu_dim6(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, lambda = c.lambda, mh2 = c.mh2, pdfY = c.pdfY, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (5.*g1*g2_2*mh2 - 80./9.*g1*g3_2*mh2 - 15./2.*g1*mh2*tr_uU - 290./27.*g1_3*mh2)*CuB_c_T[k] + (-28./27.*g1_2*g3*mh2 + 4.*g2_2*g3*mh2 - 112./9.*g3_3*mh2)*CuG_c_T[k] + (6.*g1_2*mh2 + 18.*g2_2*mh2 - 15.*lambda*mh2 - 18.*mh2*tr_dD - 6.*mh2*tr_eE - 18.*mh2*tr_uU)*CuH_c_T[k] + (17./3.*g1_2*g2*mh2 - 16.*g2*g3_2*mh2 - 27./2.*g2*mh2*tr_uU - 27./2.*g2_3*mh2)*CuW_c_T[k] + (-21./8.*g1_2*mh2 - 3./8.*g2_2*mh2 + 3./2.*mh2*tr_uU)*Clequ1_c_tr01E_T[k] + 9./4.*mh2*Clequ1_c_tr01EeE_T[k] + (-20.*g1_2*mh2 - 12.*g2_2*mh2)*Clequ3_c_tr01E_T[k] + (-25./36.*g1_2*mh2 - 3./4.*g2_2*mh2 - 16./3.*g3_2*mh2 + 3.*mh2*tr_uU)*Cqu1_tr03ux_T[k] + 9./4.*mh2*Cqu1_tr03uDdx_T[k] + 12.*mh2*Cqu1_tr03uUux_T[k] + (-25./27.*g1_2*mh2 - g2_2*mh2 - 280./9.*g3_2*mh2 + 4.*mh2*tr_uU)*Cqu8_tr03ux_T[k] + 3.*mh2*Cqu8_tr03uDdx_T[k] + 16.*mh2*Cqu8_tr03uUux_T[k] + (-7./48.*g1_2*mh2 - 3./16.*g2_2*mh2 + 6.*g3_2*mh2 - 3./4.*mh2*tr_uU)*Cquqd1_c_tr03D[k] - 9./8.*mh2*Cquqd1_c_tr03DdD[k] - 3./8.*mh2*Cquqd1_c_tr03UuD[k] + (-11./24.*g1_2*mh2 + 9./8.*g2_2*mh2 + 20.*g3_2*mh2 - 9./2.*mh2*tr_uU)*Cquqd1_c_tr23D_T[k] - 27./4.*mh2*Cquqd1_c_tr23DdD_T[k] - 15./4.*mh2*Cquqd1_c_tr23UuD_T[k] + (-7./36.*g1_2*mh2 - 1./4.*g2_2*mh2 + 11.*g3_2*mh2 - mh2*tr_uU)*Cquqd8_c_tr03D[k] - 3./2.*mh2*Cquqd8_c_tr03DdD[k] - 1./2.*mh2*Cquqd8_c_tr03UuD[k])
    SETM(m, (1885./216.*g1_2*mh2 - 21./8.*g2_2*mh2 - 8./3.*g3_2*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*u[k] - 1./4.*mh2*uDd[k] + 17./4.*mh2*uUu[k])
    slotT<0>(a, CHq1, m);
    SETM(m, (-89./24.*g1_2*mh2 + 379./24.*g2_2*mh2 + 8.*g3_2*mh2 - 18.*mh2*tr_dD - 6.*mh2*tr_eE - 18.*mh2*tr_uU)*u[k] - 3./4.*mh2*uDd[k] - 3./4.*mh2*uUu[k])
    slotT<0>(a, CHq3, m);
    SETM(m, (265./216.*g1_2*mh2 - 21./8.*g2_2*mh2 + 8./3.*g3_2*mh2 - 6.*mh2*tr_dD - 2.*mh2*tr_eE - 6.*mh2*tr_uU)*u[k] + 2.*mh2*uDd[k] - 5./2.*mh2*uUu[k])
    slot<1>(a, CHu, m);
    SETM(m, (-271./72.*g1_2*mh2 + 21./8.*g2_2*mh2 - 8./3.*g3_2*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*d[k] + 3./2.*mh2*dDd[k] - mh2*dUu[k])
    slot<1>(a, CHud, m);
    { Mat x;
      SETM(x, 1./4.*mh2*CHq1_rDd[k] - 1./4.*mh2*CHq1_rUu[k] - 105./8.*g2*mh2*CdW_rd[k] - 15./8.*g2*mh2*CuW_ru[k] - 77./54.*g1_2*mh2*Clq1_tr011[k] - mh2*Clq1_tr01Eex[k] - 7./6.*g2_2*mh2*Clq3_tr011[k] + 3.*mh2*Clq3_tr01Eex[k] - 77./54.*g1_2*mh2*Cqd1_tr231[k] + 3.*mh2*Cqd1_tr23dDx[k] + 28./27.*g3_2*mh2*Cqd8_tr231[k] - 77./54.*g1_2*mh2*Cqe_tr231[k] + mh2*Cqe_tr23eEx[k] + (11./162.*g1_2*mh2 - 1./6.*g2_2*mh2 + 16./27.*g3_2*mh2)*Cqq1_tr121[k] - 3./2.*mh2*Cqq1_tr12Dd[k] + 77./27.*g1_2*mh2*Cqq1_tr231[k] - 6.*mh2*Cqq1_tr23Ddx[k] + 12.*mh2*Cqq1_tr23Uux[k] + (11./54.*g1_2*mh2 + 1./6.*g2_2*mh2 + 16./9.*g3_2*mh2)*Cqq3_tr121[k] + 9./2.*mh2*Cqq3_tr12Dd[k] - 7.*g2_2*mh2*Cqq3_tr231[k] + 18.*mh2*Cqq3_tr23Ddx[k] + 36.*mh2*Cqq3_tr23Uux[k] + 77./27.*g1_2*mh2*Cqu1_tr231[k] + 3.*mh2*Cqu1_tr23uUx[k] + 28./27.*g3_2*mh2*Cqu8_tr231[k])
      slotT<0>(a, x, u); }
    { Mat x;
      SETM(x, 3./4.*mh2*CHq3_pux[k] - 13./3.*g1*mh2*CuB_c_T[k] - 8./3.*g3*mh2*CuG_c_T[k] - 18.*g2*mh2*CuW_c_T[k] - 3./4.*mh2*Clequ1_c_tr01E_T[k] - mh2*Cqu1_tr03ux_T[k] - 4./3.*mh2*Cqu8_tr03ux_T[k] + 3./8.*mh2*Cquqd1_c_tr03D[k] + 9./4.*mh2*Cquqd1_c_tr23D_T[k] + 1./2.*mh2*Cquqd8_c_tr03D[k])
      slot<1>(a, x, Dd); }
    { Mat x;
      SETM(x, 3./4.*mh2*CHq3_pux[k] - 19./12.*g1*mh2*CuB_c_T[k] - 68./3.*g3*mh2*CuG_c_T[k] - 3./2.*mh2*CuH_c_T[k] - 63./4.*g2*mh2*CuW_c_T[k] + 3./4.*mh2*Clequ1_c_tr01E_T[k] + mh2*Cqu1_tr03ux_T[k] + 4./3.*mh2*Cqu8_tr03ux_T[k] - 3./8.*mh2*Cquqd1_c_tr03D[k] - 9./4.*mh2*Cquqd1_c_tr23D_T[k] - 1./2.*mh2*Cquqd8_c_tr03D[k])
      slot<1>(a, x, Uu); }
    { Mat x;
      SETM(x, 1./2.*mh2*CHu_puUx[k] - 19./8.*g1*mh2*CuB_pux[k] - 6.*g3*mh2*CuG_pux[k] + 7./54.*g1_2*mh2*Ceu_tr011[k] - mh2*Ceu_tr01eEx[k] + 9./8.*mh2*Clequ1_tr01ex_pux[k] + 7./54.*g1_2*mh2*Clu_tr011[k] + mh2*Clu_tr01Eex[k] - 7./54.*g1_2*mh2*Cqu1_tr011[k] + 3.*mh2*Cqu1_tr01Ddx[k] + 3.*mh2*Cqu1_tr01Uux[k] + 3./2.*mh2*Cqu1_tr12U_pux[k] + 56./27.*g3_2*mh2*Cqu8_tr011[k] + 2.*mh2*Cqu8_tr12U_pux[k] - 9./16.*mh2*Cquqd1_tr03dx_T_pux[k] - 27./8.*mh2*Cquqd1_tr23dx_pux[k] - 3./4.*mh2*Cquqd8_tr03dx_T_pux[k] + 7./54.*g1_2*mh2*Cud1_tr231[k] - 3.*mh2*Cud1_tr23dDx[k] + 28./27.*g3_2*mh2*Cud8_tr231[k] + (-2./81.*g1_2*mh2 + 16./27.*g3_2*mh2)*Cuu_tr121[k] - 14./27.*g1_2*mh2*Cuu_tr231[k] + 12.*mh2*Cuu_tr23uUx[k])
      slot<1>(a, x, u); }
    { Mat x;
      SETM(x, -21./8.*g1*mh2*CdB_c_T[k] - 6.*g3*mh2*CdG_c_T[k] - 39./8.*g2*mh2*CdW_c_T[k] + 3./8.*mh2*Cledq_tr01ex[k] - 1./2.*mh2*Cqd1_tr03dx_T[k] - 2./3.*mh2*Cqd8_tr03dx_T[k] + 9./8.*mh2*Cquqd1_c_tr01U_T[k] + 3./16.*mh2*Cquqd1_c_tr12Ux_T[k] + 1./4.*mh2*Cquqd8_c_tr12Ux_T[k])
      SETM(m, -1./2.*mh2*u[k])
      slot<1>(x, CHud_c_T, m);
      slotT<0>(a, x, uD); }
    { Mat x;
      SETM(x, -3./4.*mh2*Cud1_tr12uD[k] - mh2*Cud8_tr12uD[k])
      { Mat y;
        SETM(y, 115./24.*g1*mh2*CdB[k] + 34./3.*g3*mh2*CdG[k] - 3./8.*mh2*Cledq_c_tr01E_T[k] + 3./4.*mh2*Cqd1_tr12D[k] + mh2*Cqd8_tr12D[k] + 3./8.*mh2*Cquqd1_tr01ux[k] + 5./16.*mh2*Cquqd1_tr12u[k] + 5./12.*mh2*Cquqd8_tr12u[k])
        slotT<0>(x, y, u); }
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, -373./24.*g1*mh2*CuB_c_T[k] - 58./3.*g3*mh2*CuG_c_T[k] - 3./2.*mh2*CuH_c_T[k] - 27./8.*g2*mh2*CuW_c_T[k] + 3./8.*mh2*Clequ1_c_tr01E_T[k] + 1./2.*mh2*Cqu1_tr03ux_T[k] + 2./3.*mh2*Cqu8_tr03ux_T[k] - 3./16.*mh2*Cquqd1_c_tr03D[k] - 9./8.*mh2*Cquqd1_c_tr23D_T[k] - 1./4.*mh2*Cquqd8_c_tr03D[k])
      slotT<0>(a, x, uU); }
    addz(a, 44.*g3_3*mh2*CG + 3./4.*g1_2*mh2*CHB + (91./36.*g1_2*mh2 + 3.*g2_2*mh2 - 1./2.*lambda*mh2 - 3.*mh2*tr_dD - mh2*tr_eE - 3.*mh2*tr_uU)*CHD + 9./4.*g2_2*mh2*CHW + 9./4.*g1*g2*mh2*CHWB + (-17./36.*g1_2*mh2 - 17./12.*g2_2*mh2 + 2.*lambda*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*CHbox - 9.*g2_3*mh2*CW + 5.*mh2*n_CHd_01dDx.r + 2./9.*g1_2*mh2*n_CHd_011.r + 5./3.*mh2*n_CHe_01eEx.r + 2./9.*g1_2*mh2*n_CHe_011.r - 5./3.*mh2*n_CHl1_01Eex.r + 2./9.*g1_2*mh2*n_CHl1_011.r - 5.*mh2*n_CHl3_01Eex.r - 2./3.*g2_2*mh2*n_CHl3_011.r - 5.*mh2*n_CHq1_01Ddx.r + 5.*mh2*n_CHq1_01Uux.r - 2./9.*g1_2*mh2*n_CHq1_011.r - 15.*mh2*n_CHq3_01Ddx.r - 15.*mh2*n_CHq3_01Uux.r - 2.*g2_2*mh2*n_CHq3_011.r - 5.*mh2*n_CHu_01uUx.r - 4./9.*g1_2*mh2*n_CHu_011.r + 5.*mh2*n_CHud_01dUx.r - 1./2.*g1*mh2*n_CdB_01dx.r + 8.*g3*mh2*n_CdG_01dx.r + 9./2.*g2*mh2*n_CdW_01dx.r - 3./2.*g1*mh2*n_CeB_01ex.r + 3./2.*g2*mh2*n_CeW_01ex.r - 2.*mh2*n_Cle_03ex_12E.r + 3./2.*mh2*n_Clequ1_01ex_23ux.r - 6.*mh2*n_Cqd1_03dx_12D.r - 8.*mh2*n_Cqd8_03dx_12D.r - 3.*mh2*n_Cqu1_03ux_12U.r - 4.*mh2*n_Cqu8_03ux_12U.r - 3./4.*mh2*n_Cquqd1_03dx_12u.r - 9./2.*mh2*n_Cquqd1_01ux_23dx.r - mh2*n_Cquqd8_03dx_12u.r - 5.*g1*mh2*n_CuB_01ux.r + 8.*g3*mh2*n_CuG_01ux.r - 9.*g2*mh2*n_CuW_01ux.r + 5.*mh2*n_CHud_c_01uD.r - 1./2.*g1*mh2*n_CdB_c_01D.r + 8.*g3*mh2*n_CdG_c_01D.r + 9./2.*g2*mh2*n_CdW_c_01D.r - 3./2.*g1*mh2*n_CeB_c_01E.r + 3./2.*g2*mh2*n_CeW_c_01E.r + 5./2.*g1*mh2*n_CuB_c_01U.r + 8.*g3*mh2*n_CuG_c_01U.r + 9./2.*g2*mh2*n_CuW_c_01U.r, (12.*g3_3*mh2 + 20./3.*g3_3*mh2*pdfY)*CGtilde + (125./36.*g1_2*mh2 - 17./24.*g1_2*mh2*pdfY)*CHBtilde + (80./3.*g3_2*mh2 - 4.*g3_2*mh2*pdfY)*CHGtilde + (15./4.*g2_2*mh2 - 9./8.*g2_2*mh2*pdfY)*CHWtilde + (-25./4.*g1*g2*mh2 + 3./8.*g1*g2*mh2*pdfY)*CHWtildeB - 5./8.*g2_3*mh2*pdfY*CWtilde + 5.*mh2*n_CHd_01dDx.i + 2./9.*g1_2*mh2*n_CHd_011.i + 5./3.*mh2*n_CHe_01eEx.i + 2./9.*g1_2*mh2*n_CHe_011.i - 5./3.*mh2*n_CHl1_01Eex.i + 2./9.*g1_2*mh2*n_CHl1_011.i - 5.*mh2*n_CHl3_01Eex.i - 2./3.*g2_2*mh2*n_CHl3_011.i - 5.*mh2*n_CHq1_01Ddx.i + 5.*mh2*n_CHq1_01Uux.i - 2./9.*g1_2*mh2*n_CHq1_011.i - 15.*mh2*n_CHq3_01Ddx.i - 15.*mh2*n_CHq3_01Uux.i - 2.*g2_2*mh2*n_CHq3_011.i - 5.*mh2*n_CHu_01uUx.i - 4./9.*g1_2*mh2*n_CHu_011.i + 5.*mh2*n_CHud_01dUx.i - 1./2.*g1*mh2*n_CdB_01dx.i + 8.*g3*mh2*n_CdG_01dx.i + 9./2.*g2*mh2*n_CdW_01dx.i - 3./2.*g1*mh2*n_CeB_01ex.i + 3./2.*g2*mh2*n_CeW_01ex.i - 2.*mh2*n_Cle_03ex_12E.i + 3./2.*mh2*n_Clequ1_01ex_23ux.i - 6.*mh2*n_Cqd1_03dx_12D.i - 8.*mh2*n_Cqd8_03dx_12D.i - 3.*mh2*n_Cqu1_03ux_12U.i - 4.*mh2*n_Cqu8_03ux_12U.i - 3./4.*mh2*n_Cquqd1_03dx_12u.i - 9./2.*mh2*n_Cquqd1_01ux_23dx.i - mh2*n_Cquqd8_03dx_12u.i - 5.*g1*mh2*n_CuB_01ux.i + 8.*g3*mh2*n_CuG_01ux.i - 9.*g2*mh2*n_CuW_01ux.i + 5.*mh2*n_CHud_c_01uD.i - 1./2.*g1*mh2*n_CdB_c_01D.i + 8.*g3*mh2*n_CdG_c_01D.i + 9./2.*g2*mh2*n_CdW_c_01D.i - 3./2.*g1*mh2*n_CeB_c_01E.i + 3./2.*g2*mh2*n_CeW_c_01E.i + 5./2.*g1*mh2*n_CuB_c_01U.i + 8.*g3*mh2*n_CuG_c_01U.i + 9./2.*g2*mh2*n_CuW_c_01U.i, u);
    addz(a, -1./4.*mh2*CHD + 1./2.*mh2*CHbox, 0., uDd);
    addz(a, -9./4.*mh2*CHD + 21./2.*mh2*CHbox, 0., uUu);
    store(f, iYu, a, true);
}
void beta_Yd_dim6(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, lambda = c.lambda, mh2 = c.mh2, pdfY = c.pdfY, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (-4.*g1*g2_2*mh2 + 16./9.*g1*g3_2*mh2 + 3./2.*g1*mh2*tr_dD + 9./2.*g1*mh2*tr_eE + 52./27.*g1_3*mh2)*CdB_c_T[k] + (68./27.*g1_2*g3*mh2 + 4.*g2_2*g3*mh2 - 112./9.*g3_3*mh2)*CdG_c_T[k] + (6.*g1_2*mh2 + 18.*g2_2*mh2 - 15.*lambda*mh2 - 18.*mh2*tr_dD - 6.*mh2*tr_eE - 18.*mh2*tr_uU)*CdH_c_T[k] + (8./3.*g1_2*g2*mh2 - 16.*g2*g3_2*mh2 - 27./2.*g2*mh2*tr_dD - 9./2.*g2*mh2*tr_eE - 27./2.*g2_3*mh2)*CdW_c_T[k] + (9./4.*g1_2*mh2 - 3./4.*g2_2*mh2 - 3./2.*mh2*tr_dD)*Cledq_tr01ex[k] - 9./4.*mh2*Cledq_tr01eEex[k] + (-1./36.*g1_2*mh2 - 3./4.*g2_2*mh2 - 16./3.*g3_2*mh2 + 3.*mh2*tr_dD)*Cqd1_tr03dx_T[k] + 12.*mh2*Cqd1_tr03dDdx_T[k] + 9./4.*mh2*Cqd1_tr03dUux_T[k] + (-1./27.*g1_2*mh2 - g2_2*mh2 - 280./9.*g3_2*mh2 + 4.*mh2*tr_dD)*Cqd8_tr03dx_T[k] + 16.*mh2*Cqd8_tr03dDdx_T[k] + 3.*mh2*Cqd8_tr03dUux_T[k] - 15./4.*mh2*Cquqd1_c_tr01DdU_T[k] + (49./24.*g1_2*mh2 + 9./8.*g2_2*mh2 + 20.*g3_2*mh2 - 9./2.*mh2*tr_dD)*Cquqd1_c_tr01U_T[k] - 27./4.*mh2*Cquqd1_c_tr01UuU_T[k] - 3./8.*mh2*Cquqd1_c_tr12DdUx_T[k] + (13./48.*g1_2*mh2 - 3./16.*g2_2*mh2 + 6.*g3_2*mh2 - 3./4.*mh2*tr_dD)*Cquqd1_c_tr12Ux_T[k] - 9./8.*mh2*Cquqd1_c_tr12UuUx_T[k] - 1./2.*mh2*Cquqd8_c_tr12DdUx_T[k] + (13./36.*g1_2*mh2 - 1./4.*g2_2*mh2 + 11.*g3_2*mh2 - mh2*tr_dD)*Cquqd8_c_tr12Ux_T[k] - 3./2.*mh2*Cquqd8_c_tr12UuUx_T[k])
    SETM(m, (667./216.*g1_2*mh2 + 21./8.*g2_2*mh2 - 8./3.*g3_2*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*d[k] + 5./2.*mh2*dDd[k] - 2.*mh2*dUu[k])
    slot<1>(a, CHd, m);
    SETM(m, (-1097./216.*g1_2*mh2 + 21./8.*g2_2*mh2 + 8./3.*g3_2*mh2 - 6.*mh2*tr_dD - 2.*mh2*tr_eE - 6.*mh2*tr_uU)*d[k] - 17./4.*mh2*dDd[k] + 1./4.*mh2*dUu[k])
    slotT<0>(a, CHq1, m);
    SETM(m, (-29./24.*g1_2*mh2 + 379./24.*g2_2*mh2 + 8.*g3_2*mh2 - 18.*mh2*tr_dD - 6.*mh2*tr_eE - 18.*mh2*tr_uU)*d[k] - 3./4.*mh2*dDd[k] - 3./4.*mh2*dUu[k])
    slotT<0>(a, CHq3, m);
    SETM(m, (-187./72.*g1_2*mh2 + 21./8.*g2_2*mh2 - 8./3.*g3_2*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*u[k] - mh2*uDd[k] + 3./2.*mh2*uUu[k])
    slot<1>(a, CHud_c_T, m);
    SETM(m, -3./8.*mh2*Dd[k] + 3./8.*mh2*Uu[k])
    slot<1>(a, Cquqd1_c_tr12Ux_T, m);
    { Mat x;
      SETM(x, -1./2.*mh2*CHd_pdDx[k] - 1./2.*mh2*CHud_pdUx[k] + 7./8.*g1*mh2*CdB_pdx[k] - 6.*g3*mh2*CdG_pdx[k] + (-5./81.*g1_2*mh2 + 16./27.*g3_2*mh2)*Cdd_tr121[k] - 35./27.*g1_2*mh2*Cdd_tr231[k] + 12.*mh2*Cdd_tr23dDx[k] - 35./54.*g1_2*mh2*Ced_tr011[k] + 5./2.*mh2*Ced_tr01eEx[k] - 35./54.*g1_2*mh2*Cld_tr011[k] + 1./2.*mh2*Cld_tr01Eex[k] + 35./54.*g1_2*mh2*Cqd1_tr011[k] + 3.*mh2*Cqd1_tr01Ddx[k] + 3.*mh2*Cqd1_tr01Uux[k] + 56./27.*g3_2*mh2*Cqd8_tr011[k] - 27./8.*mh2*Cquqd1_tr01ux_pdx[k] - 3./4.*mh2*Cquqd8_tr12u_pdx[k] + 35./27.*g1_2*mh2*Cud1_tr011[k] - 3.*mh2*Cud1_tr01uUx[k] + 28./27.*g3_2*mh2*Cud8_tr011[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, 1./4.*mh2*CHq1_rDd[k] - 1./4.*mh2*CHq1_rUu[k] - 15./8.*g2*mh2*CdW_rd[k] - 105./8.*g2*mh2*CuW_ru[k] + 3./8.*mh2*Clequ1_tr01ex_ru[k] + 49./54.*g1_2*mh2*Clq1_tr011[k] + 5./2.*mh2*Clq1_tr01Eex[k] - 7./6.*g2_2*mh2*Clq3_tr011[k] + 15./2.*mh2*Clq3_tr01Eex[k] + 49./54.*g1_2*mh2*Cqd1_tr231[k] + 3.*mh2*Cqd1_tr23dDx[k] + 28./27.*g3_2*mh2*Cqd8_tr231[k] + 49./54.*g1_2*mh2*Cqe_tr231[k] + 1./2.*mh2*Cqe_tr23eEx[k] + (-7./162.*g1_2*mh2 - 1./6.*g2_2*mh2 + 16./27.*g3_2*mh2)*Cqq1_tr121[k] - 3./2.*mh2*Cqq1_tr12Uu[k] - 49./27.*g1_2*mh2*Cqq1_tr231[k] + 12.*mh2*Cqq1_tr23Ddx[k] - 6.*mh2*Cqq1_tr23Uux[k] + (-7./54.*g1_2*mh2 + 1./6.*g2_2*mh2 + 16./9.*g3_2*mh2)*Cqq3_tr121[k] + 9./2.*mh2*Cqq3_tr12Uu[k] - 7.*g2_2*mh2*Cqq3_tr231[k] + 36.*mh2*Cqq3_tr23Ddx[k] + 18.*mh2*Cqq3_tr23Uux[k] - 49./27.*g1_2*mh2*Cqu1_tr231[k] + 3.*mh2*Cqu1_tr23uUx[k] + 28./27.*g3_2*mh2*Cqu8_tr231[k] + 5./16.*mh2*Cquqd1_tr03dx_T_ru[k] - 9./16.*mh2*Cquqd1_tr12u_rd[k] + 3./8.*mh2*Cquqd1_tr23dx_ru[k])
      { Mat y;
        SETM(y, -9./8.*mh2*Cledq_c_tr01E_T[k] + 3./2.*mh2*Cqd1_tr12D[k] + 2.*mh2*Cqd8_tr12D[k])
        slot<1>(x, y, d); }
      slotT<0>(a, x, d); }
    { Mat x;
      SETM(x, 3./4.*mh2*CHq3_pdx[k] - 49./12.*g1*mh2*CdB_c_T[k] - 68./3.*g3*mh2*CdG_c_T[k] - 3./2.*mh2*CdH_c_T[k] - 63./4.*g2*mh2*CdW_c_T[k] - 3./4.*mh2*Cledq_tr01ex[k] + mh2*Cqd1_tr03dx_T[k] + 4./3.*mh2*Cqd8_tr03dx_T[k] - 9./4.*mh2*Cquqd1_c_tr01U_T[k] - 1./2.*mh2*Cquqd8_c_tr12Ux_T[k])
      slot<1>(a, x, Dd); }
    { Mat x;
      SETM(x, 3./4.*mh2*CHq3_pdx[k] + 11./3.*g1*mh2*CdB_c_T[k] - 8./3.*g3*mh2*CdG_c_T[k] - 18.*g2*mh2*CdW_c_T[k] + 3./4.*mh2*Cledq_tr01ex[k] - mh2*Cqd1_tr03dx_T[k] - 4./3.*mh2*Cqd8_tr03dx_T[k] + 9./4.*mh2*Cquqd1_c_tr01U_T[k] + 1./2.*mh2*Cquqd8_c_tr12Ux_T[k])
      slot<1>(a, x, Uu); }
    { Mat x;
      SETM(x, 257./24.*g1*mh2*CdB_c_T[k] - 58./3.*g3*mh2*CdG_c_T[k] - 3./2.*mh2*CdH_c_T[k] - 27./8.*g2*mh2*CdW_c_T[k] - 3./8.*mh2*Cledq_tr01ex[k] + 1./2.*mh2*Cqd1_tr03dx_T[k] + 2./3.*mh2*Cqd8_tr03dx_T[k] - 9./8.*mh2*Cquqd1_c_tr01U_T[k] - 3./16.*mh2*Cquqd1_c_tr12Ux_T[k] - 1./4.*mh2*Cquqd8_c_tr12Ux_T[k])
      slotT<0>(a, x, dD); }
    { Mat x;
      SETM(x, -3./4.*mh2*Cud1_tr03dUx_T[k] - mh2*Cud8_tr03dUx_T[k])
      { Mat y;
        SETM(y, -47./24.*g1*mh2*CuB[k] + 34./3.*g3*mh2*CuG[k] + 3./4.*mh2*Cqu1_tr12U[k] + mh2*Cqu8_tr12U[k] + 5./12.*mh2*Cquqd8_tr03dx_T[k])
        slotT<0>(x, y, d); }
      slot<1>(a, x, u); }
    { Mat x;
      SETM(x, 9./8.*g1*mh2*CuB_c_T[k] - 6.*g3*mh2*CuG_c_T[k] - 39./8.*g2*mh2*CuW_c_T[k] - 3./8.*mh2*Clequ1_c_tr01E_T[k] - 1./2.*mh2*Cqu1_tr03ux_T[k] - 2./3.*mh2*Cqu8_tr03ux_T[k] + 3./16.*mh2*Cquqd1_c_tr03D[k] + 9./8.*mh2*Cquqd1_c_tr23D_T[k] + 1./4.*mh2*Cquqd8_c_tr03D[k])
      slotT<0>(a, x, dU); }
    addz(a, 44.*g3_3*mh2*CG + 3./4.*g1_2*mh2*CHB + (91./36.*g1_2*mh2 + 3.*g2_2*mh2 - 1./2.*lambda*mh2 - 3.*mh2*tr_dD - mh2*tr_eE - 3.*mh2*tr_uU)*CHD + 9./4.*g2_2*mh2*CHW + 9./4.*g1*g2*mh2*CHWB + (-17./36.*g1_2*mh2 - 17./12.*g2_2*mh2 + 2.*lambda*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*CHbox - 9.*g2_3*mh2*CW + 5.*mh2*n_CHd_01dDx.r + 2./9.*g1_2*mh2*n_CHd_011.r + 5./3.*mh2*n_CHe_01eEx.r + 2./9.*g1_2*mh2*n_CHe_011.r - 5./3.*mh2*n_CHl1_01Eex.r + 2./9.*g1_2*mh2*n_CHl1_011.r - 5.*mh2*n_CHl3_01Eex.r - 2./3.*g2_2*mh2*n_CHl3_011.r - 5.*mh2*n_CHq1_01Ddx.r + 5.*mh2*n_CHq1_01Uux.r - 2./9.*g1_2*mh2*n_CHq1_011.r - 15.*mh2*n_CHq3_01Ddx.r - 15.*mh2*n_CHq3_01Uux.r - 2.*g2_2*mh2*n_CHq3_011.r - 5.*mh2*n_CHu_01uUx.r - 4./9.*g1_2*mh2*n_CHu_011.r + 5.*mh2*n_CHud_01dUx.r + g1*mh2*n_CdB_01dx.r + 8.*g3*mh2*n_CdG_01dx.r - 9.*g2*mh2*n_CdW_01dx.r - g1*mh2*n_CeB_01ex.r - 3.*g2*mh2*n_CeW_01ex.r - 2.*mh2*n_Cle_03ex_12E.r - 3.*mh2*n_Cqd1_03dx_12D.r - 4.*mh2*n_Cqd8_03dx_12D.r - 6.*mh2*n_Cqu1_03ux_12U.r - 8.*mh2*n_Cqu8_03ux_12U.r - 3./4.*mh2*n_Cquqd1_03dx_12u.r - 9./2.*mh2*n_Cquqd1_01ux_23dx.r - mh2*n_Cquqd8_03dx_12u.r + 5./2.*g1*mh2*n_CuB_01ux.r + 8.*g3*mh2*n_CuG_01ux.r + 9./2.*g2*mh2*n_CuW_01ux.r + 5.*mh2*n_CHud_c_01uD.r - 1./2.*g1*mh2*n_CdB_c_01D.r + 8.*g3*mh2*n_CdG_c_01D.r + 9./2.*g2*mh2*n_CdW_c_01D.r - 3./2.*g1*mh2*n_CeB_c_01E.r + 3./2.*g2*mh2*n_CeW_c_01E.r - 3./2.*mh2*n_Cledq_c_01E_23d.r + 5./2.*g1*mh2*n_CuB_c_01U.r + 8.*g3*mh2*n_CuG_c_01U.r + 9./2.*g2*mh2*n_CuW_c_01U.r, (12.*g3_3*mh2 + 20./3.*g3_3*mh2*pdfY)*CGtilde + (5./36.*g1_2*mh2 - 5./24.*g1_2*mh2*pdfY)*CHBtilde + (80./3.*g3_2*mh2 - 4.*g3_2*mh2*pdfY)*CHGtilde + (15./4.*g2_2*mh2 - 9./8.*g2_2*mh2*pdfY)*CHWtilde + (-5./4.*g1*g2*mh2 - 3./8.*g1*g2*mh2*pdfY)*CHWtildeB - 5./8.*g2_3*mh2*pdfY*CWtilde + 5.*mh2*n_CHd_01dDx.i + 2./9.*g1_2*mh2*n_CHd_011.i + 5./3.*mh2*n_CHe_01eEx.i + 2./9.*g1_2*mh2*n_CHe_011.i - 5./3.*mh2*n_CHl1_01Eex.i + 2./9.*g1_2*mh2*n_CHl1_011.i - 5.*mh2*n_CHl3_01Eex.i - 2./3.*g2_2*mh2*n_CHl3_011.i - 5.*mh2*n_CHq1_01Ddx.i + 5.*mh2*n_CHq1_01Uux.i - 2./9.*g1_2*mh2*n_CHq1_011.i - 15.*mh2*n_CHq3_01Ddx.i - 15.*mh2*n_CHq3_01Uux.i - 2.*g2_2*mh2*n_CHq3_011.i - 5.*mh2*n_CHu_01uUx.i - 4./9.*g1_2*mh2*n_CHu_011.i + 5.*mh2*n_CHud_01dUx.i + g1*mh2*n_CdB_01dx.i + 8.*g3*mh2*n_CdG_01dx.i - 9.*g2*mh2*n_CdW_01dx.i - g1*mh2*n_CeB_01ex.i - 3.*g2*mh2*n_CeW_01ex.i - 2.*mh2*n_Cle_03ex_12E.i - 3.*mh2*n_Cqd1_03dx_12D.i - 4.*mh2*n_Cqd8_03dx_12D.i - 6.*mh2*n_Cqu1_03ux_12U.i - 8.*mh2*n_Cqu8_03ux_12U.i - 3./4.*mh2*n_Cquqd1_03dx_12u.i - 9./2.*mh2*n_Cquqd1_01ux_23dx.i - mh2*n_Cquqd8_03dx_12u.i + 5./2.*g1*mh2*n_CuB_01ux.i + 8.*g3*mh2*n_CuG_01ux.i + 9./2.*g2*mh2*n_CuW_01ux.i + 5.*mh2*n_CHud_c_01uD.i - 1./2.*g1*mh2*n_CdB_c_01D.i + 8.*g3*mh2*n_CdG_c_01D.i + 9./2.*g2*mh2*n_CdW_c_01D.i - 3./2.*g1*mh2*n_CeB_c_01E.i + 3./2.*g2*mh2*n_CeW_c_01E.i - 3./2.*mh2*n_Cledq_c_01E_23d.i + 5./2.*g1*mh2*n_CuB_c_01U.i + 8.*g3*mh2*n_CuG_c_01U.i + 9./2.*g2*mh2*n_CuW_c_01U.i, d);
    addz(a, -9./4.*mh2*CHD + 21./2.*mh2*CHbox, 0., dDd);
    addz(a, -1./4.*mh2*CHD + 1./2.*mh2*CHbox, 0., dUu);
    store(f, iYd, a, true);
}
void beta_Ye_dim6(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, mh2 = c.mh2, pdfY = c.pdfY, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    SETM(a, (-6.*g1*g2_2*mh2 + 3./2.*g1*mh2*tr_dD + 9./2.*g1*mh2*tr_eE + 24.*g1_3*mh2)*CeB_c_T[k] + (6.*g1_2*mh2 + 18.*g2_2*mh2 - 15.*lambda*mh2 - 18.*mh2*tr_dD - 6.*mh2*tr_eE - 18.*mh2*tr_uU)*CeH_c_T[k] + (6.*g1_2*g2*mh2 - 27./2.*g2*mh2*tr_dD - 9./2.*g2*mh2*tr_eE - 27./2.*g2_3*mh2)*CeW_c_T[k] + (-9./4.*g1_2*mh2 - 3./4.*g2_2*mh2 + mh2*tr_eE)*Cle_tr03ex_T[k] + 12.*mh2*Cle_tr03eEex_T[k] + (-19./12.*g1_2*mh2 - 9./4.*g2_2*mh2 + 20.*g3_2*mh2 - 3./2.*mh2*tr_eE)*Cledq_c_tr23d_T[k] - 27./4.*mh2*Cledq_c_tr23dDd_T[k] - 21./4.*mh2*Cledq_c_tr23dUu_T[k] + 21./4.*mh2*Clequ1_c_tr23DdU_T[k] + (-49./24.*g1_2*mh2 - 9./8.*g2_2*mh2 - 20.*g3_2*mh2 + 3./2.*mh2*tr_eE)*Clequ1_c_tr23U_T[k] + 27./4.*mh2*Clequ1_c_tr23UuU_T[k] + (-60.*g1_2*mh2 - 36.*g2_2*mh2)*Clequ3_c_tr23U_T[k])
    SETM(m, (-431./72.*g1_2*mh2 + 21./8.*g2_2*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*e[k] + 5./2.*mh2*eEe[k])
    slot<1>(a, CHe, m);
    { Mat x;
      SETM(x, -1./2.*mh2*CHe_peEx[k] + 7./18.*g1_2*mh2*Ced_tr231[k] + 15./2.*mh2*Ced_tr23dDx[k] + 8./9.*g1_2*mh2*Cee_tr231[k] + 4.*mh2*Cee_tr23eEx[k] - 7./9.*g1_2*mh2*Ceu_tr231[k] - 3.*mh2*Ceu_tr23uUx[k] + 7./18.*g1_2*mh2*Cle_tr011[k] + mh2*Cle_tr01Eex[k] + 3./2.*mh2*Cle_tr12E_pex[k] + 27./8.*mh2*Clequ1_tr23ux_pex[k] - 7./18.*g1_2*mh2*Cqe_tr011[k] + 3./2.*mh2*Cqe_tr01Ddx[k] + 3.*mh2*Cqe_tr01Uux[k])
      slot<1>(a, x, e); }
    { Mat x;
      SETM(x, (-859./72.*g1_2*mh2 + 21./8.*g2_2*mh2 - 6.*mh2*tr_dD - 2.*mh2*tr_eE - 6.*mh2*tr_uU)*CHl1[k] + (-39./8.*g1_2*mh2 + 379./24.*g2_2*mh2 - 18.*mh2*tr_dD - 6.*mh2*tr_eE - 18.*mh2*tr_uU)*CHl3[k] + 31./8.*g1*mh2*CeB_re[k] - 15./8.*g2*mh2*CeW_re[k] + 35./18.*g1_2*mh2*Cld_tr231[k] + 3./2.*mh2*Cld_tr23dDx[k] + 35./18.*g1_2*mh2*Cle_tr231[k] + mh2*Cle_tr23eEx[k] - 27./8.*mh2*Cledq_tr23Dx_re[k] + (5./18.*g1_2*mh2 - 1./6.*g2_2*mh2)*Cll_tr121[k] + 35./9.*g1_2*mh2*Cll_tr231[k] + 4.*mh2*Cll_tr23Eex[k] - 35./18.*g1_2*mh2*Clq1_tr231[k] + 15./2.*mh2*Clq1_tr23Ddx[k] - 3.*mh2*Clq1_tr23Uux[k] - 7./2.*g2_2*mh2*Clq3_tr231[k] + 45./2.*mh2*Clq3_tr23Ddx[k] + 9.*mh2*Clq3_tr23Uux[k] - 35./9.*g1_2*mh2*Clu_tr231[k] + 3.*mh2*Clu_tr23uUx[k])
      slotT<0>(a, x, e); }
    { Mat x;
      SETM(x, 29./4.*g1*mh2*CeB_c_T[k] - 3./2.*mh2*CeH_c_T[k] - 63./4.*g2*mh2*CeW_c_T[k] + mh2*Cle_tr03ex_T[k] - 9./4.*mh2*Cledq_c_tr23d_T[k] + 9./4.*mh2*Clequ1_c_tr23U_T[k])
      { Mat y;
        SETM(y, 1./4.*mh2*CHl1[k] + 3./4.*mh2*CHl3[k])
        slotT<0>(x, y, e); }
      slot<1>(a, x, Ee); }
    { Mat x;
      SETM(x, -17./4.*mh2*CHl1[k] - 3./4.*mh2*CHl3[k])
      slotT<0>(a, x, eEe); }
    { Mat x;
      SETM(x, 163./8.*g1*mh2*CeB_c_T[k] - 3./2.*mh2*CeH_c_T[k] - 27./8.*g2*mh2*CeW_c_T[k] + 1./2.*mh2*Cle_tr03ex_T[k] - 9./8.*mh2*Cledq_c_tr23d_T[k] + 9./8.*mh2*Clequ1_c_tr23U_T[k])
      slotT<0>(a, x, eE); }
    addz(a, 3./4.*g1_2*mh2*CHB + (91./36.*g1_2*mh2 + 3.*g2_2*mh2 - 1./2.*lambda*mh2 - 3.*mh2*tr_dD - mh2*tr_eE - 3.*mh2*tr_uU)*CHD + 9./4.*g2_2*mh2*CHW + 9./4.*g1*g2*mh2*CHWB + (-17./36.*g1_2*mh2 - 17./12.*g2_2*mh2 + 2.*lambda*mh2 + 6.*mh2*tr_dD + 2.*mh2*tr_eE + 6.*mh2*tr_uU)*CHbox - 9.*g2_3*mh2*CW + 5.*mh2*n_CHd_01dDx.r + 2./9.*g1_2*mh2*n_CHd_011.r + 5./3.*mh2*n_CHe_01eEx.r + 2./9.*g1_2*mh2*n_CHe_011.r - 5./3.*mh2*n_CHl1_01Eex.r + 2./9.*g1_2*mh2*n_CHl1_011.r - 5.*mh2*n_CHl3_01Eex.r - 2./3.*g2_2*mh2*n_CHl3_011.r - 5.*mh2*n_CHq1_01Ddx.r + 5.*mh2*n_CHq1_01Uux.r - 2./9.*g1_2*mh2*n_CHq1_011.r - 15.*mh2*n_CHq3_01Ddx.r - 15.*mh2*n_CHq3_01Uux.r - 2.*g2_2*mh2*n_CHq3_011.r - 5.*mh2*n_CHu_01uUx.r - 4./9.*g1_2*mh2*n_CHu_011.r + 5.*mh2*n_CHud_01dUx.r + 13.*g1*mh2*n_CdB_01dx.r + 8.*g3*mh2*n_CdG_01dx.r - 9.*g2*mh2*n_CdW_01dx.r + 3.*g1*mh2*n_CeB_01ex.r - 3.*g2*mh2*n_CeW_01ex.r - mh2*n_Cle_03ex_12E.r - 3./2.*mh2*n_Cledq_01ex_23Dx.r + 3./2.*mh2*n_Clequ1_01ex_23ux.r - 6.*mh2*n_Cqd1_03dx_12D.r - 8.*mh2*n_Cqd8_03dx_12D.r - 6.*mh2*n_Cqu1_03ux_12U.r - 8.*mh2*n_Cqu8_03ux_12U.r + 5./2.*g1*mh2*n_CuB_01ux.r + 8.*g3*mh2*n_CuG_01ux.r + 9./2.*g2*mh2*n_CuW_01ux.r + 5.*mh2*n_CHud_c_01uD.r - 1./2.*g1*mh2*n_CdB_c_01D.r + 8.*g3*mh2*n_CdG_c_01D.r + 9./2.*g2*mh2*n_CdW_c_01D.r - 3./2.*g1*mh2*n_CeB_c_01E.r + 3./2.*g2*mh2*n_CeW_c_01E.r + 5./2.*g1*mh2*n_CuB_c_01U.r + 8.*g3*mh2*n_CuG_c_01U.r + 9./2.*g2*mh2*n_CuW_c_01U.r, (45./4.*g1_2*mh2 - 15./8.*g1_2*mh2*pdfY)*CHBtilde + (15./4.*g2_2*mh2 - 9./8.*g2_2*mh2*pdfY)*CHWtilde + (-45./4.*g1*g2*mh2 + 9./8.*g1*g2*mh2*pdfY)*CHWtildeB - 5./8.*g2_3*mh2*pdfY*CWtilde + 5.*mh2*n_CHd_01dDx.i + 2./9.*g1_2*mh2*n_CHd_011.i + 5./3.*mh2*n_CHe_01eEx.i + 2./9.*g1_2*mh2*n_CHe_011.i - 5./3.*mh2*n_CHl1_01Eex.i + 2./9.*g1_2*mh2*n_CHl1_011.i - 5.*mh2*n_CHl3_01Eex.i - 2./3.*g2_2*mh2*n_CHl3_011.i - 5.*mh2*n_CHq1_01Ddx.i + 5.*mh2*n_CHq1_01Uux.i - 2./9.*g1_2*mh2*n_CHq1_011.i - 15.*mh2*n_CHq3_01Ddx.i - 15.*mh2*n_CHq3_01Uux.i - 2.*g2_2*mh2*n_CHq3_011.i - 5.*mh2*n_CHu_01uUx.i - 4./9.*g1_2*mh2*n_CHu_011.i + 5.*mh2*n_CHud_01dUx.i + 13.*g1*mh2*n_CdB_01dx.i + 8.*g3*mh2*n_CdG_01dx.i - 9.*g2*mh2*n_CdW_01dx.i + 3.*g1*mh2*n_CeB_01ex.i - 3.*g2*mh2*n_CeW_01ex.i - mh2*n_Cle_03ex_12E.i - 3./2.*mh2*n_Cledq_01ex_23Dx.i + 3./2.*mh2*n_Clequ1_01ex_23ux.i - 6.*mh2*n_Cqd1_03dx_12D.i - 8.*mh2*n_Cqd8_03dx_12D.i - 6.*mh2*n_Cqu1_03ux_12U.i - 8.*mh2*n_Cqu8_03ux_12U.i + 5./2.*g1*mh2*n_CuB_01ux.i + 8.*g3*mh2*n_CuG_01ux.i + 9./2.*g2*mh2*n_CuW_01ux.i + 5.*mh2*n_CHud_c_01uD.i - 1./2.*g1*mh2*n_CdB_c_01D.i + 8.*g3*mh2*n_CdG_c_01D.i + 9./2.*g2*mh2*n_CdW_c_01D.i - 3./2.*g1*mh2*n_CeB_c_01E.i + 3./2.*g2*mh2*n_CeW_c_01E.i + 5./2.*g1*mh2*n_CuB_c_01U.i + 8.*g3*mh2*n_CuG_c_01U.i + 9./2.*g2*mh2*n_CuW_c_01U.i, e);
    addz(a, -9./4.*mh2*CHD + 21./2.*mh2*CHbox, 0., eEe);
    store(f, iYe, a, true);
}
void beta_CG(double *f)
{
    const double CG = c.CG, g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_uU = c.tr_uU;
    f[layout().C[iCG].comp[0].re] = 2.*((11./4.*g1_2*g3_2 + 27./4.*g2_2*g3_2 - 3.*g3_2*tr_dD - 3.*g3_2*tr_uU + 99./2.*g3_4)*CG + g3_2*n_CdG_01dx.r + g3_2*n_CuG_01ux.r);
}
void beta_CGtilde(double *f)
{
    const double CGtilde = c.CGtilde, g1_2 = c.g1_2, g2_2 = c.g2_2, g3_2 = c.g3_2, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_uU = c.tr_uU;
    f[layout().C[iCGtilde].comp[0].re] = 2.*((11./4.*g1_2*g3_2 + 27./4.*g2_2*g3_2 - 3.*g3_2*tr_dD - 3.*g3_2*tr_uU + 127./2.*g3_4)*CGtilde - 1./3.*g3_2*n_CdG_01dx.i - 1./3.*g3_2*n_CuG_01ux.i);
}
void beta_CW(double *f)
{
    const double CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCW].comp[0].re] = 2.*(-5./2.*g2_3*CHW + 1./4.*g1*g2_2*CHWB + (9./4.*g1_2*g2_2 + 18.*g2_2*g3_2 - 9./4.*g2_2*tr_dD - 3./4.*g2_2*tr_eE - 9./4.*g2_2*tr_uU + 247./12.*g2_4)*CW);
}
void beta_CWtilde(double *f)
{
    const double CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    f[layout().C[iCWtilde].comp[0].re] = 2.*(-5./2.*g2_3*CHWtilde + 1./4.*g1*g2_2*CHWtildeB + (9./4.*g1_2*g2_2 + 18.*g2_2*g3_2 - 9./4.*g2_2*tr_dD - 3./4.*g2_2*tr_eE - 9./4.*g2_2*tr_uU + 893./36.*g2_4)*CWtilde - 2.*g2_2*n_CdW_01dx.i - 2./3.*g2_2*n_CeW_01ex.i - 2.*g2_2*n_CuW_01ux.i);
}
void beta_CH(double *f)
{
    const double CH = c.CH, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g1_5 = c.g1_5, g1_6 = c.g1_6, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g2_6 = c.g2_6, g2_7 = c.g2_7, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, lambda_3 = c.lambda_3, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dDdDdD = c.tr_dDdDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_eEeEeE = c.tr_eEeEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, tr_uUuUuU = c.tr_uUuUuU;
    f[layout().C[iCH].comp[0].re] = 2.*((189./16.*g1_2*g2_2 + 72.*g1_2*lambda + 25./8.*g1_2*tr_dD + 75./8.*g1_2*tr_eE + 85./8.*g1_2*tr_uU + 701./32.*g1_4 + 216.*g2_2*lambda + 135./8.*g2_2*tr_dD + 45./8.*g2_2*tr_eE + 135./8.*g2_2*tr_uU - 3./32.*g2_4 + 60.*g3_2*tr_dD + 60.*g3_2*tr_uU - 324.*lambda*tr_dD - 108.*lambda*tr_eE - 324.*lambda*tr_uU - 1722.*lambda_2 + 63./4.*tr_dDdD - 63./2.*tr_dUuD + 21./4.*tr_eEeE + 63./4.*tr_uUuU)*CH + (-9.*g1_2*g2_2*tr_dD - 11.*g1_2*g2_2*tr_eE - 21.*g1_2*g2_2*tr_uU - 331./6.*g1_2*g2_2*lambda + 385./24.*g1_2*g2_4 - 25./3.*g1_2*lambda*tr_dD - 25.*g1_2*lambda*tr_eE - 85./3.*g1_2*lambda*tr_uU - 88.*g1_2*lambda_2 - 8./3.*g1_2*tr_dDdD + 8.*g1_2*tr_eEeE + 16./3.*g1_2*tr_uUuU + 655./12.*g1_4*g2_2 - 851./6.*g1_4*lambda - 5.*g1_4*tr_dD + 25.*g1_4*tr_eE + 19.*g1_4*tr_uU + 411./8.*g1_6)*CHB + (-9./4.*g1_2*g2_2*tr_dD - 11./4.*g1_2*g2_2*tr_eE - 21./4.*g1_2*g2_2*tr_uU - 6505./216.*g1_2*g2_2*lambda + 11.*g1_2*g2_4 - 9.*g1_2*lambda*tr_dD - 3.*g1_2*lambda*tr_eE - 9.*g1_2*lambda*tr_uU - 3.*g1_2*lambda_2 + 767./48.*g1_4*g2_2 - 1427./48.*g1_4*lambda - 5./8.*g1_4*tr_dD + 25./8.*g1_4*tr_eE + 19./8.*g1_4*tr_uU + 73./8.*g1_6 + 18.*g2_2*lambda*tr_dD + 6.*g2_2*lambda*tr_eE + 18.*g2_2*lambda*tr_uU + 123.*g2_2*lambda_2 + 385./48.*g2_4*lambda + 3./8.*g2_4*tr_dD + 1./8.*g2_4*tr_eE + 3./8.*g2_4*tr_uU - 305./48.*g2_6 + 24.*lambda*tr_dDdD - 60.*lambda*tr_dUuD + 8.*lambda*tr_eEeE + 24.*lambda*tr_uUuU - 192.*lambda_2*tr_dD - 64.*lambda_2*tr_eE - 192.*lambda_2*tr_uU - 996.*lambda_3 + 12.*tr_dDdDdD + 4.*tr_eEeEeE + 12.*tr_uUuUuU)*CHD + (-160.*g3_2*lambda*tr_dD - 160.*g3_2*lambda*tr_uU + 64.*g3_2*tr_dDdD + 64.*g3_2*tr_uUuU)*CHG + (-9.*g1_2*g2_2*tr_dD - 11.*g1_2*g2_2*tr_eE - 21.*g1_2*g2_2*tr_uU - 121./2.*g1_2*g2_2*lambda + 385./12.*g1_2*g2_4 + 655./24.*g1_4*g2_2 - 45.*g2_2*lambda*tr_dD - 15.*g2_2*lambda*tr_eE - 45.*g2_2*lambda*tr_uU - 360.*g2_2*lambda_2 - 103./6.*g2_4*lambda + 9.*g2_4*tr_dD + 3.*g2_4*tr_eE + 9.*g2_4*tr_uU - 819./8.*g2_6)*CHW + (-4.*g1*g2*tr_dDdD - 4.*g1*g2*tr_eEeE - 8.*g1*g2*tr_uUuU + 55.*g1*g2*lambda*tr_dD + 41.*g1*g2*lambda*tr_eE + 89.*g1*g2*lambda*tr_uU + 32.*g1*g2*lambda_2 - 3.*g1*g2_3*tr_dD - 5.*g1*g2_3*tr_eE - 9.*g1*g2_3*tr_uU - 88.*g1*g2_3*lambda - 25./24.*g1*g2_5 - 7.*g1_3*g2*tr_dD + 7.*g1_3*g2*tr_eE - g1_3*g2*tr_uU - 641./3.*g1_3*g2*lambda + 589./12.*g1_3*g2_3 + 959./24.*g1_5*g2)*CHWB + (-2155./54.*g1_2*g2_2*lambda + 13./2.*g1_2*g2_4 - 120.*g1_2*lambda_2 + 13./2.*g1_4*g2_2 - 361./12.*g1_4*lambda + 13./6.*g1_6 - 38.*g2_2*lambda*tr_dD - 38./3.*g2_2*lambda*tr_eE - 38.*g2_2*lambda*tr_uU - 1352./3.*g2_2*lambda_2 - 325./12.*g2_4*lambda + 13./2.*g2_6 - 87.*lambda*tr_dDdD + 66.*lambda*tr_dUuD - 29.*lambda*tr_eEeE - 87.*lambda*tr_uUuU + 648.*lambda_2*tr_dD + 216.*lambda_2*tr_eE + 648.*lambda_2*tr_uU + 3984.*lambda_3 - 48.*tr_dDdDdD - 16.*tr_eEeEeE - 48.*tr_uUuUuU)*CHbox + (-21./2.*g1_2*g2_3*lambda - 3.*g1_2*g2_5 + 3.*g1_4*g2_3 + 36.*g2_3*lambda*tr_dD + 12.*g2_3*lambda*tr_eE + 36.*g2_3*lambda*tr_uU - 78.*g2_3*lambda_2 + 125./6.*g2_5*lambda - 63./2.*g2_7)*CW + (9.*g1_2*g2_2 - 5.*g1_2*lambda + 3./2.*g1_4 + 23./3.*g2_2*lambda + 15./2.*g2_4 + 8.*lambda_2)*n_CHd_01dDx.r + (2.*g1_2 + 6.*g2_2 - 48.*lambda)*n_CHd_01dDdDx.r + 6.*lambda*n_CHd_01dUuDx.r + (92./27.*g1_2*g2_2*lambda - 2./3.*g1_2*g2_4 + 8./3.*g1_2*lambda_2 - 4./3.*g1_4*g2_2 + 10./3.*g1_4*lambda - 2./3.*g1_6)*n_CHd_011.r + (-g1_2*g2_2 + 21.*g1_2*lambda - 7./2.*g1_4 + 23./9.*g2_2*lambda + 5./2.*g2_4 + 8./3.*lambda_2)*n_CHe_01eEx.r + (-2.*g1_2 + 2.*g2_2 - 16.*lambda)*n_CHe_01eEeEx.r + (92./27.*g1_2*g2_2*lambda - 2./3.*g1_2*g2_4 + 8./3.*g1_2*lambda_2 - 4./3.*g1_4*g2_2 + 10./3.*g1_4*lambda - 2./3.*g1_6)*n_CHe_011.r + (-5.*g1_2*g2_2 + 30.*g1_2*lambda - 11./2.*g1_4 + 34./9.*g2_2*lambda + 1./2.*g2_4 - 8./3.*lambda_2)*n_CHl1_01Eex.r + (-4.*g1_2 + 14.*lambda)*n_CHl1_01EeEex.r + (92./27.*g1_2*g2_2*lambda - 2./3.*g1_2*g2_4 + 8./3.*g1_2*lambda_2 - 4./3.*g1_4*g2_2 + 10./3.*g1_4*lambda - 2./3.*g1_6)*n_CHl1_011.r + (-5.*g1_2*g2_2 - 28.*g1_2*lambda - 11./2.*g1_4 - 128./3.*g2_2*lambda + 3./2.*g2_4)*n_CHl3_01Eex.r + (-4.*g1_2 + 56.*lambda)*n_CHl3_01EeEex.r - 4.*n_CHl3_01EeEeEex.r + (-1./3.*g1_2*g2_2*lambda + 4./3.*g1_2*g2_4 + 2./3.*g1_4*g2_2 - 64./3.*g2_2*lambda_2 + 9.*g2_4*lambda + 2.*g2_6)*n_CHl3_011.r + (-3.*g1_2*g2_2 + 22.*g1_2*lambda - 9./2.*g1_4 + 34./3.*g2_2*lambda + 3./2.*g2_4 - 8.*lambda_2)*n_CHq1_01Ddx.r + (-4.*g1_2 + 42.*lambda)*n_CHq1_01DdDdx.r + (9.*g1_2*g2_2 - 56.*g1_2*lambda + 21./2.*g1_4 - 34./3.*g2_2*lambda - 3./2.*g2_4 + 8.*lambda_2)*n_CHq1_01Uux.r + (8.*g1_2 - 42.*lambda)*n_CHq1_01UuUux.r + (-92./27.*g1_2*g2_2*lambda + 2./3.*g1_2*g2_4 - 8./3.*g1_2*lambda_2 + 4./3.*g1_4*g2_2 - 10./3.*g1_4*lambda + 2./3.*g1_6)*n_CHq1_011.r + (-3.*g1_2*g2_2 + 32./3.*g1_2*lambda - 9./2.*g1_4 - 128.*g2_2*lambda + 9./2.*g2_4 - 160.*g3_2*lambda)*n_CHq3_01Ddx.r + (-4.*g1_2 + 168.*lambda)*n_CHq3_01DdDdx.r - 12.*n_CHq3_01DdDdDdx.r + 12.*n_CHq3_01UuDdDdx.r + 132.*lambda*n_CHq3_01UuDdx.r + 12.*n_CHq3_01UuUuDdx.r + (-9.*g1_2*g2_2 - 70./3.*g1_2*lambda - 21./2.*g1_4 - 128.*g2_2*lambda + 9./2.*g2_4 - 160.*g3_2*lambda)*n_CHq3_01Uux.r + (-8.*g1_2 + 168.*lambda)*n_CHq3_01UuUux.r - 12.*n_CHq3_01UuUuUux.r + (-19./3.*g1_2*g2_2*lambda + 4.*g1_2*g2_4 + 2.*g1_4*g2_2 + 32.*g2_2*g3_2*lambda - 64.*g2_2*lambda_2 + 27.*g2_4*lambda + 6.*g2_6)*n_CHq3_011.r - 6.*lambda*n_CHu_01uDdUx.r + (-3.*g1_2*g2_2 - 29.*g1_2*lambda + 9./2.*g1_4 - 23./3.*g2_2*lambda - 15./2.*g2_4 - 8.*lambda_2)*n_CHu_01uUx.r + (2.*g1_2 - 6.*g2_2 + 48.*lambda)*n_CHu_01uUuUx.r + (-184./27.*g1_2*g2_2*lambda + 4./3.*g1_2*g2_4 - 16./3.*g1_2*lambda_2 + 8./3.*g1_4*g2_2 - 20./3.*g1_4*lambda + 4./3.*g1_6)*n_CHu_011.r + (118./3.*g1_2*lambda - 116./3.*g2_2*lambda + 15.*g2_4 + 160.*g3_2*lambda - 8.*lambda_2)*n_CHud_01dUx.r + (6.*g2_2 - 96.*lambda)*n_CHud_01dDdUx.r + (6.*g2_2 - 96.*lambda)*n_CHud_01dUuUx.r + (-6.*g1*g2_2 - 40.*g1*lambda + 2.*g1_3)*n_CdB_01dDdx.r - 8.*g1*n_CdB_01dDdDdx.r + (64./3.*g1*g2_2*lambda - 15./2.*g1*g2_4 - 4.*g1*lambda_2 - 5.*g1_3*g2_2 - 6.*g1_3*lambda + 5./2.*g1_5)*n_CdB_01dx.r - 78.*g1*lambda*n_CdB_01dUux.r - 224.*g3*lambda*n_CdG_01dDdx.r + 128.*g3*n_CdG_01dDdDdx.r + (128./3.*g2_2*g3*lambda + 64.*g3*lambda_2)*n_CdG_01dx.r - 192.*g3*lambda*n_CdG_01dUux.r + (8./3.*g1_2 - 64.*g3_2 + 6.*lambda)*n_CdH_01dDdx.r + 138.*n_CdH_01dDdDdx.r - 6.*n_CdH_01dUuDdx.r + (9./2.*g1_2*g2_2 + 25./6.*g1_2*lambda + 5./4.*g1_4 + 81./2.*g2_2*lambda - 9./4.*g2_4 + 80.*g3_2*lambda - 312.*lambda_2)*n_CdH_01dx.r - 60.*lambda*n_CdH_01dUux.r - 6.*n_CdH_01dDdUux.r - 6.*n_CdH_01dUuUux.r + (2.*g1_2*g2 - 6.*g2*lambda + 18.*g2_3)*n_CdW_01dDdx.r + 36.*g2*n_CdW_01dDdDdx.r + (-10.*g1_2*g2*lambda - 5.*g1_2*g2_3 + 5./2.*g1_4*g2 + 36.*g2*lambda_2 + 8.*g2_3*lambda - 45./2.*g2_5)*n_CdW_01dx.r + (84.*g2*lambda - 36.*g2_3)*n_CdW_01dUux.r + 48.*g2*n_CdW_01dDdUux.r - 12.*g2*n_CdW_01dUuUux.r + (-2.*g1*g2_2 + 24.*g1*lambda + 6.*g1_3)*n_CeB_01eEex.r - 24.*g1*n_CeB_01eEeEex.r + (-5./2.*g1*g2_4 - 12.*g1*lambda_2 + 5.*g1_3*g2_2 - 18.*g1_3*lambda + 15./2.*g1_5)*n_CeB_01ex.r + (-8.*g1_2 + 2.*lambda)*n_CeH_01eEex.r + 46.*n_CeH_01eEeEex.r + (11./2.*g1_2*g2_2 + 25./2.*g1_2*lambda - 25./4.*g1_4 + 27./2.*g2_2*lambda - 3./4.*g2_4 - 104.*lambda_2)*n_CeH_01ex.r + (6.*g1_2*g2 - 2.*g2*lambda + 6.*g2_3)*n_CeW_01eEex.r + 12.*g2*n_CeW_01eEeEex.r + (-30.*g1_2*g2*lambda + 5.*g1_2*g2_3 + 15./2.*g1_4*g2 + 12.*g2*lambda_2 + 8./3.*g2_3*lambda - 15./2.*g2_5)*n_CeW_01ex.r - 8.*n_Cle_03eEex_12EeE.r + 16.*lambda*n_Cle_03eEex_12E.r - 8.*lambda_2*n_Cle_03ex_12E.r + 8.*lambda*n_Cll_03Eex_12Ee.r - 16./3.*g2_2*lambda*n_Cll_031_12Ee.r + 8./9.*g2_4*lambda*n_Cll_031_121.r - 24.*n_Cqd1_03dDdx_12DdD.r + 48.*lambda*n_Cqd1_03dDdx_12D.r - 24.*lambda_2*n_Cqd1_03dx_12D.r - 32.*n_Cqd8_03dDdx_12DdD.r + 64.*lambda*n_Cqd8_03dDdx_12D.r - 32.*lambda_2*n_Cqd8_03dx_12D.r + 24.*lambda*n_Cqq1_03Ddx_12Dd.r + 48.*lambda*n_Cqq1_03Ddx_12Uu.r + 24.*lambda*n_Cqq1_03Uux_12Uu.r - 16.*g2_2*lambda*n_Cqq1_031_12Dd.r - 16.*g2_2*lambda*n_Cqq1_031_12Uu.r + 8./3.*g2_4*lambda*n_Cqq1_031_121.r - 24.*lambda*n_Cqq3_03Ddx_12Dd.r - 48.*lambda*n_Cqq3_03Ddx_12Uu.r - 24.*lambda*n_Cqq3_03Uux_12Uu.r + 16.*g2_2*lambda*n_Cqq3_031_12Dd.r + 16.*g2_2*lambda*n_Cqq3_031_12Uu.r - 8./3.*g2_4*lambda*n_Cqq3_031_121.r - 24.*n_Cqu1_03uUux_12UuU.r + 48.*lambda*n_Cqu1_03uUux_12U.r - 24.*lambda_2*n_Cqu1_03ux_12U.r - 32.*n_Cqu8_03uUux_12UuU.r + 64.*lambda*n_Cqu8_03uUux_12U.r - 32.*lambda_2*n_Cqu8_03ux_12U.r + 30.*g1*lambda*n_CuB_01uDdx.r + (6.*g1*g2_2 - 16.*g1*lambda - 10.*g1_3)*n_CuB_01uUux.r + 40.*g1*n_CuB_01uUuUux.r + (-32./3.*g1*g2_2*lambda + 15./2.*g1*g2_4 + 20.*g1*lambda_2 - 5.*g1_3*g2_2 + 30.*g1_3*lambda - 25./2.*g1_5)*n_CuB_01ux.r - 192.*g3*lambda*n_CuG_01uDdx.r - 224.*g3*lambda*n_CuG_01uUux.r + 128.*g3*n_CuG_01uUuUux.r + (128./3.*g2_2*g3*lambda + 64.*g3*lambda_2)*n_CuG_01ux.r - 6.*n_CuH_01uDdDdx.r - 60.*lambda*n_CuH_01uDdx.r - 6.*n_CuH_01uUuDdx.r - 6.*n_CuH_01uDdUux.r + (-16./3.*g1_2 - 64.*g3_2 + 6.*lambda)*n_CuH_01uUux.r + 138.*n_CuH_01uUuUux.r + (21./2.*g1_2*g2_2 + 85./6.*g1_2*lambda - 19./4.*g1_4 + 81./2.*g2_2*lambda - 9./4.*g2_4 + 80.*g3_2*lambda - 312.*lambda_2)*n_CuH_01ux.r - 12.*g2*n_CuW_01uDdDdx.r + (84.*g2*lambda - 36.*g2_3)*n_CuW_01uDdx.r + 48.*g2*n_CuW_01uUuDdx.r + (10.*g1_2*g2 - 6.*g2*lambda + 18.*g2_3)*n_CuW_01uUux.r + 36.*g2*n_CuW_01uUuUux.r + (-50.*g1_2*g2*lambda + 5.*g1_2*g2_3 + 25./2.*g1_4*g2 + 36.*g2*lambda_2 + 8.*g2_3*lambda - 45./2.*g2_5)*n_CuW_01ux.r + 48.*lambda*n_Cud1_03dUx_12uD.r + 64.*lambda*n_Cud8_03dUx_12uD.r);
}
void beta_CHbox(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[iCHbox].comp[0].re] = 2.*((19./2.*g1_2*g2_2 - 36.*g1_2*lambda - 13./2.*g1_2*tr_dD + 9./2.*g1_2*tr_eE - 1./2.*g1_2*tr_uU + 149./6.*g1_4)*CHB + (-65./72.*g1_2*g2_2 - 20./3.*g1_2*lambda - 5./2.*g1_2*tr_dD - 5./6.*g1_2*tr_eE - 5./2.*g1_2*tr_uU - 124./27.*g1_4 + 9./4.*g2_2*tr_dD + 3./4.*g2_2*tr_eE + 9./4.*g2_2*tr_uU - 3.*lambda*tr_dD - lambda*tr_eE - 3.*lambda*tr_uU + 21./8.*tr_dDdD - 33./4.*tr_dUuD + 7./8.*tr_eEeE + 21./8.*tr_uUuU)*CHD + (48.*g3_2*tr_dD + 48.*g3_2*tr_uU)*CHG + (19./2.*g1_2*g2_2 - 108.*g2_2*lambda - 27./2.*g2_2*tr_dD - 9./2.*g2_2*tr_eE - 27./2.*g2_2*tr_uU + 31./2.*g2_4)*CHW + (15./2.*g1*g2*tr_dD + 9./2.*g1*g2*tr_eE + 21./2.*g1*g2*tr_uU - 12.*g1*g2*lambda + 2.*g1*g2_3 - 8.*g1_3*g2)*CHWB + (523./144.*g1_2*g2_2 + 11.*g1_2*lambda - 8./3.*g1_2*tr_dD + 14./3.*g1_2*tr_eE + 7./3.*g1_2*tr_uU + 5545./864.*g1_4 + 33.*g2_2*lambda - 3.*g2_2*tr_dD - g2_2*tr_eE - 3.*g2_2*tr_uU + 339./32.*g2_4 + 40.*g3_2*tr_dD + 40.*g3_2*tr_uU - 72.*lambda*tr_dD - 24.*lambda*tr_eE - 72.*lambda*tr_uU - 102.*lambda_2 - 21./4.*tr_dDdD - 9./2.*tr_dUuD - 7./4.*tr_eEeE - 21./4.*tr_uUuU)*CHbox + (-g1_2*g2_3 - 36.*g2_3*lambda + 27./2.*g2_3*tr_dD + 9./2.*g2_3*tr_eE + 27./2.*g2_3*tr_uU - 4.*g2_5)*CW + (1./24.*g1_2 + 41./8.*g2_2 + 20.*g3_2 - 6.*lambda)*n_CHd_01dDx.r - 21.*n_CHd_01dDdDx.r + 3.*n_CHd_01dUuDx.r + (5./18.*g1_2*g2_2 - 4./3.*g1_2*g3_2 + 10./3.*g1_2*lambda + 4./27.*g1_4)*n_CHd_011.r + (545./72.*g1_2 + 41./24.*g2_2 - 2.*lambda)*n_CHe_01eEx.r - 7.*n_CHe_01eEeEx.r + (5./18.*g1_2*g2_2 + 10./3.*g1_2*lambda - 20./27.*g1_4)*n_CHe_011.r + (229./72.*g1_2 + 25./24.*g2_2 + 2.*lambda)*n_CHl1_01Eex.r + 13./2.*n_CHl1_01EeEex.r + (-17./36.*g1_2*g2_2 + 10./3.*g1_2*lambda + 1./108.*g1_4)*n_CHl1_011.r + (-287./24.*g1_2 - 119./8.*g2_2 + 6.*lambda)*n_CHl3_01Eex.r + 15.*n_CHl3_01EeEex.r + (17./36.*g1_2*g2_2 - 10.*g2_2*lambda + 27./4.*g2_4)*n_CHl3_011.r + (85./24.*g1_2 + 25./8.*g2_2 - 20.*g3_2 + 6.*lambda)*n_CHq1_01Ddx.r + 39./2.*n_CHq1_01DdDdx.r + (-197./24.*g1_2 - 25./8.*g2_2 + 20.*g3_2 - 6.*lambda)*n_CHq1_01Uux.r - 39./2.*n_CHq1_01UuUux.r + (17./36.*g1_2*g2_2 + 4./3.*g1_2*g3_2 - 10./3.*g1_2*lambda - 25./108.*g1_4)*n_CHq1_011.r + (1./8.*g1_2 - 357./8.*g2_2 - 60.*g3_2 + 18.*lambda)*n_CHq3_01Ddx.r + 45.*n_CHq3_01DdDdx.r + 18.*n_CHq3_01UuDdx.r + (-103./8.*g1_2 - 357./8.*g2_2 - 60.*g3_2 + 18.*lambda)*n_CHq3_01Uux.r + 45.*n_CHq3_01UuUux.r + (-7./12.*g1_2*g2_2 + 12.*g2_2*g3_2 - 30.*g2_2*lambda + 81./4.*g2_4)*n_CHq3_011.r - 3.*n_CHu_01uDdUx.r + (-233./24.*g1_2 - 41./8.*g2_2 - 20.*g3_2 + 6.*lambda)*n_CHu_01uUx.r + 21.*n_CHu_01uUuUx.r + (-5./9.*g1_2*g2_2 + 8./3.*g1_2*g3_2 - 20./3.*g1_2*lambda + 10./27.*g1_4)*n_CHu_011.r + (45./4.*g1_2 + 41./4.*g2_2 + 40.*g3_2 - 12.*lambda)*n_CHud_01dUx.r - 18.*n_CHud_01dDdUx.r - 18.*n_CHud_01dUuUx.r - 12.*g1*n_CdB_01dDdx.r + (23./4.*g1*g2_2 - 11./12.*g1_3)*n_CdB_01dx.r - 21.*g1*n_CdB_01dUux.r - 48.*g3*n_CdG_01dDdx.r + (16./3.*g1_2*g3 + 16.*g2_2*g3)*n_CdG_01dx.r - 48.*g3*n_CdG_01dUux.r + (9./2.*g1_2 + 27./2.*g2_2 - 18.*lambda)*n_CdH_01dx.r - 9.*n_CdH_01dUux.r + 18.*g2*n_CdW_01dDdx.r + (3./4.*g1_2*g2 - 69./4.*g2_3)*n_CdW_01dx.r + 45.*g2*n_CdW_01dUux.r + 6.*n_Cdd_03dDx_12dD.r - 4./3.*g1_2*n_Cdd_031_12dD.r + 2./27.*g1_4*n_Cdd_031_121.r + 4.*g1*n_CeB_01eEex.r + (-3./4.*g1*g2_2 - 11./4.*g1_3)*n_CeB_01ex.r + (3./2.*g1_2 + 9./2.*g2_2 - 6.*lambda)*n_CeH_01ex.r + 6.*g2*n_CeW_01eEex.r + (-23./4.*g1_2*g2 - 23./4.*g2_3)*n_CeW_01ex.r + 2.*n_Cee_01eEx_23eEx.r - 4./3.*g1_2*n_Cee_011_23eEx.r + 2./9.*g1_4*n_Cee_011_231.r + 4.*n_Cll_03Eex_12Ee.r + (2./3.*g1_2 - 2.*g2_2)*n_Cll_031_12Ee.r + (1./9.*g1_4 + 1./3.*g2_4)*n_Cll_031_121.r + 12.*n_Cqq1_03Ddx_12Dd.r + 12.*n_Cqq1_03Ddx_12Uu.r + 12.*n_Cqq1_03Uux_12Uu.r + (-2./3.*g1_2 - 6.*g2_2)*n_Cqq1_031_12Dd.r + (2./3.*g1_2 - 6.*g2_2)*n_Cqq1_031_12Uu.r + (1./27.*g1_4 + g2_4)*n_Cqq1_031_121.r - 36.*n_Cqq3_03Ddx_12Uu.r + (-2.*g1_2 + 6.*g2_2)*n_Cqq3_031_12Dd.r + (2.*g1_2 + 6.*g2_2)*n_Cqq3_031_12Uu.r + (1./9.*g1_4 - g2_4)*n_Cqq3_031_121.r + 9.*g1*n_CuB_01uDdx.r + (-7./4.*g1*g2_2 + 55./12.*g1_3)*n_CuB_01ux.r - 48.*g3*n_CuG_01uDdx.r - 48.*g3*n_CuG_01uUux.r + (16./3.*g1_2*g3 + 16.*g2_2*g3)*n_CuG_01ux.r - 9.*n_CuH_01uDdx.r + (9./2.*g1_2 + 27./2.*g2_2 - 18.*lambda)*n_CuH_01ux.r + 45.*g2*n_CuW_01uDdx.r + 18.*g2*n_CuW_01uUux.r + (-33./4.*g1_2*g2 - 69./4.*g2_3)*n_CuW_01ux.r + 12.*n_Cud1_03dUx_12uD.r + 16.*n_Cud8_03dUx_12uD.r + 6.*n_Cuu_03uUx_12uU.r - 8./3.*g1_2*n_Cuu_031_12uU.r + 8./27.*g1_4*n_Cuu_031_121.r);
}
void beta_CHD(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[iCHD].comp[0].re] = 2.*((6.*g1_2*g2_2 - 48.*g1_2*lambda + 16./3.*g1_4)*CHB + (41./4.*g1_2*g2_2 + 5./2.*g1_2*lambda + 13./12.*g1_2*tr_dD + 71./12.*g1_2*tr_eE + 73./12.*g1_2*tr_uU + 2099./432.*g1_4 - 45./2.*g2_2*lambda - 45./4.*g2_2*tr_dD - 15./4.*g2_2*tr_eE - 45./4.*g2_2*tr_uU - 121./16.*g2_4 + 40.*g3_2*tr_dD + 40.*g3_2*tr_uU - 42.*lambda*tr_dD - 14.*lambda*tr_eE - 42.*lambda*tr_uU - 72.*lambda_2 - 21./2.*tr_dDdD + 36.*tr_dUuD - 7./2.*tr_eEeE - 21./2.*tr_uUuU)*CHD + 14.*g1_2*g2_2*CHW + (-30.*g1*g2*tr_dD - 18.*g1*g2*tr_eE - 42.*g1*g2*tr_uU - 96.*g1*g2*lambda - 10.*g1*g2_3 + 56.*g1_3*g2)*CHWB + (-227./18.*g1_2*g2_2 - 136./3.*g1_2*lambda - 19.*g1_2*tr_dD - 19./3.*g1_2*tr_eE - 19.*g1_2*tr_uU - 415./27.*g1_4 + 33./2.*tr_dDdD - 33.*tr_dUuD + 11./2.*tr_eEeE + 33./2.*tr_uUuU)*CHbox - 13.*g1_2*g2_3*CW + (-4./3.*g1_2 - 27.*g2_2 + 80.*g3_2 - 12.*lambda)*n_CHd_01dDx.r - 57.*n_CHd_01dDdDx.r + 3.*n_CHd_01dUuDx.r + (1./2.*g1_2*g2_2 - 16./3.*g1_2*g3_2 + 20./3.*g1_2*lambda + 5./54.*g1_4)*n_CHd_011.r + (124./9.*g1_2 - 9.*g2_2 - 4.*lambda)*n_CHe_01eEx.r - 19.*n_CHe_01eEeEx.r + (1./2.*g1_2*g2_2 + 20./3.*g1_2*lambda - 187./54.*g1_4)*n_CHe_011.r + (-61./9.*g1_2 - 3.*g2_2 + 4.*lambda)*n_CHl1_01Eex.r + 20.*n_CHl1_01EeEex.r + (-5./2.*g1_2*g2_2 + 20./3.*g1_2*lambda - 25./54.*g1_4)*n_CHl1_011.r + 59./3.*g1_2*n_CHl3_01Eex.r + 12.*n_CHl3_01EeEex.r - 19./9.*g1_2*g2_2*n_CHl3_011.r + (11./3.*g1_2 - 9.*g2_2 - 80.*g3_2 + 12.*lambda)*n_CHq1_01Ddx.r + 60.*n_CHq1_01DdDdx.r + (5./3.*g1_2 + 9.*g2_2 + 80.*g3_2 - 12.*lambda)*n_CHq1_01Uux.r - 60.*n_CHq1_01UuUux.r + (5./2.*g1_2*g2_2 + 16./3.*g1_2*g3_2 - 20./3.*g1_2*lambda - 23./54.*g1_4)*n_CHq1_011.r + 7.*g1_2*n_CHq3_01Ddx.r + 36.*n_CHq3_01DdDdx.r - 72.*n_CHq3_01UuDdx.r + 33.*g1_2*n_CHq3_01Uux.r + 36.*n_CHq3_01UuUux.r - 19./3.*g1_2*g2_2*n_CHq3_011.r - 3.*n_CHu_01uDdUx.r + (-40./3.*g1_2 + 27.*g2_2 - 80.*g3_2 + 12.*lambda)*n_CHu_01uUx.r + 57.*n_CHu_01uUuUx.r + (-g1_2*g2_2 + 32./3.*g1_2*g3_2 - 40./3.*g1_2*lambda + 67./27.*g1_4)*n_CHu_011.r + (-14.*g1_2 + 27.*g2_2 - 80.*g3_2 + 12.*lambda)*n_CHud_01dUx.r + 27.*n_CHud_01dDdUx.r + 27.*n_CHud_01dUuUx.r + 27.*g1*n_CdB_01dDdx.r + (18.*g1*g2_2 - 11./3.*g1_3)*n_CdB_01dx.r + 33.*g1*n_CdB_01dUux.r - 96.*g3*n_CdG_01dDdx.r + 64./3.*g1_2*g3*n_CdG_01dx.r + 96.*g3*n_CdG_01dUux.r - 9.*n_CdH_01dDdx.r + 9.*g1_2*n_CdH_01dx.r + 9.*n_CdH_01dUux.r - 81.*g2*n_CdW_01dDdx.r + 9.*g1_2*g2*n_CdW_01dx.r + 81.*g2*n_CdW_01dUux.r + 24.*n_Cdd_03dDx_12dD.r - 16./3.*g1_2*n_Cdd_031_12dD.r + 8./27.*g1_4*n_Cdd_031_121.r + 25.*g1*n_CeB_01eEex.r + (6.*g1*g2_2 - 11.*g1_3)*n_CeB_01ex.r - 3.*n_CeH_01eEex.r + 3.*g1_2*n_CeH_01ex.r - 27.*g2*n_CeW_01eEex.r - 5.*g1_2*g2*n_CeW_01ex.r + 8.*n_Cee_01eEx_23eEx.r - 16./3.*g1_2*n_Cee_011_23eEx.r + 8./9.*g1_4*n_Cee_011_231.r + 4.*n_Cll_03Eex_12Ee.r + 8./3.*g1_2*n_Cll_031_12Ee.r + 4./9.*g1_4*n_Cll_031_121.r + 12.*n_Cqq1_03Ddx_12Dd.r - 24.*n_Cqq1_03Ddx_12Uu.r + 12.*n_Cqq1_03Uux_12Uu.r - 8./3.*g1_2*n_Cqq1_031_12Dd.r + 8./3.*g1_2*n_Cqq1_031_12Uu.r + 4./27.*g1_4*n_Cqq1_031_121.r + 36.*n_Cqq3_03Ddx_12Dd.r - 72.*n_Cqq3_03Ddx_12Uu.r + 36.*n_Cqq3_03Uux_12Uu.r - 8.*g1_2*n_Cqq3_031_12Dd.r + 8.*g1_2*n_Cqq3_031_12Uu.r + 4./9.*g1_4*n_Cqq3_031_121.r - 9.*g1*n_CuB_01uDdx.r - 51.*g1*n_CuB_01uUux.r + (-18.*g1*g2_2 + 55./3.*g1_3)*n_CuB_01ux.r + 96.*g3*n_CuG_01uDdx.r - 96.*g3*n_CuG_01uUux.r + 64./3.*g1_2*g3*n_CuG_01ux.r + 9.*n_CuH_01uDdx.r - 9.*n_CuH_01uUux.r + 9.*g1_2*n_CuH_01ux.r + 81.*g2*n_CuW_01uDdx.r - 81.*g2*n_CuW_01uUux.r - 3.*g1_2*g2*n_CuW_01ux.r - 24.*n_Cud1_03dUx_12uD.r - 32.*n_Cud8_03dUx_12uD.r + 24.*n_Cuu_03uUx_12uU.r - 32./3.*g1_2*n_Cuu_031_12uU.r + 32./27.*g1_4*n_Cuu_031_121.r);
}
void beta_CHG(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHbox = c.CHbox, g1 = c.g1, g1_2 = c.g1_2, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[iCHG].comp[0].re] = 2.*((207./2.*g3_3*tr_dD + 207./2.*g3_3*tr_uU)*CG + 11./6.*g1_2*g3_2*CHB + (1./4.*g3_2*tr_dD + 1./4.*g3_2*tr_uU)*CHD + (15./16.*g1_2*g2_2 + 11./6.*g1_2*g3_2 + 12.*g1_2*lambda + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 557./96.*g1_4 + 9./2.*g2_2*g3_2 + 36.*g2_2*lambda + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 145./32.*g2_4 + 16.*g3_2*tr_dD + 16.*g3_2*tr_uU - 52.*g3_4 - 36.*lambda*tr_dD - 12.*lambda*tr_eE - 36.*lambda*tr_uU - 30.*lambda_2 - 27./4.*tr_dDdD - 21./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHG + 9./2.*g2_2*g3_2*CHW + (-1./2.*g3_2*tr_dD - 1./2.*g3_2*tr_uU)*CHbox + 1./2.*g3_2*n_CHd_01dDx.r - 1./6.*g1_2*g3_2*n_CHd_011.r - 1./2.*g3_2*n_CHq1_01Ddx.r + 1./2.*g3_2*n_CHq1_01Uux.r + 1./6.*g1_2*g3_2*n_CHq1_011.r - 3./2.*g3_2*n_CHq3_01Ddx.r - 3./2.*g3_2*n_CHq3_01Uux.r + 3./2.*g2_2*g3_2*n_CHq3_011.r - 1./2.*g3_2*n_CHu_01uUx.r + 1./3.*g1_2*g3_2*n_CHu_011.r + g3_2*n_CHud_01dUx.r - 1./6.*g1*g3_2*n_CdB_01dx.r + 15.*g3*n_CdG_01dDdx.r + (5./18.*g1_2*g3 - 3./2.*g2_2*g3 - 6.*g3*lambda - 46.*g3_3)*n_CdG_01dx.r - 2.*g3*n_CdG_01dUux.r + 3./2.*g3_2*n_CdH_01dx.r + 3./2.*g2*g3_2*n_CdW_01dx.r - 2.*g3_2*n_Cqd1_03dx_12D.r + 1./3.*g3_2*n_Cqd8_03dx_12D.r - 2.*g3_2*n_Cqu1_03ux_12U.r + 1./3.*g3_2*n_Cqu8_03ux_12U.r + 5./6.*g1*g3_2*n_CuB_01ux.r - 2.*g3*n_CuG_01uDdx.r + 15.*g3*n_CuG_01uUux.r + (-37./18.*g1_2*g3 - 3./2.*g2_2*g3 - 6.*g3*lambda - 46.*g3_3)*n_CuG_01ux.r + 3./2.*g3_2*n_CuH_01ux.r + 3./2.*g2*g3_2*n_CuW_01ux.r);
}
void beta_CHB(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    f[layout().C[iCHB].comp[0].re] = 2.*((123./16.*g1_2*g2_2 + 44./3.*g1_2*g3_2 - 35./8.*g1_2*tr_dD - 25./8.*g1_2*tr_eE - 47./8.*g1_2*tr_uU + 7699./288.*g1_4 + 36.*g2_2*lambda + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 145./32.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 36.*lambda*tr_dD - 12.*lambda*tr_eE - 36.*lambda*tr_uU - 30.*lambda_2 - 27./4.*tr_dDdD - 21./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHB + (-3./8.*g1_2*g2_2 - g1_2*lambda + 5./48.*g1_2*tr_dD + 5./16.*g1_2*tr_eE + 17./48.*g1_2*tr_uU + 23./72.*g1_4)*CHD + 44./3.*g1_2*g3_2*CHG + 33./8.*g1_2*g2_2*CHW + (-51./8.*g1*g2*tr_dD - 9./8.*g1*g2*tr_eE - 39./8.*g1*g2*tr_uU - 9.*g1*g2*lambda + 113./12.*g1*g2_3 + 3./4.*g1_3*g2)*CHWB + (4./3.*g1_2*g2_2 - 2.*g1_2*lambda - 5./24.*g1_2*tr_dD - 5./8.*g1_2*tr_eE - 17./24.*g1_2*tr_uU - 1./18.*g1_4)*CHbox + 45./16.*g1_2*g2_3*CW + 35./24.*g1_2*n_CHd_01dDx.r - 7./18.*g1_4*n_CHd_011.r + 41./24.*g1_2*n_CHe_01eEx.r - 23./18.*g1_4*n_CHe_011.r - 5./24.*g1_2*n_CHl1_01Eex.r - 19./36.*g1_4*n_CHl1_011.r - 5./8.*g1_2*n_CHl3_01Eex.r + 19./12.*g1_2*g2_2*n_CHl3_011.r - 23./24.*g1_2*n_CHq1_01Ddx.r + 11./24.*g1_2*n_CHq1_01Uux.r + 11./36.*g1_4*n_CHq1_011.r - 23./8.*g1_2*n_CHq3_01Ddx.r - 11./8.*g1_2*n_CHq3_01Uux.r + 11./4.*g1_2*g2_2*n_CHq3_011.r - 71./24.*g1_2*n_CHu_01uUx.r + 13./9.*g1_4*n_CHu_011.r - 19./12.*g1_2*n_CHud_01dUx.r - 9./2.*g1*n_CdB_01dDdx.r + (-15./4.*g1*g2_2 + 28./3.*g1*g3_2 + 3.*g1*lambda + 2./3.*g1_3)*n_CdB_01dx.r + 17./2.*g1*n_CdB_01dUux.r - 8./9.*g1_2*g3*n_CdG_01dx.r + 5./8.*g1_2*n_CdH_01dx.r + 1./4.*g1_2*g2*n_CdW_01dx.r - 43./2.*g1*n_CeB_01eEex.r + (3./4.*g1*g2_2 + 9.*g1*lambda + 12.*g1_3)*n_CeB_01ex.r + 15./8.*g1_2*n_CeH_01ex.r + 15./4.*g1_2*g2*n_CeW_01ex.r - 9./4.*g1_2*n_Cle_03ex_12E.r + 15.*g1_2*xdip*n_Clequ3_01ex_23ux.r - 1./12.*g1_2*n_Cqd1_03dx_12D.r - 1./9.*g1_2*n_Cqd8_03dx_12D.r - 25./12.*g1_2*n_Cqu1_03ux_12U.r - 25./9.*g1_2*n_Cqu8_03ux_12U.r - 25./2.*g1*n_CuB_01uDdx.r + 69./2.*g1*n_CuB_01uUux.r + (3./4.*g1*g2_2 - 140./3.*g1*g3_2 - 15.*g1*lambda - 25./3.*g1_3)*n_CuB_01ux.r + 16./9.*g1_2*g3*n_CuG_01ux.r + 17./8.*g1_2*n_CuH_01ux.r + 19./4.*g1_2*g2*n_CuW_01ux.r);
}
void beta_CHW(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    f[layout().C[iCHW].comp[0].re] = 2.*(11./8.*g1_2*g2_2*CHB + (7./36.*g1_2*g2_2 + 3./16.*g2_2*tr_dD + 1./16.*g2_2*tr_eE + 3./16.*g2_2*tr_uU)*CHD + 12.*g2_2*g3_2*CHG + (51./16.*g1_2*g2_2 + 12.*g1_2*lambda + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 557./96.*g1_4 + 12.*g2_2*g3_2 + 24.*g2_2*lambda - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU + 6491./288.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 36.*lambda*tr_dD - 12.*lambda*tr_eE - 36.*lambda*tr_uU - 30.*lambda_2 - 27./4.*tr_dDdD - 21./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHW + (-17./8.*g1*g2*tr_dD - 3./8.*g1*g2*tr_eE - 13./8.*g1*g2*tr_uU - 3.*g1*g2*lambda + 5.*g1*g2_3 - 19./36.*g1_3*g2)*CHWB + (4./9.*g1_2*g2_2 - 2.*g2_2*lambda - 3./8.*g2_2*tr_dD - 1./8.*g2_2*tr_eE - 3./8.*g2_2*tr_uU + 1./2.*g2_4)*CHbox + (177./16.*g1_2*g2_3 - 171./2.*g2_3*lambda + 9./4.*g2_3*tr_dD + 3./4.*g2_3*tr_eE + 9./4.*g2_3*tr_uU - 515./12.*g2_5)*CW + 5./8.*g2_2*n_CHd_01dDx.r - 5./18.*g1_2*g2_2*n_CHd_011.r + 5./24.*g2_2*n_CHe_01eEx.r - 5./18.*g1_2*g2_2*n_CHe_011.r - 17./24.*g2_2*n_CHl1_01Eex.r - 19./36.*g1_2*g2_2*n_CHl1_011.r - 1./8.*g2_2*n_CHl3_01Eex.r + 9./4.*g2_4*n_CHl3_011.r - 17./8.*g2_2*n_CHq1_01Ddx.r + 17./8.*g2_2*n_CHq1_01Uux.r + 19./36.*g1_2*g2_2*n_CHq1_011.r - 3./8.*g2_2*n_CHq3_01Ddx.r - 3./8.*g2_2*n_CHq3_01Uux.r + 27./4.*g2_4*n_CHq3_011.r - 5./8.*g2_2*n_CHu_01uUx.r + 5./9.*g1_2*g2_2*n_CHu_011.r + 5./4.*g2_2*n_CHud_01dUx.r - 3./4.*g1*g2_2*n_CdB_01dx.r + 9./8.*g2_2*n_CdH_01dx.r + 15.*g2*n_CdW_01dDdx.r + (11./12.*g1_2*g2 - 28.*g2*g3_2 - 9.*g2*lambda - 36.*g2_3)*n_CdW_01dx.r - 6.*g2*n_CdW_01dUux.r - 1./4.*g1*g2_2*n_CeB_01ex.r + 3./8.*g2_2*n_CeH_01ex.r + 5.*g2*n_CeW_01eEex.r + (-9./4.*g1_2*g2 - 3.*g2*lambda - 12.*g2_3)*n_CeW_01ex.r - 1./4.*g2_2*n_Cle_03ex_12E.r + 3.*g2_2*xdip*n_Clequ3_01ex_23ux.r - 3./4.*g2_2*n_Cqd1_03dx_12D.r - g2_2*n_Cqd8_03dx_12D.r - 3./4.*g2_2*n_Cqu1_03ux_12U.r - g2_2*n_Cqu8_03ux_12U.r + 3./4.*g1*g2_2*n_CuB_01ux.r + 9./8.*g2_2*n_CuH_01ux.r - 6.*g2*n_CuW_01uDdx.r + 15.*g2*n_CuW_01uUux.r + (-7./12.*g1_2*g2 - 28.*g2*g3_2 - 9.*g2*lambda - 36.*g2_3)*n_CuW_01ux.r);
}
void beta_CHWB(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    f[layout().C[iCHWB].comp[0].re] = 2.*((-17./4.*g1*g2*tr_dD - 3./4.*g1*g2*tr_eE - 13./4.*g1*g2*tr_uU - 6.*g1*g2*lambda - 11./4.*g1*g2_3 - 29./36.*g1_3*g2)*CHB + (1./8.*g1*g2*tr_dD - 1./8.*g1*g2*tr_eE - 1./8.*g1*g2*tr_uU - g1*g2*lambda + 1./8.*g1*g2_3 + 1./72.*g1_3*g2)*CHD + (-17./4.*g1*g2*tr_dD - 3./4.*g1*g2*tr_eE - 13./4.*g1*g2*tr_uU - 6.*g1*g2*lambda - 35./36.*g1*g2_3 + 1./4.*g1_3*g2)*CHW + (155./16.*g1_2*g2_2 + 22./3.*g1_2*g3_2 - 5./3.*g1_2*tr_dD - 7./6.*g1_2*tr_uU + 941./96.*g1_4 + 6.*g2_2*g3_2 - 2.*g2_2*lambda + 493./96.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 12.*lambda*tr_dD - 4.*lambda*tr_eE - 12.*lambda*tr_uU - 14.*lambda_2 - 27./4.*tr_dDdD + 27./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHWB + (-1./4.*g1*g2*tr_dD + 1./4.*g1*g2*tr_eE + 1./4.*g1*g2*tr_uU - 4.*g1*g2*lambda + 1./2.*g1*g2_3 + 7./18.*g1_3*g2)*CHbox + (-9./4.*g1*g2_2*tr_dD - 3./4.*g1*g2_2*tr_eE - 9./4.*g1*g2_2*tr_uU + 9./2.*g1*g2_2*lambda - 503./48.*g1*g2_4 + 3./16.*g1_3*g2_2)*CW + 7./4.*g1*g2*n_CHd_01dDx.r - 5./9.*g1_3*g2*n_CHd_011.r + 11./12.*g1*g2*n_CHe_01eEx.r - 5./9.*g1_3*g2*n_CHe_011.r + 1./12.*g1*g2*n_CHl1_01Eex.r + (-1./2.*g1*g2_3 - 5./9.*g1_3*g2)*n_CHl1_011.r + 5./4.*g1*g2*n_CHl3_01Eex.r + (-g1*g2_3 + 1./2.*g1_3*g2)*n_CHl3_011.r - 11./4.*g1*g2*n_CHq1_01Ddx.r + 5./4.*g1*g2*n_CHq1_01Uux.r + (1./2.*g1*g2_3 + 5./9.*g1_3*g2)*n_CHq1_011.r - 5./4.*g1*g2*n_CHq3_01Ddx.r + 5./4.*g1*g2*n_CHq3_01Uux.r + (-3.*g1*g2_3 + 1./6.*g1_3*g2)*n_CHq3_011.r - 9./4.*g1*g2*n_CHu_01uUx.r + 10./9.*g1_3*g2*n_CHu_011.r - 2.*g1*g2*n_CHud_01dUx.r + 27./2.*g2*n_CdB_01dDdx.r + (7./12.*g1_2*g2 - 28.*g2*g3_2 - 3.*g2*lambda - 21./4.*g2_3)*n_CdB_01dx.r - 9./2.*g2*n_CdB_01dUux.r - 8./3.*g1*g2*g3*n_CdG_01dx.r + 1./4.*g1*g2*n_CdH_01dx.r - 5.*g1*n_CdW_01dDdx.r + (27./4.*g1*g2_2 + 28./3.*g1*g3_2 + g1*lambda + 13./36.*g1_3)*n_CdW_01dx.r + 7.*g1*n_CdW_01dUux.r + 9./2.*g2*n_CeB_01eEex.r + (-1./4.*g1_2*g2 - g2*lambda - 7./4.*g2_3)*n_CeB_01ex.r - 1./4.*g1*g2*n_CeH_01ex.r - 15.*g1*n_CeW_01eEex.r + (-11./4.*g1*g2_2 + 3.*g1*lambda + 51./4.*g1_3)*n_CeW_01ex.r + 3./2.*g1*g2*n_Cle_03ex_12E.r - 14.*g1*g2*xdip*n_Clequ3_01ex_23ux.r + 1./2.*g1*g2*n_Cqd1_03dx_12D.r + 2./3.*g1*g2*n_Cqd8_03dx_12D.r + 5./2.*g1*g2*n_Cqu1_03ux_12U.r + 10./3.*g1*g2*n_Cqu8_03ux_12U.r + 9./2.*g2*n_CuB_01uDdx.r - 27./2.*g2*n_CuB_01uUux.r + (-19./12.*g1_2*g2 + 28.*g2*g3_2 + 3.*g2*lambda + 21./4.*g2_3)*n_CuB_01ux.r - 16./3.*g1*g2*g3*n_CuG_01ux.r - 1./4.*g1*g2*n_CuH_01ux.r + 5.*g1*n_CuW_01uDdx.r - 25.*g1*n_CuW_01uUux.r + (-3./4.*g1*g2_2 + 140./3.*g1*g3_2 + 5.*g1*lambda + 275./36.*g1_3)*n_CuW_01ux.r);
}
void beta_CHGtilde(double *f)
{
    const double CGtilde = c.CGtilde, CHBtilde = c.CHBtilde, CHGtilde = c.CHGtilde, CHWtilde = c.CHWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    f[layout().C[iCHGtilde].comp[0].re] = 2.*((211./2.*g3_3*tr_dD + 211./2.*g3_3*tr_uU)*CGtilde + 11./2.*g1_2*g3_2*CHBtilde + (15./16.*g1_2*g2_2 + 11./6.*g1_2*g3_2 + 12.*g1_2*lambda + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 557./96.*g1_4 + 9./2.*g2_2*g3_2 + 36.*g2_2*lambda + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 145./32.*g2_4 + 16.*g3_2*tr_dD + 16.*g3_2*tr_uU + 22.*g3_4 - 36.*lambda*tr_dD - 12.*lambda*tr_eE - 36.*lambda*tr_uU - 30.*lambda_2 - 27./4.*tr_dDdD - 21./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHGtilde + 27./2.*g2_2*g3_2*CHWtilde + 1./2.*g3_2*n_CHud_01dUx.i - 5./3.*g1*g3_2*n_CdB_01dx.i + 9.*g3*n_CdG_01dDdx.i - (-5./18.*g1_2*g3 + 3./2.*g2_2*g3 + 6.*g3*lambda + 22.*g3_3)*n_CdG_01dx.i - 4.*g3*n_CdG_01dUux.i + 6.*g2*g3_2*n_CdW_01dx.i + 23./6.*g1*g3_2*n_CuB_01ux.i - 4.*g3*n_CuG_01uDdx.i + 9.*g3*n_CuG_01uUux.i - (37./18.*g1_2*g3 + 3./2.*g2_2*g3 + 6.*g3*lambda + 22.*g3_3)*n_CuG_01ux.i + 21./2.*g2*g3_2*n_CuW_01ux.i);
}
void beta_CHBtilde(double *f)
{
    const double CHBtilde = c.CHBtilde, CHGtilde = c.CHGtilde, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    f[layout().C[iCHBtilde].comp[0].re] = 2.*((123./16.*g1_2*g2_2 + 44./3.*g1_2*g3_2 - 35./8.*g1_2*tr_dD - 25./8.*g1_2*tr_eE - 47./8.*g1_2*tr_uU + 1515./32.*g1_4 + 36.*g2_2*lambda + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 145./32.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 36.*lambda*tr_dD - 12.*lambda*tr_eE - 36.*lambda*tr_uU - 30.*lambda_2 - 27./4.*tr_dDdD - 21./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHBtilde + 44.*g1_2*g3_2*CHGtilde + 69./8.*g1_2*g2_2*CHWtilde + (-51./8.*g1*g2*tr_dD - 9./8.*g1*g2*tr_eE - 39./8.*g1*g2*tr_uU - 9.*g1*g2*lambda + 113./12.*g1*g2_3 + 3./4.*g1_3*g2)*CHWtildeB + 21./16.*g1_2*g2_3*CWtilde + 29./24.*g1_2*n_CHud_01dUx.i - 3./2.*g1*n_CdB_01dDdx.i - (15./4.*g1*g2_2 - 28./3.*g1*g3_2 - 3.*g1*lambda - 1./4.*g1_3)*n_CdB_01dx.i + 7./2.*g1*n_CdB_01dUux.i + 43./9.*g1_2*g3*n_CdG_01dx.i + 13./4.*g1_2*g2*n_CdW_01dx.i - 25./2.*g1*n_CeB_01eEex.i - (-3./4.*g1*g2_2 - 9.*g1*lambda - 1./4.*g1_3)*n_CeB_01ex.i + 59./4.*g1_2*g2*n_CeW_01ex.i + 15.*g1_2*xdip*n_Clequ3_01ex_23ux.i - 23./2.*g1*n_CuB_01uDdx.i + 39./2.*g1*n_CuB_01uUux.i - (-3./4.*g1*g2_2 + 140./3.*g1*g3_2 + 15.*g1*lambda + 71./8.*g1_3)*n_CuB_01ux.i + 67./9.*g1_2*g3*n_CuG_01ux.i + 119./8.*g1_2*g2*n_CuW_01ux.i);
}
void beta_CHWtilde(double *f)
{
    const double CHBtilde = c.CHBtilde, CHGtilde = c.CHGtilde, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    f[layout().C[iCHWtilde].comp[0].re] = 2.*(23./8.*g1_2*g2_2*CHBtilde + 36.*g2_2*g3_2*CHGtilde + (51./16.*g1_2*g2_2 + 12.*g1_2*lambda + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 557./96.*g1_4 + 12.*g2_2*g3_2 + 24.*g2_2*lambda - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU + 12587./288.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 36.*lambda*tr_dD - 12.*lambda*tr_eE - 36.*lambda*tr_uU - 30.*lambda_2 - 27./4.*tr_dDdD - 21./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHWtilde + (-17./8.*g1*g2*tr_dD - 3./8.*g1*g2*tr_eE - 13./8.*g1*g2*tr_uU - 3.*g1*g2*lambda + g1*g2_3 - 19./36.*g1_3*g2)*CHWtildeB + (109./16.*g1_2*g2_3 - 111./2.*g2_3*lambda + 65./4.*g2_3*tr_dD + 65./12.*g2_3*tr_eE + 65./4.*g2_3*tr_uU - 55./2.*g2_5)*CWtilde - 9./8.*g2_2*n_CHud_01dUx.i - 13./6.*g1*g2_2*n_CdB_01dx.i + 5./3.*g2_2*g3*n_CdG_01dx.i + 12.*g2*n_CdW_01dDdx.i - (-11./12.*g1_2*g2 + 28.*g2*g3_2 + 9.*g2*lambda + 21.*g2_3)*n_CdW_01dx.i - 9.*g2*n_CdW_01dUux.i - g1*g2_2*n_CeB_01ex.i + 4.*g2*n_CeW_01eEex.i - (9./4.*g1_2*g2 + 3.*g2*lambda + 7.*g2_3)*n_CeW_01ex.i + 3.*g2_2*xdip*n_Clequ3_01ex_23ux.i + 125./24.*g1*g2_2*n_CuB_01ux.i + 41./3.*g2_2*g3*n_CuG_01ux.i - 9.*g2*n_CuW_01uDdx.i + 12.*g2*n_CuW_01uUux.i - (7./12.*g1_2*g2 + 28.*g2*g3_2 + 9.*g2*lambda + 87./8.*g2_3)*n_CuW_01ux.i);
}
void beta_CHWtildeB(double *f)
{
    const double CHBtilde = c.CHBtilde, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    f[layout().C[iCHWtildeB].comp[0].re] = 2.*((-17./4.*g1*g2*tr_dD - 3./4.*g1*g2*tr_eE - 13./4.*g1*g2*tr_uU - 6.*g1*g2*lambda - 11./4.*g1*g2_3 - 29./36.*g1_3*g2)*CHBtilde + (-17./4.*g1*g2*tr_dD - 3./4.*g1*g2*tr_eE - 13./4.*g1*g2*tr_uU - 6.*g1*g2*lambda + 253./36.*g1*g2_3 + 1./4.*g1_3*g2)*CHWtilde + (203./16.*g1_2*g2_2 + 22./3.*g1_2*g3_2 - 5./3.*g1_2*tr_dD - 7./6.*g1_2*tr_uU + 941./96.*g1_4 + 6.*g2_2*g3_2 - 2.*g2_2*lambda + 493./96.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 12.*lambda*tr_dD - 4.*lambda*tr_eE - 12.*lambda*tr_uU - 14.*lambda_2 - 27./4.*tr_dDdD + 27./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CHWtildeB + (-59./12.*g1*g2_2*tr_dD - 3./4.*g1*g2_2*tr_eE - 43./12.*g1*g2_2*tr_uU + 5./2.*g1*g2_2*lambda - 1./16.*g1*g2_4 + 7./16.*g1_3*g2_2)*CWtilde - 1./4.*g1*g2*n_CHud_01dUx.i + 9./2.*g2*n_CdB_01dDdx.i - (1./4.*g1_2*g2 + 28.*g2*g3_2 + 3.*g2*lambda + 21./4.*g2_3)*n_CdB_01dx.i - 3./2.*g2*n_CdB_01dUux.i - 10./3.*g1*g2*g3*n_CdG_01dx.i - 4.*g1*n_CdW_01dDdx.i - (-27./4.*g1*g2_2 - 28./3.*g1*g3_2 - g1*lambda - 13./36.*g1_3)*n_CdW_01dx.i + 12.*g1*n_CdW_01dUux.i + 3./2.*g2*n_CeB_01eEex.i - (-9./4.*g1_2*g2 + g2*lambda + 7./4.*g2_3)*n_CeB_01ex.i - 12.*g1*n_CeW_01eEex.i - (-13./4.*g1*g2_2 - 3.*g1*lambda - 51./4.*g1_3)*n_CeW_01ex.i - 14.*g1*g2*xdip*n_Clequ3_01ex_23ux.i + 3./2.*g2*n_CuB_01uDdx.i - 9./2.*g2*n_CuB_01uUux.i - (17./3.*g1_2*g2 - 28.*g2*g3_2 - 3.*g2*lambda - 21./4.*g2_3)*n_CuB_01ux.i - 18.*g1*g2*g3*n_CuG_01ux.i + 6.*g1*n_CuW_01uDdx.i - 20.*g1*n_CuW_01uUux.i - (-15./2.*g1*g2_2 - 140./3.*g1*g3_2 - 5.*g1*lambda - 275./36.*g1_3)*n_CuW_01ux.i);
}
void beta_CuH(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CH = c.CH, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g1_5 = c.g1_5, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (9.*g1*g2_2*tr_dD + 11.*g1*g2_2*tr_eE + 21.*g1*g2_2*tr_uU - 32./3.*g1*g2_2*g3_2 + 38.*g1*g2_2*lambda - 4./3.*g1*g2_4 - 320./9.*g1*g3_2*lambda - 30.*g1*lambda*tr_uU + 30.*g1*tr_uUuU - 55./3.*g1_3*g2_2 + 160./9.*g1_3*g3_2 - 1970./27.*g1_3*lambda - 25./3.*g1_3*tr_dD + 125./3.*g1_3*tr_eE + 95./3.*g1_3*tr_uU + 5845./54.*g1_5)*CuB[k] + (-152./9.*g1_2*g2_2*g3 - 112./27.*g1_2*g3*lambda + 92./27.*g1_4*g3 + 16.*g2_2*g3*lambda - 4.*g2_4*g3 - 448./9.*g3_3*lambda + 128.*g3_3*tr_dD + 128.*g3_3*tr_uU)*CuG[k] + (21./8.*g1_2*g2_2 + 19./9.*g1_2*g3_2 + 36.*g1_2*lambda + 25./8.*g1_2*tr_dD + 75./8.*g1_2*tr_eE + 85./8.*g1_2*tr_uU + 7711./432.*g1_4 + 9.*g2_2*g3_2 + 108.*g2_2*lambda + 135./8.*g2_2*tr_dD + 45./8.*g2_2*tr_eE + 135./8.*g2_2*tr_uU - 201./16.*g2_4 + 60.*g3_2*tr_dD + 60.*g3_2*tr_uU - 108.*g3_4 - 144.*lambda*tr_dD - 48.*lambda*tr_eE - 144.*lambda*tr_uU - 306.*lambda_2 - 33./4.*tr_dDdD - 39./2.*tr_dUuD - 11./4.*tr_eEeE - 33./4.*tr_uUuU)*CuH[k] + (15.*g1_2*g2*tr_dD + 55./3.*g1_2*g2*tr_eE + 35.*g1_2*g2*tr_uU - 160./9.*g1_2*g2*g3_2 + 158./3.*g1_2*g2*lambda - 373./18.*g1_2*g2_3 - 3359./54.*g1_4*g2 - 64.*g2*g3_2*lambda - 54.*g2*lambda*tr_uU + 54.*g2*tr_uUuU + 32.*g2_3*g3_2 - 108.*g2_3*lambda + 9.*g2_3*tr_dD + 3.*g2_3*tr_eE + 9.*g2_3*tr_uU - 305./2.*g2_5)*CuW[k] - 47./4.*g2*CuW_c_T_pDdUx_rU[k] + (-11./2.*g1_2*g2_2 - 21./2.*g1_2*lambda + 25./4.*g1_4 - 3./2.*g2_2*lambda + 3./4.*g2_4 + 6.*lambda*tr_uU - 6.*tr_uUuU)*Clequ1_tr01ex[k] + (8.*g1_2 + lambda)*Clequ1_tr01eEex[k] - 20.*Clequ1_tr01eEeEex[k] + (70./3.*g1_2*g2_2 - 80.*g1_2*lambda - 25.*g1_4 - 48.*g2_2*lambda - 15.*g2_4)*Clequ3_tr01ex[k] + (10.*g1_2 + 30.*g2_2)*Clequ3_tr01eEex[k] + (29./18.*g1_2*g2_2 - 14./3.*g2_2*lambda + 3./2.*g2_4)*Clq3_tr011_rU[k] + (-4./3.*g1_2*g2_2 + 14./27.*g1_2*lambda - 2./9.*g1_4)*Clu_tr011_pUx[k] + (1./2.*g1_2*g2_2 - 154./27.*g1_2*lambda + 29./18.*g1_4)*Cqd1_tr231_rU[k] + 112./27.*g3_2*lambda*Cqd8_tr231_rU[k] + 3.*Cqu1_tr12DdDdU[k] + 9.*lambda*Cqu1_tr12DdU[k] + 6.*Cqu1_tr12DdUuU[k] + (-3.*g1_2*g2_2 - 25./9.*g1_2*lambda + 11./6.*g1_4 - 3.*g2_2*lambda + 3./2.*g2_4 - 64./3.*g3_2*lambda + 12.*lambda*tr_uU - 12.*tr_uUuU)*Cqu1_tr12U[k] + (-17./6.*g1_2 + 3./2.*g2_2 - 16.*g3_2 + 4.*lambda)*Cqu1_tr12U_ruU[k] + 10.*Cqu1_tr12UuDdU[k] + (5./9.*g1_2 - 9.*g2_2 + 128./3.*g3_2 + 56.*lambda)*Cqu1_tr12UuU[k] - 52.*Cqu1_tr12UuUuU[k] + 4.*Cqu8_tr12DdDdU[k] + 12.*lambda*Cqu8_tr12DdU[k] + 8.*Cqu8_tr12DdUuU[k] + (-4.*g1_2*g2_2 - 100./27.*g1_2*lambda + 22./9.*g1_4 - 4.*g2_2*lambda + 2.*g2_4 - 1120./9.*g3_2*lambda + 16.*lambda*tr_uU - 16.*tr_uUuU)*Cqu8_tr12U[k] + 40./3.*Cqu8_tr12UuDdU[k] + (20./27.*g1_2 - 12.*g2_2 + 1376./9.*g3_2 + 224./3.*lambda)*Cqu8_tr12UuU[k] - 208./3.*Cqu8_tr12UuUuU[k] + 112./27.*g3_2*lambda*Cqu8_tr231_rU[k] + (-1./2.*g1_2*g2_2 - 7./12.*g1_2*lambda + 5./9.*g1_4 - 3./4.*g2_2*lambda + 3./2.*g2_4 + 24.*g3_2*lambda - 3.*lambda*tr_uU + 3.*tr_uUuU)*Cquqd1_tr03dx_T[k] + (61./36.*g1_2 + 15./4.*g2_2 - 176./3.*g3_2 - 1./2.*lambda)*Cquqd1_tr03dDdx_T[k] + 10.*Cquqd1_tr03dDdDdx_T[k] - Cquqd1_tr03dDdUux_T[k] + (3.*g2_2 - 3./2.*lambda)*Cquqd1_tr03dUux_T[k] - Cquqd1_tr03dUuDdx_T[k] - 2.*Cquqd1_tr03dUuUux_T[k] + (9./2.*g1_2*g2_2 - 11./6.*g1_2*lambda + 5./4.*g1_4 + 9./2.*g2_2*lambda - 9./4.*g2_4 + 80.*g3_2*lambda - 18.*lambda*tr_uU + 18.*tr_uUuU)*Cquqd1_tr23dx[k] + 9.*lambda*Cquqd1_tr23dx_pDdx[k] + (8./3.*g1_2 - 64.*g3_2 - 3.*lambda)*Cquqd1_tr23dDdx[k] + 60.*Cquqd1_tr23dDdDdx[k] - 6.*Cquqd1_tr23dDdUux[k] - 15.*lambda*Cquqd1_tr23dUux[k] - 6.*Cquqd1_tr23dUuDdx[k] - 6.*Cquqd1_tr23dUuUux[k] + (-2./3.*g1_2*g2_2 - 7./9.*g1_2*lambda + 20./27.*g1_4 - g2_2*lambda + 2.*g2_4 + 44.*g3_2*lambda - 4.*lambda*tr_uU + 4.*tr_uUuU)*Cquqd8_tr03dx_T[k] + (10./3.*g2_2 + 2.*lambda)*Cquqd8_tr03dx_T_pDdx[k] + (61./27.*g1_2 + 5.*g2_2 - 308./9.*g3_2 - 2./3.*lambda)*Cquqd8_tr03dDdx_T[k] + 40./3.*Cquqd8_tr03dDdDdx_T[k] - 4./3.*Cquqd8_tr03dDdUux_T[k] + (4.*g2_2 - 2.*lambda)*Cquqd8_tr03dUux_T[k] - 4./3.*Cquqd8_tr03dUuDdx_T[k] - 8./3.*Cquqd8_tr03dUuUux_T[k] + (4./9.*g1_2*g2_2 - 8./81.*g1_2*lambda + 20./27.*g1_4 + 64./27.*g3_2*lambda)*Cuu_tr121_pUx[k])
    SETM(m, -2.*DdDdU[k] + (15./4.*g1_2 - 3./2.*g2_2 - lambda)*DdU[k] - 5./2.*DdUuU[k] + (-107./4.*g1_2*g2_2 + 52./3.*g1_2*g3_2 + 3127./54.*g1_2*lambda - 3145./72.*g1_4 + 12.*g2_2*g3_2 - 15./2.*g2_2*lambda - 1./8.*g2_4 - 32./3.*g3_2*lambda + 24.*lambda*tr_dD + 8.*lambda*tr_eE + 24.*lambda*tr_uU + 12.*tr_dDdD + 4.*tr_eEeE + 12.*tr_uUuU)*U[k] - 7./2.*UuDdU[k] + (-4021./216.*g1_2 + 27./8.*g2_2 - 68./3.*g3_2 + 32.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*UuU[k] + 25.*UuUuU[k])
    slot<1>(a, CHq1, m);
    SETM(m, (-29./6.*g1_2 + 3./2.*g2_2 + lambda)*Dd[k] - 7./4.*DdDd[k] + 9./4.*DdUu[k] + (1009./216.*g1_2 + 11./8.*g2_2 + 4./3.*g3_2 - 4.*lambda)*Uu[k] + 71./12.*UuDd[k] + 37./12.*UuUu[k])
    slotT<0>(a, CHq1_rU, m);
    SETM(m, -20.*DdDdU[k] + (-8.*g1_2 - 61./12.*g2_2 + 48.*g3_2 - 39.*lambda - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*DdU[k] + DdUuU[k] + (85./18.*g1_2*g2_2 - 52./3.*g1_2*g3_2 - 227./6.*g1_2*lambda + 1097./24.*g1_4 - 36.*g2_2*g3_2 + 325./6.*g2_2*lambda + 9./8.*g2_4 + 32.*g3_2*lambda - 72.*lambda*tr_dD - 24.*lambda*tr_eE - 72.*lambda*tr_uU - 12.*tr_dDdD - 48.*tr_dUuD - 4.*tr_eEeE - 12.*tr_uUuU)*U[k] + 15./2.*UuDdU[k] + (479./24.*g1_2 - 251./24.*g2_2 + 20.*g3_2 - 12.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*UuU[k] - 31./2.*UuUuU[k])
    slot<1>(a, CHq3, m);
    SETM(m, (-23./4.*g1_2 + 5./4.*g2_2 + 16.*g3_2 + 9.*lambda)*Dd[k] - 39./4.*DdDd[k] + 11./4.*DdUu[k] + (17./24.*g1_2 - 335./24.*g2_2 - 20.*g3_2 + 6.*lambda)*Uu[k] + 61./4.*UuDd[k] - 23./4.*UuUu[k])
    slotT<0>(a, CHq3_rU, m);
    SETM(m, 4.*DdDdU[k] + (g1_2 - 11.*g2_2 + 8.*lambda)*DdU[k] + 4.*DdUuU[k] + (65./6.*g1_2*g2_2 - 32./3.*g1_2*g3_2 + 373./54.*g1_2*lambda + 95./18.*g1_4 - 16.*g2_2*g3_2 - 57./2.*g2_2*lambda + 5./6.*g2_4 + 32./3.*g3_2*lambda - 24.*lambda*tr_dD - 8.*lambda*tr_eE - 24.*lambda*tr_uU - 12.*tr_dDdD - 4.*tr_eEeE - 12.*tr_uUuU)*U[k] + 5./2.*UuDdU[k] + (-1921./216.*g1_2 + 129./8.*g2_2 + 68./3.*g3_2 - 25.*lambda - 3.*tr_dD - tr_eE - 3.*tr_uU)*UuU[k] - 39./2.*UuUuU[k])
    slotT<0>(a, CHu, m);
    SETM(m, (61./12.*g1_2*g2_2 - 271./18.*g1_2*lambda - 9./4.*g1_4 + 16.*g2_2*g3_2 + 57./2.*g2_2*lambda - 5./6.*g2_4 - 32./3.*g3_2*lambda + 24.*lambda*tr_dD + 8.*lambda*tr_eE + 24.*lambda*tr_uU + 24.*tr_dUuD)*D[k] + (2./9.*g1_2 - 18.*g2_2 - 64./3.*g3_2 + 22.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*DdD[k] + 11.*DdDdD[k] - DdUuD[k] + (1./72.*g1_2 + 103./8.*g2_2 - 4./3.*g3_2 - 5.*lambda - 3.*tr_dD - tr_eE - 3.*tr_uU)*UuD[k] - UuUuD[k])
    slotT<0>(a, CHud_c_T, m);
    SETM(m, (-47./72.*g1_2 + 51./8.*g2_2 + 32./3.*g3_2 - lambda)*D[k] + 7./4.*DdD[k] - 1./12.*UuD[k])
    slotT<0>(a, CHud_c_T_ruU, m);
    SETM(m, 44./3.*g3*DdU[k] + 112./3.*g3*lambda*U[k] - 4./3.*g3*UuU[k])
    slot<1>(a, CdG_c_T_pDx, m);
    SETM(m, (28./3.*g1*g2_2 - 52./3.*g1*lambda - g1_3)*Dd[k] + 3.*g1*DdDd[k] - 2.*g1*DdUu[k] + (-151./12.*g1*g2_2 + 232./9.*g1*g3_2 + 35./3.*g1*lambda + 9./2.*g1*tr_dD + 3./2.*g1*tr_eE + 9./2.*g1*tr_uU + 2713./108.*g1_3)*Uu[k] - 101./12.*g1*UuDd[k] + 185./6.*g1*UuUu[k])
    slotT<0>(a, CuB, m);
    SETM(m, (56./3.*g2_2*g3 - 32./3.*g3*lambda)*Dd[k] - 16.*g3*DdUu[k] + (254./27.*g1_2*g3 + 82./3.*g2_2*g3 - 320./3.*g3*lambda - 2488./9.*g3_3)*Uu[k] - 100./3.*g3*UuDd[k] + 332./3.*g3*UuUu[k])
    slotT<0>(a, CuG, m);
    SETM(m, (-43./48.*g1_2 + 57./16.*g2_2 - 16.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU)*Dd[k] + 35./4.*DdDd[k] - DdUu[k] + (1793./144.*g1_2 + 387./16.*g2_2 + 104./3.*g3_2 - 84.*lambda - 87./4.*tr_dD - 29./4.*tr_eE - 87./4.*tr_uU)*Uu[k] + 1./4.*UuDd[k] - 31./4.*UuUu[k])
    slotT<0>(a, CuH, m);
    SETM(m, (59./9.*g1_2*g2 - 64./3.*g2*g3_2 - 120.*g2*lambda + 28./3.*g2_3)*Dd[k] + 97.*g2*DdDd[k] - 16.*g2*DdUu[k] + (109./36.*g1_2*g2 + 88./3.*g2*g3_2 - 93.*g2*lambda - 27./2.*g2*tr_dD - 9./2.*g2*tr_eE - 27./2.*g2*tr_uU + 287./12.*g2_3)*Uu[k] - 179./4.*g2*UuDd[k] + 23.*g2*UuUu[k])
    slotT<0>(a, CuW, m);
    SETM(m, -dDdU[k] - 4.*lambda*dU[k] + dUuU[k])
    slot<1>(a, Cqd1_tr12D, m);
    SETM(m, 4./3.*g2_2*DdU[k] + (1./9.*g1_2*g2_2 + 22./81.*g1_2*lambda - 5./54.*g1_4 - 2./3.*g2_2*lambda + 3./2.*g2_4 + 64./27.*g3_2*lambda)*U[k] + (-23./162.*g1_2 + 5./6.*g2_2 + 32./27.*g3_2)*UuU[k])
    slot<1>(a, Cqq1_tr121, m);
    SETM(m, -4.*g2_2*DdU[k] + (29./3.*g1_2*g2_2 - 28.*g2_2*lambda + 9.*g2_4)*U[k] + 5.*g2_2*UuU[k])
    slot<1>(a, Cqq3_tr231, m);
    SETM(m, (-3.*g2_2 - 4.*lambda)*Dd[k] - 2.*DdDd[k] + (-1./3.*g1_2 - 16.*g3_2 + 4.*lambda)*Uu[k] + 2.*UuDd[k] + UuUu[k])
    slotT<0>(a, Cqu1_tr12U, m);
    SETM(m, (-4.*g2_2 - 16./3.*lambda)*Dd[k] - 8./3.*DdDd[k] + (-4./9.*g1_2 + 8./3.*g3_2 + 16./3.*lambda)*Uu[k] + 8./3.*UuDd[k] + 4./3.*UuUu[k])
    slotT<0>(a, Cqu8_tr12U, m);
    SETM(m, 9./2.*dDdU[k] + (-9./4.*g2_2 + 6.*lambda)*dU[k] - 3./2.*dUuU[k])
    slot<1>(a, Cquqd1_tr01ux, m);
    SETM(m, (5./2.*g2_2 + 3./2.*lambda)*Dd[k] + DdDd[k] + (-25./48.*g1_2 - 1./16.*g2_2 - 4.*g3_2 - 7./2.*lambda)*Uu[k] - 1./2.*UuDd[k] - 1./4.*UuUu[k])
    slotT<0>(a, Cquqd1_tr03dx_T, m);
    SETM(m, 3./4.*dDdU[k] + (-5./8.*g2_2 + lambda)*dU[k] - 1./4.*dUuU[k])
    slot<1>(a, Cquqd1_tr12u, m);
    { Mat x;
      SETM(x, -19./4.*CHd_pDx[k] + 7./4.*CHud_pUx[k] - 13./3.*g1*CdB[k] - 8./3.*g3*CdG[k] + 5.*CdH[k] + 35.*g2*CdW[k] + 3./2.*Cledq_c_tr01E_T[k] - 4./3.*Cqd8_tr12D[k] + Cquqd8_tr12u[k])
      slot<1>(a, x, dDdU); }
    { Mat x;
      SETM(x, (11./6.*g1_2 + 17./4.*g2_2)*CHd_pDx[k] - 7./4.*CHd_pUuDx[k] + 3./4.*CHud_pDdUx[k] + 1./4.*CHud_pUuUx[k] + (47./12.*g1*g2_2 - 10.*g1*lambda - 15./4.*g1_3)*CdB[k] - 109./12.*g1*CdB_pDdx[k] + 25./4.*g1*CdB_pUux[k] + (40./3.*g2_2*g3 - 16.*g3*lambda)*CdG[k] + (11./72.*g1_2 + 51./8.*g2_2 - 56./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CdH[k] + 11./4.*CdH_pDdx[k] + (61./9.*g1_2*g2 - 32./3.*g2*g3_2 + 24.*g2*lambda + 9.*g2*tr_dD + 3.*g2*tr_eE + 9.*g2*tr_uU + 26./3.*g2_3)*CdW[k] + 11./4.*g2*CdW_pDdx[k] + 23./4.*g2*CdW_pUux[k] + (-3./4.*g2_2 + 2.*lambda)*Cledq_c_tr01E_T[k] - 2.*Cqd1_tr12DdD[k] - 4.*Cqd1_tr12UuD[k] - 16./3.*lambda*Cqd8_tr12D[k] - 8./3.*Cqd8_tr12DdD[k] - 16./3.*Cqd8_tr12UuD[k] - Cquqd1_tr01ux_pUux[k] + 6.*Cquqd1_tr01uDdx[k] + Cquqd1_tr12uDd[k] + (-5./6.*g2_2 + 4./3.*lambda)*Cquqd8_tr12u[k] - 2./9.*Cquqd8_tr12u_pUux[k] + 4./3.*Cquqd8_tr12uDd[k] + 2.*Cud1_tr12uD_pUx[k] + 8./3.*Cud8_tr12uD_pUx[k])
      { Mat y;
        SETM(y, 1./4.*CdH[k] - 1./3.*Cledq_c_tr01E_T[k] + 2./3.*Cqd1_tr12D[k] + 8./9.*Cqd8_tr12D[k] - 1./6.*Cquqd1_tr12u[k])
        slotT<0>(x, y, Uu); }
      slot<1>(a, x, dU); }
    { Mat x;
      SETM(x, 1./4.*CHd_pDx[k] - 19./12.*CHud_pUx[k] - 31./6.*g1*CdB[k] - 40./3.*g3*CdG[k] - 1./2.*CdH[k] - 7./2.*g2*CdW[k] - 1./2.*Cledq_c_tr01E_T[k] + 4./3.*Cqd8_tr12D[k] - 1./3.*Cquqd8_tr12u[k])
      slot<1>(a, x, dUuU); }
    { Mat x;
      SETM(x, 7./4.*CHd_rdU[k])
      { Mat y;
        SETM(y, 13./12.*g1*CdB_c_T[k] + 20./3.*g3*CdG_c_T[k] + 23./4.*CdH_c_T[k] + 143./4.*g2*CdW_c_T[k] - 1./2.*Cledq_tr01ex[k] + Cqd1_tr03dx_T[k] + 4./3.*Cqd8_tr03dx_T[k] - 3./2.*Cquqd1_c_tr01U_T[k] - 1./4.*Cquqd1_c_tr12Ux_T[k] - 1./3.*Cquqd8_c_tr12Ux_T[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, DdD); }
    { Mat x;
      SETM(x, 5./4.*CHq1_rDdU[k] + 9./4.*CHq3_rUuU[k] - 32./3.*g3*CdG_rdU[k] + 8./3.*g3*CuG_ruU[k] - 3.*lambda*Clequ1_tr01ex[k] - 20.*g2_2*Clequ3_tr01ex[k] + g2_2*Clq3_tr011_rU[k] + g2_2*Cqq1_tr121_rU[k] - 8.*Cqu1_tr12DdU[k] + Cqu1_tr12U_ruU[k] - 4.*Cqu1_tr12UuU[k] - 32./3.*Cqu8_tr12DdU[k] + 4./3.*Cqu8_tr12U_ruU[k] - 16./3.*Cqu8_tr12UuU[k] + 2.*Cquqd1_tr03dUux_T[k] + 12.*Cquqd1_tr23dUux[k] + 8./3.*Cquqd8_tr03dUux_T[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, 3./4.*CHq1_pDdx[k] + 25./12.*CHq1_pUux[k] - 2./3.*g1*CdB_c_T_pDx[k] - 2.*CdH_c_T_pDx[k] - 4.*g2*CdW_c_T_pDx[k] + 13./2.*g1*CuB_c_T_pUx[k] + 16.*g3*CuG_c_T_pUx[k] + 9./2.*g2*CuW_c_T_pUx[k] + 1./6.*Clequ1_c_tr01E_T_pUx[k] + 179./54.*g1_2*Clq1_tr011[k] - 1./2.*Clq1_tr01Eex[k] + 5./6.*g2_2*Clq3_tr011[k] - 1./2.*Clq3_tr01Eex[k] + 179./54.*g1_2*Cqd1_tr231[k] + 3./2.*Cqd1_tr23dDx[k] - 88./27.*g3_2*Cqd8_tr231[k] + 179./54.*g1_2*Cqe_tr231[k] + 1./2.*Cqe_tr23eEx[k] + Cqq1_tr12Dd[k] - 2.*Cqq1_tr12Uu[k] - 179./27.*g1_2*Cqq1_tr231[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq1_tr23Uux[k] + (-23./54.*g1_2 - 5./6.*g2_2 + 32./9.*g3_2)*Cqq3_tr121[k] + 5.*Cqq3_tr12Dd[k] - 4.*Cqq3_tr12Uu[k] - 3.*Cqq3_tr23Ddx[k] - 3.*Cqq3_tr23Uux[k] + 1./3.*Cqu1_tr03ux_T_pUx[k] - 179./27.*g1_2*Cqu1_tr231[k] - 3./2.*Cqu1_tr23uUx[k] - 88./27.*g3_2*Cqu8_tr231[k] - 1./12.*Cquqd1_c_tr03D_pUx[k])
      { Mat y;
        SETM(y, 11./2.*CuH_c_T[k] + 4./9.*Cqu8_tr03ux_T[k] - 1./2.*Cquqd1_c_tr23D_T[k] - 1./9.*Cquqd8_c_tr03D[k])
        slotT<0>(x, y, U); }
      slot<1>(a, x, UuU); }
    { Mat x;
      SETM(x, -25./12.*CHq1_rDdU[k] - 15./4.*CHq3_rUuU[k] + 8.*g3*CdG_rdU[k] + 7.*g2*CuW_ruU[k] + (7./8.*g1_2 - 3./8.*g2_2 + 7.*lambda)*Clequ1_tr01ex[k] - 4.*Clequ1_tr01eEex[k] + (6.*g1_2 + 2.*g2_2)*Clequ3_tr01ex[k] + (65./162.*g1_2 - 1./6.*g2_2 + 160./27.*g3_2)*Cqq1_tr121_rU[k] + 65./27.*g1_2*Cqq1_tr231_rU[k] + 4.*Cqu1_tr12DdU[k] - Cqu1_tr12U_ruU[k] + 2.*Cqu1_tr12UuU[k] + 16./3.*Cqu8_tr12DdU[k] + 8./3.*Cqu8_tr12UuU[k] + 2.*Cquqd1_tr03dDdx_T[k] - Cquqd1_tr03dUux_T[k] + (-21./8.*g1_2 + 9./8.*g2_2 - 21.*lambda)*Cquqd1_tr23dx[k] + 12.*Cquqd1_tr23dDdx[k] - 6.*Cquqd1_tr23dUux[k] + (-25./36.*g1_2 - 1./12.*g2_2 + 2./3.*g3_2 - 14./3.*lambda)*Cquqd8_tr03dx_T[k] + 8./3.*Cquqd8_tr03dDdx_T[k] - 4./3.*Cquqd8_tr03dUux_T[k])
      { Mat y;
        SETM(y, -65./54.*g1_2*Clq1_tr011[k] - 1./2.*Clq1_tr01Eex[k] - 3./2.*Clq3_tr01Eex[k] - 65./54.*g1_2*Cqd1_tr231[k] + 3./2.*Cqd1_tr23dDx[k] + 40./27.*g3_2*Cqd8_tr231[k] + 1./2.*Cqe_tr23eEx[k] - 2.*Cqq1_tr12Dd[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq3_tr12Uu[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, -9./4.*CHq3_pDdx[k] - 17./4.*CHq3_pUux[k] + 13./3.*g1*CdB_c_T_pDx[k] + 19./2.*CdH_c_T_pDx[k] + 4.*g2*CdW_c_T_pDx[k] + 1./2.*Clequ1_c_tr01E_T_pUx[k] - 2./3.*g2_2*Clq3_tr011[k] + 2.*Clq3_tr01Eex[k] - 4.*Cqq1_tr12Dd[k] - 4.*Cqq1_tr12Uu[k] - 4./3.*g2_2*Cqq3_tr121[k] + 4.*Cqq3_tr12Dd[k] + 4.*Cqq3_tr12Uu[k] + 12.*Cqq3_tr23Ddx[k] + 12.*Cqq3_tr23Uux[k] + Cqu1_tr03ux_T_pUx[k] + 4./3.*Cqu8_tr03ux_T_pUx[k] - 1./4.*Cquqd1_c_tr03D_pUx[k] - 3./2.*Cquqd1_c_tr23D_T_pUx[k])
      slot<1>(a, x, DdU); }
    { Mat x;
      SETM(x, -1./4.*CHu_pDdUx[k] - 29./12.*CHu_pUuUx[k] + (71./6.*g1*g2_2 + 88./9.*g1*g3_2 - 275./3.*g1*lambda - 9./2.*g1*tr_dD - 3./2.*g1*tr_eE - 9./2.*g1*tr_uU + 1612./27.*g1_3)*CuB[k] - 1./6.*g1*CuB_pDdx[k] + (614./27.*g1_2*g3 + 26./3.*g2_2*g3 - 304./3.*g3*lambda - 2488./9.*g3_3)*CuG[k] + (827./72.*g1_2 + 171./8.*g2_2 + 112./3.*g3_2 - 84.*lambda - 39./2.*tr_dD - 13./2.*tr_eE - 39./2.*tr_uU)*CuH[k] + (-331./36.*g1_2*g2 + 200./3.*g2*g3_2 + 3.*g2*lambda + 9./2.*g2*tr_dD + 3./2.*g2*tr_eE + 9./2.*g2*tr_uU - 191./12.*g2_3)*CuW[k] - 19./2.*g2*CuW_pDdx[k] + (-3./8.*g1_2 + 9./8.*g2_2 + 6.*lambda)*Clequ1_tr01ex[k] + 1./2.*Clequ1_tr01ex_pDdx[k] - 4.*Clequ1_tr01eEex[k] + (-21.*g1_2 + 7.*g2_2)*Clequ3_tr01ex[k] - 35./54.*g1_2*Clu_tr011_pUx[k] + (-34./9.*g1_2 + 2.*g2_2 + 8./3.*g3_2 + 16./3.*lambda)*Cqu8_tr12U[k] + (23./48.*g1_2 - 23./16.*g2_2 - 4.*g3_2 - 3.*lambda)*Cquqd1_tr03dx_T[k] - 1./4.*Cquqd1_tr03dx_T_pDdx[k] + 2.*Cquqd1_tr03dDdx_T[k] + (9./8.*g1_2 - 27./8.*g2_2 - 18.*lambda)*Cquqd1_tr23dx[k] - 3./2.*Cquqd1_tr23dx_pDdx[k] + 12.*Cquqd1_tr23dDdx[k] + (23./36.*g1_2 - 23./12.*g2_2 + 2./3.*g3_2 - 4.*lambda)*Cquqd8_tr03dx_T[k] - 1./3.*Cquqd8_tr03dx_T_pDdx[k] + 8./3.*Cquqd8_tr03dDdx_T[k] - Cud1_tr03dUx_T_pDx[k] - 4./3.*Cud8_tr03dUx_T_pDx[k])
      SETM(m, -1./2.*Dd[k] - 5./2.*Uu[k])
      slotT<0>(x, CuH, m);
      { Mat y;
        SETM(y, (-917./216.*g1_2 - 17./8.*g2_2 - 4./3.*g3_2 + 5.*lambda)*CHu[k] - 35./54.*g1_2*Ceu_tr011[k] + 1./2.*Clu_tr01Eex[k] + 35./54.*g1_2*Cqu1_tr011[k] - 3./2.*Cud1_tr23dDx[k] + (70./81.*g1_2 + 160./27.*g3_2)*Cuu_tr121[k] + 3.*Cuu_tr23uUx[k])
        slotT<0>(x, y, U); }
      { Mat y;
        SETM(y, -1./2.*Clequ1_tr01ex[k] - 4./3.*Cqu8_tr12U[k] + 1./4.*Cquqd1_tr03dx_T[k] + 3./2.*Cquqd1_tr23dx[k] + 1./3.*Cquqd8_tr03dx_T[k])
        slotT<0>(x, y, Uu); }
      slot<1>(a, x, uU); }
    { Mat x;
      SETM(x, 5./4.*CHu_pUx[k] - 3./4.*CHud_c_T_pDx[k] - 15.*g1*CuB[k] - 36.*g3*CuG[k] + 17./4.*CuH[k])
      slot<1>(a, x, uDdU); }
    { Mat x;
      SETM(x, -59./12.*CHu_pUx[k] - 1./4.*CHud_c_T_pDx[k] + 443./12.*g1*CuB[k] + 340./3.*g3*CuG[k] - 17./2.*CuH[k] + 63./4.*g2*CuW[k] + 1./2.*Clequ1_tr01ex[k] + Cqu1_tr12U[k] + 4./3.*Cqu8_tr12U[k] - 1./4.*Cquqd1_tr03dx_T[k] - 3./2.*Cquqd1_tr23dx[k] - 1./3.*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uUuU); }
    { Mat x;
      SETM(x, (2./9.*g1_2 - 28./3.*g3_2 - 4.*lambda)*CHud_rdU[k] + (-4./3.*g1_2*g2_2 + 14./27.*g1_2*lambda - 2./9.*g1_4)*Ceu_tr011[k] + (13./3.*g1_2 + 5.*g2_2 - 4.*lambda)*Ceu_tr01eEx[k] - 4.*Ceu_tr01eEeEx[k] + (5./3.*g1_2 + g2_2 + 4.*lambda)*Clu_tr01Eex[k] + 4.*Clu_tr01EeEex[k] + (4./3.*g1_2*g2_2 - 14./27.*g1_2*lambda + 2./9.*g1_4)*Cqu1_tr011[k] + (-3.*g1_2 + 3.*g2_2 + 12.*lambda)*Cqu1_tr01Ddx[k] + 12.*Cqu1_tr01DdDdx[k] + (-g1_2 - 3.*g2_2 + 12.*lambda)*Cqu1_tr01Uux[k] - 36.*Cqu1_tr01UuUux[k] + 224./27.*g3_2*lambda*Cqu8_tr011[k] - 16.*g3_2*Cqu8_tr01Ddx[k] - 16.*g3_2*Cqu8_tr01Uux[k] + (-4./3.*g1_2*g2_2 + 14./27.*g1_2*lambda - 2./9.*g1_4)*Cud1_tr231[k] + (5.*g1_2 + 15.*g2_2 - 12.*lambda)*Cud1_tr23dDx[k] - 12.*Cud1_tr23dDdDx[k] + 112./27.*g3_2*lambda*Cud8_tr231[k] - 16.*g3_2*Cud8_tr23dDx[k] + (-8.*g1_2 - 4.*g2_2 - 64.*g3_2)*Cuu_tr12uU[k] + 8.*Cuu_tr12uUuU[k] + (16./3.*g1_2*g2_2 - 56./27.*g1_2*lambda + 8./9.*g1_4)*Cuu_tr231[k] + (-18.*g1_2 - 30.*g2_2 + 48.*lambda)*Cuu_tr23uUx[k])
      { Mat y;
        SETM(y, -11./3.*g1*CuB_c_T[k] - 40./3.*g3*CuG_c_T[k] - 1./2.*CuH_c_T[k] - 6.*g2*CuW_c_T[k] - 1./3.*Cquqd8_c_tr03D[k])
        slot<1>(x, y, DdU); }
      { Mat y;
        SETM(y, (-7./2.*g1*g2_2 + 80./9.*g1*g3_2 - 48.*g1*lambda + 128./27.*g1_3)*CuB_c_T[k] + (-43./12.*g1_2*g2 + 32.*g2*g3_2 - 30.*g2*lambda + 9.*g2*tr_dD + 3.*g2*tr_eE + 9.*g2*tr_uU + 53./4.*g2_3)*CuW_c_T[k] - 5.*Clequ1_c_tr01EeE_T[k] - 10.*Cqu1_tr03uUux_T[k] + 5./2.*Cquqd1_c_tr03DdD[k] + 15.*Cquqd1_c_tr23DdD_T[k] + (19./27.*g1_2 + g2_2 + 16./9.*g3_2 - 20./3.*lambda)*Cquqd8_c_tr03D[k])
        slot<1>(x, y, U); }
      { Mat y;
        SETM(y, -1./2.*Ceu_tr01eEx[k] + 3./2.*Cqu1_tr01Ddx[k] - 3./2.*Cqu1_tr01Uux[k] + 80./27.*g3_2*Cqu8_tr011[k] - 35./54.*g1_2*Cud1_tr231[k] + 40./27.*g3_2*Cud8_tr231[k] + Cuu_tr12uU[k] + 70./27.*g1_2*Cuu_tr231[k])
        slot<1>(x, y, uU); }
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, (-35./18.*g1_2 + 3./2.*g2_2 - 40./3.*g3_2 + 6.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*CdH_c_T_pDx[k] - 9./4.*g1*CuB_c_T_pDdUx[k] + (1./2.*g1_2*g2_2 - 154./27.*g1_2*lambda + 29./18.*g1_4)*Clq1_tr011[k] + (85./6.*g1_2 + 3./2.*g2_2 - 4.*lambda)*Clq1_tr01Eex[k] - 4.*Clq1_tr01EeEex[k] + (-85./6.*g1_2 - 9./2.*g2_2 + 12.*lambda)*Clq3_tr01Eex[k] + 4.*Clq3_tr01EeEex[k] + (-5./2.*g1_2 - 9./2.*g2_2 + 12.*lambda)*Cqd1_tr23dDx[k] + 12.*Cqd1_tr23dDdDx[k] + (-2.*g2_2 + 20./3.*lambda)*Cqd8_tr03dx_T_pDx[k] - 16.*g3_2*Cqd8_tr23dDx[k] + (1./2.*g1_2*g2_2 - 154./27.*g1_2*lambda + 29./18.*g1_4)*Cqe_tr231[k] + (59./6.*g1_2 - 3./2.*g2_2 + 4.*lambda)*Cqe_tr23eEx[k] + 4.*Cqe_tr23eEeEx[k] + (-3.*g2_2 - 6.*lambda)*Cqq1_tr12Dd[k] + 6.*Cqq1_tr12DdDd[k] - 3.*Cqq1_tr12DdUu[k] + (-29./3.*g1_2 - 6.*g2_2 - 64.*g3_2)*Cqq1_tr12Uu[k] + 19.*Cqq1_tr12UuDd[k] + 8.*Cqq1_tr12UuUu[k] + (-g1_2*g2_2 + 308./27.*g1_2*lambda - 29./9.*g1_4)*Cqq1_tr231[k] + (21.*g1_2 + 9.*g2_2 - 24.*lambda)*Cqq1_tr23Ddx[k] - 24.*Cqq1_tr23DdDdx[k] + (-53.*g1_2 - 9.*g2_2 + 48.*lambda)*Cqq1_tr23Uux[k] + (-7./9.*g1_2*g2_2 + 22./27.*g1_2*lambda - 5./18.*g1_4 + 2./3.*g2_2*lambda - 3./2.*g2_4 + 64./9.*g3_2*lambda)*Cqq3_tr121[k] + (-2.*g1_2 + 9.*g2_2 - 128.*g3_2 + 18.*lambda)*Cqq3_tr12Dd[k] - 34.*Cqq3_tr12DdDd[k] + 3.*Cqq3_tr12DdUu[k] + (-29./3.*g1_2 - 64.*g3_2)*Cqq3_tr12Uu[k] - 19.*Cqq3_tr12UuDd[k] + 8.*Cqq3_tr12UuUu[k] + (-21.*g1_2 - 27.*g2_2 + 72.*lambda)*Cqq3_tr23Ddx[k] + 24.*Cqq3_tr23DdDdx[k] - 18.*Cqq3_tr23DdUux[k] + (-53.*g1_2 - 27.*g2_2 + 144.*lambda)*Cqq3_tr23Uux[k] + 114.*Cqq3_tr23UuDdx[k] - 48.*Cqq3_tr23UuUux[k] + (-g1_2 - 3./2.*g2_2 + 20.*lambda)*Cqu1_tr03ux_T_pUx[k] + (-g1_2*g2_2 + 308./27.*g1_2*lambda - 29./9.*g1_4)*Cqu1_tr231[k] + (-27./2.*g1_2 + 9./2.*g2_2 + 12.*lambda)*Cqu1_tr23uUx[k] - 36.*Cqu1_tr23uUuUx[k] + (-4./3.*g1_2 - 2.*g2_2 + 80./3.*lambda)*Cqu8_tr03ux_T_pUx[k] - 16.*g3_2*Cqu8_tr23uUx[k] + (19./36.*g1_2 + 3./4.*g2_2 - 32./3.*g3_2 - 5.*lambda)*Cquqd1_c_tr03D_pUx[k] + (3./2.*g1_2 + 9./4.*g2_2 - 30.*lambda)*Cquqd1_c_tr23D_T_pUx[k])
      SETM(m, -7./4.*DdU[k] + (35./6.*g1_2 + 3./2.*g2_2 + 40.*g3_2 - 36.*lambda)*U[k] + 23./4.*UuU[k])
      slotT<0>(x, CuH_c_T, m);
      { Mat y;
        SETM(y, (-4.*g1*g2_2 + 56./3.*g1*lambda + 11./6.*g1_3)*CdB_c_T[k] + Cledq_tr01eEex[k] - 3.*Cqd1_tr03dDdx_T[k] - 4.*Cqd8_tr03dDdx_T[k] - 3.*Cquqd1_c_tr01UuU_T[k] + (3./2.*g2_2 + lambda)*Cquqd1_c_tr12Ux_T[k] - 3./2.*Cquqd1_c_tr12UuUx_T[k] + (2.*g2_2 + 4./3.*lambda)*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, D); }
      { Mat y;
        SETM(y, 7./4.*g1*CuB_c_T[k] + 1./3.*Clequ1_c_tr01E_T[k] + 2./3.*Cqu1_tr03ux_T[k] + 8./9.*Cqu8_tr03ux_T[k] - 2./9.*Cquqd8_c_tr03D[k])
        slotT<0>(x, y, UuU); }
      { Mat y;
        SETM(y, (28./27.*g1_2*g3 - 4.*g2_2*g3 - 144.*g3*lambda - 1184./9.*g3_3)*CuG_c_T[k] + (-1./2.*g1_2 - 3./4.*g2_2 + 10.*lambda)*Clequ1_c_tr01E_T[k] + (-20.*g1_2 - 3.*g2_2)*Clequ3_c_tr01E_T[k] - 40./3.*Cqu8_tr03uUux_T[k] + 10./3.*Cquqd8_c_tr03DdD[k])
        slotT<0>(x, y, U); }
      { Mat y;
        SETM(y, -1./6.*g2_2*Clq3_tr011[k] - 65./54.*g1_2*Cqe_tr231[k] - Cqq1_tr12Uu[k] + 3.*Cqq1_tr23Uux[k] + (65./54.*g1_2 + 1./6.*g2_2 + 160./9.*g3_2)*Cqq3_tr121[k] - g2_2*Cqq3_tr231[k] - 9.*Cqq3_tr23Ddx[k] - 9.*Cqq3_tr23Uux[k] + 65./27.*g1_2*Cqu1_tr231[k] - 3./2.*Cqu1_tr23uUx[k] + 40./27.*g3_2*Cqu8_tr231[k])
        slotT<0>(x, y, Uu); }
      { Mat y;
        SETM(y, 3.*Clq3_tr01Eex[k] + 3.*Cqq1_tr12Dd[k] + 3.*Cqq1_tr12Uu[k] - g2_2*Cqq3_tr121[k] - 3.*Cqq3_tr12Dd[k] - 3.*Cqq3_tr12Uu[k] + 6.*g2_2*Cqq3_tr231[k] + 18.*Cqq3_tr23Ddx[k] + 18.*Cqq3_tr23Uux[k])
        slotT<0>(x, y, Dd); }
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, -3.*Cud1_tr03dUx_T[k] - 4.*Cud8_tr03dUx_T[k])
      { Mat y;
        SETM(y, -13./12.*g1*CdB_c_T[k] + 4./3.*g3*CdG_c_T[k] + 11./4.*CdH_c_T[k] - 111./4.*g2*CdW_c_T[k] + 1./6.*Cledq_tr01ex[k] - 1./3.*Cqd1_tr03dx_T[k] - 4./9.*Cqd8_tr03dx_T[k] + 1./2.*Cquqd1_c_tr01U_T[k] + 1./12.*Cquqd1_c_tr12Ux_T[k] + 1./9.*Cquqd8_c_tr12Ux_T[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, UuD); }
    { Mat x;
      SETM(x, (-3./2.*g2_2 + 5.*lambda)*Cqd1_tr03dx_T_rU[k] + 7.*Cud1_tr03dDdUx_T[k] + (-4.*g2_2 - 3.*lambda)*Cud1_tr03dUx_T[k] + 4.*Cud1_tr03dUuUx_T[k] + 28./3.*Cud8_tr03dDdUx_T[k] + (-16./3.*g2_2 - 4.*lambda)*Cud8_tr03dUx_T[k] + 16./3.*Cud8_tr03dUuUx_T[k])
      { Mat y;
        SETM(y, (29./4.*g1_2*g2 - 16.*g2*g3_2 - 102.*g2*lambda - 9.*g2*tr_dD - 3.*g2*tr_eE - 9.*g2*tr_uU + 43./4.*g2_3)*CdW_c_T[k] + (3./4.*g2_2 - 2.*lambda)*Cledq_tr01ex[k] + 9./4.*g2_2*Cquqd1_c_tr01U_T[k] - 2.*Cquqd8_c_tr12UuUx_T[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 41./54.*g1_2*Ceu_tr011[k] - 1./2.*Ceu_tr01eEx[k] + 41./54.*g1_2*Clu_tr011[k] + 1./2.*Clu_tr01Eex[k] - 41./54.*g1_2*Cqu1_tr011[k] + 3./2.*Cqu1_tr01Ddx[k] - 3./2.*Cqu1_tr01Uux[k] - 176./27.*g3_2*Cqu8_tr011[k] + 41./54.*g1_2*Cud1_tr231[k] - 3./2.*Cud1_tr23dDx[k] - 88./27.*g3_2*Cud8_tr231[k] + (86./81.*g1_2 + 32./27.*g3_2)*Cuu_tr121[k] - 3.*Cuu_tr12uU[k] - 82./27.*g1_2*Cuu_tr231[k] + 3.*Cuu_tr23uUx[k])
      { Mat y;
        SETM(y, 8.*g3*CuG_c_T[k] + 21./4.*g2*CuW_c_T[k] - 1./6.*Cquqd1_c_tr03D[k] - Cquqd1_c_tr23D_T[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, UuU); }
    { Mat x;
      SETM(x, -2.*Clequ1_tr01ex[k] + 6.*Cquqd1_tr23dx[k] + 4./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, DdDd); }
    { Mat x;
      SETM(x, Clequ1_tr01ex[k] - 3.*Cquqd1_tr23dx[k] - 2./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, UuDd); }
    { Mat x;
      SETM(x, 1./2.*Clequ1_tr01ex[k] - 3./2.*Cquqd1_tr23dx[k] - 1./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, UuUu); }
    addz(a, 1./2.*CHD - 39./4.*CHbox, 0., DdDdU);
    addz(a, 43./12.*g1_2*CHB + (23./12.*g1_2 + 23./8.*g2_2 - lambda)*CHD + 64.*g3_2*CHG - 51./4.*g2_2*CHW - 5./6.*g1*g2*CHWB + (-47./4.*g2_2 + 2.*lambda)*CHbox + 3.*g2_3*CW - 5.*n_CHl3_01Eex.r - 15.*n_CHq3_01Ddx.r - 15.*n_CHq3_01Uux.r + 21./2.*n_CHud_01dUx.r + 9./2.*n_CdH_01dx.r + 3./2.*n_CeH_01ex.r + 3.*n_CuH_01ux.r + 9./2.*n_CHud_c_01uD.r + 3.*n_CdH_c_01D.r + n_CeH_c_01E.r + 9./2.*n_CuH_c_01U.r, -11./12.*g1_2*CHBtilde - 32.*g3_2*CHGtilde - 57./4.*g2_2*CHWtilde + 5./3.*g1*g2*CHWtildeB + 12.*g2_3*CWtilde - 5.*n_CHl3_01Eex.i - 15.*n_CHq3_01Ddx.i - 15.*n_CHq3_01Uux.i + 21./2.*n_CHud_01dUx.i + 9./2.*n_CdH_01dx.i + 3./2.*n_CeH_01ex.i + 3.*n_CuH_01ux.i + 9./2.*n_CHud_c_01uD.i + 3.*n_CdH_c_01D.i + n_CeH_c_01E.i + 9./2.*n_CuH_c_01U.i, DdU);
    addz(a, 1./4.*CHD + 3./4.*CHbox, 0., DdUuU);
    addz(a, 176.*g3_3*lambda*CG + 48.*lambda*CH + (9.*g1_2*g2_2 - 76./9.*g1_2*g3_2 - 95./9.*g1_2*lambda - 25./6.*g1_2*tr_dD - 25./2.*g1_2*tr_eE - 85./6.*g1_2*tr_uU - 1553./27.*g1_4)*CHB + (-3055./432.*g1_2*g2_2 + 47./18.*g1_2*lambda - 9./2.*g1_2*tr_dD - 3./2.*g1_2*tr_eE - 9./2.*g1_2*tr_uU - 8659./864.*g1_4 + 51./2.*g2_2*lambda + 9.*g2_2*tr_dD + 3.*g2_2*tr_eE + 9.*g2_2*tr_uU + 133./96.*g2_4 - 6.*lambda*tr_dD - 2.*lambda*tr_eE - 6.*lambda*tr_uU + 4.*lambda_2 - 30.*tr_dUuD)*CHD + (-76./9.*g1_2*g3_2 - 36.*g2_2*g3_2 - 128./3.*g3_2*lambda - 80.*g3_2*tr_dD - 80.*g3_2*tr_uU + 864.*g3_4)*CHG + (19./3.*g1_2*g2_2 - 36.*g2_2*g3_2 - 69.*g2_2*lambda - 45./2.*g2_2*tr_dD - 15./2.*g2_2*tr_eE - 45./2.*g2_2*tr_uU + 170./3.*g2_4)*CHW + (55./2.*g1*g2*tr_dD + 41./2.*g1*g2*tr_eE + 89./2.*g1*g2*tr_uU - 52./3.*g1*g2*g3_2 + 109./3.*g1*g2*lambda + 71./18.*g1*g2_3 - 320./9.*g1_3*g2)*CHWB + (271./54.*g1_2*g2_2 + 37./9.*g1_2*lambda - 193./54.*g1_4 - 33.*g2_2*lambda - 19.*g2_2*tr_dD - 19./3.*g2_2*tr_eE - 19.*g2_2*tr_uU + 265./12.*g2_4 - 80.*lambda_2 + 57./2.*tr_dDdD + 33.*tr_dUuD + 19./2.*tr_eEeE + 57./2.*tr_uUuU)*CHbox + (21./4.*g1_2*g2_3 - 60.*g2_3*lambda + 18.*g2_3*tr_dD + 6.*g2_3*tr_eE + 18.*g2_3*tr_uU - 199./12.*g2_5)*CW + (-5./2.*g1_2 + 23./6.*g2_2 + 20.*lambda)*n_CHd_01dDx.r - 12.*n_CHd_01dDdDx.r + 3.*n_CHd_01dUuDx.r + (5./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 103./54.*g1_4)*n_CHd_011.r + (21./2.*g1_2 + 23./18.*g2_2 + 20./3.*lambda)*n_CHe_01eEx.r - 4.*n_CHe_01eEeEx.r + (5./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 103./54.*g1_4)*n_CHe_011.r + (15.*g1_2 + 17./9.*g2_2 - 20./3.*lambda)*n_CHl1_01Eex.r + 3.*n_CHl1_01EeEex.r + (5./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 103./54.*g1_4)*n_CHl1_011.r + (-14.*g1_2 - 64./3.*g2_2 - 16.*lambda)*n_CHl3_01Eex.r + 24.*n_CHl3_01EeEex.r + (13./9.*g1_2*g2_2 - 28./3.*g2_2*lambda + 6.*g2_4)*n_CHl3_011.r + (11.*g1_2 + 17./3.*g2_2 - 20.*lambda)*n_CHq1_01Ddx.r + 9.*n_CHq1_01DdDdx.r + (-28.*g1_2 - 17./3.*g2_2 + 20.*lambda)*n_CHq1_01Uux.r - 9.*n_CHq1_01UuUux.r + (-5./54.*g1_2*g2_2 - 8./9.*g1_2*lambda - 103./54.*g1_4)*n_CHq1_011.r + (16./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Ddx.r + 72.*n_CHq3_01DdDdx.r + 9.*n_CHq3_01UuDdx.r + (-35./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Uux.r + 9.*n_CHq3_01DdUux.r + 72.*n_CHq3_01UuUux.r + (5./3.*g1_2*g2_2 + 16.*g2_2*g3_2 - 28.*g2_2*lambda + 18.*g2_4)*n_CHq3_011.r - 3.*n_CHu_01uDdUx.r + (-29./2.*g1_2 - 23./6.*g2_2 - 20.*lambda)*n_CHu_01uUx.r + 12.*n_CHu_01uUuUx.r + (-5./27.*g1_2*g2_2 - 16./9.*g1_2*lambda - 103./27.*g1_4)*n_CHu_011.r + (59./6.*g1_2 - 67./6.*g2_2 + 40.*g3_2 + 20.*lambda)*n_CHud_01dUx.r - 39./2.*n_CHud_01dDdUx.r - 39./2.*n_CHud_01dUuUx.r - 21./2.*g1*n_CdB_01dDdx.r + (25./12.*g1*g2_2 - 2.*g1*lambda - 95./36.*g1_3)*n_CdB_01dx.r - 39./2.*g1*n_CdB_01dUux.r - 48.*g3*n_CdG_01dDdx.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CdG_01dx.r - 48.*g3*n_CdG_01dUux.r - 15.*n_CdH_01dDdx.r + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CdH_01dx.r - 9./2.*n_CdH_01dUux.r - 3./2.*g2*n_CdW_01dDdx.r + (-17./12.*g1_2*g2 + 18.*g2*lambda + 35./4.*g2_3)*n_CdW_01dx.r + 117./2.*g2*n_CdW_01dUux.r + 9./2.*g1*n_CeB_01eEex.r + (-13./12.*g1*g2_2 - 6.*g1*lambda - 95./12.*g1_3)*n_CeB_01ex.r - 5.*n_CeH_01eEex.r + (3./2.*g1_2 + 9./2.*g2_2 + 4.*lambda)*n_CeH_01ex.r - 1./2.*g2*n_CeW_01eEex.r + (-17./4.*g1_2*g2 + 6.*g2*lambda + 35./12.*g2_3)*n_CeW_01ex.r + 8.*n_Cle_03eEex_12E.r - 8.*lambda*n_Cle_03ex_12E.r + 4.*n_Cll_03Eex_12Ee.r - 8./3.*g2_2*n_Cll_031_12Ee.r + 4./9.*g2_4*n_Cll_031_121.r + 24.*n_Cqd1_03dDdx_12D.r - 24.*lambda*n_Cqd1_03dx_12D.r + 32.*n_Cqd8_03dDdx_12D.r - 32.*lambda*n_Cqd8_03dx_12D.r + 12.*n_Cqq1_03Ddx_12Dd.r + 24.*n_Cqq1_03Ddx_12Uu.r + 12.*n_Cqq1_03Uux_12Uu.r - 8.*g2_2*n_Cqq1_031_12Dd.r - 8.*g2_2*n_Cqq1_031_12Uu.r + 4./3.*g2_4*n_Cqq1_031_121.r - 12.*n_Cqq3_03Ddx_12Dd.r - 24.*n_Cqq3_03Ddx_12Uu.r - 12.*n_Cqq3_03Uux_12Uu.r + 8.*g2_2*n_Cqq3_031_12Dd.r + 8.*g2_2*n_Cqq3_031_12Uu.r - 4./3.*g2_4*n_Cqq3_031_121.r + 12.*n_Cqu1_03ux_12UuU.r - 12.*lambda*n_Cqu1_03ux_12U.r + 16.*n_Cqu8_03ux_12UuU.r - 16.*lambda*n_Cqu8_03ux_12U.r + 15./2.*g1*n_CuB_01uDdx.r - 13./2.*g1*n_CuB_01uUux.r + (133./12.*g1*g2_2 + 10.*g1*lambda - 155./36.*g1_3)*n_CuB_01ux.r - 48.*g3*n_CuG_01uDdx.r - 64.*g3*n_CuG_01uUux.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CuG_01ux.r - 3./2.*n_CuH_01uDdx.r - 42.*n_CuH_01uUux.r + (31./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CuH_01ux.r - 33./2.*g2*n_CuW_01uDdx.r - 3./2.*g2*n_CuW_01uUux.r + (125./12.*g1_2*g2 + 18.*g2*lambda - 127./4.*g2_3)*n_CuW_01ux.r + 24.*n_Cud1_03dUx_12uD.r + 32.*n_Cud8_03dUx_12uD.r + (59./6.*g1_2 - 49./6.*g2_2 + 40.*g3_2 + 8.*lambda)*n_CHud_c_01uD.r - 33./2.*n_CHud_c_01uDdD.r - 33./2.*n_CHud_c_01uUuD.r - 19./2.*g1*n_CdB_c_01DdD.r + (-119./12.*g1*g2_2 - 2.*g1*lambda - 71./36.*g1_3)*n_CdB_c_01D.r - 39./2.*g1*n_CdB_c_01UuD.r - 64.*g3*n_CdG_c_01DdD.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CdG_c_01D.r - 48.*g3*n_CdG_c_01UuD.r - 42.*n_CdH_c_01DdD.r + (-29./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CdH_c_01D.r - 3./2.*n_CdH_c_01UuD.r - 3./2.*g2*n_CdW_c_01DdD.r + (31./12.*g1_2*g2 + 18.*g2*lambda - 73./4.*g2_3)*n_CdW_c_01D.r - 33./2.*g2*n_CdW_c_01UuD.r + 15./2.*g1*n_CeB_c_01EeE.r + (-61./12.*g1*g2_2 - 6.*g1*lambda - 71./12.*g1_3)*n_CeB_c_01E.r - 14.*n_CeH_c_01EeE.r + (19./4.*g1_2 + 9./4.*g2_2 + 4.*lambda)*n_CeH_c_01E.r - 1./2.*g2*n_CeW_c_01EeE.r + (31./4.*g1_2*g2 + 6.*g2*lambda - 73./12.*g2_3)*n_CeW_c_01E.r - 6.*n_Clequ1_c_01E_23UuU.r + 6.*lambda*n_Clequ1_c_01E_23U.r + 3.*n_Cquqd1_c_03D_12UuUx.r - 3.*lambda*n_Cquqd1_c_03D_12Ux.r + 18.*n_Cquqd1_c_01UuU_23D.r - 18.*lambda*n_Cquqd1_c_01U_23D.r + 4.*n_Cquqd8_c_03D_12UuUx.r - 4.*lambda*n_Cquqd8_c_03D_12Ux.r + 15./2.*g1*n_CuB_c_01DdU.r + 57./2.*g1*n_CuB_c_01UuU.r + (25./12.*g1*g2_2 - 20.*g1*lambda + 985./36.*g1_3)*n_CuB_c_01U.r - 48.*g3*n_CuG_c_01DdU.r - 48.*g3*n_CuG_c_01UuU.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CuG_c_01U.r - 9./2.*n_CuH_c_01DdU.r - 15.*n_CuH_c_01UuU.r + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CuH_c_01U.r + 117./2.*g2*n_CuW_c_01DdU.r + 105./2.*g2*n_CuW_c_01UuU.r + (-55./12.*g1_2*g2 - 36.*g2*lambda + 89./4.*g2_3)*n_CuW_c_01U.r, -48.*g3_3*lambda*CGtilde + (59./12.*g1_2*g2_2 - 68./3.*g1_2*g3_2 - 425./9.*g1_2*lambda - 3./2.*g1_2*tr_dD + 39./2.*g1_2*tr_eE - 33./2.*g1_2*tr_uU - 4037./108.*g1_4)*CHBtilde + (-68./3.*g1_2*g3_2 - 36.*g2_2*g3_2 - 1088./3.*g3_2*lambda + 144.*g3_2*tr_dD - 144.*g3_2*tr_uU + 1760./3.*g3_4)*CHGtilde + (59./12.*g1_2*g2_2 - 36.*g2_2*g3_2 - 51.*g2_2*lambda + 27./2.*g2_2*tr_dD + 9./2.*g2_2*tr_eE - 27./2.*g2_2*tr_uU + 341./4.*g2_4)*CHWtilde + (-9./2.*g1*g2*tr_dD - 15./2.*g1*g2*tr_eE + 27./2.*g1*g2*tr_uU + 4.*g1*g2*g3_2 + 45.*g1*g2*lambda - 16./9.*g1*g2_3 - 7./6.*g1_3*g2)*CHWtildeB + (-29./6.*g1_2*g2_3 - 39.*g2_5)*CWtilde + (-5./2.*g1_2 + 23./6.*g2_2 + 20.*lambda)*n_CHd_01dDx.i - 12.*n_CHd_01dDdDx.i + 3.*n_CHd_01dUuDx.i + (5./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 103./54.*g1_4)*n_CHd_011.i + (21./2.*g1_2 + 23./18.*g2_2 + 20./3.*lambda)*n_CHe_01eEx.i - 4.*n_CHe_01eEeEx.i + (5./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 103./54.*g1_4)*n_CHe_011.i + (15.*g1_2 + 17./9.*g2_2 - 20./3.*lambda)*n_CHl1_01Eex.i + 3.*n_CHl1_01EeEex.i + (5./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 103./54.*g1_4)*n_CHl1_011.i + (-14.*g1_2 - 64./3.*g2_2 - 16.*lambda)*n_CHl3_01Eex.i + 24.*n_CHl3_01EeEex.i + (13./9.*g1_2*g2_2 - 28./3.*g2_2*lambda + 6.*g2_4)*n_CHl3_011.i + (11.*g1_2 + 17./3.*g2_2 - 20.*lambda)*n_CHq1_01Ddx.i + 9.*n_CHq1_01DdDdx.i + (-28.*g1_2 - 17./3.*g2_2 + 20.*lambda)*n_CHq1_01Uux.i - 9.*n_CHq1_01UuUux.i + (-5./54.*g1_2*g2_2 - 8./9.*g1_2*lambda - 103./54.*g1_4)*n_CHq1_011.i + (16./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Ddx.i + 72.*n_CHq3_01DdDdx.i + 9.*n_CHq3_01UuDdx.i + (-35./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Uux.i + 9.*n_CHq3_01DdUux.i + 72.*n_CHq3_01UuUux.i + (5./3.*g1_2*g2_2 + 16.*g2_2*g3_2 - 28.*g2_2*lambda + 18.*g2_4)*n_CHq3_011.i - 3.*n_CHu_01uDdUx.i + (-29./2.*g1_2 - 23./6.*g2_2 - 20.*lambda)*n_CHu_01uUx.i + 12.*n_CHu_01uUuUx.i + (-5./27.*g1_2*g2_2 - 16./9.*g1_2*lambda - 103./27.*g1_4)*n_CHu_011.i + (59./6.*g1_2 - 67./6.*g2_2 + 40.*g3_2 + 20.*lambda)*n_CHud_01dUx.i - 39./2.*n_CHud_01dDdUx.i - 39./2.*n_CHud_01dUuUx.i - 21./2.*g1*n_CdB_01dDdx.i + (25./12.*g1*g2_2 - 2.*g1*lambda - 95./36.*g1_3)*n_CdB_01dx.i - 39./2.*g1*n_CdB_01dUux.i - 48.*g3*n_CdG_01dDdx.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CdG_01dx.i - 48.*g3*n_CdG_01dUux.i - 15.*n_CdH_01dDdx.i + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CdH_01dx.i - 9./2.*n_CdH_01dUux.i - 3./2.*g2*n_CdW_01dDdx.i + (-17./12.*g1_2*g2 + 18.*g2*lambda + 35./4.*g2_3)*n_CdW_01dx.i + 117./2.*g2*n_CdW_01dUux.i + 9./2.*g1*n_CeB_01eEex.i + (-13./12.*g1*g2_2 - 6.*g1*lambda - 95./12.*g1_3)*n_CeB_01ex.i - 5.*n_CeH_01eEex.i + (3./2.*g1_2 + 9./2.*g2_2 + 4.*lambda)*n_CeH_01ex.i - 1./2.*g2*n_CeW_01eEex.i + (-17./4.*g1_2*g2 + 6.*g2*lambda + 35./12.*g2_3)*n_CeW_01ex.i + 8.*n_Cle_03eEex_12E.i - 8.*lambda*n_Cle_03ex_12E.i + 4.*n_Cll_03Eex_12Ee.i - 8./3.*g2_2*n_Cll_031_12Ee.i + 4./9.*g2_4*n_Cll_031_121.i + 24.*n_Cqd1_03dDdx_12D.i - 24.*lambda*n_Cqd1_03dx_12D.i + 32.*n_Cqd8_03dDdx_12D.i - 32.*lambda*n_Cqd8_03dx_12D.i + 12.*n_Cqq1_03Ddx_12Dd.i + 24.*n_Cqq1_03Ddx_12Uu.i + 12.*n_Cqq1_03Uux_12Uu.i - 8.*g2_2*n_Cqq1_031_12Dd.i - 8.*g2_2*n_Cqq1_031_12Uu.i + 4./3.*g2_4*n_Cqq1_031_121.i - 12.*n_Cqq3_03Ddx_12Dd.i - 24.*n_Cqq3_03Ddx_12Uu.i - 12.*n_Cqq3_03Uux_12Uu.i + 8.*g2_2*n_Cqq3_031_12Dd.i + 8.*g2_2*n_Cqq3_031_12Uu.i - 4./3.*g2_4*n_Cqq3_031_121.i + 12.*n_Cqu1_03ux_12UuU.i - 12.*lambda*n_Cqu1_03ux_12U.i + 16.*n_Cqu8_03ux_12UuU.i - 16.*lambda*n_Cqu8_03ux_12U.i + 15./2.*g1*n_CuB_01uDdx.i - 13./2.*g1*n_CuB_01uUux.i + (133./12.*g1*g2_2 + 10.*g1*lambda - 155./36.*g1_3)*n_CuB_01ux.i - 48.*g3*n_CuG_01uDdx.i - 64.*g3*n_CuG_01uUux.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CuG_01ux.i - 3./2.*n_CuH_01uDdx.i - 42.*n_CuH_01uUux.i + (31./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CuH_01ux.i - 33./2.*g2*n_CuW_01uDdx.i - 3./2.*g2*n_CuW_01uUux.i + (125./12.*g1_2*g2 + 18.*g2*lambda - 127./4.*g2_3)*n_CuW_01ux.i + 24.*n_Cud1_03dUx_12uD.i + 32.*n_Cud8_03dUx_12uD.i + (59./6.*g1_2 - 49./6.*g2_2 + 40.*g3_2 + 8.*lambda)*n_CHud_c_01uD.i - 33./2.*n_CHud_c_01uDdD.i - 33./2.*n_CHud_c_01uUuD.i - 19./2.*g1*n_CdB_c_01DdD.i + (-119./12.*g1*g2_2 - 2.*g1*lambda - 71./36.*g1_3)*n_CdB_c_01D.i - 39./2.*g1*n_CdB_c_01UuD.i - 64.*g3*n_CdG_c_01DdD.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CdG_c_01D.i - 48.*g3*n_CdG_c_01UuD.i - 42.*n_CdH_c_01DdD.i + (-29./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CdH_c_01D.i - 3./2.*n_CdH_c_01UuD.i - 3./2.*g2*n_CdW_c_01DdD.i + (31./12.*g1_2*g2 + 18.*g2*lambda - 73./4.*g2_3)*n_CdW_c_01D.i - 33./2.*g2*n_CdW_c_01UuD.i + 15./2.*g1*n_CeB_c_01EeE.i + (-61./12.*g1*g2_2 - 6.*g1*lambda - 71./12.*g1_3)*n_CeB_c_01E.i - 14.*n_CeH_c_01EeE.i + (19./4.*g1_2 + 9./4.*g2_2 + 4.*lambda)*n_CeH_c_01E.i - 1./2.*g2*n_CeW_c_01EeE.i + (31./4.*g1_2*g2 + 6.*g2*lambda - 73./12.*g2_3)*n_CeW_c_01E.i - 6.*n_Clequ1_c_01E_23UuU.i + 6.*lambda*n_Clequ1_c_01E_23U.i + 3.*n_Cquqd1_c_03D_12UuUx.i - 3.*lambda*n_Cquqd1_c_03D_12Ux.i + 18.*n_Cquqd1_c_01UuU_23D.i - 18.*lambda*n_Cquqd1_c_01U_23D.i + 4.*n_Cquqd8_c_03D_12UuUx.i - 4.*lambda*n_Cquqd8_c_03D_12Ux.i + 15./2.*g1*n_CuB_c_01DdU.i + 57./2.*g1*n_CuB_c_01UuU.i + (25./12.*g1*g2_2 - 20.*g1*lambda + 985./36.*g1_3)*n_CuB_c_01U.i - 48.*g3*n_CuG_c_01DdU.i - 48.*g3*n_CuG_c_01UuU.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CuG_c_01U.i - 9./2.*n_CuH_c_01DdU.i - 15.*n_CuH_c_01UuU.i + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CuH_c_01U.i + 117./2.*g2*n_CuW_c_01DdU.i + 105./2.*g2*n_CuW_c_01UuU.i + (-55./12.*g1_2*g2 - 36.*g2*lambda + 89./4.*g2_3)*n_CuW_c_01U.i, U);
    addz(a, CHD - 37./4.*CHbox, 0., UuDdU);
    addz(a, 28.*g3_3*CG - 48.*CH - 1511./36.*g1_2*CHB + (1./18.*g1_2 + 43./8.*g2_2 + 32./3.*g3_2 - 62.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*CHD - 584./3.*g3_2*CHG - 243./4.*g2_2*CHW + 5./2.*g1*g2*CHWB + (-277./12.*g1_2 - 83./2.*g2_2 - 64.*g3_2 + 278.*lambda + 42.*tr_dD + 14.*tr_eE + 42.*tr_uU)*CHbox + 9./4.*g2_3*CW + 3.*n_CHd_01dDx.r + n_CHe_01eEx.r - n_CHl1_01Eex.r + 2.*n_CHl3_01Eex.r - 3.*n_CHq1_01Ddx.r + 3.*n_CHq1_01Uux.r + 6.*n_CHq3_01Ddx.r + 6.*n_CHq3_01Uux.r - 3.*n_CHu_01uUx.r - 15./2.*n_CHud_01dUx.r - 15.*n_CdH_01dx.r - 5.*n_CeH_01ex.r - 39./2.*n_CuH_01ux.r - 3./2.*n_CHud_c_01uD.r - 39./2.*n_CdH_c_01D.r - 13./2.*n_CeH_c_01E.r - 15.*n_CuH_c_01U.r, 140.*g3_3*CGtilde - 487./12.*g1_2*CHBtilde - 280.*g3_2*CHGtilde - 213./4.*g2_2*CHWtilde + 9.*g1*g2*CHWtildeB + 9./4.*g2_3*CWtilde + 3.*n_CHd_01dDx.i + n_CHe_01eEx.i - n_CHl1_01Eex.i + 2.*n_CHl3_01Eex.i - 3.*n_CHq1_01Ddx.i + 3.*n_CHq1_01Uux.i + 6.*n_CHq3_01Ddx.i + 6.*n_CHq3_01Uux.i - 3.*n_CHu_01uUx.i - 15./2.*n_CHud_01dUx.i - 15.*n_CdH_01dx.i - 5.*n_CeH_01ex.i - 39./2.*n_CuH_01ux.i - 3./2.*n_CHud_c_01uD.i - 39./2.*n_CdH_c_01D.i - 13./2.*n_CeH_c_01E.i - 15.*n_CuH_c_01U.i, UuU);
    addz(a, 2.*CHD + 61./4.*CHbox, 0., UuUuU);
    store(f, iCuH, a);
}
void beta_CdH(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CH = c.CH, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g1_5 = c.g1_5, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (-9.*g1*g2_2*tr_dD - 11.*g1*g2_2*tr_eE - 21.*g1*g2_2*tr_uU + 32./3.*g1*g2_2*g3_2 - 34.*g1*g2_2*lambda + 1./3.*g1*g2_4 + 64./9.*g1*g3_2*lambda + 6.*g1*lambda*tr_dD + 18.*g1*lambda*tr_eE - 6.*g1*tr_dDdD - 18.*g1*tr_eEeE + 104./3.*g1_3*g2_2 - 32./9.*g1_3*g3_2 + 370./27.*g1_3*lambda + 5./3.*g1_3*tr_dD - 25./3.*g1_3*tr_eE - 19./3.*g1_3*tr_uU - 1121./54.*g1_5)*CdB[k] + (-29./3.*g1*g2_2 + 40./9.*g1*g3_2 + 199./3.*g1*lambda + 9./2.*g1*tr_dD + 3./2.*g1*tr_eE + 9./2.*g1*tr_uU - 1249./54.*g1_3)*CdB_rdD[k] + 9./4.*g1*CdB_c_T_pUuDx_rD[k] + (-88./9.*g1_2*g2_2*g3 + 272./27.*g1_2*g3*lambda - 100./27.*g1_4*g3 + 16.*g2_2*g3*lambda - 4.*g2_4*g3 - 448./9.*g3_3*lambda + 128.*g3_3*tr_dD + 128.*g3_3*tr_uU)*CdG[k] + (9./8.*g1_2*g2_2 + 31./9.*g1_2*g3_2 + 36.*g1_2*lambda + 25./8.*g1_2*tr_dD + 75./8.*g1_2*tr_eE + 85./8.*g1_2*tr_uU + 5083./432.*g1_4 + 9.*g2_2*g3_2 + 108.*g2_2*lambda + 135./8.*g2_2*tr_dD + 45./8.*g2_2*tr_eE + 135./8.*g2_2*tr_uU - 201./16.*g2_4 + 60.*g3_2*tr_dD + 60.*g3_2*tr_uU - 108.*g3_4 - 144.*lambda*tr_dD - 48.*lambda*tr_eE - 144.*lambda*tr_uU - 306.*lambda_2 - 33./4.*tr_dDdD - 39./2.*tr_dUuD - 11./4.*tr_eEeE - 33./4.*tr_uUuU)*CdH[k] + (3.*g1_2*g2*tr_dD + 11./3.*g1_2*g2*tr_eE + 7.*g1_2*g2*tr_uU - 32./9.*g1_2*g2*g3_2 + 50./3.*g1_2*g2*lambda + 205./18.*g1_2*g2_3 - 781./54.*g1_4*g2 - 64.*g2*g3_2*lambda - 54.*g2*lambda*tr_dD - 18.*g2*lambda*tr_eE + 54.*g2*tr_dDdD + 18.*g2*tr_eEeE + 32.*g2_3*g3_2 - 108.*g2_3*lambda + 9.*g2_3*tr_dD + 3.*g2_3*tr_eE + 9.*g2_3*tr_uU - 305./2.*g2_5)*CdW[k] + (-271./36.*g1_2*g2 + 200./3.*g2*g3_2 + 3.*g2*lambda + 9./2.*g2*tr_dD + 3./2.*g2*tr_eE + 9./2.*g2*tr_uU - 191./12.*g2_3)*CdW_rdD[k] + (-7./12.*g1*g2_2 + 6.*g1*lambda + 1./4.*g1_3)*CuB_ruD[k] + (2./9.*g1_2*g2_2 - 20./81.*g1_2*lambda + 8./27.*g1_4 + 64./27.*g3_2*lambda)*Cdd_tr121_pDx[k] + (8./3.*g1_2*g2_2 - 140./27.*g1_2*lambda + 14./9.*g1_4)*Cdd_tr231_pDx[k] + (4./3.*g1_2*g2_2 - 70./27.*g1_2*lambda + 7./9.*g1_4)*Cld_tr011_pDx[k] + (11./2.*g1_2*g2_2 + 9.*g1_2*lambda - 25./4.*g1_4 - 3.*g2_2*lambda - 3./4.*g2_4 - 6.*lambda*tr_dD + 6.*tr_dDdD)*Cledq_c_tr01E_T[k] + (-13./2.*g1_2 + 9./2.*g2_2 - lambda)*Cledq_c_tr01EeE_T[k] + 20.*Cledq_c_tr01EeEeE_T[k] + (3./4.*g2_2 - 2.*lambda)*Clequ1_tr01ex_ruD[k] + (19./18.*g1_2*g2_2 - 14./3.*g2_2*lambda + 3./2.*g2_4)*Clq3_tr011_rD[k] + (-g1_2*g2_2 - 1./9.*g1_2*lambda - 1./6.*g1_4 - 3.*g2_2*lambda + 3./2.*g2_4 - 64./3.*g3_2*lambda + 12.*lambda*tr_dD - 12.*tr_dDdD)*Cqd1_tr12D[k] + (1./6.*g1_2 + 3./2.*g2_2 - 16.*g3_2 + 4.*lambda)*Cqd1_tr12D_rdD[k] + (-43./9.*g1_2 - 9.*g2_2 + 128./3.*g3_2 + 56.*lambda)*Cqd1_tr12DdD[k] - 52.*Cqd1_tr12DdDdD[k] + 10.*Cqd1_tr12DdUuD[k] + 9.*lambda*Cqd1_tr12UuD[k] + 6.*Cqd1_tr12UuDdD[k] + 3.*Cqd1_tr12UuUuD[k] + (-4./3.*g1_2*g2_2 - 4./27.*g1_2*lambda - 2./9.*g1_4 - 4.*g2_2*lambda + 2.*g2_4 - 1120./9.*g3_2*lambda + 16.*lambda*tr_dD - 16.*tr_dDdD)*Cqd8_tr12D[k] + (-172./27.*g1_2 - 12.*g2_2 + 1376./9.*g3_2 + 224./3.*lambda)*Cqd8_tr12DdD[k] - 208./3.*Cqd8_tr12DdDdD[k] + 40./3.*Cqd8_tr12DdUuD[k] + 12.*lambda*Cqd8_tr12UuD[k] + 8.*Cqd8_tr12UuDdD[k] + 4.*Cqd8_tr12UuUuD[k] + 112./27.*g3_2*lambda*Cqd8_tr231_rD[k] + (-1./2.*g1_2*g2_2 + 98./27.*g1_2*lambda - 19./18.*g1_4)*Cqe_tr231_rD[k] + (38./3.*g1_2 + 9.*g2_2 - 128.*g3_2 + 18.*lambda)*Cqq3_tr12Uu_rD[k] + (-15.*g1_2 - 27.*g2_2 + 144.*lambda)*Cqq3_tr23Ddx_rD[k] - 4.*lambda*Cqu1_tr12U_ruD[k] + 112./27.*g3_2*lambda*Cqu8_tr231_rD[k] + (21./2.*g1_2*g2_2 + 49./6.*g1_2*lambda - 19./4.*g1_4 + 9./2.*g2_2*lambda - 9./4.*g2_4 + 80.*g3_2*lambda - 18.*lambda*tr_dD + 18.*tr_dDdD)*Cquqd1_tr01ux[k] - 15.*lambda*Cquqd1_tr01uDdx[k] - 6.*Cquqd1_tr01uDdDdx[k] - 6.*Cquqd1_tr01uDdUux[k] + (-16./3.*g1_2 - 64.*g3_2 - 3.*lambda)*Cquqd1_tr01uUux[k] - 6.*Cquqd1_tr01uUuDdx[k] + 60.*Cquqd1_tr01uUuUux[k] + (-5./8.*g2_2 + lambda)*Cquqd1_tr03dx_T_ruD[k] + (1./2.*g1_2*g2_2 + 13./12.*g1_2*lambda - 4./9.*g1_4 - 3./4.*g2_2*lambda + 3./2.*g2_4 + 24.*g3_2*lambda - 3.*lambda*tr_dD + 3.*tr_dDdD)*Cquqd1_tr12u[k] + (3.*g2_2 - 3./2.*lambda)*Cquqd1_tr12uDd[k] - 2.*Cquqd1_tr12uDdDd[k] - Cquqd1_tr12uDdUu[k] + (13./36.*g1_2 + 15./4.*g2_2 - 176./3.*g3_2 - 1./2.*lambda)*Cquqd1_tr12uUu[k] - Cquqd1_tr12uUuDd[k] + 10.*Cquqd1_tr12uUuUu[k] + (-9./4.*g2_2 + 6.*lambda)*Cquqd1_tr23dx_ruD[k] + (2./3.*g1_2*g2_2 + 13./9.*g1_2*lambda - 16./27.*g1_4 - g2_2*lambda + 2.*g2_4 + 44.*g3_2*lambda - 4.*lambda*tr_dD + 4.*tr_dDdD)*Cquqd8_tr12u[k] + (10./3.*g2_2 + 2.*lambda)*Cquqd8_tr12u_pUux[k] + (4.*g2_2 - 2.*lambda)*Cquqd8_tr12uDd[k] - 8./3.*Cquqd8_tr12uDdDd[k] - 4./3.*Cquqd8_tr12uDdUu[k] + (13./27.*g1_2 + 5.*g2_2 - 308./9.*g3_2 - 2./3.*lambda)*Cquqd8_tr12uUu[k] - 4./3.*Cquqd8_tr12uUuDd[k] + 40./3.*Cquqd8_tr12uUuUu[k] + (-16./3.*g2_2 - 4.*lambda)*Cud8_tr12uD_pUx[k])
    SETM(m, (-265./12.*g1_2*g2_2 + 40./3.*g1_2*g3_2 + 1099./54.*g1_2*lambda - 785./36.*g1_4 + 16.*g2_2*g3_2 + 57./2.*g2_2*lambda - 5./6.*g2_4 - 32./3.*g3_2*lambda + 24.*lambda*tr_dD + 8.*lambda*tr_eE + 24.*lambda*tr_uU + 12.*tr_dDdD + 4.*tr_eEeE + 12.*tr_uUuU)*D[k] + (221./216.*g1_2 - 129./8.*g2_2 - 68./3.*g3_2 + 25.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*DdD[k] + 39./2.*DdDdD[k] - 5./2.*DdUuD[k] + (g1_2 + 11.*g2_2 - 8.*lambda)*UuD[k] - 4.*UuDdD[k] - 4.*UuUuD[k])
    slotT<0>(a, CHd, m);
    SETM(m, (21.*g1_2*g2_2 - 44./3.*g1_2*g3_2 - 1799./54.*g1_2*lambda + 2135./72.*g1_4 - 12.*g2_2*g3_2 + 15./2.*g2_2*lambda + 1./8.*g2_4 + 32./3.*g3_2*lambda - 24.*lambda*tr_dD - 8.*lambda*tr_eE - 24.*lambda*tr_uU - 12.*tr_dDdD - 4.*tr_eEeE - 12.*tr_uUuU)*D[k] + (773./216.*g1_2 - 27./8.*g2_2 + 68./3.*g3_2 - 32.*lambda - 3.*tr_dD - tr_eE - 3.*tr_uU)*DdD[k] - 25.*DdDdD[k] + 7./2.*DdUuD[k] + (-1./4.*g1_2 + 3./2.*g2_2 + lambda)*UuD[k] + 5./2.*UuDdD[k] + 2.*UuUuD[k])
    slot<1>(a, CHq1, m);
    SETM(m, (-1073./216.*g1_2 - 11./8.*g2_2 - 4./3.*g3_2 + 4.*lambda)*Dd[k] - 37./12.*DdDd[k] - 71./12.*DdUu[k] + (17./3.*g1_2 - 3./2.*g2_2 - lambda)*Uu[k] - 9./4.*UuDd[k] + 7./4.*UuUu[k])
    slotT<0>(a, CHq1_rD, m);
    SETM(m, (373./36.*g1_2*g2_2 - 44./3.*g1_2*g3_2 - 107./6.*g1_2*lambda + 727./24.*g1_4 - 36.*g2_2*g3_2 + 325./6.*g2_2*lambda + 9./8.*g2_4 + 32.*g3_2*lambda - 72.*lambda*tr_dD - 24.*lambda*tr_eE - 72.*lambda*tr_uU - 12.*tr_dDdD - 48.*tr_dUuD - 4.*tr_eEeE - 12.*tr_uUuU)*D[k] + (5./8.*g1_2 - 251./24.*g2_2 + 20.*g3_2 - 12.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*DdD[k] - 31./2.*DdDdD[k] + 15./2.*DdUuD[k] + (1./2.*g1_2 - 61./12.*g2_2 + 48.*g3_2 - 39.*lambda - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*UuD[k] + UuDdD[k] - 20.*UuUuD[k])
    slot<1>(a, CHq3, m);
    SETM(m, 7./4.*DdU[k] + (-1./6.*g1_2 - 17./4.*g2_2)*U[k] - 7./4.*UuU[k])
    slotT<0>(a, CHu_ruD, m);
    SETM(m, -DdDdU[k] + (121./72.*g1_2 + 103./8.*g2_2 - 4./3.*g3_2 - 5.*lambda - 3.*tr_dD - tr_eE - 3.*tr_uU)*DdU[k] + (49./12.*g1_2*g2_2 - 187./18.*g1_2*lambda - 13./4.*g1_4 + 16.*g2_2*g3_2 + 57./2.*g2_2*lambda - 5./6.*g2_4 - 32./3.*g3_2*lambda + 24.*lambda*tr_dD + 8.*lambda*tr_eE + 24.*lambda*tr_uU + 24.*tr_dUuD)*U[k] - UuDdU[k] + (-28./9.*g1_2 - 18.*g2_2 - 64./3.*g3_2 + 22.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*UuU[k] + 11.*UuUuU[k])
    slotT<0>(a, CHud, m);
    SETM(m, (233./12.*g1*g2_2 - 104./9.*g1*g3_2 - 115./3.*g1*lambda - 9./2.*g1*tr_dD - 3./2.*g1*tr_eE - 9./2.*g1*tr_uU + 859./108.*g1_3)*Dd[k] - 19./6.*g1*DdDd[k] + 1./12.*g1*DdUu[k] + (-14./3.*g1*g2_2 + 44./3.*g1*lambda - g1_3)*Uu[k] - 2.*g1*UuDd[k] - 3.*g1*UuUu[k])
    slotT<0>(a, CdB, m);
    SETM(m, (206./27.*g1_2*g3 + 82./3.*g2_2*g3 - 320./3.*g3*lambda - 2488./9.*g3_3)*Dd[k] + 332./3.*g3*DdDd[k] - 100./3.*g3*DdUu[k] + (56./3.*g2_2*g3 - 32./3.*g3*lambda)*Uu[k] - 16.*g3*UuDd[k])
    slotT<0>(a, CdG, m);
    SETM(m, (278./27.*g1_2*g3 + 26./3.*g2_2*g3 - 304./3.*g3*lambda - 2488./9.*g3_3)*dD[k] + 340./3.*g3*dDdD[k] - 36.*g3*dUuD[k])
    slot<1>(a, CdG, m);
    SETM(m, (1349./144.*g1_2 + 387./16.*g2_2 + 104./3.*g3_2 - 84.*lambda - 87./4.*tr_dD - 29./4.*tr_eE - 87./4.*tr_uU)*Dd[k] - 31./4.*DdDd[k] + 1./4.*DdUu[k] + (-79./48.*g1_2 + 57./16.*g2_2 - 16.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU)*Uu[k] - UuDd[k] + 35./4.*UuUu[k])
    slotT<0>(a, CdH, m);
    SETM(m, (403./36.*g1_2*g2 + 88./3.*g2*g3_2 - 93.*g2*lambda - 27./2.*g2*tr_dD - 9./2.*g2*tr_eE - 27./2.*g2*tr_uU + 287./12.*g2_3)*Dd[k] + 23.*g2*DdDd[k] - 179./4.*g2*DdUu[k] + (-31./9.*g1_2*g2 - 64./3.*g2*g3_2 - 120.*g2*lambda + 28./3.*g2_3)*Uu[k] - 16.*g2*UuDd[k] + 97.*g2*UuUu[k])
    slotT<0>(a, CdW, m);
    SETM(m, (2./3.*g1_2 - 16.*g3_2 + 4.*lambda)*Dd[k] + DdDd[k] + 2.*DdUu[k] + (-3.*g2_2 - 4.*lambda)*Uu[k] - 2.*UuUu[k])
    slotT<0>(a, Cqd1_tr12D, m);
    SETM(m, (-g1_2 - 6.*g2_2 - 64.*g3_2)*D[k] - 2.*DdD[k] - 4.*UuD[k])
    slot<1>(a, Cqq1_tr12Dd, m);
    SETM(m, -16./3.*lambda*uD[k] + 4./3.*uDdD[k] - 4./3.*uUuD[k])
    slot<1>(a, Cqu8_tr12U, m);
    SETM(m, (-9./8.*g1_2 + 9./8.*g2_2 - 21.*lambda)*Dd[k] - 3./2.*DdDd[k] - 3.*DdUu[k] + 9.*lambda*Uu[k] + 6.*UuUu[k])
    slotT<0>(a, Cquqd1_tr01ux, m);
    SETM(m, (-49./48.*g1_2 - 1./16.*g2_2 - 4.*g3_2 - 7./2.*lambda)*Dd[k] - 1./4.*DdDd[k] - 1./2.*DdUu[k] + (5./2.*g2_2 + 3./2.*lambda)*Uu[k] + UuUu[k])
    slotT<0>(a, Cquqd1_tr12u, m);
    SETM(m, (-5./6.*g2_2 + 4./3.*lambda)*uD[k] - 1./3.*uDdD[k] + uUuD[k])
    slot<1>(a, Cquqd8_tr03dx_T, m);
    SETM(m, (15.*g2_2 - 12.*lambda)*D[k] - 3./2.*DdD[k])
    slotT<0>(a, Cud1_tr01uUx, m);
    { Mat x;
      SETM(x, (601./216.*g1_2 + 17./8.*g2_2 + 4./3.*g3_2 - 5.*lambda)*CHd_rdD[k] + (-2./3.*g1_2 - 4.*g2_2 - 64.*g3_2)*Cdd_tr12dD[k] + 8.*Cdd_tr12dDdD[k] + (-8.*g1_2 - 30.*g2_2 + 48.*lambda)*Cdd_tr23dDx[k] + (4./3.*g1_2*g2_2 - 70./27.*g1_2*lambda + 7./9.*g1_4)*Ced_tr011[k] + (4./3.*g1_2 - 5.*g2_2 + 10.*lambda)*Ced_tr01eEx[k] - 2.*Ced_tr01eEeEx[k] + (14./3.*g1_2 - g2_2 + 2.*lambda)*Cld_tr01Eex[k] - 10.*Cld_tr01EeEex[k] + (1./2.*g1_2 + 3./4.*g2_2 - 10.*lambda)*Cledq_tr01ex_rD[k] + (-4./3.*g1_2*g2_2 + 70./27.*g1_2*lambda - 7./9.*g1_4)*Cqd1_tr011[k] + (6.*g1_2 - 3.*g2_2 + 12.*lambda)*Cqd1_tr01Ddx[k] - 36.*Cqd1_tr01DdDdx[k] + (-10.*g1_2 + 3.*g2_2 + 12.*lambda)*Cqd1_tr01Uux[k] + 12.*Cqd1_tr01UuUux[k] + 224./27.*g3_2*lambda*Cqd8_tr011[k] - 16.*g3_2*Cqd8_tr01Ddx[k] - 16.*g3_2*Cqd8_tr01Uux[k] + (-8./3.*g1_2*g2_2 + 140./27.*g1_2*lambda - 14./9.*g1_4)*Cud1_tr011[k] - 12.*Cud1_tr01uUuUx[k] + 112./27.*g3_2*lambda*Cud8_tr011[k] - 16.*g3_2*Cud8_tr01uUx[k])
      SETM(m, (-4./3.*g1_2 - 2.*g2_2 + 80./3.*lambda)*D[k] + 4./9.*DdD[k] + 4./3.*UuD[k])
      slot<1>(x, Cqd8_tr03dx_T, m);
      { Mat y;
        SETM(y, (-68./27.*g1_2*g3 - 4.*g2_2*g3 - 144.*g3*lambda - 1184./9.*g3_3)*CdG_c_T[k] - 40./3.*Cqd8_tr03dDdx_T[k] + 5./2.*Cquqd1_c_tr12UuUx_T[k] + (19./27.*g1_2 + g2_2 + 16./9.*g3_2 - 20./3.*lambda)*Cquqd8_c_tr12Ux_T[k] + 10./3.*Cquqd8_c_tr12UuUx_T[k])
        slot<1>(x, y, D); }
      { Mat y;
        SETM(y, (-5./81.*g1_2 + 160./27.*g3_2)*Cdd_tr121[k] + Cdd_tr12dD[k] - 5./27.*g1_2*Cdd_tr231[k] + 3.*Cdd_tr23dDx[k] - 5./54.*g1_2*Ced_tr011[k] + 1./2.*Ced_tr01eEx[k] - 1./2.*Cld_tr01Eex[k] + 5./54.*g1_2*Cqd1_tr011[k] - 3./2.*Cqd1_tr01Ddx[k] + 3./2.*Cqd1_tr01Uux[k] + 80./27.*g3_2*Cqd8_tr011[k] + 5./27.*g1_2*Cud1_tr011[k] - 3./2.*Cud1_tr01uUx[k])
        slot<1>(x, y, dD); }
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 59./12.*CHd_pDx[k] - 1./4.*CHud_pUx[k] - 103./12.*g1*CdB[k] - 17./2.*CdH[k] + 63./4.*g2*CdW[k] - 1./2.*Cledq_c_tr01E_T[k] + Cqd1_tr12D[k] + 4./3.*Cqd8_tr12D[k] - 3./2.*Cquqd1_tr01ux[k] - 1./4.*Cquqd1_tr12u[k] - 1./3.*Cquqd8_tr12u[k])
      slot<1>(a, x, dDdD); }
    { Mat x;
      SETM(x, -5./4.*CHd_pDx[k] - 3./4.*CHud_pUx[k] + 6.*g1*CdB[k] + 17./4.*CdH[k])
      slot<1>(a, x, dUuD); }
    { Mat x;
      SETM(x, 29./12.*CHd_rdD[k] + (35./81.*g1_2 + 32./27.*g3_2)*Cdd_tr121[k] - 3.*Cdd_tr12dD[k] + 47./27.*g1_2*Cdd_tr231[k] + 3.*Cdd_tr23dDx[k] + 47./54.*g1_2*Ced_tr011[k] + 1./2.*Ced_tr01eEx[k] + 47./54.*g1_2*Cld_tr011[k] - 1./2.*Cld_tr01Eex[k] - 47./54.*g1_2*Cqd1_tr011[k] - 3./2.*Cqd1_tr01Ddx[k] + 3./2.*Cqd1_tr01Uux[k] - 176./27.*g3_2*Cqd8_tr011[k] - 47./27.*g1_2*Cud1_tr011[k] - 88./27.*g3_2*Cud8_tr011[k])
      { Mat y;
        SETM(y, 1./4.*g1*CdB_c_T[k] + 8.*g3*CdG_c_T[k] - 1./3.*Cledq_tr01ex[k] + 2./3.*Cqd1_tr03dx_T[k] + 8./9.*Cqd8_tr03dx_T[k] - Cquqd1_c_tr01U_T[k] - 1./6.*Cquqd1_c_tr12Ux_T[k] - 2./9.*Cquqd8_c_tr12Ux_T[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, DdD); }
    { Mat x;
      SETM(x, 1./4.*CHd_pUuDx[k] + (-11./72.*g1_2 + 51./8.*g2_2 + 32./3.*g3_2 - lambda)*CHud_pUx[k] + 8./3.*g3*CdG_pUux[k] + (599./72.*g1_2 + 171./8.*g2_2 + 112./3.*g3_2 - 84.*lambda - 39./2.*tr_dD - 13./2.*tr_eE - 39./2.*tr_uU)*CdH[k] + 7.*g2*CdW_pDdx[k] - 5./54.*g1_2*Cld_tr011_pDx[k] + (-1./8.*g1_2 - 9./8.*g2_2 - 6.*lambda)*Cledq_c_tr01E_T[k] + 4.*Cledq_c_tr01EeE_T[k] + (2./9.*g1_2 + 2.*g2_2 + 8./3.*g3_2 + 16./3.*lambda)*Cqd8_tr12D[k] + (-3./8.*g1_2 - 27./8.*g2_2 - 18.*lambda)*Cquqd1_tr01ux[k] - 3./2.*Cquqd1_tr01ux_pUux[k] + 12.*Cquqd1_tr01uUux[k] + (47./48.*g1_2 - 23./16.*g2_2 - 4.*g3_2 - 3.*lambda)*Cquqd1_tr12u[k] - 1./4.*Cquqd1_tr12u_pUux[k] + 2.*Cquqd1_tr12uUu[k] + (47./36.*g1_2 - 23./12.*g2_2 + 2./3.*g3_2 - 4.*lambda)*Cquqd8_tr12u[k] + 8./3.*Cquqd8_tr12uUu[k] - Cud1_tr12uD_pUx[k] + 40./27.*g3_2*Cud8_tr011_pDx[k] - 4./3.*Cud8_tr12uD_pUx[k])
      { Mat y;
        SETM(y, 5./6.*g1*CdB[k] - 1./2.*CdH[k] - 19./2.*g2*CdW[k] - 1./2.*Cledq_c_tr01E_T[k] + Cqd1_tr12D[k] + 4./3.*Cqd8_tr12D[k] - 1./3.*Cquqd8_tr12u[k])
        slotT<0>(x, y, Uu); }
      { Mat y;
        SETM(y, -5./2.*CdH[k] + 1./2.*Cledq_c_tr01E_T[k] - Cqd1_tr12D[k] - 4./3.*Cqd8_tr12D[k] + 3./2.*Cquqd1_tr01ux[k] + 1./4.*Cquqd1_tr12u[k] + 1./3.*Cquqd8_tr12u[k])
        slotT<0>(x, y, Dd); }
      slot<1>(a, x, dD); }
    { Mat x;
      SETM(x, -25./12.*CHq1_rDdD[k] - 17./4.*CHq3_rUuD[k] - 17./4.*g1*CuB_ruD[k] + 1./4.*CuH_ruD[k] + 23./4.*g2*CuW_ruD[k] + (-3./8.*g1_2 + 3./8.*g2_2 - 7.*lambda)*Cledq_c_tr01E_T[k] + 4.*Cledq_c_tr01EeE_T[k] + 2.*Cqd1_tr12DdD[k] + 4.*Cqd1_tr12UuD[k] + (8./9.*g1_2 + 8./3.*g3_2 + 16./3.*lambda)*Cqd8_tr12D[k] + 8./3.*Cqd8_tr12DdD[k] + 16./3.*Cqd8_tr12UuD[k] + 25./54.*g1_2*Cqe_tr231_rD[k] - 25./27.*g1_2*Cqq1_tr231_rD[k] + 2./3.*Cqu1_tr12U_ruD[k] - 25./27.*g1_2*Cqu1_tr231_rD[k] + 8./9.*Cqu8_tr12U_ruD[k] - 6.*Cquqd1_tr01uDdx[k] + 12.*Cquqd1_tr01uUux[k] - Cquqd1_tr12uDd[k] + 2.*Cquqd1_tr12uUu[k] + (-49./36.*g1_2 - 1./12.*g2_2 + 2./3.*g3_2 - 14./3.*lambda)*Cquqd8_tr12u[k] - 4./3.*Cquqd8_tr12uDd[k] + 8./3.*Cquqd8_tr12uUu[k])
      { Mat y;
        SETM(y, 25./54.*g1_2*Clq1_tr011[k] + 1./2.*Clq1_tr01Eex[k] - 3./2.*Clq3_tr01Eex[k] - 1./2.*Cqe_tr23eEx[k] + (-25./162.*g1_2 - 1./6.*g2_2 + 160./27.*g3_2)*Cqq1_tr121[k] - 2.*Cqq1_tr12Uu[k] - 3.*Cqq1_tr23Uux[k] - 9.*Cqq3_tr23Ddx[k] + 40./27.*g3_2*Cqu8_tr231[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, 25./12.*CHq1_pDdx[k] - 5./4.*CHq1_pUux[k] - 1./2.*CdH_c_T_pDx[k] - 2./3.*g1*CuB_c_T_pUx[k] + 44./3.*g3*CuG_c_T_pUx[k] + 4.*g2*CuW_c_T_pUx[k] - 2./3.*g2_2*Clq3_tr011[k] + 2.*Clq3_tr01Eex[k] + Cqd1_tr03dx_T_pDx[k] + 4./3.*g2_2*Cqq1_tr121[k] - 4.*Cqq1_tr12Uu[k] - 4./3.*g2_2*Cqq3_tr121[k] + 4.*Cqq3_tr12Dd[k] + 4.*Cqq3_tr12Uu[k] - 4.*g2_2*Cqq3_tr231[k] + 12.*Cqq3_tr23Ddx[k] + 12.*Cqq3_tr23Uux[k] - 3./2.*Cquqd1_c_tr01U_T_pDx[k])
      { Mat y;
        SETM(y, 1./3.*g1*CdB_c_T[k] - 40./3.*g3*CdG_c_T[k] - 6.*g2*CdW_c_T[k] - 1./2.*Cledq_tr01ex[k] - 1./4.*Cquqd1_c_tr12Ux_T[k] - 1./3.*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, UuD); }
    { Mat x;
      SETM(x, -3./4.*CHq1_pUux[k] - 15./4.*CHq3_pDdx[k] + 9./4.*CHq3_pUux[k] - 5./2.*g1*CdB_c_T_pDx[k] + 11./2.*CdH_c_T_pDx[k] + 1./3.*g1*CuB_c_T_pUx[k] - 4./3.*g3*CuG_c_T_pUx[k] - 4.*g2*CuW_c_T_pUx[k] - 91./54.*g1_2*Clq1_tr011[k] + 1./2.*Clq1_tr01Eex[k] + 5./6.*g2_2*Clq3_tr011[k] - 1./2.*Clq3_tr01Eex[k] - 91./54.*g1_2*Cqd1_tr231[k] - 3./2.*Cqd1_tr23dDx[k] - 88./27.*g3_2*Cqd8_tr231[k] - 91./54.*g1_2*Cqe_tr231[k] - 1./2.*Cqe_tr23eEx[k] + (31./162.*g1_2 + 5./6.*g2_2 + 32./27.*g3_2)*Cqq1_tr121[k] + Cqq1_tr12Uu[k] + 91./27.*g1_2*Cqq1_tr231[k] + 3.*Cqq1_tr23Ddx[k] - 3.*Cqq1_tr23Uux[k] + (31./54.*g1_2 - 5./6.*g2_2 + 32./9.*g3_2)*Cqq3_tr121[k] - 4.*Cqq3_tr12Dd[k] + 5.*Cqq3_tr12Uu[k] + 5.*g2_2*Cqq3_tr231[k] - 3.*Cqq3_tr23Ddx[k] - 3.*Cqq3_tr23Uux[k] + 91./27.*g1_2*Cqu1_tr231[k] + 3./2.*Cqu1_tr23uUx[k] - 88./27.*g3_2*Cqu8_tr231[k] - 1./2.*Cquqd1_c_tr01U_T_pDx[k] - 1./12.*Cquqd1_c_tr12Ux_T_pDx[k])
      { Mat y;
        SETM(y, 16.*g3*CdG_c_T[k] + 9./2.*g2*CdW_c_T[k] - 1./6.*Cledq_tr01ex[k] + 1./3.*Cqd1_tr03dx_T[k] - 1./9.*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, DdD); }
    { Mat x;
      SETM(x, (4.*g1*g2_2 - 28./3.*g1*lambda + 4./3.*g1_3)*CuB_c_T_pUx[k] + (-1./2.*g1_2*g2_2 + 98./27.*g1_2*lambda - 19./18.*g1_4)*Clq1_tr011[k] + (-47./6.*g1_2 - 3./2.*g2_2 + 10.*lambda)*Clq1_tr01Eex[k] - 2.*Clq1_tr01EeEex[k] + (-47./6.*g1_2 - 9./2.*g2_2 + 30.*lambda)*Clq3_tr01Eex[k] - 14.*Clq3_tr01EeEex[k] + (-g1_2 - 3./2.*g2_2 + 20.*lambda)*Cqd1_tr03dx_T_pDx[k] + (-1./2.*g1_2*g2_2 + 98./27.*g1_2*lambda - 19./18.*g1_4)*Cqd1_tr231[k] + (7./2.*g1_2 + 9./2.*g2_2 + 12.*lambda)*Cqd1_tr23dDx[k] - 36.*Cqd1_tr23dDdDx[k] - 16.*g3_2*Cqd8_tr23dDx[k] + (-25./6.*g1_2 + 3./2.*g2_2 + 2.*lambda)*Cqe_tr23eEx[k] - 10.*Cqe_tr23eEeEx[k] + (5./9.*g1_2*g2_2 - 14./81.*g1_2*lambda + 7./54.*g1_4 - 2./3.*g2_2*lambda + 3./2.*g2_4 + 64./27.*g3_2*lambda)*Cqq1_tr121[k] + 8.*Cqq1_tr12DdDd[k] + 19.*Cqq1_tr12DdUu[k] + (-3.*g2_2 - 6.*lambda)*Cqq1_tr12Uu[k] - 3.*Cqq1_tr12UuDd[k] + 6.*Cqq1_tr12UuUu[k] + (g1_2*g2_2 - 196./27.*g1_2*lambda + 19./9.*g1_4)*Cqq1_tr231[k] + (-15.*g1_2 - 9.*g2_2 + 48.*lambda)*Cqq1_tr23Ddx[k] + (31.*g1_2 + 9.*g2_2 - 24.*lambda)*Cqq1_tr23Uux[k] - 24.*Cqq1_tr23UuUux[k] + (1./9.*g1_2*g2_2 - 14./27.*g1_2*lambda + 7./18.*g1_4 + 2./3.*g2_2*lambda - 3./2.*g2_4 + 64./9.*g3_2*lambda)*Cqq3_tr121[k] + (-g1_2 - 64.*g3_2)*Cqq3_tr12Dd[k] + 8.*Cqq3_tr12DdDd[k] - 19.*Cqq3_tr12DdUu[k] + 3.*Cqq3_tr12UuDd[k] - 34.*Cqq3_tr12UuUu[k] + (19./3.*g1_2*g2_2 - 28.*g2_2*lambda + 9.*g2_4)*Cqq3_tr231[k] - 48.*Cqq3_tr23DdDdx[k] + 114.*Cqq3_tr23DdUux[k] + (-31.*g1_2 - 27.*g2_2 + 72.*lambda)*Cqq3_tr23Uux[k] - 18.*Cqq3_tr23UuDdx[k] + 24.*Cqq3_tr23UuUux[k] + (g1_2*g2_2 - 196./27.*g1_2*lambda + 19./9.*g1_4)*Cqu1_tr231[k] + (9./2.*g1_2 - 9./2.*g2_2 + 12.*lambda)*Cqu1_tr23uUx[k] + 12.*Cqu1_tr23uUuUx[k] + (-2.*g2_2 + 20./3.*lambda)*Cqu8_tr03ux_T_pUx[k] - 16.*g3_2*Cqu8_tr23uUx[k] + (3./2.*g1_2 + 9./4.*g2_2 - 30.*lambda)*Cquqd1_c_tr01U_T_pDx[k] + (3./2.*g2_2 + lambda)*Cquqd1_c_tr03D_pUx[k] + (19./36.*g1_2 + 3./4.*g2_2 - 32./3.*g3_2 - 5.*lambda)*Cquqd1_c_tr12Ux_T_pDx[k])
      SETM(m, (17./24.*g1_2 - 335./24.*g2_2 - 20.*g3_2 + 6.*lambda)*Dd[k] - 23./4.*DdDd[k] + 61./4.*DdUu[k] + (-103./12.*g1_2 + 5./4.*g2_2 + 16.*g3_2 + 9.*lambda)*Uu[k] + 11./4.*UuDd[k] - 39./4.*UuUu[k])
      slotT<0>(x, CHq3, m);
      SETM(m, (11./6.*g1_2 + 3./2.*g2_2 + 40.*g3_2 - 36.*lambda)*D[k] + 23./4.*DdD[k] - 7./4.*UuD[k])
      slotT<0>(x, CdH_c_T, m);
      SETM(m, (-49./12.*g1_2*g2 + 32.*g2*g3_2 - 30.*g2*lambda + 9.*g2*tr_dD + 3.*g2*tr_eE + 9.*g2*tr_uU + 53./4.*g2_3)*D[k] + 21./4.*g2*DdD[k] - 47./4.*g2*UuD[k])
      slotT<0>(x, CdW_c_T, m);
      { Mat y;
        SETM(y, (5./2.*g1*g2_2 - 16./9.*g1*g3_2 + 12.*g1*lambda - 23./54.*g1_3)*CdB_c_T[k] + 5.*Cledq_tr01eEex[k] - 10.*Cqd1_tr03dDdx_T[k] + 15.*Cquqd1_c_tr01UuU_T[k])
        slotT<0>(x, y, D); }
      { Mat y;
        SETM(y, 20./3.*g3*CuG_c_T[k] + 23./4.*CuH_c_T[k] + 143./4.*g2*CuW_c_T[k] + 1./2.*Clequ1_c_tr01E_T[k] + 4./3.*Cqu8_tr03ux_T[k] - 1./4.*Cquqd1_c_tr03D[k] - 1./3.*Cquqd8_c_tr03D[k])
        slotT<0>(x, y, UuU); }
      { Mat y;
        SETM(y, (-3./4.*g2_2 + 2.*lambda)*Clequ1_c_tr01E_T[k] - 9.*g2_2*Clequ3_c_tr01E_T[k] + (-3./2.*g2_2 + 5.*lambda)*Cqu1_tr03ux_T[k] - 3.*Cqu1_tr03uUux_T[k] - 3./2.*Cquqd1_c_tr03DdD[k] + 9./4.*g2_2*Cquqd1_c_tr23D_T[k])
        slotT<0>(x, y, U); }
      { Mat y;
        SETM(y, -1./6.*g2_2*Clq3_tr011[k] + 25./54.*g1_2*Cqd1_tr231[k] - 3./2.*Cqd1_tr23dDx[k] + 40./27.*g3_2*Cqd8_tr231[k] - Cqq1_tr12Dd[k] + 3.*Cqq1_tr23Ddx[k] + (-25./54.*g1_2 + 1./6.*g2_2 + 160./9.*g3_2)*Cqq3_tr121[k] + 3.*Cqq3_tr12Dd[k] - g2_2*Cqq3_tr231[k] - 9.*Cqq3_tr23Uux[k] + 3./2.*Cqu1_tr23uUx[k])
        slotT<0>(x, y, Dd); }
      { Mat y;
        SETM(y, g2_2*Clq3_tr011[k] + 3.*Clq3_tr01Eex[k] + g2_2*Cqq1_tr121[k] + 3.*Cqq1_tr12Dd[k] - 3.*Cqq3_tr12Dd[k] - 3.*Cqq3_tr12Uu[k] + 6.*g2_2*Cqq3_tr231[k] + 18.*Cqq3_tr23Ddx[k] + 18.*Cqq3_tr23Uux[k])
        slotT<0>(x, y, Uu); }
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, -9./4.*CHq3_rUuD[k] + 77./12.*g1*CuB_ruD[k] + 11./4.*CuH_ruD[k] + 11./4.*g2*CuW_ruD[k] + 3.*lambda*Cledq_c_tr01E_T[k] - 4.*Cqd1_tr12DdD[k] - 8.*Cqd1_tr12UuD[k] + (-4.*g2_2 - 16./3.*lambda)*Cqd8_tr12D[k] - 16./3.*Cqd8_tr12DdD[k] - 32./3.*Cqd8_tr12UuD[k] + 3.*Cqq1_tr12Uu_rD[k] - g2_2*Cqq3_tr121_rD[k] + 12.*Cquqd1_tr01uDdx[k] + 2.*Cquqd1_tr12uDd[k] + 8./3.*Cquqd8_tr12uDd[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, -1./4.*CHu_pUx[k] - 19./12.*CHud_c_T_pDx[k] + 11./6.*g1*CuB[k] - 40./3.*g3*CuG[k] - 1./2.*CuH[k] - 7./2.*g2*CuW[k] + 1./2.*Clequ1_tr01ex[k] + Cqu1_tr12U[k] - 1./4.*Cquqd1_tr03dx_T[k] - 3./2.*Cquqd1_tr23dx[k])
      slot<1>(a, x, uDdD); }
    { Mat x;
      SETM(x, 19./4.*CHu_pUx[k] + 7./4.*CHud_c_T_pDx[k] + 11./3.*g1*CuB[k] - 8./3.*g3*CuG[k] + 5.*CuH[k] + 35.*g2*CuW[k] - 3./2.*Clequ1_tr01ex[k] - Cqu1_tr12U[k] + 3./4.*Cquqd1_tr03dx_T[k] + 9./2.*Cquqd1_tr23dx[k])
      slot<1>(a, x, uUuD); }
    { Mat x;
      SETM(x, -1./12.*CHud_rdD[k] + 1./12.*Cquqd1_c_tr03D_rD[k] + 1./2.*Cquqd1_c_tr23D_T_rD[k] - 3.*Cud1_tr12uD[k] - 4.*Cud8_tr12uD[k])
      { Mat y;
        SETM(y, 17./12.*g1*CuB_c_T[k] + 4./3.*g3*CuG_c_T[k] + 11./4.*CuH_c_T[k] - 111./4.*g2*CuW_c_T[k] - 1./6.*Clequ1_c_tr01E_T[k] - 1./3.*Cqu1_tr03ux_T[k] - 4./9.*Cqu8_tr03ux_T[k] + 1./9.*Cquqd8_c_tr03D[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, DdU); }
    { Mat x;
      SETM(x, 7./4.*CHud_rdD[k] + 7./12.*g1*CuB_c_T_rD[k] + Cqu1_tr03ux_T_rD[k] - 3./2.*Cquqd1_c_tr23D_T_rD[k])
      slotT<0>(a, x, UuU); }
    { Mat x;
      SETM(x, (7./18.*g1_2 - 28./3.*g3_2 - 4.*lambda)*CHud_c_T_pDx[k] + 1./4.*CHud_c_T_pDdDx[k] + 3./4.*CHud_c_T_pUuDx[k] + (40./3.*g2_2*g3 - 16.*g3*lambda)*CuG[k] + 8.*g3*CuG_pDdx[k] - 32./3.*g3*CuG_pUux[k] + (-49./72.*g1_2 + 51./8.*g2_2 - 56./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CuH[k] + (-103./18.*g1_2*g2 - 32./3.*g2*g3_2 + 24.*g2*lambda + 9.*g2*tr_dD + 3.*g2*tr_eE + 9.*g2*tr_uU + 26./3.*g2_3)*CuW[k] + 1./3.*Clequ1_tr01ex_pDdx[k] + 2.*g2_2*Clequ3_tr01ex[k] - 4.*Cqu1_tr12DdU[k] - 2.*Cqu1_tr12UuU[k] - 16./3.*Cqu8_tr12DdU[k] - 8./3.*Cqu8_tr12UuU[k] - 1./6.*Cquqd1_tr03dx_T_pDdx[k] + Cquqd1_tr03dUux_T[k] - Cquqd1_tr23dx_pDdx[k] + 6.*Cquqd1_tr23dUux[k] - 2./9.*Cquqd8_tr03dx_T_pDdx[k] + 4./3.*Cquqd8_tr03dUux_T[k] + 2.*Cud1_tr03dUx_T_pDx[k] + 8./3.*Cud8_tr03dUx_T_pDx[k])
      slot<1>(a, x, uD); }
    { Mat x;
      SETM(x, 112./3.*g3*lambda*CuG_c_T_rD[k] + (-4.*g2_2 - 3.*lambda)*Cud1_tr12uD[k] + 4.*Cud1_tr12uDdD[k] + 7.*Cud1_tr12uUuD[k] + 16./3.*Cud8_tr12uDdD[k] + 28./3.*Cud8_tr12uUuD[k])
      SETM(m, (-47./18.*g1_2 + 3./2.*g2_2 - 40./3.*g3_2 + 6.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*D[k] - 2.*DdD[k] + 19./2.*UuD[k])
      slot<1>(x, CuH_c_T, m);
      { Mat y;
        SETM(y, (37./12.*g1_2*g2 - 16.*g2*g3_2 - 102.*g2*lambda - 9.*g2*tr_dD - 3.*g2*tr_eE - 9.*g2*tr_uU + 43./4.*g2_3)*CuW_c_T[k] - Clequ1_c_tr01EeE_T[k] - 4.*Cqu8_tr03uUux_T[k] - 3.*Cquqd1_c_tr23DdD_T[k] + (2.*g2_2 + 4./3.*lambda)*Cquqd8_c_tr03D[k] - 2.*Cquqd8_c_tr03DdD[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, -1./2.*Cledq_c_tr01E_T[k] + 4./3.*Cqd8_tr12D[k] - 1./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, DdDd); }
    { Mat x;
      SETM(x, -Cledq_c_tr01E_T[k] + 8./3.*Cqd8_tr12D[k] - 2./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, DdUu); }
    { Mat x;
      SETM(x, 2.*Cledq_c_tr01E_T[k] - 8./3.*Cqd8_tr12D[k] + 4./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, UuUu); }
    addz(a, 176.*g3_3*lambda*CG + 48.*lambda*CH + (28./3.*g1_2*g2_2 - 124./9.*g1_2*g3_2 - 47./9.*g1_2*lambda - 25./6.*g1_2*tr_dD - 25./2.*g1_2*tr_eE - 85./6.*g1_2*tr_uU + 67./27.*g1_4)*CHB + (-3187./432.*g1_2*g2_2 + 47./18.*g1_2*lambda - 9./2.*g1_2*tr_dD - 3./2.*g1_2*tr_eE - 9./2.*g1_2*tr_uU - 8131./864.*g1_4 + 51./2.*g2_2*lambda + 9.*g2_2*tr_dD + 3.*g2_2*tr_eE + 9.*g2_2*tr_uU + 133./96.*g2_4 - 6.*lambda*tr_dD - 2.*lambda*tr_eE - 6.*lambda*tr_uU + 4.*lambda_2 - 30.*tr_dUuD)*CHD + (-124./9.*g1_2*g3_2 - 36.*g2_2*g3_2 - 128./3.*g3_2*lambda - 80.*g3_2*tr_dD - 80.*g3_2*tr_uU + 864.*g3_4)*CHG + (20./3.*g1_2*g2_2 - 36.*g2_2*g3_2 - 69.*g2_2*lambda - 45./2.*g2_2*tr_dD - 15./2.*g2_2*tr_eE - 45./2.*g2_2*tr_uU + 170./3.*g2_4)*CHW + (55./2.*g1*g2*tr_dD + 41./2.*g1*g2*tr_eE + 89./2.*g1*g2*tr_uU - 44./3.*g1*g2*g3_2 + 101./3.*g1*g2*lambda - 34./9.*g1*g2_3 - 757./18.*g1_3*g2)*CHWB + (119./27.*g1_2*g2_2 + 37./9.*g1_2*lambda - 80./27.*g1_4 - 33.*g2_2*lambda - 19.*g2_2*tr_dD - 19./3.*g2_2*tr_eE - 19.*g2_2*tr_uU + 265./12.*g2_4 - 80.*lambda_2 + 57./2.*tr_dDdD + 33.*tr_dUuD + 19./2.*tr_eEeE + 57./2.*tr_uUuU)*CHbox + (9./4.*g1_2*g2_3 - 60.*g2_3*lambda + 18.*g2_3*tr_dD + 6.*g2_3*tr_eE + 18.*g2_3*tr_uU - 199./12.*g2_5)*CW + (-5./2.*g1_2 + 23./6.*g2_2 + 20.*lambda)*n_CHd_01dDx.r - 12.*n_CHd_01dDdDx.r + 3.*n_CHd_01dUuDx.r + (35./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 43./54.*g1_4)*n_CHd_011.r + (21./2.*g1_2 + 23./18.*g2_2 + 20./3.*lambda)*n_CHe_01eEx.r - 4.*n_CHe_01eEeEx.r + (35./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 43./54.*g1_4)*n_CHe_011.r + (15.*g1_2 + 17./9.*g2_2 - 20./3.*lambda)*n_CHl1_01Eex.r + 3.*n_CHl1_01EeEex.r + (35./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 43./54.*g1_4)*n_CHl1_011.r + (-14.*g1_2 - 64./3.*g2_2 - 16.*lambda)*n_CHl3_01Eex.r + 24.*n_CHl3_01EeEex.r + (8./9.*g1_2*g2_2 - 28./3.*g2_2*lambda + 6.*g2_4)*n_CHl3_011.r + (11.*g1_2 + 17./3.*g2_2 - 20.*lambda)*n_CHq1_01Ddx.r + 9.*n_CHq1_01DdDdx.r + (-28.*g1_2 - 17./3.*g2_2 + 20.*lambda)*n_CHq1_01Uux.r - 9.*n_CHq1_01UuUux.r + (-35./54.*g1_2*g2_2 - 8./9.*g1_2*lambda - 43./54.*g1_4)*n_CHq1_011.r + (16./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Ddx.r + 72.*n_CHq3_01DdDdx.r + 9.*n_CHq3_01UuDdx.r + (-35./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Uux.r + 9.*n_CHq3_01DdUux.r + 72.*n_CHq3_01UuUux.r + (16.*g2_2*g3_2 - 28.*g2_2*lambda + 18.*g2_4)*n_CHq3_011.r - 3.*n_CHu_01uDdUx.r + (-29./2.*g1_2 - 23./6.*g2_2 - 20.*lambda)*n_CHu_01uUx.r + 12.*n_CHu_01uUuUx.r + (-35./27.*g1_2*g2_2 - 16./9.*g1_2*lambda - 43./27.*g1_4)*n_CHu_011.r + (59./6.*g1_2 - 49./6.*g2_2 + 40.*g3_2 + 8.*lambda)*n_CHud_01dUx.r - 33./2.*n_CHud_01dDdUx.r - 33./2.*n_CHud_01dUuUx.r - 19./2.*g1*n_CdB_01dDdx.r + (-77./12.*g1*g2_2 - 2.*g1*lambda + 79./36.*g1_3)*n_CdB_01dx.r - 39./2.*g1*n_CdB_01dUux.r - 64.*g3*n_CdG_01dDdx.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CdG_01dx.r - 48.*g3*n_CdG_01dUux.r - 42.*n_CdH_01dDdx.r + (-29./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CdH_01dx.r - 3./2.*n_CdH_01dUux.r - 3./2.*g2*n_CdW_01dDdx.r + (17./12.*g1_2*g2 + 18.*g2*lambda - 127./4.*g2_3)*n_CdW_01dx.r - 33./2.*g2*n_CdW_01dUux.r + 15./2.*g1*n_CeB_01eEex.r + (-47./12.*g1*g2_2 - 6.*g1*lambda + 79./12.*g1_3)*n_CeB_01ex.r - 14.*n_CeH_01eEex.r + (19./4.*g1_2 + 9./4.*g2_2 + 4.*lambda)*n_CeH_01ex.r - 1./2.*g2*n_CeW_01eEex.r + (17./4.*g1_2*g2 + 6.*g2*lambda - 127./12.*g2_3)*n_CeW_01ex.r + 8.*n_Cle_03ex_12EeE.r - 8.*lambda*n_Cle_03ex_12E.r + 6.*n_Cledq_01ex_23DdDx.r - 6.*lambda*n_Cledq_01ex_23Dx.r + 4.*n_Cll_03Eex_12Ee.r - 8./3.*g2_2*n_Cll_031_12Ee.r + 4./9.*g2_4*n_Cll_031_121.r + 12.*n_Cqd1_03dx_12DdD.r - 12.*lambda*n_Cqd1_03dx_12D.r + 16.*n_Cqd8_03dx_12DdD.r - 16.*lambda*n_Cqd8_03dx_12D.r + 12.*n_Cqq1_03Ddx_12Dd.r + 24.*n_Cqq1_03Ddx_12Uu.r + 12.*n_Cqq1_03Uux_12Uu.r - 8.*g2_2*n_Cqq1_031_12Dd.r - 8.*g2_2*n_Cqq1_031_12Uu.r + 4./3.*g2_4*n_Cqq1_031_121.r - 12.*n_Cqq3_03Ddx_12Dd.r - 24.*n_Cqq3_03Ddx_12Uu.r - 12.*n_Cqq3_03Uux_12Uu.r + 8.*g2_2*n_Cqq3_031_12Dd.r + 8.*g2_2*n_Cqq3_031_12Uu.r - 4./3.*g2_4*n_Cqq3_031_121.r + 24.*n_Cqu1_03uUux_12U.r - 24.*lambda*n_Cqu1_03ux_12U.r + 32.*n_Cqu8_03uUux_12U.r - 32.*lambda*n_Cqu8_03ux_12U.r + 15./2.*g1*n_CuB_01uDdx.r - 3./2.*g1*n_CuB_01uUux.r + (-17./12.*g1*g2_2 + 10.*g1*lambda + 235./36.*g1_3)*n_CuB_01ux.r - 48.*g3*n_CuG_01uDdx.r - 48.*g3*n_CuG_01uUux.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CuG_01ux.r - 9./2.*n_CuH_01uDdx.r - 15.*n_CuH_01uUux.r + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CuH_01ux.r + 117./2.*g2*n_CuW_01uDdx.r - 3./2.*g2*n_CuW_01uUux.r + (-125./12.*g1_2*g2 + 18.*g2*lambda + 35./4.*g2_3)*n_CuW_01ux.r + 24.*n_Cud1_03dUx_12uD.r + 32.*n_Cud8_03dUx_12uD.r + (59./6.*g1_2 - 67./6.*g2_2 + 40.*g3_2 + 20.*lambda)*n_CHud_c_01uD.r - 39./2.*n_CHud_c_01uDdD.r - 39./2.*n_CHud_c_01uUuD.r - 33./2.*g1*n_CdB_c_01DdD.r + (67./12.*g1*g2_2 + 4.*g1*lambda - 77./36.*g1_3)*n_CdB_c_01D.r - 39./2.*g1*n_CdB_c_01UuD.r - 48.*g3*n_CdG_c_01DdD.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CdG_c_01D.r - 48.*g3*n_CdG_c_01UuD.r - 15.*n_CdH_c_01DdD.r + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CdH_c_01D.r - 9./2.*n_CdH_c_01UuD.r + 105./2.*g2*n_CdW_c_01DdD.r + (-31./12.*g1_2*g2 - 36.*g2*lambda + 89./4.*g2_3)*n_CdW_c_01D.r + 117./2.*g2*n_CdW_c_01UuD.r + 5./2.*g1*n_CeB_c_01EeE.r + (1./12.*g1*g2_2 - 4.*g1*lambda - 77./12.*g1_3)*n_CeB_c_01E.r - 5.*n_CeH_c_01EeE.r + (3./2.*g1_2 + 9./2.*g2_2 + 4.*lambda)*n_CeH_c_01E.r + 35./2.*g2*n_CeW_c_01EeE.r + (-31./4.*g1_2*g2 - 12.*g2*lambda + 89./12.*g2_3)*n_CeW_c_01E.r + 3.*n_Cquqd1_c_03DdD_12Ux.r - 3.*lambda*n_Cquqd1_c_03D_12Ux.r + 18.*n_Cquqd1_c_01U_23DdD.r - 18.*lambda*n_Cquqd1_c_01U_23D.r + 4.*n_Cquqd8_c_03DdD_12Ux.r - 4.*lambda*n_Cquqd8_c_03D_12Ux.r + 15./2.*g1*n_CuB_c_01DdU.r - 13./2.*g1*n_CuB_c_01UuU.r + (91./12.*g1*g2_2 + 10.*g1*lambda - 245./36.*g1_3)*n_CuB_c_01U.r - 48.*g3*n_CuG_c_01DdU.r - 64.*g3*n_CuG_c_01UuU.r + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CuG_c_01U.r - 3./2.*n_CuH_c_01DdU.r - 42.*n_CuH_c_01UuU.r + (31./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CuH_c_01U.r - 33./2.*g2*n_CuW_c_01DdU.r - 3./2.*g2*n_CuW_c_01UuU.r + (55./12.*g1_2*g2 + 18.*g2*lambda - 73./4.*g2_3)*n_CuW_c_01U.r, -48.*g3_3*lambda*CGtilde + (-17./12.*g1_2*g2_2 - 20./3.*g1_2*g3_2 - 17./9.*g1_2*lambda + 3./2.*g1_2*tr_dD - 39./2.*g1_2*tr_eE + 33./2.*g1_2*tr_uU - 821./108.*g1_4)*CHBtilde + (-20./3.*g1_2*g3_2 - 36.*g2_2*g3_2 - 1088./3.*g3_2*lambda - 144.*g3_2*tr_dD + 144.*g3_2*tr_uU + 1760./3.*g3_4)*CHGtilde + (-17./12.*g1_2*g2_2 - 36.*g2_2*g3_2 - 51.*g2_2*lambda - 27./2.*g2_2*tr_dD - 9./2.*g2_2*tr_eE + 27./2.*g2_2*tr_uU + 341./4.*g2_4)*CHWtilde + (9./2.*g1*g2*tr_dD + 15./2.*g1*g2*tr_eE - 27./2.*g1*g2*tr_uU - 4.*g1*g2*g3_2 + 9.*g1*g2*lambda - 103./18.*g1*g2_3 - 37./9.*g1_3*g2)*CHWtildeB + (-13./6.*g1_2*g2_3 - 39.*g2_5)*CWtilde + (-5./2.*g1_2 + 23./6.*g2_2 + 20.*lambda)*n_CHd_01dDx.i - 12.*n_CHd_01dDdDx.i + 3.*n_CHd_01dUuDx.i + (35./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 43./54.*g1_4)*n_CHd_011.i + (21./2.*g1_2 + 23./18.*g2_2 + 20./3.*lambda)*n_CHe_01eEx.i - 4.*n_CHe_01eEeEx.i + (35./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 43./54.*g1_4)*n_CHe_011.i + (15.*g1_2 + 17./9.*g2_2 - 20./3.*lambda)*n_CHl1_01Eex.i + 3.*n_CHl1_01EeEex.i + (35./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 43./54.*g1_4)*n_CHl1_011.i + (-14.*g1_2 - 64./3.*g2_2 - 16.*lambda)*n_CHl3_01Eex.i + 24.*n_CHl3_01EeEex.i + (8./9.*g1_2*g2_2 - 28./3.*g2_2*lambda + 6.*g2_4)*n_CHl3_011.i + (11.*g1_2 + 17./3.*g2_2 - 20.*lambda)*n_CHq1_01Ddx.i + 9.*n_CHq1_01DdDdx.i + (-28.*g1_2 - 17./3.*g2_2 + 20.*lambda)*n_CHq1_01Uux.i - 9.*n_CHq1_01UuUux.i + (-35./54.*g1_2*g2_2 - 8./9.*g1_2*lambda - 43./54.*g1_4)*n_CHq1_011.i + (16./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Ddx.i + 72.*n_CHq3_01DdDdx.i + 9.*n_CHq3_01UuDdx.i + (-35./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Uux.i + 9.*n_CHq3_01DdUux.i + 72.*n_CHq3_01UuUux.i + (16.*g2_2*g3_2 - 28.*g2_2*lambda + 18.*g2_4)*n_CHq3_011.i - 3.*n_CHu_01uDdUx.i + (-29./2.*g1_2 - 23./6.*g2_2 - 20.*lambda)*n_CHu_01uUx.i + 12.*n_CHu_01uUuUx.i + (-35./27.*g1_2*g2_2 - 16./9.*g1_2*lambda - 43./27.*g1_4)*n_CHu_011.i + (59./6.*g1_2 - 49./6.*g2_2 + 40.*g3_2 + 8.*lambda)*n_CHud_01dUx.i - 33./2.*n_CHud_01dDdUx.i - 33./2.*n_CHud_01dUuUx.i - 19./2.*g1*n_CdB_01dDdx.i + (-77./12.*g1*g2_2 - 2.*g1*lambda + 79./36.*g1_3)*n_CdB_01dx.i - 39./2.*g1*n_CdB_01dUux.i - 64.*g3*n_CdG_01dDdx.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CdG_01dx.i - 48.*g3*n_CdG_01dUux.i - 42.*n_CdH_01dDdx.i + (-29./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CdH_01dx.i - 3./2.*n_CdH_01dUux.i - 3./2.*g2*n_CdW_01dDdx.i + (17./12.*g1_2*g2 + 18.*g2*lambda - 127./4.*g2_3)*n_CdW_01dx.i - 33./2.*g2*n_CdW_01dUux.i + 15./2.*g1*n_CeB_01eEex.i + (-47./12.*g1*g2_2 - 6.*g1*lambda + 79./12.*g1_3)*n_CeB_01ex.i - 14.*n_CeH_01eEex.i + (19./4.*g1_2 + 9./4.*g2_2 + 4.*lambda)*n_CeH_01ex.i - 1./2.*g2*n_CeW_01eEex.i + (17./4.*g1_2*g2 + 6.*g2*lambda - 127./12.*g2_3)*n_CeW_01ex.i + 8.*n_Cle_03ex_12EeE.i - 8.*lambda*n_Cle_03ex_12E.i + 6.*n_Cledq_01ex_23DdDx.i - 6.*lambda*n_Cledq_01ex_23Dx.i + 4.*n_Cll_03Eex_12Ee.i - 8./3.*g2_2*n_Cll_031_12Ee.i + 4./9.*g2_4*n_Cll_031_121.i + 12.*n_Cqd1_03dx_12DdD.i - 12.*lambda*n_Cqd1_03dx_12D.i + 16.*n_Cqd8_03dx_12DdD.i - 16.*lambda*n_Cqd8_03dx_12D.i + 12.*n_Cqq1_03Ddx_12Dd.i + 24.*n_Cqq1_03Ddx_12Uu.i + 12.*n_Cqq1_03Uux_12Uu.i - 8.*g2_2*n_Cqq1_031_12Dd.i - 8.*g2_2*n_Cqq1_031_12Uu.i + 4./3.*g2_4*n_Cqq1_031_121.i - 12.*n_Cqq3_03Ddx_12Dd.i - 24.*n_Cqq3_03Ddx_12Uu.i - 12.*n_Cqq3_03Uux_12Uu.i + 8.*g2_2*n_Cqq3_031_12Dd.i + 8.*g2_2*n_Cqq3_031_12Uu.i - 4./3.*g2_4*n_Cqq3_031_121.i + 24.*n_Cqu1_03uUux_12U.i - 24.*lambda*n_Cqu1_03ux_12U.i + 32.*n_Cqu8_03uUux_12U.i - 32.*lambda*n_Cqu8_03ux_12U.i + 15./2.*g1*n_CuB_01uDdx.i - 3./2.*g1*n_CuB_01uUux.i + (-17./12.*g1*g2_2 + 10.*g1*lambda + 235./36.*g1_3)*n_CuB_01ux.i - 48.*g3*n_CuG_01uDdx.i - 48.*g3*n_CuG_01uUux.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 64./3.*g3_3)*n_CuG_01ux.i - 9./2.*n_CuH_01uDdx.i - 15.*n_CuH_01uUux.i + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CuH_01ux.i + 117./2.*g2*n_CuW_01uDdx.i - 3./2.*g2*n_CuW_01uUux.i + (-125./12.*g1_2*g2 + 18.*g2*lambda + 35./4.*g2_3)*n_CuW_01ux.i + 24.*n_Cud1_03dUx_12uD.i + 32.*n_Cud8_03dUx_12uD.i + (59./6.*g1_2 - 67./6.*g2_2 + 40.*g3_2 + 20.*lambda)*n_CHud_c_01uD.i - 39./2.*n_CHud_c_01uDdD.i - 39./2.*n_CHud_c_01uUuD.i - 33./2.*g1*n_CdB_c_01DdD.i + (67./12.*g1*g2_2 + 4.*g1*lambda - 77./36.*g1_3)*n_CdB_c_01D.i - 39./2.*g1*n_CdB_c_01UuD.i - 48.*g3*n_CdG_c_01DdD.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CdG_c_01D.i - 48.*g3*n_CdG_c_01UuD.i - 15.*n_CdH_c_01DdD.i + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CdH_c_01D.i - 9./2.*n_CdH_c_01UuD.i + 105./2.*g2*n_CdW_c_01DdD.i + (-31./12.*g1_2*g2 - 36.*g2*lambda + 89./4.*g2_3)*n_CdW_c_01D.i + 117./2.*g2*n_CdW_c_01UuD.i + 5./2.*g1*n_CeB_c_01EeE.i + (1./12.*g1*g2_2 - 4.*g1*lambda - 77./12.*g1_3)*n_CeB_c_01E.i - 5.*n_CeH_c_01EeE.i + (3./2.*g1_2 + 9./2.*g2_2 + 4.*lambda)*n_CeH_c_01E.i + 35./2.*g2*n_CeW_c_01EeE.i + (-31./4.*g1_2*g2 - 12.*g2*lambda + 89./12.*g2_3)*n_CeW_c_01E.i + 3.*n_Cquqd1_c_03DdD_12Ux.i - 3.*lambda*n_Cquqd1_c_03D_12Ux.i + 18.*n_Cquqd1_c_01U_23DdD.i - 18.*lambda*n_Cquqd1_c_01U_23D.i + 4.*n_Cquqd8_c_03DdD_12Ux.i - 4.*lambda*n_Cquqd8_c_03D_12Ux.i + 15./2.*g1*n_CuB_c_01DdU.i - 13./2.*g1*n_CuB_c_01UuU.i + (91./12.*g1*g2_2 + 10.*g1*lambda - 245./36.*g1_3)*n_CuB_c_01U.i - 48.*g3*n_CuG_c_01DdU.i - 64.*g3*n_CuG_c_01UuU.i + (32./3.*g2_2*g3 + 32.*g3*lambda + 160./3.*g3_3)*n_CuG_c_01U.i - 3./2.*n_CuH_c_01DdU.i - 42.*n_CuH_c_01UuU.i + (31./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CuH_c_01U.i - 33./2.*g2*n_CuW_c_01DdU.i - 3./2.*g2*n_CuW_c_01UuU.i + (55./12.*g1_2*g2 + 18.*g2*lambda - 73./4.*g2_3)*n_CuW_c_01U.i, D);
    addz(a, 28.*g3_3*CG - 48.*CH - 815./36.*g1_2*CHB + (-85./36.*g1_2 + 43./8.*g2_2 + 32./3.*g3_2 - 62.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*CHD - 584./3.*g3_2*CHG - 243./4.*g2_2*CHW - 23./2.*g1*g2*CHWB + (-181./12.*g1_2 - 83./2.*g2_2 - 64.*g3_2 + 278.*lambda + 42.*tr_dD + 14.*tr_eE + 42.*tr_uU)*CHbox + 9./4.*g2_3*CW + 3.*n_CHd_01dDx.r + n_CHe_01eEx.r - n_CHl1_01Eex.r + 2.*n_CHl3_01Eex.r - 3.*n_CHq1_01Ddx.r + 3.*n_CHq1_01Uux.r + 6.*n_CHq3_01Ddx.r + 6.*n_CHq3_01Uux.r - 3.*n_CHu_01uUx.r - 3./2.*n_CHud_01dUx.r - 39./2.*n_CdH_01dx.r - 13./2.*n_CeH_01ex.r - 15.*n_CuH_01ux.r - 15./2.*n_CHud_c_01uD.r - 15.*n_CdH_c_01D.r - 5.*n_CeH_c_01E.r - 39./2.*n_CuH_c_01U.r, 140.*g3_3*CGtilde - 103./12.*g1_2*CHBtilde - 280.*g3_2*CHGtilde - 213./4.*g2_2*CHWtilde - 6.*g1*g2*CHWtildeB + 9./4.*g2_3*CWtilde + 3.*n_CHd_01dDx.i + n_CHe_01eEx.i - n_CHl1_01Eex.i + 2.*n_CHl3_01Eex.i - 3.*n_CHq1_01Ddx.i + 3.*n_CHq1_01Uux.i + 6.*n_CHq3_01Ddx.i + 6.*n_CHq3_01Uux.i - 3.*n_CHu_01uUx.i - 3./2.*n_CHud_01dUx.i - 39./2.*n_CdH_01dx.i - 13./2.*n_CeH_01ex.i - 15.*n_CuH_01ux.i - 15./2.*n_CHud_c_01uD.i - 15.*n_CdH_c_01D.i - 5.*n_CeH_c_01E.i - 39./2.*n_CuH_c_01U.i, DdD);
    addz(a, 2.*CHD + 61./4.*CHbox, 0., DdDdD);
    addz(a, CHD - 37./4.*CHbox, 0., DdUuD);
    addz(a, 79./12.*g1_2*CHB + (17./6.*g1_2 + 23./8.*g2_2 - lambda)*CHD + 64.*g3_2*CHG - 51./4.*g2_2*CHW - 11./3.*g1*g2*CHWB + (-47./4.*g2_2 + 2.*lambda)*CHbox + 3.*g2_3*CW - 5.*n_CHl3_01Eex.r - 15.*n_CHq3_01Ddx.r - 15.*n_CHq3_01Uux.r + 9./2.*n_CHud_01dUx.r + 3.*n_CdH_01dx.r + n_CeH_01ex.r + 9./2.*n_CuH_01ux.r + 21./2.*n_CHud_c_01uD.r + 9./2.*n_CdH_c_01D.r + 3./2.*n_CeH_c_01E.r + 3.*n_CuH_c_01U.r, -95./12.*g1_2*CHBtilde - 32.*g3_2*CHGtilde - 57./4.*g2_2*CHWtilde - 1./6.*g1*g2*CHWtildeB + 12.*g2_3*CWtilde - 5.*n_CHl3_01Eex.i - 15.*n_CHq3_01Ddx.i - 15.*n_CHq3_01Uux.i + 9./2.*n_CHud_01dUx.i + 3.*n_CdH_01dx.i + n_CeH_01ex.i + 9./2.*n_CuH_01ux.i + 21./2.*n_CHud_c_01uD.i + 9./2.*n_CdH_c_01D.i + 3./2.*n_CeH_c_01E.i + 3.*n_CuH_c_01U.i, UuD);
    addz(a, 1./4.*CHD + 3./4.*CHbox, 0., UuDdD);
    addz(a, 1./2.*CHD - 39./4.*CHbox, 0., UuUuD);
    store(f, iCdH, a);
}
void beta_CeH(double *f)
{
    const double CH = c.CH, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g1_5 = c.g1_5, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    Mat a; Mat m;
    SETM(a, (-9.*g1*g2_2*tr_dD - 11.*g1*g2_2*tr_eE - 21.*g1*g2_2*tr_uU - 42.*g1*g2_2*lambda + 7./3.*g1*g2_4 + 6.*g1*lambda*tr_dD + 18.*g1*lambda*tr_eE - 6.*g1*tr_dDdD - 18.*g1*tr_eEeE + 22./3.*g1_3*g2_2 + 150.*g1_3*lambda + 15.*g1_3*tr_dD - 75.*g1_3*tr_eE - 57.*g1_3*tr_uU - 427./2.*g1_5)*CeB[k] + (23./4.*g1*g2_2 + 15.*g1*lambda - 9./2.*g1*tr_dD - 3./2.*g1*tr_eE - 9./2.*g1*tr_uU - 263./4.*g1_3)*CeB_pEex[k] + (45./8.*g1_2*g2_2 + 36.*g1_2*lambda + 25./8.*g1_2*tr_dD + 75./8.*g1_2*tr_eE + 85./8.*g1_2*tr_uU + 1507./48.*g1_4 + 108.*g2_2*lambda + 135./8.*g2_2*tr_dD + 45./8.*g2_2*tr_eE + 135./8.*g2_2*tr_uU - 201./16.*g2_4 + 60.*g3_2*tr_dD + 60.*g3_2*tr_uU - 144.*lambda*tr_dD - 48.*lambda*tr_eE - 144.*lambda*tr_uU - 306.*lambda_2 - 33./4.*tr_dDdD - 39./2.*tr_dUuD - 11./4.*tr_eEeE - 33./4.*tr_uUuU)*CeH[k] + (27.*g1_2*g2*tr_dD + 33.*g1_2*g2*tr_eE + 63.*g1_2*g2*tr_uU + 78.*g1_2*g2*lambda - 95./2.*g1_2*g2_3 - 227./2.*g1_4*g2 - 54.*g2*lambda*tr_dD - 18.*g2*lambda*tr_eE + 54.*g2*tr_dDdD + 18.*g2*tr_eEeE - 108.*g2_3*lambda + 9.*g2_3*tr_dD + 3.*g2_3*tr_eE + 9.*g2_3*tr_uU - 305./2.*g2_5)*CeW[k] + (1./4.*g1_2*g2 + 3.*g2*lambda + 9./2.*g2*tr_dD + 3./2.*g2*tr_eE + 9./2.*g2*tr_uU - 191./12.*g2_3)*CeW_reE[k] + (4./3.*g1_2*g2_2 + 14./9.*g1_2*lambda - 1./3.*g1_4)*Ced_tr231_pEx[k] + (10./3.*g1_2*g2_2 + 32./9.*g1_2*lambda + 2./3.*g1_4)*Cee_tr231_pEx[k] + (-8./3.*g1_2*g2_2 - 28./9.*g1_2*lambda + 2./3.*g1_4)*Ceu_tr231_pEx[k] + (-1./2.*g1_2*g2_2 + 70./9.*g1_2*lambda - 13./6.*g1_4)*Cld_tr231_rE[k] + (4./3.*g1_2*g2_2 + 14./9.*g1_2*lambda - 1./3.*g1_4)*Cle_tr011_pEx[k] + (-5.*g1_2*g2_2 - 9.*g1_2*lambda + 13./2.*g1_4 - 3.*g2_2*lambda + 3./2.*g2_4 + 4.*lambda*tr_eE - 4.*tr_eEeE)*Cle_tr12E[k] + (-17./2.*g1_2 + 3./2.*g2_2 + 4.*lambda)*Cle_tr12E_reE[k] + (13.*g1_2 - 9.*g2_2 + 56.*lambda)*Cle_tr12EeE[k] - 52.*Cle_tr12EeEeE[k] + (9./2.*g1_2*g2_2 - 19./3.*g1_2*lambda + 5./4.*g1_4 - 9.*g2_2*lambda - 9./4.*g2_4 + 80.*g3_2*lambda - 6.*lambda*tr_eE + 6.*tr_eEeE)*Cledq_tr23Dx[k] + (43./6.*g1_2 + 27./2.*g2_2 - 64.*g3_2 - 3.*lambda)*Cledq_tr23DdDx[k] + 60.*Cledq_tr23DdDdDx[k] - 6.*Cledq_tr23DdUuDx[k] - 21.*lambda*Cledq_tr23UuDx[k] - 6.*Cledq_tr23UuDdDx[k] + (-21./2.*g1_2*g2_2 - 49./6.*g1_2*lambda + 19./4.*g1_4 - 9./2.*g2_2*lambda + 9./4.*g2_4 - 80.*g3_2*lambda + 6.*lambda*tr_eE - 6.*tr_eEeE)*Clequ1_tr23ux[k] + (33./8.*g1_2 - 9./8.*g2_2 + 21.*lambda)*Clequ1_tr23ux_pEex[k] + 21.*lambda*Clequ1_tr23uDdx[k] + 6.*Clequ1_tr23uDdUux[k] + (16./3.*g1_2 + 64.*g3_2 + 3.*lambda)*Clequ1_tr23uUux[k] + 6.*Clequ1_tr23uUuDdx[k] - 60.*Clequ1_tr23uUuUux[k] + (70.*g1_2*g2_2 - 42.*g1_2*g2_2*xdip - 240.*g1_2*lambda + 45.*g1_4*xdip - 75.*g1_4 - 144.*g2_2*lambda + 27.*g2_4*xdip - 45.*g2_4)*Clequ3_tr23ux[k] - 72.*g2_2*Clequ3_tr23uDdx[k] + (30.*g1_2 + 90.*g2_2)*Clequ3_tr23uUux[k])
    SETM(m, (37./12.*g1_2*g2_2 - 647./18.*g1_2*lambda + 45./4.*g1_4 + 57./2.*g2_2*lambda - 5./6.*g2_4 + 24.*lambda*tr_dD + 8.*lambda*tr_eE + 24.*lambda*tr_uU + 12.*tr_dDdD + 4.*tr_eEeE + 12.*tr_uUuU)*E[k] + (935./72.*g1_2 - 129./8.*g2_2 + 25.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*EeE[k] + 39./2.*EeEeE[k])
    slotT<0>(a, CHe, m);
    SETM(m, (61./2.*g1_2*g2_2 - 1453./18.*g1_2*lambda + 435./8.*g1_4 + 15./2.*g2_2*lambda + 1./8.*g2_4 - 24.*lambda*tr_dD - 8.*lambda*tr_eE - 24.*lambda*tr_uU - 12.*tr_dDdD - 4.*tr_eEeE - 12.*tr_uUuU)*E[k] + (2695./72.*g1_2 - 27./8.*g2_2 - 32.*lambda - 3.*tr_dD - tr_eE - 3.*tr_uU)*EeE[k] - 25.*EeEeE[k])
    slot<1>(a, CHl1, m);
    SETM(m, (-83./12.*g1_2*g2_2 - 105./2.*g1_2*lambda + 1387./24.*g1_4 + 325./6.*g2_2*lambda + 9./8.*g2_4 - 72.*lambda*tr_dD - 24.*lambda*tr_eE - 72.*lambda*tr_uU - 12.*tr_dDdD - 48.*tr_dUuD - 4.*tr_eEeE - 12.*tr_uUuU)*E[k] + (341./8.*g1_2 - 251./24.*g2_2 - 12.*lambda + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*EeE[k] - 31./2.*EeEeE[k])
    slot<1>(a, CHl3, m);
    { Mat x;
      SETM(x, (427./72.*g1_2 + 17./8.*g2_2 - 5.*lambda)*CHe_reE[k] + (-6.*g1_2 - 15.*g2_2 + 30.*lambda)*Ced_tr23dDx[k] - 6.*Ced_tr23dDdDx[k] + (-46.*g1_2 - 14.*g2_2 + 16.*lambda)*Cee_tr23eEx[k] + 8.*Cee_tr23eEeEx[k] + (18.*g1_2 + 15.*g2_2 - 12.*lambda)*Ceu_tr23uUx[k] - 12.*Ceu_tr23uUuUx[k] + (-8.*g1_2 - g2_2 + 4.*lambda)*Cle_tr01Eex[k] - 12.*Cle_tr01EeEex[k] + (-4./3.*g1_2*g2_2 - 14./9.*g1_2*lambda + 1./3.*g1_4)*Cqe_tr011[k] + (-3.*g2_2 + 6.*lambda)*Cqe_tr01Ddx[k] - 30.*Cqe_tr01DdDdx[k] + (12.*g1_2 + 3.*g2_2 + 12.*lambda)*Cqe_tr01Uux[k] + 12.*Cqe_tr01UuUux[k])
      { Mat y;
        SETM(y, -21./2.*g1*CeB_c_T[k] + 11./2.*CeH_c_T[k] + 9./2.*g2*CeW_c_T[k] + 1./3.*Cle_tr03ex_T[k] - 1./2.*Cledq_c_tr23d_T[k] + 1./2.*Clequ1_c_tr23U_T[k])
        slot<1>(x, y, EeE); }
      { Mat y;
        SETM(y, 25./18.*g1_2*Ced_tr231[k] + 3./2.*Ced_tr23dDx[k] + 50./9.*g1_2*Cee_tr231[k] + 2.*Cee_tr23eEx[k] - 25./9.*g1_2*Ceu_tr231[k] - 3./2.*Ceu_tr23uUx[k] + 25./18.*g1_2*Cle_tr011[k] - 1./2.*Cle_tr01Eex[k] - 3./2.*Cqe_tr01Ddx[k] + 3./2.*Cqe_tr01Uux[k])
        slot<1>(x, y, eE); }
      slotT<0>(a, x, E); }
    { Mat x;
      SETM(x, 59./12.*CHe_pEx[k] - 261./4.*g1*CeB[k] - 17./2.*CeH[k] + 63./4.*g2*CeW[k] + Cle_tr12E[k] - 3./2.*Cledq_tr23Dx[k] + 3./2.*Clequ1_tr23ux[k])
      slot<1>(a, x, eEeE); }
    { Mat x;
      SETM(x, 29./12.*CHe_pEeEx[k] + (-14.*g1*g2_2 + 117.*g1*lambda + 9./2.*g1*tr_dD + 3./2.*g1*tr_eE + 9./2.*g1*tr_uU - 213./2.*g1_3)*CeB[k] + (167./8.*g1_2 + 171./8.*g2_2 - 84.*lambda - 39./2.*tr_dD - 13./2.*tr_eE - 39./2.*tr_uU)*CeH[k] - 5./2.*CeH_pEex[k] + (21./8.*g1_2 - 27./8.*g2_2 - 18.*lambda)*Cledq_tr23Dx[k] + 12.*Cledq_tr23DdDx[k] + (-21./8.*g1_2 + 27./8.*g2_2 + 18.*lambda)*Clequ1_tr23ux[k] - 3./2.*Clequ1_tr23ux_pEex[k] - 12.*Clequ1_tr23uUux[k] + (45.*g1_2*xdip - 45.*g1_2 + 9.*g2_2*xdip + 21.*g2_2)*Clequ3_tr23ux[k] - 25./18.*g1_2*Cqe_tr011_pEx[k])
      slot<1>(a, x, eE); }
    { Mat x;
      SETM(x, (341./16.*g1_2 + 387./16.*g2_2 - 84.*lambda - 87./4.*tr_dD - 29./4.*tr_eE - 87./4.*tr_uU)*CeH[k] + (-1./4.*g1_2*g2 - 93.*g2*lambda - 27./2.*g2*tr_dD - 9./2.*g2*tr_eE - 27./2.*g2*tr_uU + 287./12.*g2_3)*CeW[k] + 7.*g2*CeW_reE[k] + (-4.*g1_2 + 4.*lambda)*Cle_tr12E[k] - Cle_tr12E_reE[k] + 2.*Cle_tr12EeE[k] + (-33./8.*g1_2 + 9./8.*g2_2 - 21.*lambda)*Cledq_tr23Dx[k] + 3./2.*Cledq_tr23Dx_reE[k] + 12.*Cledq_tr23DdDx[k] - 6.*Cledq_tr23UuDx[k] + 6.*Clequ1_tr23uDdx[k] - 12.*Clequ1_tr23uUux[k] + (45.*g1_2*xdip - 9.*g2_2*xdip + 6.*g2_2)*Clequ3_tr23ux[k] + (35./18.*g1_2 - 1./6.*g2_2)*Cll_tr121_rE[k])
      { Mat y;
        SETM(y, (-331./72.*g1_2 - 11./8.*g2_2 + 4.*lambda)*CHl1[k] + 35./18.*g1_2*Cld_tr231[k] - 3./2.*Cld_tr23dDx[k] + 35./9.*g1_2*Cll_tr231[k] + Cll_tr23Eex[k] - 35./18.*g1_2*Clq1_tr231[k] - 1./2.*g2_2*Clq3_tr231[k] - 9./2.*Clq3_tr23Ddx[k])
        slot<1>(x, y, E); }
      slotT<0>(a, x, Ee); }
    { Mat x;
      SETM(x, -25./12.*CHl1_pEex[k] - 15./4.*CHl3_pEex[k] - 89./18.*g1_2*Cld_tr231[k] - 3./2.*Cld_tr23dDx[k] - 89./18.*g1_2*Cle_tr231[k] - 1./2.*Cle_tr23eEx[k] + (-5./18.*g1_2 + 5./6.*g2_2)*Cll_tr121[k] - 2.*Cll_tr12Ee[k] - 89./9.*g1_2*Cll_tr231[k] + Cll_tr23Eex[k] + 89./18.*g1_2*Clq1_tr231[k] + 3./2.*Clq1_tr23Ddx[k] - 3./2.*Clq1_tr23Uux[k] + 5./2.*g2_2*Clq3_tr231[k] - 3./2.*Clq3_tr23Ddx[k] - 3./2.*Clq3_tr23Uux[k] + 89./9.*g1_2*Clu_tr231[k] + 3./2.*Clu_tr23uUx[k])
      slot<1>(a, x, EeE); }
    { Mat x;
      SETM(x, -37./12.*CHl1_pEeEex[k] + (3./2.*g1_2 + 9./2.*g2_2 + 6.*lambda)*Cld_tr23dDx[k] - 30.*Cld_tr23dDdDx[k] + (-g1_2 - 3./2.*g2_2 + 20.*lambda)*Cle_tr03ex_T_pEx[k] + (-1./2.*g1_2*g2_2 + 70./9.*g1_2*lambda - 13./6.*g1_4)*Cle_tr231[k] + (-31./2.*g1_2 + 3./2.*g2_2 + 4.*lambda)*Cle_tr23eEx[k] - 12.*Cle_tr23eEeEx[k] + (-1./3.*g1_2*g2_2 + 10./9.*g1_2*lambda - 1./6.*g1_4 - 2./3.*g2_2*lambda + 3./2.*g2_4)*Cll_tr121[k] + (-29.*g1_2 - 6.*g2_2)*Cll_tr12Ee[k] + 8.*Cll_tr12EeEe[k] + (-g1_2*g2_2 + 140./9.*g1_2*lambda - 13./3.*g1_4)*Cll_tr231[k] + (-41.*g1_2 - 3.*g2_2 + 16.*lambda)*Cll_tr23Eex[k] + (1./2.*g1_2*g2_2 - 70./9.*g1_2*lambda + 13./6.*g1_4)*Clq1_tr231[k] + (-27./2.*g1_2 - 9./2.*g2_2 + 30.*lambda)*Clq1_tr23Ddx[k] - 6.*Clq1_tr23DdDdx[k] + (75./2.*g1_2 + 9./2.*g2_2 - 12.*lambda)*Clq1_tr23Uux[k] - 12.*Clq1_tr23UuUux[k] + (13./2.*g1_2*g2_2 - 14.*g2_2*lambda + 9./2.*g2_4)*Clq3_tr231[k] + (-27./2.*g1_2 - 27./2.*g2_2 + 90.*lambda)*Clq3_tr23Ddx[k] - 42.*Clq3_tr23DdDdx[k] + 57.*Clq3_tr23DdUux[k] + (-75./2.*g1_2 - 27./2.*g2_2 + 36.*lambda)*Clq3_tr23Uux[k] - 9.*Clq3_tr23UuDdx[k] + 12.*Clq3_tr23UuUux[k] + (g1_2*g2_2 - 140./9.*g1_2*lambda + 13./3.*g1_4)*Clu_tr231[k] + (45./2.*g1_2 - 9./2.*g2_2 + 12.*lambda)*Clu_tr23uUx[k] + 12.*Clu_tr23uUuUx[k])
      { Mat y;
        SETM(y, (-21./8.*g1_2 - 335./24.*g2_2 + 6.*lambda)*CHl3[k] + 35./18.*g1_2*Cle_tr231[k] - 1./2.*Cle_tr23eEx[k] - Cll_tr12Ee[k] + 3./2.*Clq1_tr23Ddx[k] - 3./2.*Clq1_tr23Uux[k] - 9./2.*Clq3_tr23Uux[k] - 35./9.*g1_2*Clu_tr231[k] + 3./2.*Clu_tr23uUx[k])
        slotT<0>(x, y, Ee); }
      { Mat y;
        SETM(y, (9./2.*g1*g2_2 + 84.*g1*lambda - 27./2.*g1_3)*CeB_c_T[k] + (33./2.*g1_2 + 3./2.*g2_2 - 36.*lambda)*CeH_c_T[k] + (9./4.*g1_2*g2 - 30.*g2*lambda + 9.*g2*tr_dD + 3.*g2*tr_eE + 9.*g2*tr_uU + 53./4.*g2_3)*CeW_c_T[k] - 10.*Cle_tr03eEex_T[k] + (3./2.*g1_2 + 9./4.*g2_2 - 30.*lambda)*Cledq_c_tr23d_T[k] + 15.*Cledq_c_tr23dDd_T[k] + (-3./2.*g1_2 - 9./4.*g2_2 + 30.*lambda)*Clequ1_c_tr23U_T[k] - 15.*Clequ1_c_tr23UuU_T[k] + (-60.*g1_2 - 9.*g2_2)*Clequ3_c_tr23U_T[k])
        slotT<0>(x, y, E); }
      { Mat y;
        SETM(y, -15./4.*g1*CeB_c_T[k] + 23./4.*CeH_c_T[k] + 21./4.*g2*CeW_c_T[k] + 2./3.*Cle_tr03ex_T[k] - Cledq_c_tr23d_T[k] + Clequ1_c_tr23U_T[k])
        slotT<0>(x, y, EeE); }
      slot<1>(a, x, E); }
    { Mat x;
      SETM(x, -23./4.*CHl3_rE[k] - 117./2.*g1*CeB[k] - 31./4.*CeH[k] + 23.*g2*CeW[k] + Cle_tr12E[k] - 3./2.*Cledq_tr23Dx[k] + 3./2.*Clequ1_tr23ux[k])
      slotT<0>(a, x, EeEe); }
    { Mat x;
      SETM(x, -43./18.*g1_2*Ced_tr231[k] + 3./2.*Ced_tr23dDx[k] - 26./9.*g1_2*Cee_tr231[k] - 2.*Cee_tr23eEx[k] + 43./9.*g1_2*Ceu_tr231[k] - 3./2.*Ceu_tr23uUx[k] - 43./18.*g1_2*Cle_tr011[k] - 1./2.*Cle_tr01Eex[k] + 43./18.*g1_2*Cqe_tr011[k] - 3./2.*Cqe_tr01Ddx[k] + 3./2.*Cqe_tr01Uux[k])
      slotT<0>(a, x, EeE); }
    addz(a, 48.*lambda*CH + (8./3.*g1_2*g2_2 - 23.*g1_2*lambda - 25./6.*g1_2*tr_dD - 25./2.*g1_2*tr_eE - 85./6.*g1_2*tr_uU - 577./3.*g1_4)*CHB + (-2923./432.*g1_2*g2_2 + 47./18.*g1_2*lambda - 9./2.*g1_2*tr_dD - 3./2.*g1_2*tr_eE - 9./2.*g1_2*tr_uU - 1099./96.*g1_4 + 51./2.*g2_2*lambda + 9.*g2_2*tr_dD + 3.*g2_2*tr_eE + 9.*g2_2*tr_uU + 133./96.*g2_4 - 6.*lambda*tr_dD - 2.*lambda*tr_eE - 6.*lambda*tr_uU + 4.*lambda_2 - 30.*tr_dUuD)*CHD + (-80.*g3_2*tr_dD - 80.*g3_2*tr_uU)*CHG + (-69.*g2_2*lambda - 45./2.*g2_2*tr_dD - 15./2.*g2_2*tr_eE - 45./2.*g2_2*tr_uU + 170./3.*g2_4)*CHW + (55./2.*g1*g2*tr_dD + 41./2.*g1*g2*tr_eE + 89./2.*g1*g2*tr_uU + 39.*g1*g2*lambda + 35./3.*g1*g2_3 - 277./6.*g1_3*g2)*CHWB + (152./27.*g1_2*g2_2 + 37./9.*g1_2*lambda - 5.*g1_4 - 33.*g2_2*lambda - 19.*g2_2*tr_dD - 19./3.*g2_2*tr_eE - 19.*g2_2*tr_uU + 265./12.*g2_4 - 80.*lambda_2 + 57./2.*tr_dDdD + 33.*tr_dUuD + 19./2.*tr_eEeE + 57./2.*tr_uUuU)*CHbox + (33./4.*g1_2*g2_3 - 60.*g2_3*lambda + 18.*g2_3*tr_dD + 6.*g2_3*tr_eE + 18.*g2_3*tr_uU - 199./12.*g2_5)*CW + (-5./2.*g1_2 + 23./6.*g2_2 + 20.*lambda)*n_CHd_01dDx.r - 12.*n_CHd_01dDdDx.r + 3.*n_CHd_01dUuDx.r + (-25./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 9./2.*g1_4)*n_CHd_011.r + (21./2.*g1_2 + 23./18.*g2_2 + 20./3.*lambda)*n_CHe_01eEx.r - 4.*n_CHe_01eEeEx.r + (-25./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 9./2.*g1_4)*n_CHe_011.r + (15.*g1_2 + 17./9.*g2_2 - 20./3.*lambda)*n_CHl1_01Eex.r + 3.*n_CHl1_01EeEex.r + (-25./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 9./2.*g1_4)*n_CHl1_011.r + (-14.*g1_2 - 64./3.*g2_2 - 16.*lambda)*n_CHl3_01Eex.r + 24.*n_CHl3_01EeEex.r + (2.*g1_2*g2_2 - 28./3.*g2_2*lambda + 6.*g2_4)*n_CHl3_011.r + (11.*g1_2 + 17./3.*g2_2 - 20.*lambda)*n_CHq1_01Ddx.r + 9.*n_CHq1_01DdDdx.r + (-28.*g1_2 - 17./3.*g2_2 + 20.*lambda)*n_CHq1_01Uux.r - 9.*n_CHq1_01UuUux.r + (25./54.*g1_2*g2_2 - 8./9.*g1_2*lambda - 9./2.*g1_4)*n_CHq1_011.r + (16./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Ddx.r + 72.*n_CHq3_01DdDdx.r + 9.*n_CHq3_01UuDdx.r + (-35./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Uux.r + 9.*n_CHq3_01DdUux.r + 72.*n_CHq3_01UuUux.r + (10./3.*g1_2*g2_2 + 16.*g2_2*g3_2 - 28.*g2_2*lambda + 18.*g2_4)*n_CHq3_011.r - 3.*n_CHu_01uDdUx.r + (-29./2.*g1_2 - 23./6.*g2_2 - 20.*lambda)*n_CHu_01uUx.r + 12.*n_CHu_01uUuUx.r + (25./27.*g1_2*g2_2 - 16./9.*g1_2*lambda - 9.*g1_4)*n_CHu_011.r + (59./6.*g1_2 - 49./6.*g2_2 + 40.*g3_2 + 8.*lambda)*n_CHud_01dUx.r - 33./2.*n_CHud_01dDdUx.r - 33./2.*n_CHud_01dUuUx.r - 19./2.*g1*n_CdB_01dDdx.r + (-125./12.*g1*g2_2 - 2.*g1*lambda - 9./4.*g1_3)*n_CdB_01dx.r - 39./2.*g1*n_CdB_01dUux.r - 64.*g3*n_CdG_01dDdx.r + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CdG_01dx.r - 48.*g3*n_CdG_01dUux.r - 42.*n_CdH_01dDdx.r + (-29./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CdH_01dx.r - 3./2.*n_CdH_01dUux.r - 3./2.*g2*n_CdW_01dDdx.r + (11./4.*g1_2*g2 + 18.*g2*lambda - 127./4.*g2_3)*n_CdW_01dx.r - 33./2.*g2*n_CdW_01dUux.r + 15./2.*g1*n_CeB_01eEex.r + (-21./4.*g1*g2_2 - 6.*g1*lambda - 27./4.*g1_3)*n_CeB_01ex.r - 14.*n_CeH_01eEex.r + (19./4.*g1_2 + 9./4.*g2_2 + 4.*lambda)*n_CeH_01ex.r - 1./2.*g2*n_CeW_01eEex.r + (33./4.*g1_2*g2 + 6.*g2*lambda - 127./12.*g2_3)*n_CeW_01ex.r + 4.*n_Cle_03ex_12EeE.r - 4.*lambda*n_Cle_03ex_12E.r + 4.*n_Cll_03Eex_12Ee.r - 8./3.*g2_2*n_Cll_031_12Ee.r + 4./9.*g2_4*n_Cll_031_121.r + 24.*n_Cqd1_03dx_12DdD.r - 24.*lambda*n_Cqd1_03dx_12D.r + 32.*n_Cqd8_03dx_12DdD.r - 32.*lambda*n_Cqd8_03dx_12D.r + 12.*n_Cqq1_03Ddx_12Dd.r + 24.*n_Cqq1_03Ddx_12Uu.r + 12.*n_Cqq1_03Uux_12Uu.r - 8.*g2_2*n_Cqq1_031_12Dd.r - 8.*g2_2*n_Cqq1_031_12Uu.r + 4./3.*g2_4*n_Cqq1_031_121.r - 12.*n_Cqq3_03Ddx_12Dd.r - 24.*n_Cqq3_03Ddx_12Uu.r - 12.*n_Cqq3_03Uux_12Uu.r + 8.*g2_2*n_Cqq3_031_12Dd.r + 8.*g2_2*n_Cqq3_031_12Uu.r - 4./3.*g2_4*n_Cqq3_031_121.r + 24.*n_Cqu1_03uUux_12U.r - 24.*lambda*n_Cqu1_03ux_12U.r + 32.*n_Cqu8_03uUux_12U.r - 32.*lambda*n_Cqu8_03ux_12U.r + 15./2.*g1*n_CuB_01uDdx.r - 3./2.*g1*n_CuB_01uUux.r + (31./12.*g1*g2_2 + 10.*g1*lambda + 115./4.*g1_3)*n_CuB_01ux.r - 48.*g3*n_CuG_01uDdx.r - 48.*g3*n_CuG_01uUux.r + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CuG_01ux.r - 9./2.*n_CuH_01uDdx.r - 15.*n_CuH_01uUux.r + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CuH_01ux.r + 117./2.*g2*n_CuW_01uDdx.r - 3./2.*g2*n_CuW_01uUux.r + (-15./4.*g1_2*g2 + 18.*g2*lambda + 35./4.*g2_3)*n_CuW_01ux.r + 24.*n_Cud1_03dUx_12uD.r + 32.*n_Cud8_03dUx_12uD.r + (59./6.*g1_2 - 67./6.*g2_2 + 40.*g3_2 + 20.*lambda)*n_CHud_c_01uD.r - 39./2.*n_CHud_c_01uDdD.r - 39./2.*n_CHud_c_01uUuD.r - 129./2.*g1*n_CdB_c_01DdD.r + (-53./12.*g1*g2_2 + 52.*g1*lambda - 53./4.*g1_3)*n_CdB_c_01D.r - 39./2.*g1*n_CdB_c_01UuD.r - 48.*g3*n_CdG_c_01DdD.r + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CdG_c_01D.r - 48.*g3*n_CdG_c_01UuD.r - 15.*n_CdH_c_01DdD.r + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CdH_c_01D.r - 9./2.*n_CdH_c_01UuD.r + 105./2.*g2*n_CdW_c_01DdD.r + (3./4.*g1_2*g2 - 36.*g2*lambda + 89./4.*g2_3)*n_CdW_c_01D.r + 117./2.*g2*n_CdW_c_01UuD.r - 27./2.*g1*n_CeB_c_01EeE.r + (-13./4.*g1*g2_2 + 12.*g1*lambda - 159./4.*g1_3)*n_CeB_c_01E.r - 5.*n_CeH_c_01EeE.r + (3./2.*g1_2 + 9./2.*g2_2 + 4.*lambda)*n_CeH_c_01E.r + 35./2.*g2*n_CeW_c_01EeE.r + (9./4.*g1_2*g2 - 12.*g2*lambda + 89./12.*g2_3)*n_CeW_c_01E.r + 6.*n_Cledq_c_01EeE_23d.r - 6.*lambda*n_Cledq_c_01E_23d.r - 6.*n_Clequ1_c_01EeE_23U.r + 6.*lambda*n_Clequ1_c_01E_23U.r + 15./2.*g1*n_CuB_c_01DdU.r - 13./2.*g1*n_CuB_c_01UuU.r + (211./12.*g1*g2_2 + 10.*g1*lambda + 195./4.*g1_3)*n_CuB_c_01U.r - 48.*g3*n_CuG_c_01DdU.r - 64.*g3*n_CuG_c_01UuU.r + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CuG_c_01U.r - 3./2.*n_CuH_c_01DdU.r - 42.*n_CuH_c_01UuU.r + (31./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CuH_c_01U.r - 33./2.*g2*n_CuW_c_01DdU.r - 3./2.*g2*n_CuW_c_01UuU.r + (85./4.*g1_2*g2 + 18.*g2*lambda - 73./4.*g2_3)*n_CuW_c_01U.r, (21./4.*g1_2*g2_2 - 153.*g1_2*lambda + 3./2.*g1_2*tr_dD - 39./2.*g1_2*tr_eE + 33./2.*g1_2*tr_uU - 1469./12.*g1_4)*CHBtilde + (-144.*g3_2*tr_dD + 144.*g3_2*tr_uU)*CHGtilde + (21./4.*g1_2*g2_2 - 51.*g2_2*lambda - 27./2.*g2_2*tr_dD - 9./2.*g2_2*tr_eE + 27./2.*g2_2*tr_uU + 341./4.*g2_4)*CHWtilde + (9./2.*g1*g2*tr_dD + 15./2.*g1*g2*tr_eE - 27./2.*g1*g2*tr_uU + 81.*g1*g2*lambda + 13./6.*g1*g2_3 - 22./3.*g1_3*g2)*CHWtildeB + (-15./2.*g1_2*g2_3 - 39.*g2_5)*CWtilde + (-5./2.*g1_2 + 23./6.*g2_2 + 20.*lambda)*n_CHd_01dDx.i - 12.*n_CHd_01dDdDx.i + 3.*n_CHd_01dUuDx.i + (-25./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 9./2.*g1_4)*n_CHd_011.i + (21./2.*g1_2 + 23./18.*g2_2 + 20./3.*lambda)*n_CHe_01eEx.i - 4.*n_CHe_01eEeEx.i + (-25./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 9./2.*g1_4)*n_CHe_011.i + (15.*g1_2 + 17./9.*g2_2 - 20./3.*lambda)*n_CHl1_01Eex.i + 3.*n_CHl1_01EeEex.i + (-25./54.*g1_2*g2_2 + 8./9.*g1_2*lambda + 9./2.*g1_4)*n_CHl1_011.i + (-14.*g1_2 - 64./3.*g2_2 - 16.*lambda)*n_CHl3_01Eex.i + 24.*n_CHl3_01EeEex.i + (2.*g1_2*g2_2 - 28./3.*g2_2*lambda + 6.*g2_4)*n_CHl3_011.i + (11.*g1_2 + 17./3.*g2_2 - 20.*lambda)*n_CHq1_01Ddx.i + 9.*n_CHq1_01DdDdx.i + (-28.*g1_2 - 17./3.*g2_2 + 20.*lambda)*n_CHq1_01Uux.i - 9.*n_CHq1_01UuUux.i + (25./54.*g1_2*g2_2 - 8./9.*g1_2*lambda - 9./2.*g1_4)*n_CHq1_011.i + (16./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Ddx.i + 72.*n_CHq3_01DdDdx.i + 9.*n_CHq3_01UuDdx.i + (-35./3.*g1_2 - 64.*g2_2 - 80.*g3_2 - 48.*lambda)*n_CHq3_01Uux.i + 9.*n_CHq3_01DdUux.i + 72.*n_CHq3_01UuUux.i + (10./3.*g1_2*g2_2 + 16.*g2_2*g3_2 - 28.*g2_2*lambda + 18.*g2_4)*n_CHq3_011.i - 3.*n_CHu_01uDdUx.i + (-29./2.*g1_2 - 23./6.*g2_2 - 20.*lambda)*n_CHu_01uUx.i + 12.*n_CHu_01uUuUx.i + (25./27.*g1_2*g2_2 - 16./9.*g1_2*lambda - 9.*g1_4)*n_CHu_011.i + (59./6.*g1_2 - 49./6.*g2_2 + 40.*g3_2 + 8.*lambda)*n_CHud_01dUx.i - 33./2.*n_CHud_01dDdUx.i - 33./2.*n_CHud_01dUuUx.i - 19./2.*g1*n_CdB_01dDdx.i + (-125./12.*g1*g2_2 - 2.*g1*lambda - 9./4.*g1_3)*n_CdB_01dx.i - 39./2.*g1*n_CdB_01dUux.i - 64.*g3*n_CdG_01dDdx.i + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CdG_01dx.i - 48.*g3*n_CdG_01dUux.i - 42.*n_CdH_01dDdx.i + (-29./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CdH_01dx.i - 3./2.*n_CdH_01dUux.i - 3./2.*g2*n_CdW_01dDdx.i + (11./4.*g1_2*g2 + 18.*g2*lambda - 127./4.*g2_3)*n_CdW_01dx.i - 33./2.*g2*n_CdW_01dUux.i + 15./2.*g1*n_CeB_01eEex.i + (-21./4.*g1*g2_2 - 6.*g1*lambda - 27./4.*g1_3)*n_CeB_01ex.i - 14.*n_CeH_01eEex.i + (19./4.*g1_2 + 9./4.*g2_2 + 4.*lambda)*n_CeH_01ex.i - 1./2.*g2*n_CeW_01eEex.i + (33./4.*g1_2*g2 + 6.*g2*lambda - 127./12.*g2_3)*n_CeW_01ex.i + 4.*n_Cle_03ex_12EeE.i - 4.*lambda*n_Cle_03ex_12E.i + 4.*n_Cll_03Eex_12Ee.i - 8./3.*g2_2*n_Cll_031_12Ee.i + 4./9.*g2_4*n_Cll_031_121.i + 24.*n_Cqd1_03dx_12DdD.i - 24.*lambda*n_Cqd1_03dx_12D.i + 32.*n_Cqd8_03dx_12DdD.i - 32.*lambda*n_Cqd8_03dx_12D.i + 12.*n_Cqq1_03Ddx_12Dd.i + 24.*n_Cqq1_03Ddx_12Uu.i + 12.*n_Cqq1_03Uux_12Uu.i - 8.*g2_2*n_Cqq1_031_12Dd.i - 8.*g2_2*n_Cqq1_031_12Uu.i + 4./3.*g2_4*n_Cqq1_031_121.i - 12.*n_Cqq3_03Ddx_12Dd.i - 24.*n_Cqq3_03Ddx_12Uu.i - 12.*n_Cqq3_03Uux_12Uu.i + 8.*g2_2*n_Cqq3_031_12Dd.i + 8.*g2_2*n_Cqq3_031_12Uu.i - 4./3.*g2_4*n_Cqq3_031_121.i + 24.*n_Cqu1_03uUux_12U.i - 24.*lambda*n_Cqu1_03ux_12U.i + 32.*n_Cqu8_03uUux_12U.i - 32.*lambda*n_Cqu8_03ux_12U.i + 15./2.*g1*n_CuB_01uDdx.i - 3./2.*g1*n_CuB_01uUux.i + (31./12.*g1*g2_2 + 10.*g1*lambda + 115./4.*g1_3)*n_CuB_01ux.i - 48.*g3*n_CuG_01uDdx.i - 48.*g3*n_CuG_01uUux.i + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CuG_01ux.i - 9./2.*n_CuH_01uDdx.i - 15.*n_CuH_01uUux.i + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CuH_01ux.i + 117./2.*g2*n_CuW_01uDdx.i - 3./2.*g2*n_CuW_01uUux.i + (-15./4.*g1_2*g2 + 18.*g2*lambda + 35./4.*g2_3)*n_CuW_01ux.i + 24.*n_Cud1_03dUx_12uD.i + 32.*n_Cud8_03dUx_12uD.i + (59./6.*g1_2 - 67./6.*g2_2 + 40.*g3_2 + 20.*lambda)*n_CHud_c_01uD.i - 39./2.*n_CHud_c_01uDdD.i - 39./2.*n_CHud_c_01uUuD.i - 129./2.*g1*n_CdB_c_01DdD.i + (-53./12.*g1*g2_2 + 52.*g1*lambda - 53./4.*g1_3)*n_CdB_c_01D.i - 39./2.*g1*n_CdB_c_01UuD.i - 48.*g3*n_CdG_c_01DdD.i + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CdG_c_01D.i - 48.*g3*n_CdG_c_01UuD.i - 15.*n_CdH_c_01DdD.i + (9./2.*g1_2 + 27./2.*g2_2 + 12.*lambda)*n_CdH_c_01D.i - 9./2.*n_CdH_c_01UuD.i + 105./2.*g2*n_CdW_c_01DdD.i + (3./4.*g1_2*g2 - 36.*g2*lambda + 89./4.*g2_3)*n_CdW_c_01D.i + 117./2.*g2*n_CdW_c_01UuD.i - 27./2.*g1*n_CeB_c_01EeE.i + (-13./4.*g1*g2_2 + 12.*g1*lambda - 159./4.*g1_3)*n_CeB_c_01E.i - 5.*n_CeH_c_01EeE.i + (3./2.*g1_2 + 9./2.*g2_2 + 4.*lambda)*n_CeH_c_01E.i + 35./2.*g2*n_CeW_c_01EeE.i + (9./4.*g1_2*g2 - 12.*g2*lambda + 89./12.*g2_3)*n_CeW_c_01E.i + 6.*n_Cledq_c_01EeE_23d.i - 6.*lambda*n_Cledq_c_01E_23d.i - 6.*n_Clequ1_c_01EeE_23U.i + 6.*lambda*n_Clequ1_c_01E_23U.i + 15./2.*g1*n_CuB_c_01DdU.i - 13./2.*g1*n_CuB_c_01UuU.i + (211./12.*g1*g2_2 + 10.*g1*lambda + 195./4.*g1_3)*n_CuB_c_01U.i - 48.*g3*n_CuG_c_01DdU.i - 64.*g3*n_CuG_c_01UuU.i + (32./3.*g2_2*g3 + 32.*g3*lambda)*n_CuG_c_01U.i - 3./2.*n_CuH_c_01DdU.i - 42.*n_CuH_c_01UuU.i + (31./12.*g1_2 + 27./4.*g2_2 + 40.*g3_2 + 12.*lambda)*n_CuH_c_01U.i - 33./2.*g2*n_CuW_c_01DdU.i - 3./2.*g2*n_CuW_c_01UuU.i + (85./4.*g1_2*g2 + 18.*g2*lambda - 73./4.*g2_3)*n_CuW_c_01U.i, E);
    addz(a, -48.*CH - 375./4.*g1_2*CHB + (17./4.*g1_2 + 43./8.*g2_2 - 62.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*CHD - 243./4.*g2_2*CHW + 33./2.*g1*g2*CHWB + (-167./4.*g1_2 - 83./2.*g2_2 + 278.*lambda + 42.*tr_dD + 14.*tr_eE + 42.*tr_uU)*CHbox + 9./4.*g2_3*CW + 3.*n_CHd_01dDx.r + n_CHe_01eEx.r - n_CHl1_01Eex.r + 2.*n_CHl3_01Eex.r - 3.*n_CHq1_01Ddx.r + 3.*n_CHq1_01Uux.r + 6.*n_CHq3_01Ddx.r + 6.*n_CHq3_01Uux.r - 3.*n_CHu_01uUx.r - 3./2.*n_CHud_01dUx.r - 39./2.*n_CdH_01dx.r - 13./2.*n_CeH_01ex.r - 15.*n_CuH_01ux.r - 15./2.*n_CHud_c_01uD.r - 15.*n_CdH_c_01D.r - 5.*n_CeH_c_01E.r - 39./2.*n_CuH_c_01U.r, -477./4.*g1_2*CHBtilde - 213./4.*g2_2*CHWtilde + 24.*g1*g2*CHWtildeB + 9./4.*g2_3*CWtilde + 3.*n_CHd_01dDx.i + n_CHe_01eEx.i - n_CHl1_01Eex.i + 2.*n_CHl3_01Eex.i - 3.*n_CHq1_01Ddx.i + 3.*n_CHq1_01Uux.i + 6.*n_CHq3_01Ddx.i + 6.*n_CHq3_01Uux.i - 3.*n_CHu_01uUx.i - 3./2.*n_CHud_01dUx.i - 39./2.*n_CdH_01dx.i - 13./2.*n_CeH_01ex.i - 15.*n_CuH_01ux.i - 15./2.*n_CHud_c_01uD.i - 15.*n_CdH_c_01D.i - 5.*n_CeH_c_01E.i - 39./2.*n_CuH_c_01U.i, EeE);
    addz(a, 2.*CHD + 61./4.*CHbox, 0., EeEeE);
    store(f, iCeH, a);
}
void beta_CeW(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    Mat a; Mat m;
    SETM(a, (5./12.*g1_2*g2 + g2*lambda + 1./4.*g2_3)*CHe_pEx[k] - 3./8.*g2*CHe_pEeEx[k] + 1./24.*g2*CHl1_rEeE[k] + (1./2.*g1_2*g2 + 3.*g2*lambda - 29./6.*g2_3)*CHl3_rE[k] - 17./8.*g2*CHl3_rEeE[k] + (-7./4.*g1*g2*tr_dD - 5./4.*g1*g2*tr_eE - 1./2.*g1*g2*tr_uU - g1*g2*lambda + 5./2.*g1*g2*xdip*tr_uU + 25./16.*g1*g2_3 + 1645./144.*g1_3*g2)*CeB[k] - 1./8.*g1*g2*CeB_reE[k] + 17./8.*g1*g2*CeB_pEex[k] + (3./8.*g1_2*g2 - 3./8.*g2_3)*CeH[k] + 1./8.*g2*CeH_pEex[k] + (-39./16.*g1_2*g2_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU - 1549./72.*g1_4 + 12.*g2_2*g3_2 - 3.*g2_2*lambda - 9./2.*g2_2*xdip*tr_uU - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 3./8.*g2_2*tr_uU + 763./48.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CeW[k] - 1./3.*g1_2*g2*Ceu_tr231_pEx[k] - 1./18.*g1_2*g2*Cld_tr231_rE[k] + (5./2.*g1_2*g2 - 1./2.*g2*tr_eE + 1./2.*g2_3)*Cle_tr12E[k] - 3./4.*g2*Cle_tr12EeE[k] - 1./18.*g1_2*g2*Cle_tr231_rE[k] + (-15./16.*g1_2*g2 + 3./4.*g2*tr_eE + 15./16.*g2_3)*Cledq_tr23Dx[k] + 1./8.*g2*Cledq_tr23Dx_reE[k] + (15./8.*g1_2*g2 + 15./8.*g1_2*g2*xdip - 3./4.*g2*tr_eE + 9./8.*g2_3*xdip - 9./8.*g2_3)*Clequ1_tr23ux[k] + (-23./12.*g1_2*g2 - 41./6.*g1_2*g2*xdip - 56.*g2*g3_2 - 16.*g2*g3_2*xdip - 45./2.*g2_3*xdip - 87./4.*g2_3)*Clequ3_tr23ux[k] + (-3.*g2*xdip - 15./2.*g2)*Clequ3_tr23uDdx[k] + (9.*g2*xdip + 27./2.*g2)*Clequ3_tr23uUux[k] + (-1./6.*g1_2*g2 - 3.*g2_3)*Cqe_tr011_pEx[k])
    SETM(m, (-25./16.*g1_2 + 63./16.*g2_2 - 4.*lambda - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] + 7./4.*EeEe[k])
    slotT<0>(a, CeW, m);
    SETM(m, (4.*g1_2 + 103./8.*g2_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*eE[k] + 5./4.*eEeE[k])
    slot<1>(a, CeW, m);
    { Mat x;
      SETM(x, 3./8.*g2*CHe_pEx[k] - 1./8.*g2*CeH[k] - 2.*CeW_pEex[k] + 1./6.*g2*Cle_tr12E[k] - 1./8.*g2*Clequ1_tr23ux[k] - 3.*g2*xdip*Clequ3_tr23ux[k])
      slot<1>(a, x, eE); }
    { Mat x;
      SETM(x, (5./18.*g1_2*g2 + g2*lambda + 5./2.*g2_3)*CHl1[k] + 19./24.*g2*CHl1_pEex[k] - 3./8.*g2*CHl3_pEex[k] - 3./4.*g2*Cld_tr23dDx[k] - 1./2.*g2*Cle_tr23eEx[k] + (22./9.*g1_2*g2 + 4./3.*g2_3)*Cll_tr121[k] + g2*Cll_tr12Ee[k] + (-1./9.*g1_2*g2 + g2_3)*Cll_tr231[k] + (1./18.*g1_2*g2 + 3./2.*g2_3)*Clq1_tr231[k] - 3./4.*g2*Clq1_tr23Ddx[k] + (-3./2.*g2*xdip - 3.*g2)*Clq1_tr23Uux[k] + (-5./2.*g1_2*g2 + 5./2.*g2_3)*Clq3_tr231[k] + 3./4.*g2*Clq3_tr23Ddx[k] + 9./2.*g2*xdip*Clq3_tr23Uux[k] + 1./9.*g1_2*g2*Clu_tr231[k] - 3./2.*g2*xdip*Clu_tr23uUx[k])
      slot<1>(a, x, E); }
    { Mat x;
      SETM(x, 1./6.*g1_2*g2*Ced_tr231[k] - 3./4.*g2*Ced_tr23dDx[k] + 2./3.*g1_2*g2*Cee_tr231[k] - 3./2.*g2*xdip*Ceu_tr23uUx[k] + (1./6.*g1_2*g2 - g2_3)*Cle_tr011[k] - 1./2.*g2*Cle_tr01Eex[k] - 3./4.*g2*Cqe_tr01Ddx[k] + (-3./2.*g2*xdip - 3.*g2)*Cqe_tr01Uux[k])
      { Mat y;
        SETM(y, -1./12.*g2*Cle_tr03ex_T[k] + 1./8.*g2*Cledq_c_tr23d_T[k] - 1./8.*g2*Clequ1_c_tr23U_T[k] + 3./2.*g2*Clequ3_c_tr23U_T[k])
        slot<1>(x, y, E); }
      slotT<0>(a, x, E); }
    addz(a, 13./8.*g1_2*g2*CHB + (-1./16.*g1_2*g2 - 1./16.*g2_3)*CHD + (23./8.*g1_2*g2 + 3.*g2*lambda + 3./2.*g2*tr_dD + 1./2.*g2*tr_eE + 3./2.*g2*tr_uU - 271./36.*g2_3)*CHW + (43./16.*g1*g2_2 - 3./2.*g1*lambda - 9./4.*g1*tr_dD - 3./4.*g1*tr_eE - 9./4.*g1*tr_uU - 301./48.*g1_3)*CHWB + (1./8.*g1_2*g2 + 3./8.*g2_3)*CHbox + (-3./4.*g1_2*g2_2 + 35./2.*g2_4)*CW - 1./2.*g1_2*g2*n_CHd_011.r - 1./2.*g1_2*g2*n_CHe_011.r + (-1./2.*g1_2*g2 - 1./2.*g2_3)*n_CHl1_011.r + (-3./2.*g1_2*g2 - 1./2.*g2_3)*n_CHl3_011.r + (1./2.*g1_2*g2 - 3./2.*g2_3)*n_CHq1_011.r + (3./2.*g1_2*g2 - 3./2.*g2_3)*n_CHq3_011.r + g1_2*g2*n_CHu_011.r - 9./2.*g1*g2*n_CdB_01dx.r + (9./4.*g1_2 + 21./4.*g2_2)*n_CdW_01dx.r - 3./2.*g1*g2*n_CeB_01ex.r + (27./4.*g1_2 + 7./4.*g2_2)*n_CeW_01ex.r - 1./2.*g2*n_Cle_03ex_12E.r - 9./2.*g1*g2*xdip*n_CuB_01ux.r + (-15./4.*g1_2 - 9./2.*g2_2*xdip + 3./4.*g2_2)*n_CuW_01ux.r + 3./4.*g2*n_Cledq_c_01E_23d.r - 3./4.*g2*n_Clequ1_c_01E_23U.r - 9./4.*g1*g2*n_CuB_c_01U.r + 3./4.*g2_2*n_CuW_c_01U.r, 13./8.*g1_2*g2*CHBtilde + (23./8.*g1_2*g2 + 3.*g2*lambda + 3./2.*g2*tr_dD + 1./2.*g2*tr_eE + 3./2.*g2*tr_uU - 559./36.*g2_3)*CHWtilde + (43./16.*g1*g2_2 - 3./2.*g1*lambda - 9./4.*g1*tr_dD - 3./4.*g1*tr_eE - 9./4.*g1*tr_uU - 301./48.*g1_3)*CHWtildeB + (-11./12.*g1_2*g2_2 + 92./9.*g2_4)*CWtilde - 1./2.*g1_2*g2*n_CHd_011.i - 1./2.*g1_2*g2*n_CHe_011.i + (-1./2.*g1_2*g2 - 1./2.*g2_3)*n_CHl1_011.i + (-3./2.*g1_2*g2 - 1./2.*g2_3)*n_CHl3_011.i + (1./2.*g1_2*g2 - 3./2.*g2_3)*n_CHq1_011.i + (3./2.*g1_2*g2 - 3./2.*g2_3)*n_CHq3_011.i + g1_2*g2*n_CHu_011.i - 9./2.*g1*g2*n_CdB_01dx.i + (9./4.*g1_2 + 21./4.*g2_2)*n_CdW_01dx.i - 3./2.*g1*g2*n_CeB_01ex.i + (27./4.*g1_2 + 7./4.*g2_2)*n_CeW_01ex.i - 1./2.*g2*n_Cle_03ex_12E.i - 9./2.*g1*g2*xdip*n_CuB_01ux.i + (-15./4.*g1_2 - 9./2.*g2_2*xdip + 3./4.*g2_2)*n_CuW_01ux.i + 3./4.*g2*n_Cledq_c_01E_23d.i - 3./4.*g2*n_Clequ1_c_01E_23U.i - 9./4.*g1*g2*n_CuB_c_01U.i + 3./4.*g2_2*n_CuW_c_01U.i, E);
    addz(a, 9./4.*g2*CHW - 27./8.*g1*CHWB - 3./4.*g2_2*CW, 9./4.*g2*CHWtilde - 27./8.*g1*CHWtildeB - 5./12.*g2_2*CWtilde, EeE);
    store(f, iCeW, a);
}
void beta_CeB(double *f)
{
    const double CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3_2 = c.g3_2, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU, xdip = c.xdip;
    Mat a; Mat m;
    SETM(a, (-3./2.*g1*g2_2 + 3.*g1*lambda - 19./36.*g1_3)*CHe_pEx[k] - 41./24.*g1*CHe_pEeEx[k] + 35./24.*g1*CHl1_rEeE[k] + (-2./3.*g1*g2_2 + 3.*g1*lambda + 9./4.*g1_3)*CHl3_rE[k] + 5./8.*g1*CHl3_rEeE[k] + (141./16.*g1_2*g2_2 + 44./3.*g1_2*g3_2 - 3.*g1_2*lambda - 25./6.*g1_2*xdip*tr_uU - 29./24.*g1_2*tr_dD + 19./8.*g1_2*tr_eE - 155./24.*g1_2*tr_uU - 9161./144.*g1_4 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CeB[k] + (-3./8.*g1*g2_2 + 9./8.*g1_3)*CeH[k] + 9./8.*g1*CeH_pEex[k] + (-21./4.*g1*g2*tr_dD - 15./4.*g1*g2*tr_eE - 3./2.*g1*g2*tr_uU - 3.*g1*g2*lambda + 15./2.*g1*g2*xdip*tr_uU + 91./48.*g1*g2_3 + 45./16.*g1_3*g2)*CeW[k] - 106./9.*g1_3*Cee_tr231_pEx[k] + 37./18.*g1_3*Cld_tr231_rE[k] + (3./2.*g1*tr_eE - 15./2.*g1_3)*Cle_tr12E[k] - 7./6.*g1*Cle_tr12E_reE[k] + 9./4.*g1*Cle_tr12EeE[k] + (15./16.*g1*g2_2 - 9./4.*g1*tr_eE - 19./16.*g1_3)*Cledq_tr23Dx[k] + (-15./8.*g1*g2_2 - 15./8.*g1*g2_2*xdip + 9./4.*g1*tr_eE - 25./8.*g1_3*xdip - 25./8.*g1_3)*Clequ1_tr23ux[k] + (-63./4.*g1*g2_2 + 39./2.*g1*g2_2*xdip + 280./3.*g1*g3_2 + 80./3.*g1*g3_2*xdip + 625./18.*g1_3*xdip - 665./36.*g1_3)*Clequ3_tr23ux[k] + (5.*g1*xdip + 33./2.*g1)*Clequ3_tr23uDdx[k] + (-15.*g1*xdip - 69./2.*g1)*Clequ3_tr23uUux[k] - 7./18.*g1_3*Cqe_tr011_pEx[k])
    SETM(m, (-135./16.*g1_2 + 237./16.*g2_2 - 12.*lambda - 45./4.*tr_dD - 15./4.*tr_eE - 45./4.*tr_uU)*Ee[k] + 5./4.*EeEe[k])
    slotT<0>(a, CeB, m);
    SETM(m, (-27./8.*g1_2 + 9.*g2_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*eE[k] + 5./4.*eEeE[k])
    slot<1>(a, CeB, m);
    { Mat x;
      SETM(x, -5./24.*g1*CHe_pEx[k] - 3.*CeB_pEex[k] + 9./8.*g1*CeH[k] - 3./8.*g1*g2*CeW[k] + 5./8.*g1*Cledq_tr23Dx[k] - 5./8.*g1*Clequ1_tr23ux[k] + 5.*g1*xdip*Clequ3_tr23ux[k])
      slot<1>(a, x, eE); }
    { Mat x;
      SETM(x, (3./4.*g1*g2_2 + 3.*g1*lambda + 5./9.*g1_3)*CHl1[k] + 35./24.*g1*CHl1_pEex[k] + 1./4.*g1*Cld_tr23dDx[k] + 97./18.*g1_3*Cle_tr231[k] + 3./2.*g1*Cle_tr23eEx[k] + (-4./3.*g1*g2_2 - 19./9.*g1_3)*Cll_tr121[k] - 38./9.*g1_3*Cll_tr231[k] - 11./9.*g1_3*Clq1_tr231[k] + 1./4.*g1*Clq1_tr23Ddx[k] + (5./2.*g1*xdip + g1)*Clq1_tr23Uux[k] + 2.*g1*g2_2*Clq3_tr231[k] + 3./4.*g1*Clq3_tr23Ddx[k] + (-15./2.*g1*xdip - 3.*g1)*Clq3_tr23Uux[k] + 53./9.*g1_3*Clu_tr231[k] + (5./2.*g1*xdip + 4.*g1)*Clu_tr23uUx[k])
      slot<1>(a, x, E); }
    { Mat x;
      SETM(x, 5./8.*g1*CHl3_rE[k] + 9./8.*g1*g2*CeW[k] - 5./3.*g1*Cle_tr12E[k] + 1./4.*g1*Cledq_tr23Dx[k] - 1./4.*g1*Clequ1_tr23ux[k] + 10.*g1*xdip*Clequ3_tr23ux[k])
      slotT<0>(a, x, Ee); }
    { Mat x;
      SETM(x, -5./18.*g1_3*Ced_tr231[k] + 1./4.*g1*Ced_tr23dDx[k] - 67./9.*g1_3*Ceu_tr231[k] + (5./2.*g1*xdip + 4.*g1)*Ceu_tr23uUx[k] + 55./18.*g1_3*Cle_tr011[k] + 3./2.*g1*Cle_tr01Eex[k] + 1./4.*g1*Cqe_tr01Ddx[k] + (5./2.*g1*xdip + g1)*Cqe_tr01Uux[k])
      { Mat y;
        SETM(y, -7./12.*g1*Cle_tr03ex_T[k] + 7./8.*g1*Cledq_c_tr23d_T[k] - 7./8.*g1*Clequ1_c_tr23U_T[k] - 15./2.*g1*Clequ3_c_tr23U_T[k])
        slot<1>(x, y, E); }
      slotT<0>(a, x, E); }
    addz(a, (9./8.*g1*g2_2 - 9.*g1*lambda - 9./2.*g1*tr_dD - 3./2.*g1*tr_eE - 9./2.*g1*tr_uU - 209./12.*g1_3)*CHB + (3./16.*g1*g2_2 + 5./16.*g1_3)*CHD - 9./8.*g1*g2_2*CHW + (159./16.*g1_2*g2 + 3./2.*g2*lambda + 9./4.*g2*tr_dD + 3./4.*g2*tr_eE + 9./4.*g2*tr_uU - 425./48.*g2_3)*CHWB + (-1./8.*g1*g2_2 - 11./8.*g1_3)*CHbox - 9./4.*g1*g2_3*CW - 3./2.*g1_3*n_CHd_011.r - 7./2.*g1_3*n_CHe_011.r + g1_3*n_CHl1_011.r + g1*g2_2*n_CHl3_011.r + g1_3*n_CHq1_011.r - 3.*g1*g2_2*n_CHq3_011.r - 3.*g1_3*n_CHu_011.r + (15./4.*g1_2 + 27./4.*g2_2)*n_CdB_01dx.r - 3./2.*g1*g2*n_CdW_01dx.r + (45./4.*g1_2 + 9./4.*g2_2)*n_CeB_01ex.r - 9./2.*g1*g2*n_CeW_01ex.r + 3./2.*g1*n_Cle_03ex_12E.r + (15./2.*g1_2*xdip + 15./4.*g1_2 + 9./4.*g2_2)*n_CuB_01ux.r + 15./2.*g1*g2*xdip*n_CuW_01ux.r - 9./4.*g1*n_Cledq_c_01E_23d.r + 9./4.*g1*n_Clequ1_c_01E_23U.r + 15./4.*g1_2*n_CuB_c_01U.r + 15./4.*g1*g2*n_CuW_c_01U.r, (9./8.*g1*g2_2 - 9.*g1*lambda - 9./2.*g1*tr_dD - 3./2.*g1*tr_eE - 9./2.*g1*tr_uU - 209./12.*g1_3)*CHBtilde - 9./8.*g1*g2_2*CHWtilde + (159./16.*g1_2*g2 + 3./2.*g2*lambda + 9./4.*g2*tr_dD + 3./4.*g2*tr_eE + 9./4.*g2*tr_uU - 425./48.*g2_3)*CHWtildeB - 5./4.*g1*g2_3*CWtilde - 3./2.*g1_3*n_CHd_011.i - 7./2.*g1_3*n_CHe_011.i + g1_3*n_CHl1_011.i + g1*g2_2*n_CHl3_011.i + g1_3*n_CHq1_011.i - 3.*g1*g2_2*n_CHq3_011.i - 3.*g1_3*n_CHu_011.i + (15./4.*g1_2 + 27./4.*g2_2)*n_CdB_01dx.i - 3./2.*g1*g2*n_CdW_01dx.i + (45./4.*g1_2 + 9./4.*g2_2)*n_CeB_01ex.i - 9./2.*g1*g2*n_CeW_01ex.i + 3./2.*g1*n_Cle_03ex_12E.i + (15./2.*g1_2*xdip + 15./4.*g1_2 + 9./4.*g2_2)*n_CuB_01ux.i + 15./2.*g1*g2*xdip*n_CuW_01ux.i - 9./4.*g1*n_Cledq_c_01E_23d.i + 9./4.*g1*n_Clequ1_c_01E_23U.i + 15./4.*g1_2*n_CuB_c_01U.i + 15./4.*g1*g2*n_CuW_c_01U.i, E);
    addz(a, -41./4.*g1*CHB + 1./8.*g1*CHD + 9./8.*g2*CHWB - 5./2.*g1*CHbox, -41./4.*g1*CHBtilde + 9./8.*g2*CHWtildeB, EeE);
    store(f, iCeB, a);
}
void beta_CuG(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, -2./3.*g3*CHq1_rDdU[k] + 19./6.*g3*CHq1_rUuU[k] - 2.*g3*CHq3_rDdU[k] + (-3./2.*g1_2*g3 + 5./6.*g2_2*g3)*CHq3_rU[k] - 1./2.*g3*CHq3_rUuU[k] + g3*CHu_pDdUx[k] - 5./6.*g3*CHu_pUx_ruU[k] - 11./6.*g3*CHu_pUuUx[k] + 2.*g3*CHud_c_T_pDdDx[k] - 7./6.*g3*CHud_c_T_pUuDx[k] - 3.*g2*g3*CdW_rdU[k] + (7./4.*g1*g2_2*g3 + 65./9.*g1*g3_3 - 1105./36.*g1_3*g3)*CuB[k] + 1./3.*g1*g3*CuB_pDdx[k] + (23./12.*g1_2*g2_2 + 8./27.*g1_2*g3_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU - 1831./648.*g1_4 + 7.*g2_2*g3_2 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 14.*g3_2*tr_dD + 20.*g3_2*tr_uU + 128./9.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CuG[k] + (19./12.*g1_2*g2*g3 + 13.*g2*g3_3 + 167./12.*g2_3*g3)*CuW[k] - 15.*g2*g3*CuW_pDdx[k] + 1./6.*g3*Clequ1_tr01ex_ruU[k] + (15.*g1_2*g3 + 9.*g2_2*g3)*Clequ3_tr01ex[k] + 16./27.*g1_2*g3*Clu_tr011_pUx[k] + (4./27.*g1_2*g3 - 3.*g3_3)*Cqd1_tr231_rU[k] + (-8./27.*g1_2*g3 + 12.*g3_3)*Cqq1_tr231_rU[k] + (77./27.*g1_2*g3 - 5./3.*g2_2*g3 + 152./9.*g3_3)*Cqq3_tr121_rU[k] + 1./2.*g3*Cqu1_tr12DdU[k] + (20./9.*g1_2*g3 + 8./3.*g3_3)*Cqu1_tr12U[k] + 4./3.*g3*Cqu1_tr12U_ruU[k] - 3.*g3*Cqu1_tr12UuU[k] - 1./12.*g3*Cqu8_tr12DdU[k] + (185./108.*g1_2*g3 + 9./4.*g2_2*g3 - 22./9.*g3_3)*Cqu8_tr12U[k] + 5./18.*g3*Cqu8_tr12U_ruU[k] + 1./2.*g3*Cqu8_tr12UuU[k] + g3*Cquqd1_tr01ux_rdU[k] + (7./24.*g1_2*g3 - 9./8.*g2_2*g3 - 19./2.*g3_3)*Cquqd1_tr03dx_T[k] + 3./4.*g3*Cquqd1_tr03dx_T_pDdx[k] + 15./4.*g3*Cquqd1_tr03dDdx_T[k] - 5./4.*g3*Cquqd1_tr03dUux_T[k] - 4.*g3_3*Cquqd1_tr23dx[k] + 3./2.*g3*Cquqd1_tr23dx_pDdx[k] + (-13./36.*g1_2*g3 - 3./2.*g2_2*g3 + 7./3.*g3_3)*Cquqd8_tr03dx_T[k] + 1./4.*g3*Cquqd8_tr03dx_T_pDdx[k] - 5./8.*g3*Cquqd8_tr03dDdx_T[k] + 5./24.*g3*Cquqd8_tr03dUux_T[k] + (5./36.*g1_2*g3 + 3./4.*g2_2*g3 - 5./3.*g3_3)*Cquqd8_tr23dx[k] - 1./2.*g3*Cquqd8_tr23dUux[k] + (16./27.*g1_2*g3 + 3.*g3_3)*Cud1_tr231_pUx[k] + (-1./3.*g1_2*g3 + 49./54.*g3_3)*Cud8_tr231_pUx[k] + (152./81.*g1_2*g3 + 152./27.*g3_3)*Cuu_tr121_pUx[k] + (-64./27.*g1_2*g3 + 6.*g3_3)*Cuu_tr231_pUx[k])
    SETM(m, 5./2.*dDdU[k] + (7./8.*g1_2 - 39./8.*g2_2 - 16.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*dU[k] - dUuU[k])
    slot<1>(a, CdG, m);
    SETM(m, (-1./144.*g1_2 + 9./16.*g2_2 - 47./3.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU)*Dd[k] + 11./4.*DdDd[k] - DdUu[k] + (-1./144.*g1_2 + 237./16.*g2_2 + 7./3.*g3_2 - 12.*lambda - 45./4.*tr_dD - 15./4.*tr_eE - 45./4.*tr_uU)*Uu[k] - 1./2.*UuDd[k] + 5./4.*UuUu[k])
    slotT<0>(a, CuG, m);
    SETM(m, -1./4.*uDdU[k] + (46./9.*g1_2 + 9.*g2_2 + 8./3.*g3_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*uU[k] + 5./4.*uUuU[k])
    slot<1>(a, CuG, m);
    SETM(m, 1./2.*DdU[k])
    slot<1>(a, CuG_c_T_pUx, m);
    { Mat x;
      SETM(x, (23./54.*g1_2*g3 + 3./2.*g2_2*g3)*CHq1[k] - 2./3.*g3*CHq1_pDdx[k] - 1./3.*g1*g3*CdB_c_T_pDx[k] + 3.*g2*g3*CdW_c_T_pDx[k] + 1./2.*g3*Clequ1_c_tr01E_T_pUx[k] + 4./27.*g1_2*g3*Clq1_tr011[k] - 4./3.*g2_2*g3*Clq3_tr011[k] + 19./36.*g3*Cqd8_tr03dx_T_pDx[k] + (1./2.*g1_2*g3 - 43./27.*g3_3)*Cqd8_tr231[k] + g3*Cqd8_tr23dDx[k] + 4./27.*g1_2*g3*Cqe_tr231[k] + (77./81.*g1_2*g3 + 5./3.*g2_2*g3 + 152./27.*g3_3)*Cqq1_tr121[k] - 3.*g3*Cqq1_tr12Dd[k] + 9.*g3*Cqq3_tr12Dd[k] - 8.*g2_2*g3*Cqq3_tr231[k] + g3*Cqu1_tr03ux_T_pUx[k] + (-8./27.*g1_2*g3 - 3.*g3_3)*Cqu1_tr231[k] + 4./3.*g3*Cqu8_tr03ux_T_pUx[k] + (-g1_2*g3 - 43./27.*g3_3)*Cqu8_tr231[k] - g3*Cqu8_tr23uUx[k] + 1./2.*g3*Cquqd1_c_tr03D_pUx[k] - 5./6.*g3*Cquqd1_c_tr12Ux_T_pDx[k] - 3./2.*g3*Cquqd1_c_tr23D_T_pUx[k] - 11./24.*g3*Cquqd8_c_tr03D_pUx[k])
      SETM(m, (-13./12.*g1_2 - 9./4.*g2_2 - 17./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*D[k] + 5./2.*DdD[k] - 2.*UuD[k])
      slotT<0>(x, CdG_c_T, m);
      SETM(m, -1./2.*DdU[k])
      slotT<0>(x, CuG_c_T, m);
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, 7./6.*g3*CHq1_rU[k] - 1./2.*g3*CHq3_rU[k] - 13./6.*g1*g3*CuB[k] - 3./2.*g3*CuH[k] - 3./2.*g2*g3*CuW[k] + 1./3.*g3*Clequ1_tr01ex[k] + 8./3.*g3*Cqu1_tr12U[k] + 5./9.*g3*Cqu8_tr12U[k] - 1./6.*g3*Cquqd1_tr03dx_T[k] - g3*Cquqd1_tr23dx[k] - 2./9.*g3*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, -2.*g3*CHq3_rU[k] + 5./2.*CdG_rdU[k] - 1./2.*g3*Clequ1_tr01ex[k] - 2.*g3*Cqu1_tr12U[k] + 1./3.*g3*Cqu8_tr12U[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, (-43./54.*g1_2*g3 - 3./2.*g2_2*g3)*CHu[k] + 16./27.*g1_2*g3*Ceu_tr011[k] + (-16./27.*g1_2*g3 - 6.*g3_3)*Cqu1_tr011[k] + (-1./3.*g1_2*g3 - 86./27.*g3_3)*Cqu8_tr011[k] + g3*Cqu8_tr01Ddx[k] - g3*Cqu8_tr01Uux[k] + g3*Cud8_tr23dDx[k])
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, 1./3.*g3*CHud_pUx[k] + 2.*g1*g3*CdB[k] - 1./2.*CdG_pUux[k] + 1./3.*g3*Cledq_c_tr01E_T[k] - 2./3.*g3*Cqd1_tr12D[k] + 11./18.*g3*Cqd8_tr12D[k] + 2./3.*g3*Cquqd1_tr12u[k] + 5./36.*g3*Cquqd8_tr12u[k])
      slot<1>(a, x, dU); }
    { Mat x;
      SETM(x, (-1./2.*g1_2*g3 + 3./2.*g2_2*g3)*CHud_c_T[k] + 1./2.*g3*CHud_c_T_ruU[k] - 3./2.*g3*Cud1_tr03dUx_T[k] + 1./4.*g3*Cud8_tr03dUx_T[k])
      SETM(m, 1./2.*DdU[k] - UuU[k])
      slot<1>(x, CdG_c_T, m);
      { Mat y;
        SETM(y, -1./6.*g3*Cledq_tr01ex[k] - 1./6.*g3*Cqd1_tr03dx_T[k] - 1./2.*g3*Cquqd1_c_tr01U_T[k] - 1./2.*g3*Cquqd8_c_tr01U_T[k] + 1./72.*g3*Cquqd8_c_tr12Ux_T[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, -35./6.*g1*g3*CuB[k] - 3.*CuG_pUux[k] - 3./2.*g3*CuH[k] - 3./2.*g2*g3*CuW[k] - 1./12.*g3*Cquqd1_tr03dx_T[k] - 1./2.*g3*Cquqd1_tr23dx[k] - 1./9.*g3*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uU); }
    addz(a, 45./2.*g3_2*CG - 1./2.*g3*CHD - 5.*g3*CHG + g3*CHbox, 29./2.*g3_2*CGtilde - g3*CHGtilde, DdU);
    addz(a, (-85./8.*g1_2*g3_2 - 135./8.*g2_2*g3_2 + 144.*g3_4)*CG + 11./6.*g1_2*g3*CHB + (13./6.*g1_2*g3 - 3./2.*g2_2*g3 + 12.*g3*lambda + 6.*g3*tr_dD + 2.*g3*tr_eE + 6.*g3*tr_uU - 80./3.*g3_3)*CHG + 3./2.*g2_2*g3*CHW - 9./2.*g1*g2*g3*CHWB - 9./2.*g2_3*g3*CW - 2.*g3_3*n_CHd_011.r + 4.*g3_3*n_CHq1_011.r - 2.*g3_3*n_CHu_011.r - 2.*g3_2*n_CdG_01dx.r + 10.*g3_2*n_CuG_01ux.r - 2.*g3_2*n_CdG_c_01D.r, (-829./72.*g1_2*g3_2 - 135./8.*g2_2*g3_2 + 482./3.*g3_4)*CGtilde + 11./6.*g1_2*g3*CHBtilde + (13./6.*g1_2*g3 - 3./2.*g2_2*g3 + 12.*g3*lambda + 6.*g3*tr_dD + 2.*g3*tr_eE + 6.*g3*tr_uU - 224./3.*g3_3)*CHGtilde + 3./2.*g2_2*g3*CHWtilde - 9./2.*g1*g2*g3*CHWtildeB - 5./2.*g2_3*g3*CWtilde - 2.*g3_3*n_CHd_011.i + 4.*g3_3*n_CHq1_011.i - 2.*g3_3*n_CHu_011.i - 2.*g3_2*n_CdG_01dx.i + 10.*g3_2*n_CuG_01ux.i - 2.*g3_2*n_CdG_c_01D.i, U);
    addz(a, -27.*g3_2*CG + 15.*g3*CHG + 3.*g3*CHbox, -30.*g3_2*CGtilde + 15.*g3*CHGtilde, UuU);
    store(f, iCuG, a);
}
void beta_CuW(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, 5./12.*g2*CHq1_rDdU[k] + (5./27.*g1_2*g2 - 4./3.*g2*g3_2 - g2*lambda - 5./2.*g2_3)*CHq1_rU[k] - 1./24.*g2*CHq1_rUuU[k] + 7./4.*g2*CHq3_rDdU[k] - 17./8.*g2*CHq3_rUuU[k] - 1./2.*g2*CHu_pDdUx[k] + (-1./36.*g1_2*g2 - 4./3.*g2*g3_2 - g2*lambda - 1./4.*g2_3)*CHu_pUx[k] + 3./8.*g2*CHu_pUuUx[k] + g1*g2*CdB_rdU[k] + (5./2.*g1*g2*tr_dD - 1./2.*g1*g2*tr_eE + 11./4.*g1*g2*tr_uU - 28./9.*g1*g2*g3_2 + g1*g2*lambda - 47./48.*g1*g2_3 - 481./144.*g1_3*g2)*CuB[k] + 7./24.*g1*g2*CuB_ruU[k] + 2./3.*g1*g2*CuB_pDdx[k] - 23./24.*g1*g2*CuB_pUux[k] + (-41./27.*g1_2*g2*g3 + 164./9.*g2*g3_3 - 7./3.*g2_3*g3)*CuG[k] - 8./3.*g2*g3*CuG_pDdx[k] - 14./3.*g2*g3*CuG_pUux[k] + (5./24.*g1_2*g2 - 3./8.*g2_3)*CuH[k] + 1./8.*g2*CuH_pUux[k] + (-15./16.*g1_2*g2_2 - 215./27.*g1_2*g3_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU - 1831./648.*g1_4 + 9.*g2_2*g3_2 - 3.*g2_2*lambda - 3./8.*g2_2*tr_dD - 1./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU + 763./48.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 172./3.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CuW[k] + 1./2.*CuW_c_T_pDdUx_rU[k] + (5./8.*g1_2*g2 - 3./4.*g2*tr_uU - 3./8.*g2_3)*Clequ1_tr01ex[k] + (-27./4.*g1_2*g2 - 29./4.*g2_3)*Clequ3_tr01ex[k] + 9./2.*g2*Clequ3_tr01eEex[k] + (-1./6.*g1_2*g2 - g2_3)*Clu_tr011_pUx[k] - 5./54.*g1_2*g2*Cqd1_tr231_rU[k] - 8./27.*g2*g3_2*Cqd8_tr231_rU[k] + (43./81.*g1_2*g2 + 184./27.*g2*g3_2 + 4./3.*g2_3)*Cqq1_tr121_rU[k] + (5./27.*g1_2*g2 + 3.*g2_3)*Cqq1_tr231_rU[k] + 3./8.*g2*Cqu1_tr12DdU[k] + (5./9.*g1_2*g2 + 20./3.*g2*g3_2 - 3./2.*g2*tr_uU + 1./2.*g2_3)*Cqu1_tr12U[k] + 1./6.*g2*Cqu1_tr12U_ruU[k] - 3./4.*g2*Cqu1_tr12UuU[k] + 1./2.*g2*Cqu8_tr12DdU[k] + (20./27.*g1_2*g2 + 80./9.*g2*g3_2 - 2.*g2*tr_uU + 2./3.*g2_3)*Cqu8_tr12U[k] - g2*Cqu8_tr12UuU[k] - 8./27.*g2*g3_2*Cqu8_tr231_rU[k] + (-5./32.*g1_2*g2 + 3.*g2*g3_2 + 3./8.*g2*tr_uU + 41./32.*g2_3)*Cquqd1_tr03dx_T[k] - 9./16.*g2*Cquqd1_tr03dDdx_T[k] + 3./16.*g2*Cquqd1_tr03dUux_T[k] - 7./24.*g2*Cquqd1_tr12u_rdU[k] + (-5./24.*g1_2*g2 + 9./4.*g2*tr_uU + 9./8.*g2_3)*Cquqd1_tr23dx[k] - 9./8.*g2*Cquqd1_tr23dx_pDdx[k] - 3./4.*g2*Cquqd1_tr23dUux[k] + (-5./24.*g1_2*g2 + 5./2.*g2*g3_2 + 1./2.*g2*tr_uU + 41./24.*g2_3)*Cquqd8_tr03dx_T[k] - 1./12.*g2*Cquqd8_tr03dx_T_pDdx[k] - 3./4.*g2*Cquqd8_tr03dDdx_T[k] + 1./4.*g2*Cquqd8_tr03dUux_T[k] - 7./18.*g2*Cquqd8_tr12u_rdU[k] + 4./3.*g2*g3_2*Cquqd8_tr23dx[k] - 1./8.*g2*Cud1_tr03dUx_T_pDx[k] - 1./6.*g2*Cud8_tr03dUx_T_pDx[k] + 2./9.*g1_2*g2*Cuu_tr121_pUx[k])
    SETM(m, (1./36.*g1_2*g2 + 4./3.*g2*g3_2 + g2*lambda + 1./4.*g2_3)*D[k] - 1./4.*g2*DdD[k] + 3./8.*g2*UuD[k])
    slotT<0>(a, CHud_c_T, m);
    SETM(m, 5./2.*dDdU[k] + (7./8.*g1_2 + 39./8.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*dU[k] - dUuU[k])
    slot<1>(a, CdW, m);
    SETM(m, 1./2.*DdU[k] - UuU[k])
    slot<1>(a, CdW_c_T_pDx, m);
    SETM(m, (431./144.*g1_2 + 129./16.*g2_2 - 16./3.*g3_2 - 8.*lambda - 33./4.*tr_dD - 11./4.*tr_eE - 33./4.*tr_uU)*Dd[k] - 13./4.*DdDd[k] + DdUu[k] + (11./144.*g1_2 + 63./16.*g2_2 - 16./3.*g3_2 - 4.*lambda - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] + 7./4.*UuUu[k])
    slotT<0>(a, CuW, m);
    SETM(m, -1./4.*uDdU[k] + (46./9.*g1_2 + 103./8.*g2_2 - 32./3.*g3_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*uU[k] + 5./4.*uUuU[k])
    slot<1>(a, CuW, m);
    { Mat x;
      SETM(x, -1./4.*g2*CHd_pDx[k] - 1./4.*g2*CdH[k] - CdW_pDdx[k] - 1./3.*g2*Cledq_c_tr01E_T[k] + 1./6.*g2*Cqd1_tr12D[k] + 2./9.*g2*Cqd8_tr12D[k] - g2*Cquqd1_tr01ux[k])
      slot<1>(a, x, dU); }
    { Mat x;
      SETM(x, 2./3.*g2*CHq1_pDdx[k] - 19./24.*g2*CHq1_pUux[k] + (1./3.*g1_2*g2 + 4.*g2*g3_2 + 3.*g2*lambda - 29./6.*g2_3)*CHq3[k] + g2*CHq3_pDdx[k] - 3./8.*g2*CHq3_pUux[k] + 1./24.*g2*Cledq_tr01ex_pDx[k] - 1./24.*g2*Clequ1_c_tr01E_T_pUx[k] + 1./2.*g2*Clequ3_c_tr01E_T_pUx[k] + (-5./54.*g1_2*g2 + 1./2.*g2_3)*Clq1_tr011[k] - g2*Clq1_tr01Eex[k] + (-3./2.*g1_2*g2 + 5./6.*g2_3)*Clq3_tr011[k] + 1./18.*g2*Cqd8_tr03dx_T_pDx[k] - 5./54.*g1_2*g2*Cqe_tr231[k] - 5./4.*g2*Cqq1_tr12Dd[k] + g2*Cqq1_tr12Uu[k] - 6.*g2*Cqq1_tr23Ddx[k] + (-11./27.*g1_2*g2 - 104./9.*g2*g3_2 + 2./3.*g2_3)*Cqq3_tr121[k] - 9./4.*g2*Cqq3_tr12Dd[k] - g2*Cqq3_tr12Uu[k] + (3.*g1_2*g2 + 5.*g2_3)*Cqq3_tr231[k] + 6.*g2*Cqq3_tr23Uux[k] - 1./12.*g2*Cqu1_tr03ux_T_pUx[k] + 5./27.*g1_2*g2*Cqu1_tr231[k] - 3./2.*g2*Cqu1_tr23uUx[k] - 1./9.*g2*Cqu8_tr03ux_T_pUx[k] - 1./24.*g2*Cquqd1_c_tr03D_pUx[k] + 1./8.*g2*Cquqd1_c_tr23D_T_pUx[k] - 1./18.*g2*Cquqd8_c_tr03D_pUx[k])
      SETM(m, (13./12.*g1_2 + 2.*g2_2 + 8.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*D[k] - 1./2.*DdD[k] + UuD[k])
      slotT<0>(x, CdW_c_T, m);
      { Mat y;
        SETM(y, -3./4.*g1*g2*CdB_c_T[k] - 4.*g2*g3*CdG_c_T[k] + 1./24.*g2*Cqd1_tr03dx_T[k] - 5./8.*g2*Cquqd1_c_tr01U_T[k] - 7./24.*g2*Cquqd1_c_tr12Ux_T[k] - 7./18.*g2*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, -3./8.*g2*CHu_pUx[k] + 1./8.*g2*CHud_c_T_pDx[k] - 2./3.*g2*g3*CuG[k] - 1./8.*g2*CuH[k] - 1./24.*g2*Clequ1_tr01ex[k] + 2./9.*g2*Cqu8_tr12U[k] + 1./48.*g2*Cquqd1_tr03dx_T[k] + 1./8.*g2*Cquqd1_tr23dx[k] + 1./36.*g2*Cquqd8_tr03dx_T[k])
      SETM(m, -2.*Dd[k] - 2.*Uu[k])
      slotT<0>(x, CuW, m);
      slot<1>(a, x, uU); }
    { Mat x;
      SETM(x, -1./2.*g2*CuH[k] + 3./8.*g2*Clequ1_tr01ex[k] - g2*Clequ3_tr01ex[k] + g2*Cqu1_tr12U[k] + 4./3.*g2*Cqu8_tr12U[k] - 1./16.*g2*Cquqd1_tr03dx_T[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, -1./6.*g1_2*g2*Ceu_tr011[k] - g2*Clu_tr01Eex[k] + (1./6.*g1_2*g2 - 3.*g2_3)*Cqu1_tr011[k] - 3.*g2*Cqu1_tr01Ddx[k] - 3./2.*g2*Cqu1_tr01Uux[k] - 1./6.*g1_2*g2*Cud1_tr231[k] + 2./3.*g1_2*g2*Cuu_tr231[k])
      SETM(m, -1./2.*DdU[k])
      slot<1>(x, CuW_c_T, m);
      slotT<0>(a, x, U); }
    addz(a, -1./8.*g2*CHD - 1./4.*g2*CHW - 7./24.*g1*CHWB + 1./2.*g2*CHbox - 27./4.*g2_2*CW, -5./4.*g2*CHWtilde - 1./8.*g1*CHWtildeB - 23./4.*g2_2*CWtilde, DdU);
    addz(a, -6.*g2*g3_3*CG + 11./24.*g1_2*g2*CHB + (-5./144.*g1_2*g2 - 1./16.*g2_3)*CHD + 4.*g2*g3_2*CHG + (13./24.*g1_2*g2 + 8.*g2*g3_2 + 3.*g2*lambda + 3./2.*g2*tr_dD + 1./2.*g2*tr_eE + 3./2.*g2*tr_uU - 271./36.*g2_3)*CHW + (35./16.*g1*g2_2 - 20./3.*g1*g3_2 - 5./6.*g1*lambda - 5./4.*g1*tr_dD - 5./12.*g1*tr_eE - 5./4.*g1*tr_uU - 665./432.*g1_3)*CHWB + (5./72.*g1_2*g2 + 3./8.*g2_3)*CHbox + (17./12.*g1_2*g2_2 - 10.*g2_2*g3_2 + 35./2.*g2_4)*CW - 5./18.*g1_2*g2*n_CHd_011.r - 5./18.*g1_2*g2*n_CHe_011.r + (-5./18.*g1_2*g2 + 1./2.*g2_3)*n_CHl1_011.r + (5./6.*g1_2*g2 - 1./2.*g2_3)*n_CHl3_011.r + (5./18.*g1_2*g2 + 3./2.*g2_3)*n_CHq1_011.r + (-5./6.*g1_2*g2 - 3./2.*g2_3)*n_CHq3_011.r + 5./9.*g1_2*g2*n_CHu_011.r + (-5./12.*g1_2 + 3./4.*g2_2)*n_CdW_01dx.r + (-5./4.*g1_2 + 1./4.*g2_2)*n_CeW_01ex.r - 3./2.*g2*n_Cqu1_03ux_12U.r - 2.*g2*n_Cqu8_03ux_12U.r + 5./2.*g1*g2*n_CuB_01ux.r + (25./4.*g1_2 + 21./4.*g2_2)*n_CuW_01ux.r + 5./4.*g1*g2*n_CdB_c_01D.r + 3./4.*g2_2*n_CdW_c_01D.r + 5./12.*g1*g2*n_CeB_c_01E.r + 1./4.*g2_2*n_CeW_c_01E.r - 3./4.*g2*n_Clequ1_c_01E_23U.r + 3./8.*g2*n_Cquqd1_c_03D_12Ux.r + 9./4.*g2*n_Cquqd1_c_01U_23D.r + 1./2.*g2*n_Cquqd8_c_03D_12Ux.r, -26./3.*g2*g3_3*CGtilde + 11./24.*g1_2*g2*CHBtilde + 4.*g2*g3_2*CHGtilde + (13./24.*g1_2*g2 + 8.*g2*g3_2 + 3.*g2*lambda + 3./2.*g2*tr_dD + 1./2.*g2*tr_eE + 3./2.*g2*tr_uU - 559./36.*g2_3)*CHWtilde + (35./16.*g1*g2_2 - 20./3.*g1*g3_2 - 5./6.*g1*lambda - 5./4.*g1*tr_dD - 5./12.*g1*tr_eE - 5./4.*g1*tr_uU - 665./432.*g1_3)*CHWtildeB + (95./108.*g1_2*g2_2 - 58./9.*g2_2*g3_2 + 92./9.*g2_4)*CWtilde - 5./18.*g1_2*g2*n_CHd_011.i - 5./18.*g1_2*g2*n_CHe_011.i + (-5./18.*g1_2*g2 + 1./2.*g2_3)*n_CHl1_011.i + (5./6.*g1_2*g2 - 1./2.*g2_3)*n_CHl3_011.i + (5./18.*g1_2*g2 + 3./2.*g2_3)*n_CHq1_011.i + (-5./6.*g1_2*g2 - 3./2.*g2_3)*n_CHq3_011.i + 5./9.*g1_2*g2*n_CHu_011.i + (-5./12.*g1_2 + 3./4.*g2_2)*n_CdW_01dx.i + (-5./4.*g1_2 + 1./4.*g2_2)*n_CeW_01ex.i - 3./2.*g2*n_Cqu1_03ux_12U.i - 2.*g2*n_Cqu8_03ux_12U.i + 5./2.*g1*g2*n_CuB_01ux.i + (25./4.*g1_2 + 21./4.*g2_2)*n_CuW_01ux.i + 5./4.*g1*g2*n_CdB_c_01D.i + 3./4.*g2_2*n_CdW_c_01D.i + 5./12.*g1*g2*n_CeB_c_01E.i + 1./4.*g2_2*n_CeW_c_01E.i - 3./4.*g2*n_Clequ1_c_01E_23U.i + 3./8.*g2*n_Cquqd1_c_03D_12Ux.i + 9./4.*g2*n_Cquqd1_c_01U_23D.i + 1./2.*g2*n_Cquqd8_c_03D_12Ux.i, U);
    addz(a, 9./4.*g2*CHW - 15./8.*g1*CHWB - 3./4.*g2_2*CW, 9./4.*g2*CHWtilde - 15./8.*g1*CHWtildeB - 5./12.*g2_2*CWtilde, UuU);
    store(f, iCuW, a);
}
void beta_CuB(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, -1./9.*g1*CHq1_rDdU[k] + (1./4.*g1*g2_2 + 4./3.*g1*g3_2 + 3.*g1*lambda + 8./81.*g1_3)*CHq1_rU[k] + 29./72.*g1*CHq1_rUuU[k] - 1./3.*g1*CHq3_rDdU[k] - 11./24.*g1*CHq3_rUuU[k] - 5./6.*g1*CHu_pDdUx[k] + (-g1*g2_2 + 4./3.*g1*g3_2 + 3.*g1*lambda - 163./324.*g1_3)*CHu_pUx[k] + 5./72.*g1*CHu_pUx_ruU[k] - 79./72.*g1*CHu_pUuUx[k] - 11./12.*g1*CHud_c_T_pDdDx[k] + 25./72.*g1*CHud_c_T_pUuDx[k] + 1./4.*g1*g2*CdW_rdU[k] + (415./48.*g1_2*g2_2 - 55./27.*g1_2*g3_2 - 3.*g1_2*lambda - 71./24.*g1_2*tr_dD - 39./8.*g1_2*tr_eE + 31./24.*g1_2*tr_uU - 11525./1296.*g1_4 - 7.*g2_2*g3_2 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 172./3.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CuB[k] + (-5./3.*g1*g2_2*g3 + 820./27.*g1*g3_3 - 205./81.*g1_3*g3)*CuG[k] + (3./8.*g1*g2_2 - 5./8.*g1_3)*CuH[k] - 5./8.*g1*CuH_pUux[k] + (15./2.*g1*g2*tr_dD - 3./2.*g1*g2*tr_eE + 33./4.*g1*g2*tr_uU - 28./3.*g1*g2*g3_2 + 3.*g1*g2*lambda - 941./144.*g1*g2_3 - 73./144.*g1_3*g2)*CuW[k] + 7./8.*g1*g2*CuW_ruU[k] - 4.*g1*g2*CuW_pDdx[k] + (9./8.*g1*g2_2 - 5./4.*g1*tr_uU + 15./8.*g1_3)*Clequ1_tr01ex[k] + 7./24.*g1*Clequ1_tr01ex_pDdx[k] + (9./4.*g1*g2_2 - 77./4.*g1_3)*Clequ3_tr01ex[k] + 43./2.*g1*Clequ3_tr01eEex[k] - 71./162.*g1_3*Clu_tr011_pUx[k] + 100./81.*g1*g3_2*Cqd8_tr231_rU[k] + (7./9.*g1*g2_2 + 184./81.*g1*g3_2 + 25./243.*g1_3)*Cqq1_tr121_rU[k] + 50./81.*g1_3*Cqq1_tr231_rU[k] + 11./24.*g1*Cqu1_tr12DdU[k] + (100./9.*g1*g3_2 - 5./2.*g1*tr_uU + 25./27.*g1_3)*Cqu1_tr12U[k] - 5./4.*g1*Cqu1_tr12UuU[k] + 11./18.*g1*Cqu8_tr12DdU[k] + (400./27.*g1*g3_2 - 10./3.*g1*tr_uU + 100./81.*g1_3)*Cqu8_tr12U[k] + 26./27.*g1*Cqu8_tr12U_ruU[k] - 5./3.*g1*Cqu8_tr12UuU[k] - 224./81.*g1*g3_2*Cqu8_tr231_rU[k] - 7./12.*g1*Cquqd1_tr01ux_rdU[k] + (-9./32.*g1*g2_2 + 11./3.*g1*g3_2 + 5./8.*g1*tr_uU - 43./288.*g1_3)*Cquqd1_tr03dx_T[k] - 3./16.*g1*Cquqd1_tr03dx_T_pDdx[k] - 3./16.*g1*Cquqd1_tr03dDdx_T[k] + 11./48.*g1*Cquqd1_tr03dUux_T[k] + 1./9.*g1*Cquqd1_tr12u_rdU[k] + (-3./8.*g1*g2_2 + 15./4.*g1*tr_uU - 5./72.*g1_3)*Cquqd1_tr23dx[k] - 7./8.*g1*Cquqd1_tr23dx_pDdx[k] - 5./4.*g1*Cquqd1_tr23dUux[k] + (-3./8.*g1*g2_2 + 7./18.*g1*g3_2 + 5./6.*g1*tr_uU - 43./216.*g1_3)*Cquqd8_tr03dx_T[k] - 1./4.*g1*Cquqd8_tr03dx_T_pDdx[k] - 1./4.*g1*Cquqd8_tr03dDdx_T[k] + 11./36.*g1*Cquqd8_tr03dUux_T[k] + 4./9.*g1*g3_2*Cquqd8_tr23dx[k] - 3./8.*g1*Cud1_tr03dUx_T_pDx[k] + 199./162.*g1_3*Cud1_tr231_pUx[k] - 1./2.*g1*Cud8_tr03dUx_T_pDx[k] + (736./81.*g1*g3_2 + 250./243.*g1_3)*Cuu_tr121_pUx[k] + 250./81.*g1_3*Cuu_tr231_pUx[k])
    SETM(m, 5./2.*dDdU[k] + (25./24.*g1_2 - 39./8.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*dU[k] - dUuU[k])
    slot<1>(a, CdB, m);
    SETM(m, 1./2.*DdU[k] + (-17./9.*g1_2 - 9./4.*g2_2 - 8.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*U[k] - UuU[k])
    slot<1>(a, CdB_c_T_pDx, m);
    SETM(m, (151./144.*g1_2 + 9./16.*g2_2 - 16./3.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU)*Dd[k] + 11./4.*DdDd[k] - DdUu[k] + (-83./144.*g1_2 + 237./16.*g2_2 - 16./3.*g3_2 - 12.*lambda - 45./4.*tr_dD - 15./4.*tr_eE - 45./4.*tr_uU)*Uu[k] - 1./2.*UuDd[k] + 5./4.*UuUu[k])
    slotT<0>(a, CuB, m);
    SETM(m, -1./4.*uDdU[k] + (181./72.*g1_2 + 9.*g2_2 - 32./3.*g3_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*uU[k] + 5./4.*uUuU[k])
    slot<1>(a, CuB, m);
    SETM(m, 1./2.*DdU[k])
    slot<1>(a, CuB_c_T_pUx, m);
    { Mat x;
      SETM(x, -1./9.*g1*CHq1_rU[k] - 1./3.*g1*CHq3_rU[k] + 16./9.*g1*g3*CuG[k] + 3.*g1*Clequ3_tr01ex[k] - 1./3.*g1*Cqu1_tr12U[k] - 4./9.*g1*Cqu8_tr12U[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, 77./72.*g1*CHq1_rU[k] - 1./2.*CdB_rdU[k] - 26./9.*g1*g3*CuG[k] - 5./8.*g1*g2*CuW[k] - 1./36.*g1*Clequ1_tr01ex[k] + 7./9.*g1*Cqu1_tr12U[k] + 28./27.*g1*Cqu8_tr12U[k] + 1./72.*g1*Cquqd1_tr03dx_T[k] + 1./12.*g1*Cquqd1_tr23dx[k] + 1./54.*g1*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, (7./18.*g1*g2_2 - 4.*g1*g3_2 - 3.*g1*lambda - 7./12.*g1_3)*CHq3[k] - 11./24.*g1*CHq3_pUux[k] - 28./9.*g1*g3*CdG_c_T_pDx[k] + 5./4.*g1*g2*CdW_c_T_pDx[k] - 1./2.*CuB_c_T_pDdUx[k] + 7./72.*g1*Cledq_tr01ex_pDx[k] + 1./8.*g1*Clequ1_c_tr01E_T_pUx[k] + 9./2.*g1*Clequ3_c_tr01E_T_pUx[k] + 137./81.*g1_3*Clq1_tr011[k] - g1*Clq1_tr01Eex[k] - 11./9.*g1*g2_2*Clq3_tr011[k] + 3.*g1*Clq3_tr01Eex[k] - 131./162.*g1_3*Cqd1_tr231[k] - 2.*g1*Cqd1_tr23dDx[k] - 11./54.*g1*Cqd8_tr03dx_T_pDx[k] - 455./162.*g1_3*Cqe_tr231[k] - 2.*g1*Cqe_tr23eEx[k] - 3./4.*g1*Cqq1_tr12Dd[k] + 2.*g1*Cqq1_tr23Ddx[k] + (-7./9.*g1*g2_2 + 184./27.*g1*g3_2 + 25./81.*g1_3)*Cqq3_tr121[k] + 9./4.*g1*Cqq3_tr12Dd[k] + 14./3.*g1*g2_2*Cqq3_tr231[k] - 6.*g1*Cqq3_tr23Ddx[k] + 1./4.*g1*Cqu1_tr03ux_T_pUx[k] - 355./81.*g1_3*Cqu1_tr231[k] - 5./2.*g1*Cqu1_tr23uUx[k] + 1./3.*g1*Cqu8_tr03ux_T_pUx[k] - 23./24.*g1*Cquqd1_c_tr01U_T_pDx[k] - 1./8.*g1*Cquqd1_c_tr03D_pUx[k] - 19./72.*g1*Cquqd1_c_tr12Ux_T_pDx[k] - 3./8.*g1*Cquqd1_c_tr23D_T_pUx[k] - 1./6.*g1*Cquqd8_c_tr03D_pUx[k])
      SETM(m, 5./2.*DdD[k] - 2.*UuD[k])
      slotT<0>(x, CdB_c_T, m);
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, -1./36.*g1*CHud_rdU[k] + 415./162.*g1_3*Ceu_tr011[k] - 2.*g1*Ceu_tr01eEx[k] - g1*Clu_tr01Eex[k] - 145./162.*g1_3*Cqu1_tr011[k] + g1*Cqu1_tr01Ddx[k] - 5./2.*g1*Cqu1_tr01Uux[k] - 172./81.*g1*g3_2*Cqu8_tr011[k] - 2.*g1*Cud1_tr23dDx[k] - 140./81.*g1*g3_2*Cud8_tr231[k])
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, (-7./8.*g1*g2_2 - 4./3.*g1*g3_2 + 79./72.*g1_3)*CHud_c_T[k] - 1./24.*g1*CHud_c_T_ruU[k] - 11./72.*g1*Cqd1_tr03dx_T_rU[k])
      SETM(m, -19./54.*g1*U[k])
      slot<1>(x, Cquqd8_c_tr12Ux_T, m);
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 5./2.*CdB_pDdx[k] - 7./36.*g1*Cledq_c_tr01E_T[k] + 7./18.*g1*Cqd1_tr12D[k] + 14./27.*g1*Cqd8_tr12D[k] + 4./27.*g1*Cquqd8_tr12u[k])
      slot<1>(a, x, dU); }
    { Mat x;
      SETM(x, -3.*CuB_pUux[k] - 70./9.*g1*g3*CuG[k] - 5./8.*g1*CuH[k] + 11./72.*g1*Clequ1_tr01ex[k] + 13./18.*g1*Cqu1_tr12U[k] - 11./144.*g1*Cquqd1_tr03dx_T[k] - 11./24.*g1*Cquqd1_tr23dx[k] - 11./108.*g1*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uU); }
    addz(a, -19./12.*g1*CHB + 1./6.*g1*CHD - 15./8.*g2*CHWB - 1./3.*g1*CHbox, -23./12.*g1*CHBtilde - 3./8.*g2*CHWtildeB, DdU);
    addz(a, -10.*g1*g3_3*CG + (-5./8.*g1*g2_2 + 40./3.*g1*g3_2 + 5.*g1*lambda + 5./2.*g1*tr_dD + 5./6.*g1*tr_eE + 5./2.*g1*tr_uU + 415./108.*g1_3)*CHB + (-3./16.*g1*g2_2 - 25./144.*g1_3)*CHD + 20./3.*g1*g3_2*CHG + 5./8.*g1*g2_2*CHW + (-43./16.*g1_2*g2 - 12.*g2*g3_2 - 3./2.*g2*lambda - 9./4.*g2*tr_dD - 3./4.*g2*tr_eE - 9./4.*g2*tr_uU + 425./48.*g2_3)*CHWB + (1./8.*g1*g2_2 + 55./72.*g1_3)*CHbox + 15./4.*g1*g2_3*CW - 5./18.*g1_3*n_CHd_011.r - 25./18.*g1_3*n_CHe_011.r + 10./9.*g1_3*n_CHl1_011.r + 2.*g1*g2_2*n_CHl3_011.r - 25./9.*g1_3*n_CHu_011.r + (5./12.*g1_2 + 9./4.*g2_2)*n_CdB_01dx.r + (5./4.*g1_2 + 3./4.*g2_2)*n_CeB_01ex.r - 5./2.*g1*n_Cqu1_03ux_12U.r - 10./3.*g1*n_Cqu8_03ux_12U.r + (125./12.*g1_2 + 27./4.*g2_2)*n_CuB_01ux.r + 15./2.*g1*g2*n_CuW_01ux.r + 5./12.*g1_2*n_CdB_c_01D.r - 3./4.*g1*g2*n_CdW_c_01D.r + 5./4.*g1_2*n_CeB_c_01E.r - 9./4.*g1*g2*n_CeW_c_01E.r - 5./4.*g1*n_Clequ1_c_01E_23U.r + 5./8.*g1*n_Cquqd1_c_03D_12Ux.r + 15./4.*g1*n_Cquqd1_c_01U_23D.r + 5./6.*g1*n_Cquqd8_c_03D_12Ux.r, -130./9.*g1*g3_3*CGtilde + (-5./8.*g1*g2_2 + 40./3.*g1*g3_2 + 5.*g1*lambda + 5./2.*g1*tr_dD + 5./6.*g1*tr_eE + 5./2.*g1*tr_uU + 415./108.*g1_3)*CHBtilde + 20./3.*g1*g3_2*CHGtilde + 5./8.*g1*g2_2*CHWtilde + (-43./16.*g1_2*g2 - 12.*g2*g3_2 - 3./2.*g2*lambda - 9./4.*g2*tr_dD - 3./4.*g2*tr_eE - 9./4.*g2*tr_uU + 425./48.*g2_3)*CHWtildeB + 25./12.*g1*g2_3*CWtilde - 5./18.*g1_3*n_CHd_011.i - 25./18.*g1_3*n_CHe_011.i + 10./9.*g1_3*n_CHl1_011.i + 2.*g1*g2_2*n_CHl3_011.i - 25./9.*g1_3*n_CHu_011.i + (5./12.*g1_2 + 9./4.*g2_2)*n_CdB_01dx.i + (5./4.*g1_2 + 3./4.*g2_2)*n_CeB_01ex.i - 5./2.*g1*n_Cqu1_03ux_12U.i - 10./3.*g1*n_Cqu8_03ux_12U.i + (125./12.*g1_2 + 27./4.*g2_2)*n_CuB_01ux.i + 15./2.*g1*g2*n_CuW_01ux.i + 5./12.*g1_2*n_CdB_c_01D.i - 3./4.*g1*g2*n_CdW_c_01D.i + 5./4.*g1_2*n_CeB_c_01E.i - 9./4.*g1*g2*n_CeW_c_01E.i - 5./4.*g1*n_Clequ1_c_01E_23U.i + 5./8.*g1*n_Cquqd1_c_03D_12Ux.i + 15./4.*g1*n_Cquqd1_c_01U_23D.i + 5./6.*g1*n_Cquqd8_c_03D_12Ux.i, U);
    addz(a, 21./4.*g1*CHB - 1./8.*g1*CHD - 9./8.*g2*CHWB + 3./2.*g1*CHbox, 21./4.*g1*CHBtilde - 9./8.*g2*CHWtildeB, UuU);
    store(f, iCuB, a);
}
void beta_CdG(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (35./54.*g1_2*g3 + 3./2.*g2_2*g3)*CHd_pDx[k] + 11./6.*g3*CHd_pDdDx[k] - g3*CHd_pUuDx[k] - 19./6.*g3*CHq1_rDdD[k] + 2./3.*g3*CHq1_rUuD[k] - 1./2.*g3*CHq3_rDdD[k] - 2.*g3*CHq3_rUuD[k] - 7./6.*g3*CHud_pDdUx[k] + 2.*g3*CHud_pUuUx[k] + (-11./4.*g1*g2_2*g3 - 13./9.*g1*g3_3 + 205./36.*g1_3*g3)*CdB[k] - 7./6.*g1*g3*CdB_pDdx[k] + 7./3.*g1*g3*CdB_pUux[k] + (5./12.*g1_2*g2_2 + 104./27.*g1_2*g3_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 2219./648.*g1_4 + 7.*g2_2*g3_2 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 14.*g3_2*tr_uU + 128./9.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CdG[k] + (19./12.*g1_2*g2*g3 + 13.*g2*g3_3 + 167./12.*g2_3*g3)*CdW[k] - 3./2.*g2*g3*CdW_rdD[k] - 15.*g2*g3*CdW_pUux[k] - 3.*g2*g3*CuW_ruD[k] + (-16./27.*g1_2*g3 + 6.*g3_3)*Cdd_tr231_pDx[k] - 8./27.*g1_2*g3*Cld_tr011_pDx[k] - 4./3.*g2_2*g3*Clq3_tr011_rD[k] + (-10./9.*g1_2*g3 + 8./3.*g3_3)*Cqd1_tr12D[k] - 3.*g3*Cqd1_tr12DdD[k] + 1./2.*g3*Cqd1_tr12UuD[k] + (4./27.*g1_2*g3 - 3.*g3_3)*Cqd1_tr231_rD[k] + (29./108.*g1_2*g3 + 9./4.*g2_2*g3 - 22./9.*g3_3)*Cqd8_tr12D[k] + 1./2.*g3*Cqd8_tr12DdD[k] - 1./12.*g3*Cqd8_tr12UuD[k] - 3.*g3*Cqq1_tr12Uu_rD[k] + (-8./27.*g1_2*g3 + 12.*g3_3)*Cqq1_tr231_rD[k] + 9.*g3*Cqq3_tr12Uu_rD[k] - 2./3.*g3*Cqu1_tr12U_ruD[k] + (-8./27.*g1_2*g3 - 3.*g3_3)*Cqu1_tr231_rD[k] + (1./3.*g1_2*g3 - 43./27.*g3_3)*Cqu8_tr231_rD[k] - 4.*g3_3*Cquqd1_tr01ux[k] + (-7./8.*g1_2*g3 - 9./8.*g2_2*g3 - 19./2.*g3_3)*Cquqd1_tr12u[k] + 3./4.*g3*Cquqd1_tr12u_pUux[k] - 5./4.*g3*Cquqd1_tr12uDd[k] + 15./4.*g3*Cquqd1_tr12uUu[k] + g3*Cquqd1_tr23dx_ruD[k] + (5./36.*g1_2*g3 + 3./4.*g2_2*g3 - 5./3.*g3_3)*Cquqd8_tr01ux[k] - 1./2.*g3*Cquqd8_tr01uDdx[k] + (-1./6.*g1_2*g3 - 3./2.*g2_2*g3 + 7./3.*g3_3)*Cquqd8_tr12u[k] + 1./4.*g3*Cquqd8_tr12u_pUux[k] + 5./24.*g3*Cquqd8_tr12uDd[k] - 5./8.*g3*Cquqd8_tr12uUu[k] + (16./27.*g1_2*g3 + 3.*g3_3)*Cud1_tr011_pDx[k] - 3./2.*g3*Cud1_tr12uD_pUx[k])
    SETM(m, (635./144.*g1_2 + 237./16.*g2_2 + 7./3.*g3_2 - 12.*lambda - 45./4.*tr_dD - 15./4.*tr_eE - 45./4.*tr_uU)*Dd[k] + 5./4.*DdDd[k] - 1./2.*DdUu[k] + (-301./144.*g1_2 + 9./16.*g2_2 - 47./3.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU)*Uu[k] - UuDd[k] + 11./4.*UuUu[k])
    slotT<0>(a, CdG, m);
    SETM(m, (40./9.*g1_2 + 9.*g2_2 + 8./3.*g3_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*dD[k] + 5./4.*dDdD[k] - 1./4.*dUuD[k])
    slot<1>(a, CdG, m);
    SETM(m, (-5./8.*g1_2 - 39./8.*g2_2 - 16.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*uD[k] - uDdD[k] + 5./2.*uUuD[k])
    slot<1>(a, CuG, m);
    SETM(m, -2.*DdU[k] + (-3./4.*g1_2 - 9./4.*g2_2 - 17./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*U[k] + 5./2.*UuU[k])
    slotT<0>(a, CuG_c_T_rD, m);
    SETM(m, -DdD[k] + 1./2.*UuD[k])
    slot<1>(a, CuG_c_T_pUx, m);
    { Mat x;
      SETM(x, 5./6.*g3*CHd_pDx[k] + 1./2.*g3*CHud_pUx[k] + 19./6.*g1*g3*CdB[k] - 3.*CdG_pDdx[k] - 3./2.*g3*CdH[k] - 1./6.*g3*Cledq_c_tr01E_T[k] + 4./3.*g3*Cqd1_tr12D[k] + 5./18.*g3*Cqd8_tr12D[k] - 1./2.*g3*Cquqd1_tr01ux[k] - 1./12.*g3*Cquqd1_tr12u[k] - 1./9.*g3*Cquqd8_tr12u[k])
      slot<1>(a, x, dD); }
    { Mat x;
      SETM(x, (-31./54.*g1_2*g3 - 3./2.*g2_2*g3)*CHq1[k] + (-3./2.*g1_2*g3 + 5./6.*g2_2*g3)*CHq3[k] - 1./2.*g3*CHq3_pDdx[k] + 5./3.*g1*g3*CuB_c_T_pUx[k] + 3.*g2*g3*CuW_c_T_pUx[k] - 1./2.*g3*Cledq_tr01ex_pDx[k] + 1./6.*g3*Clequ1_c_tr01E_T_pUx[k] + 4./27.*g1_2*g3*Clq1_tr011[k] + g3*Cqd1_tr03dx_T_pDx[k] + 4./3.*g3*Cqd8_tr03dx_T_pDx[k] + (-1./6.*g1_2*g3 - 43./27.*g3_3)*Cqd8_tr231[k] - g3*Cqd8_tr23dDx[k] + 4./27.*g1_2*g3*Cqe_tr231[k] + (-31./81.*g1_2*g3 + 5./3.*g2_2*g3 + 152./27.*g3_3)*Cqq1_tr121[k] + (-31./27.*g1_2*g3 - 5./3.*g2_2*g3 + 152./9.*g3_3)*Cqq3_tr121[k] - 8.*g2_2*g3*Cqq3_tr231[k] + 19./36.*g3*Cqu8_tr03ux_T_pUx[k] + g3*Cqu8_tr23uUx[k] - 3./2.*g3*Cquqd1_c_tr01U_T_pDx[k] - 5./6.*g3*Cquqd1_c_tr03D_pUx[k] + 1./2.*g3*Cquqd1_c_tr12Ux_T_pDx[k])
      SETM(m, -1./2.*UuD[k])
      slotT<0>(x, CdG_c_T, m);
      { Mat y;
        SETM(y, -1./2.*g3*Cquqd1_c_tr23D_T[k] + 1./72.*g3*Cquqd8_c_tr03D[k] - 1./2.*g3*Cquqd8_c_tr23D_T[k])
        slotT<0>(x, y, U); }
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, -7./6.*g3*CHq1_rD[k] - 3./2.*g3*CdH[k] - 3./2.*g2*g3*CdW[k] - 1./3.*g3*Cledq_c_tr01E_T[k] + 8./3.*g3*Cqd1_tr12D[k] + 5./9.*g3*Cqd8_tr12D[k] - g3*Cquqd1_tr01ux[k] - 1./6.*g3*Cquqd1_tr12u[k] - 2./9.*g3*Cquqd8_tr12u[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, 2./3.*g3*CHq1_rD[k] - 2.*g3*CHq3_rD[k] + 1./2.*g3*Cledq_c_tr01E_T[k] - 2.*g3*Cqd1_tr12D[k] + 1./3.*g3*Cqd8_tr12D[k] + 3./2.*g3*Cquqd1_tr01ux[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, (-1./2.*g1_2*g3 + 3./2.*g2_2*g3)*CHud[k] - 1./6.*g3*Cqu1_tr03ux_T_rD[k] + 1./4.*g3*Cud8_tr12uD[k])
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, 1./3.*g3*CHud_c_T_pDx[k] - 1./2.*CuG_pDdx[k] + 5./2.*CuG_pUux[k] - 1./3.*g3*Clequ1_tr01ex[k] + 11./18.*g3*Cqu8_tr12U[k] + 2./3.*g3*Cquqd1_tr03dx_T[k] + 5./36.*g3*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uD); }
    { Mat x;
      SETM(x, (-16./81.*g1_2*g3 + 152./27.*g3_3)*Cdd_tr121[k] - 8./27.*g1_2*g3*Ced_tr011[k] + (8./27.*g1_2*g3 - 6.*g3_3)*Cqd1_tr011[k] - 86./27.*g3_3*Cqd8_tr011[k] - g3*Cqd8_tr01Ddx[k] + g3*Cqd8_tr01Uux[k] - 11./24.*g3*Cquqd8_c_tr12Ux_T_rD[k] + 49./54.*g3_3*Cud8_tr011[k] + g3*Cud8_tr01uUx[k])
      SETM(m, 1./2.*UuD[k])
      slot<1>(x, CdG_c_T, m);
      slotT<0>(a, x, D); }
    addz(a, (-25./8.*g1_2*g3_2 - 135./8.*g2_2*g3_2 + 144.*g3_4)*CG - 1./6.*g1_2*g3*CHB + (-11./6.*g1_2*g3 - 3./2.*g2_2*g3 + 12.*g3*lambda + 6.*g3*tr_dD + 2.*g3*tr_eE + 6.*g3*tr_uU - 80./3.*g3_3)*CHG + 3./2.*g2_2*g3*CHW - 3./2.*g1*g2*g3*CHWB - 9./2.*g2_3*g3*CW + 2.*g3_3*n_CHd_011.r - 4.*g3_3*n_CHq1_011.r + 2.*g3_3*n_CHu_011.r + 10.*g3_2*n_CdG_01dx.r - 2.*g3_2*n_CuG_01ux.r - 2.*g3_2*n_CuG_c_01U.r, (-193./72.*g1_2*g3_2 - 135./8.*g2_2*g3_2 + 482./3.*g3_4)*CGtilde - 1./6.*g1_2*g3*CHBtilde + (-11./6.*g1_2*g3 - 3./2.*g2_2*g3 + 12.*g3*lambda + 6.*g3*tr_dD + 2.*g3*tr_eE + 6.*g3*tr_uU - 224./3.*g3_3)*CHGtilde + 3./2.*g2_2*g3*CHWtilde - 3./2.*g1*g2*g3*CHWtildeB - 5./2.*g2_3*g3*CWtilde + 2.*g3_3*n_CHd_011.i - 4.*g3_3*n_CHq1_011.i + 2.*g3_3*n_CHu_011.i + 10.*g3_2*n_CdG_01dx.i - 2.*g3_2*n_CuG_01ux.i - 2.*g3_2*n_CuG_c_01U.i, D);
    addz(a, -27.*g3_2*CG + 15.*g3*CHG + 3.*g3*CHbox, -30.*g3_2*CGtilde + 15.*g3*CHGtilde, DdD);
    addz(a, 45./2.*g3_2*CG - 1./2.*g3*CHD - 5.*g3*CHG + g3*CHbox, 29./2.*g3_2*CGtilde - g3*CHGtilde, UuD);
    store(f, iCdG, a);
}
void beta_CdW(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (-5./36.*g1_2*g2 + 4./3.*g2*g3_2 + g2*lambda + 1./4.*g2_3)*CHd_pDx[k] - 3./8.*g2*CHd_pDdDx[k] + 1./2.*g2*CHd_pUuDx[k] + 1./24.*g2*CHq1_rDdD[k] - 5./12.*g2*CHq1_rUuD[k] + (5./6.*g1_2*g2 + 4.*g2*g3_2 + 3.*g2*lambda - 29./6.*g2_3)*CHq3_rD[k] - 17./8.*g2*CHq3_rDdD[k] + 7./4.*g2*CHq3_rUuD[k] + 3./8.*g2*CHud_pDdUx[k] + (1./36.*g1_2*g2 + 4./3.*g2*g3_2 + g2*lambda + 1./4.*g2_3)*CHud_pUx[k] - 1./4.*g2*CHud_pUuUx[k] + (-7./4.*g1*g2*tr_dD - 5./4.*g1*g2*tr_eE - 1./2.*g1*g2*tr_uU - 4./9.*g1*g2*g3_2 - g1*g2*lambda + 19./48.*g1*g2_3 - 395./144.*g1_3*g2)*CdB[k] - 11./24.*g1*g2*CdB_rdD[k] - 5./24.*g1*g2*CdB_pDdx[k] - 4./3.*g1*g2*CdB_pUux[k] + (7./27.*g1_2*g2*g3 + 164./9.*g2*g3_3 - 7./3.*g2_3*g3)*CdG[k] - 2./3.*g2*g3*CdG_rdD[k] - 14./3.*g2*g3*CdG_pDdx[k] - 8./3.*g2*g3*CdG_pUux[k] + (1./24.*g1_2*g2 - 3./8.*g2_3)*CdH[k] + 1./8.*g2*CdH_pDdx[k] + (1./16.*g1_2*g2_2 + 13./27.*g1_2*g3_2 + 25./24.*g1_2*tr_dD + 25./8.*g1_2*tr_eE + 85./24.*g1_2*tr_uU + 2219./648.*g1_4 + 9.*g2_2*g3_2 - 3.*g2_2*lambda - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 3./8.*g2_2*tr_uU + 763./48.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 172./3.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CdW[k] + (1./48.*g1_2*g2 + 3./4.*g2*tr_dD + 5./16.*g2_3)*Cledq_c_tr01E_T[k] + (-5./18.*g1_2*g2 + 20./3.*g2*g3_2 - 3./2.*g2*tr_dD + 1./2.*g2_3)*Cqd1_tr12D[k] + 1./6.*g2*Cqd1_tr12D_rdD[k] - 3./4.*g2*Cqd1_tr12DdD[k] + 3./8.*g2*Cqd1_tr12UuD[k] + 13./54.*g1_2*g2*Cqd1_tr231_rD[k] + (-10./27.*g1_2*g2 + 80./9.*g2*g3_2 - 2.*g2*tr_dD + 2./3.*g2_3)*Cqd8_tr12D[k] - g2*Cqd8_tr12DdD[k] + 1./2.*g2*Cqd8_tr12UuD[k] - 8./27.*g2*g3_2*Cqd8_tr231_rD[k] + (-20./81.*g1_2*g2 + 184./27.*g2*g3_2 + 4./3.*g2_3)*Cqq1_tr121_rD[k] + (-13./27.*g1_2*g2 + 3.*g2_3)*Cqq1_tr231_rD[k] + (-2./27.*g1_2*g2 - 104./9.*g2*g3_2 + 2./3.*g2_3)*Cqq3_tr121_rD[k] - 9./4.*g2*Cqq3_tr12Uu_rD[k] + 2./9.*g2*Cqu8_tr12U_ruD[k] - 8./27.*g2*g3_2*Cqu8_tr231_rD[k] + (-5./24.*g1_2*g2 + 9./4.*g2*tr_dD + 9./8.*g2_3)*Cquqd1_tr01ux[k] - 9./8.*g2*Cquqd1_tr01ux_pUux[k] - 3./4.*g2*Cquqd1_tr01uDdx[k] + (7./32.*g1_2*g2 + 3.*g2*g3_2 + 3./8.*g2*tr_dD + 41./32.*g2_3)*Cquqd1_tr12u[k] + 3./16.*g2*Cquqd1_tr12uDd[k] - 9./16.*g2*Cquqd1_tr12uUu[k] + 4./3.*g2*g3_2*Cquqd8_tr01ux[k] - 7./18.*g2*Cquqd8_tr03dx_T_ruD[k] + (7./24.*g1_2*g2 + 5./2.*g2*g3_2 + 1./2.*g2*tr_dD + 41./24.*g2_3)*Cquqd8_tr12u[k] - 1./12.*g2*Cquqd8_tr12u_pUux[k] + 1./4.*g2*Cquqd8_tr12uDd[k] - 3./4.*g2*Cquqd8_tr12uUu[k] - 1./6.*g2*Cud8_tr12uD_pUx[k])
    SETM(m, (119./144.*g1_2 + 63./16.*g2_2 - 16./3.*g3_2 - 4.*lambda - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] + 7./4.*DdDd[k] + (707./144.*g1_2 + 129./16.*g2_2 - 16./3.*g3_2 - 8.*lambda - 33./4.*tr_dD - 11./4.*tr_eE - 33./4.*tr_uU)*Uu[k] + UuDd[k] - 13./4.*UuUu[k])
    slotT<0>(a, CdW, m);
    SETM(m, (40./9.*g1_2 + 103./8.*g2_2 - 32./3.*g3_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*dD[k] + 5./4.*dDdD[k] - 1./4.*dUuD[k])
    slot<1>(a, CdW, m);
    SETM(m, -1./2.*UuD[k])
    slot<1>(a, CdW_c_T_pDx, m);
    SETM(m, (-5./8.*g1_2 + 39./8.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*uD[k] - uDdD[k] + 5./2.*uUuD[k])
    slot<1>(a, CuW, m);
    { Mat x;
      SETM(x, 3./8.*g2*CHd_rdD[k] + 1./9.*g1_2*g2*Cdd_tr121[k] + 1./3.*g1_2*g2*Cdd_tr231[k] + 1./6.*g1_2*g2*Ced_tr011[k] - 1./4.*g2*Ced_tr01eEx[k] + (1./6.*g1_2*g2 - g2_3)*Cld_tr011[k] - 1./4.*g2*Cld_tr01Eex[k] + 1./24.*g2*Cledq_tr01ex_rD[k] + (-1./6.*g1_2*g2 - 3.*g2_3)*Cqd1_tr011[k] - 3./2.*g2*Cqd1_tr01Ddx[k] - 3.*g2*Cqd1_tr01Uux[k] - 1./18.*g2*Cquqd8_c_tr12Ux_T_rD[k] - 1./3.*g1_2*g2*Cud1_tr011[k])
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, (-23./54.*g1_2*g2 + 4./3.*g2*g3_2 + g2*lambda + 5./2.*g2_3)*CHq1[k] + 19./24.*g2*CHq1_pDdx[k] - 3./8.*g2*CHq3_pDdx[k] - 4.*g2*g3*CuG_c_T_pUx[k] - 1./24.*g2*Clequ1_c_tr01E_T_pUx[k] + (13./54.*g1_2*g2 + 1./2.*g2_3)*Clq1_tr011[k] - 1./4.*g2*Clq1_tr01Eex[k] + (1./2.*g1_2*g2 + 5./6.*g2_3)*Clq3_tr011[k] + 1./4.*g2*Clq3_tr01Eex[k] - 1./12.*g2*Cqd1_tr03dx_T_pDx[k] - 3./2.*g2*Cqd1_tr23dDx[k] - 1./9.*g2*Cqd8_tr03dx_T_pDx[k] + 13./54.*g1_2*g2*Cqe_tr231[k] - 1./4.*g2*Cqe_tr23eEx[k] + g2*Cqq1_tr12Dd[k] - 5./4.*g2*Cqq1_tr12Uu[k] - 6.*g2*Cqq1_tr23Uux[k] - g2*Cqq3_tr12Dd[k] + (-g1_2*g2 + 5.*g2_3)*Cqq3_tr231[k] + 6.*g2*Cqq3_tr23Ddx[k] + 1./24.*g2*Cqu1_tr03ux_T_pUx[k] - 13./27.*g1_2*g2*Cqu1_tr231[k] + 1./18.*g2*Cqu8_tr03ux_T_pUx[k] + 1./8.*g2*Cquqd1_c_tr01U_T_pDx[k] - 7./24.*g2*Cquqd1_c_tr03D_pUx[k] - 1./24.*g2*Cquqd1_c_tr12Ux_T_pDx[k])
      SETM(m, 1./2.*UuD[k])
      slotT<0>(x, CdW_c_T, m);
      SETM(m, DdU[k] - 1./2.*UuU[k])
      slotT<0>(x, CuW_c_T, m);
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, -2./3.*g2*CHq1_rD[k] + g2*CHq3_rD[k] - 1./2.*g2*CdH[k] - 2.*CdW_rdD[k] - CuW_ruD[k] - 3./8.*g2*Cledq_c_tr01E_T[k] + g2*Cqd1_tr12D[k] + 4./3.*g2*Cqd8_tr12D[k] - 1./16.*g2*Cquqd1_tr12u[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, 1./4.*g2*CHu_ruD[k] - 1./4.*g1*g2*CuB_c_T_rD[k] - 1./8.*g2*Cud1_tr12uD[k])
      SETM(m, (3./4.*g1_2 + 2.*g2_2 + 8.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*D[k] - DdD[k] + 1./2.*UuD[k])
      slot<1>(x, CuW_c_T, m);
      { Mat y;
        SETM(y, 3./2.*g2*Clequ3_c_tr01E_T[k] - 5./8.*g2*Cquqd1_c_tr23D_T[k] - 7./18.*g2*Cquqd8_c_tr03D[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, 1./8.*g2*CHud_pUx[k] - 1./8.*g2*CdH[k] - 2.*CdW_pDdx[k] + 1./24.*g2*Cledq_c_tr01E_T[k] + 2./9.*g2*Cqd8_tr12D[k] + 1./8.*g2*Cquqd1_tr01ux[k] + 1./48.*g2*Cquqd1_tr12u[k] + 1./36.*g2*Cquqd8_tr12u[k])
      slot<1>(a, x, dD); }
    { Mat x;
      SETM(x, -g1*g2*CuB[k] - 1./4.*g2*CuH[k] + 1./3.*g2*Clequ1_tr01ex[k] + g2*Clequ3_tr01ex[k] + 1./6.*g2*Cqu1_tr12U[k] - 7./24.*g2*Cquqd1_tr03dx_T[k] - g2*Cquqd1_tr23dx[k])
      slot<1>(a, x, uD); }
    addz(a, -6.*g2*g3_3*CG - 1./24.*g1_2*g2*CHB + (-1./144.*g1_2*g2 - 1./16.*g2_3)*CHD + 4.*g2*g3_2*CHG + (-11./24.*g1_2*g2 + 8.*g2*g3_2 + 3.*g2*lambda + 3./2.*g2*tr_dD + 1./2.*g2*tr_eE + 3./2.*g2*tr_uU - 271./36.*g2_3)*CHW + (27./16.*g1*g2_2 - 4./3.*g1*g3_2 - 1./6.*g1*lambda - 1./4.*g1*tr_dD - 1./12.*g1*tr_eE - 1./4.*g1*tr_uU - 61./432.*g1_3)*CHWB + (1./72.*g1_2*g2 + 3./8.*g2_3)*CHbox + (23./12.*g1_2*g2_2 - 10.*g2_2*g3_2 + 35./2.*g2_4)*CW - 1./18.*g1_2*g2*n_CHd_011.r - 1./18.*g1_2*g2*n_CHe_011.r + (-1./18.*g1_2*g2 - 1./2.*g2_3)*n_CHl1_011.r + (-1./6.*g1_2*g2 - 1./2.*g2_3)*n_CHl3_011.r + (1./18.*g1_2*g2 - 3./2.*g2_3)*n_CHq1_011.r + (1./6.*g1_2*g2 - 3./2.*g2_3)*n_CHq3_011.r + 1./9.*g1_2*g2*n_CHu_011.r - 1./2.*g1*g2*n_CdB_01dx.r + (1./4.*g1_2 + 21./4.*g2_2)*n_CdW_01dx.r - 1./6.*g1*g2*n_CeB_01ex.r + (3./4.*g1_2 + 7./4.*g2_2)*n_CeW_01ex.r + 3./4.*g2*n_Cledq_01ex_23Dx.r - 3./2.*g2*n_Cqd1_03dx_12D.r - 2.*g2*n_Cqd8_03dx_12D.r + (-5./12.*g1_2 + 3./4.*g2_2)*n_CuW_01ux.r + 3./8.*g2*n_Cquqd1_c_03D_12Ux.r + 9./4.*g2*n_Cquqd1_c_01U_23D.r + 1./2.*g2*n_Cquqd8_c_03D_12Ux.r - 1./4.*g1*g2*n_CuB_c_01U.r + 3./4.*g2_2*n_CuW_c_01U.r, -26./3.*g2*g3_3*CGtilde - 1./24.*g1_2*g2*CHBtilde + 4.*g2*g3_2*CHGtilde + (-11./24.*g1_2*g2 + 8.*g2*g3_2 + 3.*g2*lambda + 3./2.*g2*tr_dD + 1./2.*g2*tr_eE + 3./2.*g2*tr_uU - 559./36.*g2_3)*CHWtilde + (27./16.*g1*g2_2 - 4./3.*g1*g3_2 - 1./6.*g1*lambda - 1./4.*g1*tr_dD - 1./12.*g1*tr_eE - 1./4.*g1*tr_uU - 61./432.*g1_3)*CHWtildeB + (173./108.*g1_2*g2_2 - 58./9.*g2_2*g3_2 + 92./9.*g2_4)*CWtilde - 1./18.*g1_2*g2*n_CHd_011.i - 1./18.*g1_2*g2*n_CHe_011.i + (-1./18.*g1_2*g2 - 1./2.*g2_3)*n_CHl1_011.i + (-1./6.*g1_2*g2 - 1./2.*g2_3)*n_CHl3_011.i + (1./18.*g1_2*g2 - 3./2.*g2_3)*n_CHq1_011.i + (1./6.*g1_2*g2 - 3./2.*g2_3)*n_CHq3_011.i + 1./9.*g1_2*g2*n_CHu_011.i - 1./2.*g1*g2*n_CdB_01dx.i + (1./4.*g1_2 + 21./4.*g2_2)*n_CdW_01dx.i - 1./6.*g1*g2*n_CeB_01ex.i + (3./4.*g1_2 + 7./4.*g2_2)*n_CeW_01ex.i + 3./4.*g2*n_Cledq_01ex_23Dx.i - 3./2.*g2*n_Cqd1_03dx_12D.i - 2.*g2*n_Cqd8_03dx_12D.i + (-5./12.*g1_2 + 3./4.*g2_2)*n_CuW_01ux.i + 3./8.*g2*n_Cquqd1_c_03D_12Ux.i + 9./4.*g2*n_Cquqd1_c_01U_23D.i + 1./2.*g2*n_Cquqd8_c_03D_12Ux.i - 1./4.*g1*g2*n_CuB_c_01U.i + 3./4.*g2_2*n_CuW_c_01U.i, D);
    addz(a, 9./4.*g2*CHW - 3./8.*g1*CHWB - 3./4.*g2_2*CW, 9./4.*g2*CHWtilde - 3./8.*g1*CHWtildeB - 5./12.*g2_2*CWtilde, DdD);
    addz(a, -1./8.*g2*CHD - 1./4.*g2*CHW + 13./24.*g1*CHWB + 1./2.*g2*CHbox - 27./4.*g2_2*CW, -5./4.*g2*CHWtilde + 11./8.*g1*CHWtildeB - 23./4.*g2_2*CWtilde, UuD);
    store(f, iCdW, a);
}
void beta_CdB(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, lambda_2 = c.lambda_2, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (-1./2.*g1*g2_2 + 4./3.*g1*g3_2 + 3.*g1*lambda - 115./324.*g1_3)*CHd_pDx[k] - 35./72.*g1*CHd_pDdDx[k] - 7./6.*g1*CHd_pUuDx[k] + (-1./4.*g1*g2_2 + 4./3.*g1*g3_2 + 3.*g1*lambda - 19./81.*g1_3)*CHq1_rD[k] - 47./72.*g1*CHq1_rDdD[k] + 1./9.*g1*CHq1_rUuD[k] + 7./24.*g1*CHq3_rDdD[k] - 1./3.*g1*CHq3_rUuD[k] - 53./72.*g1*CHud_pDdUx[k] + 19./12.*g1*CHud_pUuUx[k] + (319./48.*g1_2*g2_2 + 365./27.*g1_2*g3_2 - 3.*g1_2*lambda - 29./24.*g1_2*tr_dD + 19./8.*g1_2*tr_eE - 155./24.*g1_2*tr_uU + 12751./1296.*g1_4 - 7.*g2_2*g3_2 + 45./8.*g2_2*tr_dD + 15./8.*g2_2*tr_eE + 45./8.*g2_2*tr_uU - 23./4.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU + 172./3.*g3_4 + 6.*lambda_2 - 27./4.*tr_dDdD + 3./2.*tr_dUuD - 9./4.*tr_eEeE - 27./4.*tr_uUuU)*CdB[k] - 1./2.*CdB_c_T_pUuDx_rD[k] + (1./3.*g1*g2_2*g3 - 164./27.*g1*g3_3 - 7./81.*g1_3*g3)*CdG[k] + (-3./8.*g1*g2_2 + 1./8.*g1_3)*CdH[k] + 1./8.*g1*CdH_pDdx[k] + (-21./4.*g1*g2*tr_dD - 15./4.*g1*g2*tr_eE - 3./2.*g1*g2*tr_uU - 4./3.*g1*g2*g3_2 - 3.*g1*g2*lambda + 1609./144.*g1*g2_3 + 221./144.*g1_3*g2)*CdW[k] - 11./8.*g1*g2*CdW_rdD[k] + 1./8.*g1*g2*CdW_pDdx[k] + (-368./81.*g1*g3_2 + 43./243.*g1_3)*Cdd_tr121_pDx[k] + 43./162.*g1_3*Cld_tr011_pDx[k] + (-3./16.*g1*g2_2 - 1./4.*g1*tr_dD - 11./48.*g1_3)*Cledq_c_tr01E_T[k] - 11./36.*g1*Clequ1_tr01ex_ruD[k] - 43./162.*g1_3*Cqd1_tr011_pDx[k] + (-20./9.*g1*g3_2 + 1./2.*g1*tr_dD + 5./54.*g1_3)*Cqd1_tr12D[k] + 1./4.*g1*Cqd1_tr12DdD[k] - 7./24.*g1*Cqd1_tr12UuD[k] + (-80./27.*g1*g3_2 + 2./3.*g1*tr_dD + 10./81.*g1_3)*Cqd8_tr12D[k] + 1./3.*g1*Cqd8_tr12DdD[k] - 7./18.*g1*Cqd8_tr12UuD[k] + (-2./9.*g1*g2_2 + 184./81.*g1*g3_2 - 29./243.*g1_3)*Cqq1_tr121_rD[k] - 1./4.*g1*Cqq1_tr12Uu_rD[k] + 3./4.*g1*Cqq3_tr12Uu_rD[k] - 11./18.*g1*Cqu1_tr12U_ruD[k] + 77./81.*g1_3*Cqu1_tr231_rD[k] - 22./27.*g1*Cqu8_tr12U_ruD[k] + (15./8.*g1*g2_2 - 3./4.*g1*tr_dD + 25./72.*g1_3)*Cquqd1_tr01ux[k] + 1./4.*g1*Cquqd1_tr01uDdx[k] + (-3./32.*g1*g2_2 - 7./3.*g1*g3_2 - 1./8.*g1*tr_dD - 5./32.*g1_3)*Cquqd1_tr12u[k] - 31./48.*g1*Cquqd1_tr12uDd[k] + 23./16.*g1*Cquqd1_tr12uUu[k] + 11./12.*g1*Cquqd1_tr23dx_ruD[k] - 20./9.*g1*g3_2*Cquqd8_tr01ux[k] + (-1./8.*g1*g2_2 - 83./18.*g1*g3_2 - 1./6.*g1*tr_dD - 5./24.*g1_3)*Cquqd8_tr12u[k] - 31./36.*g1*Cquqd8_tr12uDd[k] + 23./12.*g1*Cquqd8_tr12uUu[k] - 43./81.*g1_3*Cud1_tr011_pDx[k] - 1./6.*g1*Cud8_tr12uD_pUx[k])
    SETM(m, (601./144.*g1_2 + 237./16.*g2_2 - 16./3.*g3_2 - 12.*lambda - 45./4.*tr_dD - 15./4.*tr_eE - 45./4.*tr_uU)*Dd[k] + 5./4.*DdDd[k] - 1./2.*DdUu[k] + (-101./144.*g1_2 + 9./16.*g2_2 - 16./3.*g3_2 + 15./4.*tr_dD + 5./4.*tr_eE + 15./4.*tr_uU)*Uu[k] - UuDd[k] + 11./4.*UuUu[k])
    slotT<0>(a, CdB, m);
    SETM(m, (349./72.*g1_2 + 9.*g2_2 - 32./3.*g3_2 - 12.*lambda - 9.*tr_dD - 3.*tr_eE - 9.*tr_uU)*dD[k] + 5./4.*dDdD[k] - 1./4.*dUuD[k])
    slot<1>(a, CdB, m);
    SETM(m, (-11./24.*g1_2 - 39./8.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*uD[k] - uDdD[k] + 5./2.*uUuD[k])
    slot<1>(a, CuB, m);
    SETM(m, -2.*DdU[k] + 5./2.*UuU[k])
    slotT<0>(a, CuB_c_T_rD, m);
    SETM(m, (-2./9.*g1_2 - 9./4.*g2_2 - 8.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*D[k] - DdD[k] + 1./2.*UuD[k])
    slot<1>(a, CuB_c_T_pUx, m);
    { Mat x;
      SETM(x, 25./72.*g1*CHd_pDx[k] - 3.*CdB_pDdx[k] + 38./9.*g1*g3*CdG[k] + 1./8.*g1*CdH[k] + 7./72.*g1*Cledq_c_tr01E_T[k] - 5./18.*g1*Cqd1_tr12D[k] - 10./27.*g1*Cqd8_tr12D[k] + 7./24.*g1*Cquqd1_tr01ux[k] + 7./144.*g1*Cquqd1_tr12u[k] + 7./108.*g1*Cquqd8_tr12u[k])
      slot<1>(a, x, dD); }
    { Mat x;
      SETM(x, 49./72.*g1*CHq1_rD[k] - 14./9.*g1*g3*CdG[k] - 5./36.*g1*Cledq_c_tr01E_T[k] + 1./9.*g1*Cqd1_tr12D[k] + 4./27.*g1*Cqd8_tr12D[k] - 5./12.*g1*Cquqd1_tr01ux[k] - 5./72.*g1*Cquqd1_tr12u[k] - 5./54.*g1*Cquqd8_tr12u[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, 1./9.*g1*CHq1_rD[k] + 16./9.*g1*g3*CdG[k] - g1*g2*CdW[k] + 11./24.*g1*Cledq_c_tr01E_T[k] - 1./3.*g1*Cqd1_tr12D[k] - 4./9.*g1*Cqd8_tr12D[k] + 11./8.*g1*Cquqd1_tr01ux[k] + 7./16.*g1*Cquqd1_tr12u[k] + 7./12.*g1*Cquqd8_tr12u[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, (-1./9.*g1*g2_2 + 4.*g1*g3_2 + 3.*g1*lambda - 5./12.*g1_3)*CHq3[k] + 7./24.*g1*CHq3_pDdx[k] - 1./3.*g1*CHq3_pUux[k] + 44./9.*g1*g3*CuG_c_T_pUx[k] - 1./4.*g1*g2*CuW_c_T_pUx[k] - 3./2.*g1*Clequ3_c_tr01E_T_pUx[k] - 25./81.*g1_3*Clq1_tr011[k] + 3./4.*g1*Clq1_tr01Eex[k] - 20./9.*g1*g2_2*Clq3_tr011[k] + 9./4.*g1*Clq3_tr01Eex[k] + 1./12.*g1*Cqd1_tr03dx_T_pDx[k] + 85./162.*g1_3*Cqd1_tr231[k] + 1./2.*g1*Cqd1_tr23dDx[k] + 1./9.*g1*Cqd8_tr03dx_T_pDx[k] + 100./81.*g1*g3_2*Cqd8_tr231[k] + 193./162.*g1_3*Cqe_tr231[k] + 3./4.*g1*Cqe_tr23eEx[k] - 58./81.*g1_3*Cqq1_tr231[k] + 2.*g1*Cqq1_tr23Uux[k] + (2./9.*g1*g2_2 + 184./27.*g1*g3_2 - 29./81.*g1_3)*Cqq3_tr121[k] - 4./3.*g1*g2_2*Cqq3_tr231[k] - 6.*g1*Cqq3_tr23Uux[k] + 4.*g1*Cqu1_tr23uUx[k] + 7./54.*g1*Cqu8_tr03ux_T_pUx[k] - 224./81.*g1*g3_2*Cqu8_tr231[k] - 1./8.*g1*Cquqd1_c_tr01U_T_pDx[k] - 1./72.*g1*Cquqd1_c_tr03D_pUx[k] + 7./24.*g1*Cquqd1_c_tr12Ux_T_pDx[k] - 1./54.*g1*Cquqd8_c_tr03D_pUx[k])
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, (11./8.*g1*g2_2 + 4./3.*g1*g3_2 - 79./72.*g1_3)*CHud[k] + 5./24.*g1*CHud_rdD[k] - 1./8.*g1*Cud1_tr12uD[k])
      { Mat y;
        SETM(y, 11./72.*g1*Clequ1_c_tr01E_T[k] + 7./72.*g1*Cqu1_tr03ux_T[k] - 5./24.*g1*Cquqd1_c_tr23D_T[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, 5./36.*g1*CHud_c_T_pDx[k] - 1./2.*CuB_pDdx[k] + 5./2.*CuB_pUux[k] + 8./3.*g1*g3*CuG[k] - 5./4.*g1*g2*CuW[k] + 3.*g1*Clequ3_tr01ex[k] + 1./9.*g1*Cquqd1_tr03dx_T[k] + 4./27.*g1*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uD); }
    { Mat x;
      SETM(x, 43./81.*g1_3*Cdd_tr231[k] + 43./162.*g1_3*Ced_tr011[k] + 3./4.*g1*Ced_tr01eEx[k] + 3./4.*g1*Cld_tr01Eex[k] - 1./24.*g1*Cledq_tr01ex_rD[k] + 1./2.*g1*Cqd1_tr01Ddx[k] + g1*Cqd1_tr01Uux[k] - 76./81.*g1*g3_2*Cqd8_tr011[k] + 7./18.*g1*Cquqd8_c_tr12Ux_T_rD[k] + 4.*g1*Cud1_tr01uUx[k] + 232./81.*g1*g3_2*Cud8_tr011[k])
      SETM(m, 1./2.*UuD[k])
      slot<1>(x, CdB_c_T, m);
      slotT<0>(a, x, D); }
    addz(a, 2.*g1*g3_3*CG + (1./8.*g1*g2_2 - 8./3.*g1*g3_2 - g1*lambda - 1./2.*g1*tr_dD - 1./6.*g1*tr_eE - 1./2.*g1*tr_uU - 29./108.*g1_3)*CHB + (3./16.*g1*g2_2 + 5./144.*g1_3)*CHD - 4./3.*g1*g3_2*CHG - 1./8.*g1*g2_2*CHW + (-9./16.*g1_2*g2 + 12.*g2*g3_2 + 3./2.*g2*lambda + 9./4.*g2*tr_dD + 3./4.*g2*tr_eE + 9./4.*g2*tr_uU - 425./48.*g2_3)*CHWB + (-1./8.*g1*g2_2 - 11./72.*g1_3)*CHbox - 21./4.*g1*g2_3*CW - 1./6.*g1_3*n_CHd_011.r - 7./18.*g1_3*n_CHe_011.r + 1./9.*g1_3*n_CHl1_011.r + g1*g2_2*n_CHl3_011.r + 1./9.*g1_3*n_CHq1_011.r - 3.*g1*g2_2*n_CHq3_011.r - 1./3.*g1_3*n_CHu_011.r + (5./12.*g1_2 + 27./4.*g2_2)*n_CdB_01dx.r - 3./2.*g1*g2*n_CdW_01dx.r + (5./4.*g1_2 + 9./4.*g2_2)*n_CeB_01ex.r - 9./2.*g1*g2*n_CeW_01ex.r - 1./4.*g1*n_Cledq_01ex_23Dx.r + 1./2.*g1*n_Cqd1_03dx_12D.r + 2./3.*g1*n_Cqd8_03dx_12D.r + (5./12.*g1_2 + 9./4.*g2_2)*n_CuB_01ux.r - 1./8.*g1*n_Cquqd1_c_03D_12Ux.r - 3./4.*g1*n_Cquqd1_c_01U_23D.r - 1./6.*g1*n_Cquqd8_c_03D_12Ux.r + 5./12.*g1_2*n_CuB_c_01U.r + 15./4.*g1*g2*n_CuW_c_01U.r, 26./9.*g1*g3_3*CGtilde + (1./8.*g1*g2_2 - 8./3.*g1*g3_2 - g1*lambda - 1./2.*g1*tr_dD - 1./6.*g1*tr_eE - 1./2.*g1*tr_uU - 29./108.*g1_3)*CHBtilde - 4./3.*g1*g3_2*CHGtilde - 1./8.*g1*g2_2*CHWtilde + (-9./16.*g1_2*g2 + 12.*g2*g3_2 + 3./2.*g2*lambda + 9./4.*g2*tr_dD + 3./4.*g2*tr_eE + 9./4.*g2*tr_uU - 425./48.*g2_3)*CHWtildeB - 35./12.*g1*g2_3*CWtilde - 1./6.*g1_3*n_CHd_011.i - 7./18.*g1_3*n_CHe_011.i + 1./9.*g1_3*n_CHl1_011.i + g1*g2_2*n_CHl3_011.i + 1./9.*g1_3*n_CHq1_011.i - 3.*g1*g2_2*n_CHq3_011.i - 1./3.*g1_3*n_CHu_011.i + (5./12.*g1_2 + 27./4.*g2_2)*n_CdB_01dx.i - 3./2.*g1*g2*n_CdW_01dx.i + (5./4.*g1_2 + 9./4.*g2_2)*n_CeB_01ex.i - 9./2.*g1*g2*n_CeW_01ex.i - 1./4.*g1*n_Cledq_01ex_23Dx.i + 1./2.*g1*n_Cqd1_03dx_12D.i + 2./3.*g1*n_Cqd8_03dx_12D.i + (5./12.*g1_2 + 9./4.*g2_2)*n_CuB_01ux.i - 1./8.*g1*n_Cquqd1_c_03D_12Ux.i - 3./4.*g1*n_Cquqd1_c_01U_23D.i - 1./6.*g1*n_Cquqd8_c_03D_12Ux.i + 5./12.*g1_2*n_CuB_c_01U.i + 15./4.*g1*g2*n_CuW_c_01U.i, D);
    addz(a, -1./4.*g1*CHB + 1./8.*g1*CHD + 9./8.*g2*CHWB - 1./2.*g1*CHbox, -1./4.*g1*CHBtilde + 9./8.*g2*CHWtildeB, DdD);
    addz(a, -1./12.*g1*CHB - 1./3.*g1*CHD + 15./8.*g2*CHWB + 2./3.*g1*CHbox, 19./12.*g1*CHBtilde + 3./8.*g2*CHWtildeB, UuD);
    store(f, iCdB, a);
}
void beta_CHl1(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (3./2.*g1_2*g2_2 - 41./24.*g1_2*tr_dD + 53./24.*g1_2*tr_eE + 19./24.*g1_2*tr_uU - 131./108.*g1_4 - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU - 9./2.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 9.*tr_dDdD + 3.*tr_dUuD - 3.*tr_eEeE - 9.*tr_uUuU)*CHl1[k] + (43./144.*g1_2 + 147./16.*g2_2 - 9.*lambda - 15./2.*tr_dD - 5./2.*tr_eE - 15./2.*tr_uU)*CHl1_pEex[k] - 17./8.*CHl1_pEeEex[k] + (115./12.*g1_2*g2_2 - 1./6.*g1_2*tr_eE + 1./6.*g2_2*tr_eE - 1./2.*tr_eEeE)*CHl3[k] - 77./8.*CHl3_pEeEex[k] + (-51./16.*g1*g2_2 + 9.*g1*lambda + 9./4.*g1*tr_dD + 3./4.*g1*tr_eE + 9./4.*g1*tr_uU + 5./16.*g1_3)*CeB_re[k] + (1./16.*g1_2*g2 + 9.*g2*lambda + 27./4.*g2*tr_dD + 9./4.*g2*tr_eE + 27./4.*g2*tr_uU + 393./16.*g2_3)*CeW_re[k] + (-4./3.*g1_2*g3_2 + 22./27.*g1_4)*Cld_tr231[k] + (-137./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Cld_tr23dDx[k] - 9.*Cld_tr23dDdDx[k] + 3./2.*Cld_tr23dUuDx[k] + 31./27.*g1_4*Cle_tr231[k] + (29./24.*g1_2 - 3./8.*g2_2)*Cle_tr23eEx[k] - 3.*Cle_tr23eEeEx[k] + (-173./12.*g1_2 - 63./4.*g2_2)*Clequ3_tr23ux_re[k] + (-1./2.*g1_2*g2_2 + 29./54.*g1_4 + 1./3.*g2_2*tr_eE)*Cll_tr121[k] + (5./8.*g1_2 + 3./8.*g2_2)*Cll_tr12Ee[k] + 4.*Cll_tr12EeEe[k] + (-1./2.*g1_2*g2_2 + 8./27.*g1_4)*Cll_tr231[k] + (61./12.*g1_2 + 15./4.*g2_2)*Cll_tr23Eex[k] + 6.*Cll_tr23EeEex[k] + (3./4.*g1_2*g2_2 + 4./3.*g1_2*g3_2 - 7./27.*g1_4)*Clq1_tr231[k] + (71./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Clq1_tr23Ddx[k] + 9.*Clq1_tr23DdDdx[k] + (181./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Clq1_tr23Uux[k] - 9.*Clq1_tr23UuUux[k] + (9./4.*g1_2*g2_2 + g2_2*tr_eE)*Clq3_tr231[k] + 45./4.*g2_2*Clq3_tr23Ddx[k] - 45./4.*g2_2*Clq3_tr23Uux[k] + (8./3.*g1_2*g3_2 + 73./27.*g1_4)*Clu_tr231[k] - 3./2.*Clu_tr23uDdUx[k] + (-199./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Clu_tr23uUx[k] + 9.*Clu_tr23uUuUx[k])
    SETM(m, (103./72.*g1_2 - 15./8.*g2_2)*E[k] - EeE[k])
    slotT<0>(a, Cle_tr03ex_T, m);
    SETM(m, -7./4.*E[k])
    slotT<0>(a, Cle_tr03eEex_T, m);
    { Mat x;
      SETM(x, (-29./36.*g1_2 - 15./8.*g2_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*CHe_pEx[k] + 85./24.*CHe_pEeEx[k] - 7./2.*g1*CeB_pEex[k] + (-9./4.*g1_2 + 3./2.*lambda)*CeH[k] + 3.*g2*CeW_pEex[k] - 5./36.*g1_2*Ced_tr231_pEx[k] + 1./9.*g1_2*Cee_tr231_pEx[k] + 5./18.*g1_2*Ceu_tr231_pEx[k] - 5./36.*g1_2*Cle_tr011_pEx[k] + (-103./48.*g1_2 + 45./16.*g2_2)*Cledq_tr23Dx[k] + 9./8.*Cledq_tr23DdDx[k] - 3./8.*Cledq_tr23UuDx[k] + (103./48.*g1_2 - 45./16.*g2_2)*Clequ1_tr23ux[k] + 3./8.*Clequ1_tr23uDdx[k] - 9./8.*Clequ1_tr23uUux[k] - 21.*Clequ3_tr23uDdx[k] + 15.*Clequ3_tr23uUux[k] + 5./36.*g1_2*Cqe_tr011_pEx[k])
      { Mat y;
        SETM(y, 3./4.*Ced_tr23dDx[k] - Cee_tr23eEx[k] - 3./4.*Ceu_tr23uUx[k] - 1./4.*Cle_tr01Eex[k] - 3./4.*Cqe_tr01Ddx[k] + 3./4.*Cqe_tr01Uux[k])
        slotT<0>(x, y, E); }
      slot<1>(a, x, e); }
    { Mat x;
      SETM(x, (31./12.*g1_2 + 241./24.*g2_2 - 9.*lambda - 63./4.*tr_dD - 21./4.*tr_eE - 63./4.*tr_uU)*CHl3[k] + 13./18.*g1_2*Cld_tr231[k] - 3./2.*Cld_tr23dDx[k] + 1./3.*Cle_tr12E_re[k] + 13./18.*g1_2*Cle_tr231[k] - 1./2.*Cle_tr23eEx[k] - 1./2.*Cledq_tr23Dx_re[k] + 1./2.*Clequ1_tr23ux_re[k] + (-1./9.*g1_2 - 2./3.*g2_2)*Cll_tr121[k] - 4.*Cll_tr12Ee[k] + 13./9.*g1_2*Cll_tr231[k] + Cll_tr23Eex[k] - 13./18.*g1_2*Clq1_tr231[k] + 3./2.*Clq1_tr23Ddx[k] - 3./2.*Clq1_tr23Uux[k] - 7./2.*g2_2*Clq3_tr231[k] + 9./2.*Clq3_tr23Ddx[k] + 9./2.*Clq3_tr23Uux[k] - 13./9.*g1_2*Clu_tr231[k] + 3./2.*Clu_tr23uUx[k])
      { Mat y;
        SETM(y, -9./4.*CHl1[k] - 3.*CHl3[k])
        slot<1>(x, y, Ee); }
      slotT<0>(a, x, Ee); }
    { Mat x;
      SETM(x, -6.*g1*CeB[k] + 3./4.*CeH[k] - 3./2.*g2*CeW[k] + 3.*Cledq_tr23Dx[k] - 3.*Clequ1_tr23ux[k])
      slot<1>(a, x, eEe); }
    addz1(a, (-3./4.*g1_2*g2_2 + 6.*g1_2*lambda - 3./2.*g1_4)*CHB + (-41./32.*g1_2*g2_2 - 5./12.*g1_2*lambda + 1./4.*g1_2*tr_dD + 1./12.*g1_2*tr_eE + 1./4.*g1_2*tr_uU - 181./864.*g1_4)*CHD - 11./4.*g1_2*g2_2*CHW + (3.*g1*g2*lambda + 9./8.*g1*g2_3 - 11./8.*g1_3*g2)*CHWB + (-7./72.*g1_2*g2_2 - 5./6.*g1_2*lambda + 1./4.*g1_2*tr_dD + 1./12.*g1_2*tr_eE + 1./4.*g1_2*tr_uU - 20./27.*g1_4)*CHbox + 7./2.*g1_2*g2_3*CW - 7./8.*g1_2*n_CHd_01dDx.r + (4./3.*g1_2*g3_2 - 113./216.*g1_4)*n_CHd_011.r - 77./72.*g1_2*n_CHe_01eEx.r - 137./216.*g1_4*n_CHe_011.r - 49./72.*g1_2*n_CHl1_01Eex.r + (3./4.*g1_2*g2_2 + 187./216.*g1_4 + 9./4.*g2_4)*n_CHl1_011.r + (-1./24.*g1_2 + 1./6.*g2_2)*n_CHl3_01Eex.r + 11./24.*g1_2*g2_2*n_CHl3_011.r + 7./24.*g1_2*n_CHq1_01Ddx.r + 7./8.*g1_2*n_CHq1_01Uux.r + (-3./4.*g1_2*g2_2 - 4./3.*g1_2*g3_2 + 77./216.*g1_4 + 27./4.*g2_4)*n_CHq1_011.r + 7./8.*g1_2*n_CHq3_01Ddx.r + 3./8.*g1_2*n_CHq3_01Uux.r + 29./24.*g1_2*g2_2*n_CHq3_011.r + 49./24.*g1_2*n_CHu_01uUx.r + (-8./3.*g1_2*g3_2 - 283./108.*g1_4)*n_CHu_011.r - 17./12.*g1_2*n_CHud_01dUx.r + 3./2.*g1*n_CdB_01dDdx.r + (-9./2.*g1*g2_2 + 9./4.*g1_3)*n_CdB_01dx.r + 3./2.*g1*n_CdB_01dUux.r - 16./3.*g1_2*g3*n_CdG_01dx.r + (-9./4.*g1_2*g2 - 27./2.*g2_3)*n_CdW_01dx.r + 4./3.*g1_2*n_Cdd_031_12dD.r - 4./27.*g1_4*n_Cdd_031_121.r + 1./2.*g1*n_CeB_01eEex.r + (-3./2.*g1*g2_2 + 27./4.*g1_3)*n_CeB_01ex.r + (5./4.*g1_2*g2 - 9./2.*g2_3)*n_CeW_01ex.r + 4./3.*g1_2*n_Cee_011_23eEx.r - 4./9.*g1_4*n_Cee_011_231.r + (-2./3.*g1_2 + 1./3.*g2_2)*n_Cll_031_12Ee.r + (1./9.*g1_2*g2_2 - 2./9.*g1_4)*n_Cll_031_121.r + g2_2*n_Clq3_01Eex_231.r + 1./3.*g1_2*g2_2*n_Clq3_011_231.r + 2./3.*g1_2*n_Cqq1_031_12Dd.r - 2./3.*g1_2*n_Cqq1_031_12Uu.r - 2./27.*g1_4*n_Cqq1_031_121.r + 2.*g1_2*n_Cqq3_031_12Dd.r - 2.*g1_2*n_Cqq3_031_12Uu.r - 2./9.*g1_4*n_Cqq3_031_121.r - 3./2.*g1*n_CuB_01uDdx.r - 3./2.*g1*n_CuB_01uUux.r + (9./2.*g1*g2_2 + 15./4.*g1_3)*n_CuB_01ux.r - 16./3.*g1_2*g3*n_CuG_01ux.r + (3./4.*g1_2*g2 + 27./2.*g2_3)*n_CuW_01ux.r + 8./3.*g1_2*n_Cuu_031_12uU.r - 16./27.*g1_4*n_Cuu_031_121.r, -7./8.*g1_2*n_CHd_01dDx.i + (4./3.*g1_2*g3_2 - 113./216.*g1_4)*n_CHd_011.i - 77./72.*g1_2*n_CHe_01eEx.i - 137./216.*g1_4*n_CHe_011.i - 49./72.*g1_2*n_CHl1_01Eex.i + (3./4.*g1_2*g2_2 + 187./216.*g1_4 + 9./4.*g2_4)*n_CHl1_011.i + (-1./24.*g1_2 + 1./6.*g2_2)*n_CHl3_01Eex.i + 11./24.*g1_2*g2_2*n_CHl3_011.i + 7./24.*g1_2*n_CHq1_01Ddx.i + 7./8.*g1_2*n_CHq1_01Uux.i + (-3./4.*g1_2*g2_2 - 4./3.*g1_2*g3_2 + 77./216.*g1_4 + 27./4.*g2_4)*n_CHq1_011.i + 7./8.*g1_2*n_CHq3_01Ddx.i + 3./8.*g1_2*n_CHq3_01Uux.i + 29./24.*g1_2*g2_2*n_CHq3_011.i + 49./24.*g1_2*n_CHu_01uUx.i + (-8./3.*g1_2*g3_2 - 283./108.*g1_4)*n_CHu_011.i - 17./12.*g1_2*n_CHud_01dUx.i + 3./2.*g1*n_CdB_01dDdx.i + (-9./2.*g1*g2_2 + 9./4.*g1_3)*n_CdB_01dx.i + 3./2.*g1*n_CdB_01dUux.i - 16./3.*g1_2*g3*n_CdG_01dx.i + (-9./4.*g1_2*g2 - 27./2.*g2_3)*n_CdW_01dx.i + 4./3.*g1_2*n_Cdd_031_12dD.i - 4./27.*g1_4*n_Cdd_031_121.i + 1./2.*g1*n_CeB_01eEex.i + (-3./2.*g1*g2_2 + 27./4.*g1_3)*n_CeB_01ex.i + (5./4.*g1_2*g2 - 9./2.*g2_3)*n_CeW_01ex.i + 4./3.*g1_2*n_Cee_011_23eEx.i - 4./9.*g1_4*n_Cee_011_231.i + (-2./3.*g1_2 + 1./3.*g2_2)*n_Cll_031_12Ee.i + (1./9.*g1_2*g2_2 - 2./9.*g1_4)*n_Cll_031_121.i + g2_2*n_Clq3_01Eex_231.i + 1./3.*g1_2*g2_2*n_Clq3_011_231.i + 2./3.*g1_2*n_Cqq1_031_12Dd.i - 2./3.*g1_2*n_Cqq1_031_12Uu.i - 2./27.*g1_4*n_Cqq1_031_121.i + 2.*g1_2*n_Cqq3_031_12Dd.i - 2.*g1_2*n_Cqq3_031_12Uu.i - 2./9.*g1_4*n_Cqq3_031_121.i - 3./2.*g1*n_CuB_01uDdx.i - 3./2.*g1*n_CuB_01uUux.i + (9./2.*g1*g2_2 + 15./4.*g1_3)*n_CuB_01ux.i - 16./3.*g1_2*g3*n_CuG_01ux.i + (3./4.*g1_2*g2 + 27./2.*g2_3)*n_CuW_01ux.i + 8./3.*g1_2*n_Cuu_031_12uU.i - 16./27.*g1_4*n_Cuu_031_121.i);
    addz(a, 2.*g1_2*CHB + (-49./144.*g1_2 - 9./4.*g2_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHD + 9./4.*g2_2*CHW - 39./8.*g1*g2*CHWB + (523./288.*g1_2 - 41./96.*g2_2 - 3./2.*lambda + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHbox - 57./4.*g2_3*CW - 3./8.*n_CHd_01dDx.r - 31./72.*g1_2*n_CHd_011.r - 1./8.*n_CHe_01eEx.r - 31./72.*g1_2*n_CHe_011.r + 1./8.*n_CHl1_01Eex.r - 31./72.*g1_2*n_CHl1_011.r - 7./8.*n_CHl3_01Eex.r + (-1./6.*g1_2 - 29./24.*g2_2)*n_CHl3_011.r + 3./8.*n_CHq1_01Ddx.r - 3./8.*n_CHq1_01Uux.r + 31./72.*g1_2*n_CHq1_011.r - 9./8.*n_CHq3_01Ddx.r - 9./8.*n_CHq3_01Uux.r - 29./8.*g2_2*n_CHq3_011.r + 3./8.*n_CHu_01uUx.r + 31./36.*g1_2*n_CHu_011.r - 3./4.*n_CHud_01dUx.r, -3./8.*n_CHd_01dDx.i - 31./72.*g1_2*n_CHd_011.i - 1./8.*n_CHe_01eEx.i - 31./72.*g1_2*n_CHe_011.i + 1./8.*n_CHl1_01Eex.i - 31./72.*g1_2*n_CHl1_011.i - 7./8.*n_CHl3_01Eex.i + (-1./6.*g1_2 - 29./24.*g2_2)*n_CHl3_011.i + 3./8.*n_CHq1_01Ddx.i - 3./8.*n_CHq1_01Uux.i + 31./72.*g1_2*n_CHq1_011.i - 9./8.*n_CHq3_01Ddx.i - 9./8.*n_CHq3_01Uux.i - 29./8.*g2_2*n_CHq3_011.i + 3./8.*n_CHu_01uUx.i + 31./36.*g1_2*n_CHu_011.i - 3./4.*n_CHud_01dUx.i, Ee);
    addz(a, 25./16.*CHD + 7./4.*CHbox, 0., EeEe);
    store(f, iCHl1, a);
}
void beta_CHl3(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, 347./108.*g1_2*g2_2*CHl1[k] + (-11./72.*g1_2 + 34./9.*g2_2 - 3.*lambda - 21./4.*tr_dD - 7./4.*tr_eE - 21./4.*tr_uU)*CHl1_pEex[k] - 25./8.*CHl1_pEeEex[k] + (-1./4.*g1_2*g2_2 - 29./24.*g1_2*tr_dD + 19./8.*g1_2*tr_eE + 31./24.*g1_2*tr_uU - 3./2.*g1_4 + 59./8.*g2_2*tr_dD + 67./24.*g2_2*tr_eE + 59./8.*g2_2*tr_uU - 245./36.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 15./2.*tr_dDdD - 3.*tr_eEeE - 15./2.*tr_uUuU)*CHl3[k] + 31./8.*CHl3_pEeEex[k] - 17./54.*g1_2*g2_2*Cld_tr231[k] + 9./2.*g2_2*Cld_tr23dDx[k] + (7./8.*g1_2 - 19./72.*g2_2)*Cle_tr03ex_T_pEx[k] - 17./54.*g1_2*g2_2*Cle_tr231[k] + 3./2.*g2_2*Cle_tr23eEx[k] + (-45./4.*g1_2 - 29./4.*g2_2)*Clequ3_tr23ux_re[k] + (-29./54.*g1_2*g2_2 + 1./3.*g2_2*tr_eE + 32./9.*g2_4)*Cll_tr121[k] + (-3./8.*g1_2 - 67./24.*g2_2)*Cll_tr12Ee[k] + 9./2.*Cll_tr12EeEe[k] + (-17./27.*g1_2*g2_2 - 7./6.*g2_4)*Cll_tr231[k] + 11./2.*g2_2*Cll_tr23Eex[k] + (17./54.*g1_2*g2_2 - 1./4.*g2_4)*Clq1_tr231[k] + 15./4.*g2_2*Clq1_tr23Ddx[k] + 15./4.*g2_2*Clq1_tr23Uux[k] + (1./6.*g1_2*g2_2 + 4.*g2_2*g3_2 + g2_2*tr_eE + 65./12.*g2_4)*Clq3_tr231[k] + (71./24.*g1_2 - 71./8.*g2_2 - 20.*g3_2)*Clq3_tr23Ddx[k] + 15./2.*Clq3_tr23DdDdx[k] + (-205./24.*g1_2 - 71./8.*g2_2 - 20.*g3_2)*Clq3_tr23Uux[k] + 15./2.*Clq3_tr23UuUux[k] + 17./27.*g1_2*g2_2*Clu_tr231[k] + 9./2.*g2_2*Clu_tr23uUx[k])
    SETM(m, (-31./16.*g1*g2_2 + 3.*g1*lambda + 9./4.*g1*tr_dD + 3./4.*g1*tr_eE + 9./4.*g1*tr_uU - 55./16.*g1_3)*e[k] + 9./4.*g1*eEe[k])
    slot<1>(a, CeB, m);
    SETM(m, (-47./16.*g1_2*g2 + 9.*g2*lambda - 9./4.*g2*tr_dD - 3./4.*g2*tr_eE - 9./4.*g2*tr_uU - 87./16.*g2_3)*e[k] + 3./4.*g2*eEe[k])
    slot<1>(a, CeW, m);
    { Mat x;
      SETM(x, 1./24.*CHe_pEeEx[k] + (-3./4.*g1_2 + 3./2.*lambda)*CeH[k] + 3./2.*g2*CeW_pEex[k] - 5./36.*g1_2*Ced_tr231_pEx[k] + 5./18.*g1_2*Ceu_tr231_pEx[k] + (-21./16.*g1_2 + 19./48.*g2_2)*Cledq_tr23Dx[k] + 3./8.*Cledq_tr23DdDx[k] + 3./8.*Cledq_tr23UuDx[k] + (21./16.*g1_2 - 19./48.*g2_2)*Clequ1_tr23ux[k] + 1./2.*Clequ1_tr23ux_pEex[k] - 3./8.*Clequ1_tr23uDdx[k] - 3./8.*Clequ1_tr23uUux[k] + 21.*Clequ3_tr23uDdx[k] + 3.*Clequ3_tr23uUux[k])
      { Mat y;
        SETM(y, (-53./144.*g1_2 + 3./16.*g2_2)*CHe[k] + 3./4.*Ced_tr23dDx[k] - 5./9.*g1_2*Cee_tr231[k] + Cee_tr23eEx[k] - 5./36.*g1_2*Cle_tr011[k] - 1./4.*Cle_tr01Eex[k])
        slotT<0>(x, y, E); }
      slot<1>(a, x, e); }
    { Mat x;
      SETM(x, (-55./16.*g1_2 + 165./16.*g2_2 - 9.*lambda - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*CHl3[k] + 13./18.*g1_2*Cld_tr231[k] - 3./2.*Cld_tr23dDx[k] + 1./3.*Cle_tr12E_re[k] + 13./18.*g1_2*Cle_tr231[k] - 1./2.*Cle_tr23eEx[k] - 1./2.*Cledq_tr23Dx_re[k] + (-1./9.*g1_2 - 1./3.*g2_2)*Cll_tr121[k] - Cll_tr12Ee[k] + 13./9.*g1_2*Cll_tr231[k] + Cll_tr23Eex[k] - 13./18.*g1_2*Clq1_tr231[k] + 3./2.*Clq1_tr23Ddx[k] - 3./2.*Clq1_tr23Uux[k] - 5./2.*g2_2*Clq3_tr231[k] + 3./2.*Clq3_tr23Ddx[k] + 3./2.*Clq3_tr23Uux[k] - 13./9.*g1_2*Clu_tr231[k] + 3./2.*Clu_tr23uUx[k])
      slotT<0>(a, x, Ee); }
    { Mat x;
      SETM(x, -1./4.*Cle_tr03eEex_T[k])
      { Mat y;
        SETM(y, -3./4.*Ceu_tr23uUx[k] + 5./36.*g1_2*Cqe_tr011[k] - 3./4.*Cqe_tr01Ddx[k] + 3./4.*Cqe_tr01Uux[k])
        slot<1>(x, y, e); }
      slotT<0>(a, x, E); }
    addz1(a, 11./12.*g1_2*g2_2*CHB + 59./432.*g1_2*g2_2*CHD + (1./4.*g1_2*g2_2 - 6.*g2_2*lambda + 71./6.*g2_4)*CHW + (-g1*g2*lambda - 11./24.*g1*g2_3 + 7./8.*g1_3*g2)*CHWB + (7./216.*g1_2*g2_2 + 5./6.*g2_2*lambda - 1./4.*g2_2*tr_dD - 1./12.*g2_2*tr_eE - 1./4.*g2_2*tr_uU + 3./8.*g2_4)*CHbox + (-3./4.*g1_2*g2_3 + 9./2.*g2_3*tr_dD + 3./2.*g2_3*tr_eE + 9./2.*g2_3*tr_uU + 10./3.*g2_5)*CW + 5./24.*g2_2*n_CHd_01dDx.r + 29./216.*g1_2*g2_2*n_CHd_011.r + 5./72.*g2_2*n_CHe_01eEx.r + 29./216.*g1_2*g2_2*n_CHe_011.r - 11./72.*g2_2*n_CHl1_01Eex.r + 29./216.*g1_2*g2_2*n_CHl1_011.r - 19./24.*g2_2*n_CHl3_01Eex.r + (7./4.*g1_2*g2_2 + 173./72.*g2_4)*n_CHl3_011.r - 11./24.*g2_2*n_CHq1_01Ddx.r + 11./24.*g2_2*n_CHq1_01Uux.r - 29./216.*g1_2*g2_2*n_CHq1_011.r - 23./8.*g2_2*n_CHq3_01Ddx.r - 23./8.*g2_2*n_CHq3_01Uux.r + (-17./12.*g1_2*g2_2 + 4.*g2_2*g3_2 + 59./8.*g2_4)*n_CHq3_011.r - 5./24.*g2_2*n_CHu_01uUx.r - 29./108.*g1_2*g2_2*n_CHu_011.r + 5./12.*g2_2*n_CHud_01dUx.r + 59./12.*g1*g2_2*n_CdB_01dx.r + 16./3.*g2_2*g3*n_CdG_01dx.r + 3./2.*g2*n_CdW_01dDdx.r + (-2.*g1_2*g2 - 25./4.*g2_3)*n_CdW_01dx.r + 3./2.*g2*n_CdW_01dUux.r + 3./4.*g1*g2_2*n_CeB_01ex.r + 1./2.*g2*n_CeW_01eEex.r + (-6.*g1_2*g2 - 25./12.*g2_3)*n_CeW_01ex.r - 1./3.*g2_2*n_Cll_031_12Ee.r + 1./9.*g2_4*n_Cll_031_121.r + g2_2*n_Clq3_01Eex_231.r - 1./3.*g2_4*n_Clq3_011_231.r - 2.*g2_2*n_Cqq1_031_12Dd.r - 2.*g2_2*n_Cqq1_031_12Uu.r + 2./3.*g2_4*n_Cqq1_031_121.r + 2.*g2_2*n_Cqq3_031_12Dd.r + 2.*g2_2*n_Cqq3_031_12Uu.r - 2./3.*g2_4*n_Cqq3_031_121.r + 65./12.*g1*g2_2*n_CuB_01ux.r + 16./3.*g2_2*g3*n_CuG_01ux.r + 3./2.*g2*n_CuW_01uDdx.r + 3./2.*g2*n_CuW_01uUux.r + (5.*g1_2*g2 - 25./4.*g2_3)*n_CuW_01ux.r, 5./24.*g2_2*n_CHd_01dDx.i + 29./216.*g1_2*g2_2*n_CHd_011.i + 5./72.*g2_2*n_CHe_01eEx.i + 29./216.*g1_2*g2_2*n_CHe_011.i - 11./72.*g2_2*n_CHl1_01Eex.i + 29./216.*g1_2*g2_2*n_CHl1_011.i - 19./24.*g2_2*n_CHl3_01Eex.i + (7./4.*g1_2*g2_2 + 173./72.*g2_4)*n_CHl3_011.i - 11./24.*g2_2*n_CHq1_01Ddx.i + 11./24.*g2_2*n_CHq1_01Uux.i - 29./216.*g1_2*g2_2*n_CHq1_011.i - 23./8.*g2_2*n_CHq3_01Ddx.i - 23./8.*g2_2*n_CHq3_01Uux.i + (-17./12.*g1_2*g2_2 + 4.*g2_2*g3_2 + 59./8.*g2_4)*n_CHq3_011.i - 5./24.*g2_2*n_CHu_01uUx.i - 29./108.*g1_2*g2_2*n_CHu_011.i + 5./12.*g2_2*n_CHud_01dUx.i + 59./12.*g1*g2_2*n_CdB_01dx.i + 16./3.*g2_2*g3*n_CdG_01dx.i + 3./2.*g2*n_CdW_01dDdx.i + (-2.*g1_2*g2 - 25./4.*g2_3)*n_CdW_01dx.i + 3./2.*g2*n_CdW_01dUux.i + 3./4.*g1*g2_2*n_CeB_01ex.i + 1./2.*g2*n_CeW_01eEex.i + (-6.*g1_2*g2 - 25./12.*g2_3)*n_CeW_01ex.i - 1./3.*g2_2*n_Cll_031_12Ee.i + 1./9.*g2_4*n_Cll_031_121.i + g2_2*n_Clq3_01Eex_231.i - 1./3.*g2_4*n_Clq3_011_231.i - 2.*g2_2*n_Cqq1_031_12Dd.i - 2.*g2_2*n_Cqq1_031_12Uu.i + 2./3.*g2_4*n_Cqq1_031_121.i + 2.*g2_2*n_Cqq3_031_12Dd.i + 2.*g2_2*n_Cqq3_031_12Uu.i - 2./3.*g2_4*n_Cqq3_031_121.i + 65./12.*g1*g2_2*n_CuB_01ux.i + 16./3.*g2_2*g3*n_CuG_01ux.i + 3./2.*g2*n_CuW_01uDdx.i + 3./2.*g2*n_CuW_01uUux.i + (5.*g1_2*g2 - 25./4.*g2_3)*n_CuW_01ux.i);
    addz(a, 7./4.*g1_2*CHB + (2./9.*g1_2 + 1./4.*lambda)*CHD + 1./8.*g1*g2*CHWB + (127./288.*g1_2 - 51./32.*g2_2 - 3./2.*lambda + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHbox - 3.*g2_3*CW + 3./8.*n_CHd_01dDx.r - 31./72.*g1_2*n_CHd_011.r + 1./8.*n_CHe_01eEx.r - 31./72.*g1_2*n_CHe_011.r - 1./8.*n_CHl1_01Eex.r - 31./72.*g1_2*n_CHl1_011.r - 1./8.*n_CHl3_01Eex.r - 5./24.*g2_2*n_CHl3_011.r - 3./8.*n_CHq1_01Ddx.r + 3./8.*n_CHq1_01Uux.r + 31./72.*g1_2*n_CHq1_011.r + 9./8.*n_CHq3_01Ddx.r + 9./8.*n_CHq3_01Uux.r - 9./8.*g2_2*n_CHq3_011.r - 3./8.*n_CHu_01uUx.r + 31./36.*g1_2*n_CHu_011.r + 3./4.*n_CHud_01dUx.r, 3./8.*n_CHd_01dDx.i - 31./72.*g1_2*n_CHd_011.i + 1./8.*n_CHe_01eEx.i - 31./72.*g1_2*n_CHe_011.i - 1./8.*n_CHl1_01Eex.i - 31./72.*g1_2*n_CHl1_011.i - 1./8.*n_CHl3_01Eex.i - 5./24.*g2_2*n_CHl3_011.i - 3./8.*n_CHq1_01Ddx.i + 3./8.*n_CHq1_01Uux.i + 31./72.*g1_2*n_CHq1_011.i + 9./8.*n_CHq3_01Ddx.i + 9./8.*n_CHq3_01Uux.i - 9./8.*g2_2*n_CHq3_011.i - 3./8.*n_CHu_01uUx.i + 31./36.*g1_2*n_CHu_011.i + 3./4.*n_CHud_01dUx.i, Ee);
    addz(a, 7./16.*CHD + 5./8.*CHbox, 0., EeEe);
    store(f, iCHl3, a);
}
void beta_CHe(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (3./2.*g1_2*g2_2 - 41./24.*g1_2*tr_dD + 61./24.*g1_2*tr_eE + 19./24.*g1_2*tr_uU - 173./27.*g1_4 - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 9.*tr_dDdD + 3.*tr_dUuD - 7./2.*tr_eEeE - 9.*tr_uUuU)*CHe[k] + (33./8.*g1*g2_2 + 18.*g1*lambda + 9./2.*g1*tr_dD + 3./2.*g1*tr_eE + 9./2.*g1*tr_uU - 155./8.*g1_3)*CeB_pex[k] + (-79./8.*g1_2*g2 + 18.*g2*lambda + 27./2.*g2*tr_dD + 9./2.*g2*tr_eE + 27./2.*g2*tr_uU + 69./8.*g2_3)*CeW_pex[k] + (-4./3.*g1_2*g3_2 - 1./3.*g1_2*tr_eE + 37./27.*g1_4)*Ced_tr231[k] + (-65./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Ced_tr23dDx[k] - 9.*Ced_tr23dDdDx[k] + 3./2.*Ced_tr23dUuDx[k] + (-4./3.*g1_2*tr_eE + 160./27.*g1_4)*Cee_tr231[k] + (-67./3.*g1_2 + 3.*g2_2)*Cee_tr23eEx[k] - 16.*Cee_tr23eEeEx[k] + (8./3.*g1_2*g3_2 + 2./3.*g1_2*tr_eE - 38./27.*g1_4)*Ceu_tr231[k] - 3./2.*Ceu_tr23uDdUx[k] + (-379./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Ceu_tr23uUx[k] + 9.*Ceu_tr23uUuUx[k] + (-3./4.*g1_2*g2_2 - 1./3.*g1_2*tr_eE + 319./108.*g1_4)*Cle_tr011[k] + (-35./8.*g1_2 + 3./8.*g2_2)*Cle_tr01Eex[k] + 7./2.*Cle_tr01EeEex[k] + (-107./24.*g1_2 + 9./8.*g2_2)*Cledq_tr23Dx_pex[k] + (3./4.*g1_2*g2_2 + 4./3.*g1_2*g3_2 + 1./3.*g1_2*tr_eE - 79./108.*g1_4)*Cqe_tr011[k] + (-199./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Cqe_tr01Ddx[k] + 9.*Cqe_tr01DdDdx[k] + (-197./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Cqe_tr01Uux[k] - 9.*Cqe_tr01UuUux[k])
    SETM(m, (721./72.*g1_2 + 93./8.*g2_2 - 18.*lambda - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*eE[k] - 27./4.*eEeE[k])
    slotT<0>(a, CHe, m);
    { Mat x;
      SETM(x, -9./4.*CHe_reE[k] - 2./9.*g1_2*Ced_tr231[k] - 3.*Ced_tr23dDx[k] - 2./9.*g1_2*Cee_tr231[k] + 2.*Cee_tr23eEx[k] + 4./9.*g1_2*Ceu_tr231[k] + 3.*Ceu_tr23uUx[k] - 2./9.*g1_2*Cle_tr011[k] + Cle_tr01Eex[k] + 2./9.*g1_2*Cqe_tr011[k] + 3.*Cqe_tr01Ddx[k] - 3.*Cqe_tr01Uux[k])
      slotT<0>(a, x, eE); }
    { Mat x;
      SETM(x, 3./2.*Cle_tr03eEex_T[k])
      { Mat y;
        SETM(y, (11./36.*g1_2 - 6.*g2_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*CHl1[k] + 3./2.*Cld_tr23dDx[k] + 2./9.*g1_2*Cle_tr231[k] + 7./9.*g1_2*Cll_tr231[k] - Cll_tr23Eex[k] - 3./2.*Clq1_tr23Ddx[k] + 3./2.*Clq1_tr23Uux[k] - 9./2.*Clq3_tr23Uux[k])
        slotT<0>(x, y, e); }
      slot<1>(a, x, E); }
    { Mat x;
      SETM(x, 47./12.*CHl1_rE[k] + 23./4.*CHl3_rE[k] - 3./2.*CeH[k] - 9.*g2*CeW[k] + Cle_tr12E[k] - 3.*Cledq_tr23Dx[k] + 3.*Clequ1_tr23ux[k])
      slotT<0>(a, x, eEe); }
    { Mat x;
      SETM(x, 10.*g1*CeB_reE[k] + (-9./4.*g1_2 + 9./4.*g2_2 - 3.*lambda)*CeH[k] + (119./36.*g1_2 - 3./4.*g2_2)*Cle_tr12E[k] - 1./3.*Cle_tr12E_reE[k] + 1./2.*Cledq_tr23Dx_reE[k] - 9./4.*Cledq_tr23DdDx[k] + 3./4.*Cledq_tr23UuDx[k] + (107./24.*g1_2 - 9./8.*g2_2)*Clequ1_tr23ux[k] - 3./4.*Clequ1_tr23uDdx[k] + 9./4.*Clequ1_tr23uUux[k] + (223./6.*g1_2 + 9./2.*g2_2)*Clequ3_tr23ux[k] - 24.*Clequ3_tr23uDdx[k] - 24.*Clequ3_tr23uUux[k])
      SETM(m, -1./2.*eE[k])
      slot<1>(x, Clequ1_tr23ux, m);
      { Mat y;
        SETM(y, (-21./8.*g1_2 - 7./24.*g2_2)*CHl3[k] + 7./18.*g1_2*Cld_tr231[k] + Cle_tr23eEx[k] + (19./18.*g1_2 + 1./6.*g2_2)*Cll_tr121[k] - 7./18.*g1_2*Clq1_tr231[k] + 1./2.*g2_2*Clq3_tr231[k] - 9./2.*Clq3_tr23Ddx[k] - 7./9.*g1_2*Clu_tr231[k] - 3./2.*Clu_tr23uUx[k])
        slot<1>(x, y, E); }
      slotT<0>(a, x, e); }
    addz1(a, (-3./2.*g1_2*g2_2 + 12.*g1_2*lambda - 15./2.*g1_4)*CHB + (-41./16.*g1_2*g2_2 - 5./6.*g1_2*lambda + 1./2.*g1_2*tr_dD + 1./6.*g1_2*tr_eE + 1./2.*g1_2*tr_uU - 181./432.*g1_4)*CHD - g1_2*g2_2*CHW + (6.*g1*g2*lambda + 27./4.*g1*g2_3 - 11./4.*g1_3*g2)*CHWB + (-7./36.*g1_2*g2_2 - 5./3.*g1_2*lambda + 1./2.*g1_2*tr_dD + 1./6.*g1_2*tr_eE + 1./2.*g1_2*tr_uU - 40./27.*g1_4)*CHbox + 2.*g1_2*g2_3*CW - 7./4.*g1_2*n_CHd_01dDx.r + (8./3.*g1_2*g3_2 + 211./108.*g1_4)*n_CHd_011.r - 71./36.*g1_2*n_CHe_01eEx.r + 829./108.*g1_4*n_CHe_011.r - 49./36.*g1_2*n_CHl1_01Eex.r + (3./2.*g1_2*g2_2 - 299./108.*g1_4)*n_CHl1_011.r - 1./12.*g1_2*n_CHl3_01Eex.r + 29./36.*g1_2*g2_2*n_CHl3_011.r + 7./12.*g1_2*n_CHq1_01Ddx.r + 7./4.*g1_2*n_CHq1_01Uux.r + (-3./2.*g1_2*g2_2 - 8./3.*g1_2*g3_2 - 85./108.*g1_4)*n_CHq1_011.r + 7./4.*g1_2*n_CHq3_01Ddx.r + 3./4.*g1_2*n_CHq3_01Uux.r + 29./12.*g1_2*g2_2*n_CHq3_011.r + 49./12.*g1_2*n_CHu_01uUx.r + (-16./3.*g1_2*g3_2 + 365./54.*g1_4)*n_CHu_011.r - 17./6.*g1_2*n_CHud_01dUx.r + 3.*g1*n_CdB_01dDdx.r + (-9.*g1*g2_2 - 9./2.*g1_3)*n_CdB_01dx.r + 3.*g1*n_CdB_01dUux.r - 32./3.*g1_2*g3*n_CdG_01dx.r - 9./2.*g1_2*g2*n_CdW_01dx.r + 8./3.*g1_2*n_Cdd_031_12dD.r - 8./27.*g1_4*n_Cdd_031_121.r + g1*n_CeB_01eEex.r + (-3.*g1*g2_2 - 27./2.*g1_3)*n_CeB_01ex.r + 5./2.*g1_2*g2*n_CeW_01ex.r - 1./3.*g1_2*n_Ced_01eEx_231.r + 1./9.*g1_4*n_Ced_011_231.r + 4./3.*g1_2*n_Cee_011_23eEx.r - 4./9.*g1_4*n_Cee_011_231.r + 2./3.*g1_2*n_Ceu_01eEx_231.r - 2./9.*g1_4*n_Ceu_011_231.r - 1./3.*g1_2*n_Cle_011_23eEx.r + 1./9.*g1_4*n_Cle_011_231.r - 4./3.*g1_2*n_Cll_031_12Ee.r - 4./9.*g1_4*n_Cll_031_121.r + 1./3.*g1_2*n_Cqe_011_23eEx.r - 1./9.*g1_4*n_Cqe_011_231.r + 4./3.*g1_2*n_Cqq1_031_12Dd.r - 4./3.*g1_2*n_Cqq1_031_12Uu.r - 4./27.*g1_4*n_Cqq1_031_121.r + 4.*g1_2*n_Cqq3_031_12Dd.r - 4.*g1_2*n_Cqq3_031_12Uu.r - 4./9.*g1_4*n_Cqq3_031_121.r - 3.*g1*n_CuB_01uDdx.r - 3.*g1*n_CuB_01uUux.r + (9.*g1*g2_2 - 75./2.*g1_3)*n_CuB_01ux.r - 32./3.*g1_2*g3*n_CuG_01ux.r + 3./2.*g1_2*g2*n_CuW_01ux.r + 16./3.*g1_2*n_Cuu_031_12uU.r - 32./27.*g1_4*n_Cuu_031_121.r, -7./4.*g1_2*n_CHd_01dDx.i + (8./3.*g1_2*g3_2 + 211./108.*g1_4)*n_CHd_011.i - 71./36.*g1_2*n_CHe_01eEx.i + 829./108.*g1_4*n_CHe_011.i - 49./36.*g1_2*n_CHl1_01Eex.i + (3./2.*g1_2*g2_2 - 299./108.*g1_4)*n_CHl1_011.i - 1./12.*g1_2*n_CHl3_01Eex.i + 29./36.*g1_2*g2_2*n_CHl3_011.i + 7./12.*g1_2*n_CHq1_01Ddx.i + 7./4.*g1_2*n_CHq1_01Uux.i + (-3./2.*g1_2*g2_2 - 8./3.*g1_2*g3_2 - 85./108.*g1_4)*n_CHq1_011.i + 7./4.*g1_2*n_CHq3_01Ddx.i + 3./4.*g1_2*n_CHq3_01Uux.i + 29./12.*g1_2*g2_2*n_CHq3_011.i + 49./12.*g1_2*n_CHu_01uUx.i + (-16./3.*g1_2*g3_2 + 365./54.*g1_4)*n_CHu_011.i - 17./6.*g1_2*n_CHud_01dUx.i + 3.*g1*n_CdB_01dDdx.i + (-9.*g1*g2_2 - 9./2.*g1_3)*n_CdB_01dx.i + 3.*g1*n_CdB_01dUux.i - 32./3.*g1_2*g3*n_CdG_01dx.i - 9./2.*g1_2*g2*n_CdW_01dx.i + 8./3.*g1_2*n_Cdd_031_12dD.i - 8./27.*g1_4*n_Cdd_031_121.i + g1*n_CeB_01eEex.i + (-3.*g1*g2_2 - 27./2.*g1_3)*n_CeB_01ex.i + 5./2.*g1_2*g2*n_CeW_01ex.i - 1./3.*g1_2*n_Ced_01eEx_231.i + 1./9.*g1_4*n_Ced_011_231.i + 4./3.*g1_2*n_Cee_011_23eEx.i - 4./9.*g1_4*n_Cee_011_231.i + 2./3.*g1_2*n_Ceu_01eEx_231.i - 2./9.*g1_4*n_Ceu_011_231.i - 1./3.*g1_2*n_Cle_011_23eEx.i + 1./9.*g1_4*n_Cle_011_231.i - 4./3.*g1_2*n_Cll_031_12Ee.i - 4./9.*g1_4*n_Cll_031_121.i + 1./3.*g1_2*n_Cqe_011_23eEx.i - 1./9.*g1_4*n_Cqe_011_231.i + 4./3.*g1_2*n_Cqq1_031_12Dd.i - 4./3.*g1_2*n_Cqq1_031_12Uu.i - 4./27.*g1_4*n_Cqq1_031_121.i + 4.*g1_2*n_Cqq3_031_12Dd.i - 4.*g1_2*n_Cqq3_031_12Uu.i - 4./9.*g1_4*n_Cqq3_031_121.i - 3.*g1*n_CuB_01uDdx.i - 3.*g1*n_CuB_01uUux.i + (9.*g1*g2_2 - 75./2.*g1_3)*n_CuB_01ux.i - 32./3.*g1_2*g3*n_CuG_01ux.i + 3./2.*g1_2*g2*n_CuW_01ux.i + 16./3.*g1_2*n_Cuu_031_12uU.i - 32./27.*g1_4*n_Cuu_031_121.i);
    addz(a, -11./2.*g1_2*CHB + (-7./36.*g1_2 + 9./2.*g2_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHD + 15./4.*g1*g2*CHWB + (809./144.*g1_2 + 29./48.*g2_2 + 3.*lambda - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHbox - 3./2.*g2_3*CW + 3./4.*n_CHd_01dDx.r - 59./36.*g1_2*n_CHd_011.r - 1./4.*n_CHe_01eEx.r - 53./36.*g1_2*n_CHe_011.r - 1./4.*n_CHl1_01Eex.r - 59./36.*g1_2*n_CHl1_011.r + 3./4.*n_CHl3_01Eex.r - 1./12.*g2_2*n_CHl3_011.r - 3./4.*n_CHq1_01Ddx.r + 3./4.*n_CHq1_01Uux.r + 59./36.*g1_2*n_CHq1_011.r + 9./4.*n_CHq3_01Ddx.r + 9./4.*n_CHq3_01Uux.r - 1./4.*g2_2*n_CHq3_011.r - 3./4.*n_CHu_01uUx.r + 59./18.*g1_2*n_CHu_011.r + 3./2.*n_CHud_01dUx.r, 3./4.*n_CHd_01dDx.i - 59./36.*g1_2*n_CHd_011.i - 1./4.*n_CHe_01eEx.i - 53./36.*g1_2*n_CHe_011.i - 1./4.*n_CHl1_01Eex.i - 59./36.*g1_2*n_CHl1_011.i + 3./4.*n_CHl3_01Eex.i - 1./12.*g2_2*n_CHl3_011.i - 3./4.*n_CHq1_01Ddx.i + 3./4.*n_CHq1_01Uux.i + 59./36.*g1_2*n_CHq1_011.i + 9./4.*n_CHq3_01Ddx.i + 9./4.*n_CHq3_01Uux.i - 1./4.*g2_2*n_CHq3_011.i - 3./4.*n_CHu_01uUx.i + 59./18.*g1_2*n_CHu_011.i + 3./2.*n_CHud_01dUx.i, eE);
    addz(a, -5./2.*CHD - 5./2.*CHbox, 0., eEeE);
    store(f, iCHe, a);
}
void beta_CHq1(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (3./2.*g1_2*g2_2 - 41./24.*g1_2*tr_dD + 53./24.*g1_2*tr_eE + 19./24.*g1_2*tr_uU + 301./972.*g1_4 - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU - 9./2.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 9.*tr_dDdD + 3.*tr_dUuD - 3.*tr_eEeE - 9.*tr_uUuU)*CHq1[k] - 347./108.*g1_2*g2_2*CHq3[k] + (1./3.*g1_2*g3 - g2_2*g3 + 160./9.*g3_3)*CdG_rd[k] + (1./48.*g1_2*g2 + 8.*g2*g3_2 - 9.*g2*lambda - 27./4.*g2*tr_dD - 9./4.*g2*tr_eE - 27./4.*g2*tr_uU - 393./16.*g2_3)*CuW_ru[k] + (-169./432.*g1_2 + 15./16.*g2_2)*Clequ1_tr01ex_ru[k] + (-3./4.*g1_2*g2_2 - 59./243.*g1_4)*Clq1_tr011[k] + (-25./8.*g1_2 + 3./8.*g2_2)*Clq1_tr01Eex[k] + 3.*Clq1_tr01EeEex[k] - 7./108.*g1_2*g2_2*Clq3_tr011[k] + 15./4.*g2_2*Clq3_tr01Eex[k] + (-4./3.*g1_2*g3_2 - 68./243.*g1_4)*Cqd1_tr231[k] + (23./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Cqd1_tr23dDx[k] - 9.*Cqd1_tr23dDdDx[k] + 3./2.*Cqd1_tr23dUuDx[k] + (164./243.*g1_2*g3_2 + 1./6.*g3_2*tr_dD - 1./6.*g3_2*tr_uU)*Cqd8_tr231[k] + (1./36.*g1_2 - 2./3.*g3_2)*Cqd8_tr23dDx[k] - 1./4.*Cqd8_tr23dDdDx[k] + 1./4.*Cqd8_tr23dUuDx[k] - 383./243.*g1_4*Cqe_tr231[k] + (31./8.*g1_2 - 3./8.*g2_2)*Cqe_tr23eEx[k] - 3.*Cqe_tr23eEeEx[k] + (-29./54.*g1_2*g2_2 + 11./243.*g1_2*g3_2 - 29./1458.*g1_4 + 2./3.*g3_2*tr_dD - 2./3.*g3_2*tr_uU)*Cqq1_tr121[k] + (-11./72.*g1_2 + 51./8.*g2_2 - g3_2)*Cqq1_tr12Dd[k] + 4.*Cqq1_tr12DdDd[k] + (31./72.*g1_2 - 51./8.*g2_2 + g3_2)*Cqq1_tr12Uu[k] - 4.*Cqq1_tr12UuUu[k] + (3./2.*g1_2*g2_2 + 2.*g1_2*g3_2 - 8./243.*g1_4)*Cqq1_tr231[k] + (5./4.*g1_2 + 9./4.*g2_2 - 34.*g3_2)*Cqq1_tr23Ddx[k] + 18.*Cqq1_tr23DdDdx[k] + (-17./4.*g1_2 - 9./4.*g2_2 + 34.*g3_2)*Cqq1_tr23Uux[k] - 18.*Cqq1_tr23UuUux[k] + (83./54.*g1_2*g2_2 + 11./81.*g1_2*g3_2 - 29./486.*g1_4 + 2.*g3_2*tr_dD - 2.*g3_2*tr_uU)*Cqq3_tr121[k] + (-11./24.*g1_2 - 111./8.*g2_2 - 3.*g3_2)*Cqq3_tr12Dd[k] + 12.*Cqq3_tr12DdDd[k] + (31./24.*g1_2 + 111./8.*g2_2 + 3.*g3_2)*Cqq3_tr12Uu[k] - 12.*Cqq3_tr12UuUu[k] - 43./18.*g1_2*g2_2*Cqq3_tr231[k] + 45./2.*g2_2*Cqq3_tr23Ddx[k] - 45./2.*g2_2*Cqq3_tr23Uux[k] + (8./3.*g1_2*g3_2 + 1./243.*g1_4)*Cqu1_tr231[k] - 3./2.*Cqu1_tr23uDdUx[k] + (-23./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Cqu1_tr23uUx[k] + 9.*Cqu1_tr23uUuUx[k] + (-430./243.*g1_2*g3_2 + 1./6.*g3_2*tr_dD - 1./6.*g3_2*tr_uU)*Cqu8_tr231[k] - 1./4.*Cqu8_tr23uDdUx[k] + (1./36.*g1_2 + 2./3.*g3_2)*Cqu8_tr23uUx[k] + 1./4.*Cqu8_tr23uUuUx[k] + (-65./648.*g1_2 + 3./2.*g2_2 + 4./9.*g3_2)*Cquqd8_tr12u_rd[k])
    SETM(m, (977./432.*g1_2 + 147./16.*g2_2 + 2./3.*g3_2 - 9.*lambda - 15./2.*tr_dD - 5./2.*tr_eE - 15./2.*tr_uU)*Dd[k] - 17./8.*DdDd[k] + 3./2.*DdUu[k] + (529./432.*g1_2 + 147./16.*g2_2 + 2./3.*g3_2 - 9.*lambda - 15./2.*tr_dD - 5./2.*tr_eE - 15./2.*tr_uU)*Uu[k] + 3./2.*UuDd[k] - 17./8.*UuUu[k])
    slotT<0>(a, CHq1, m);
    SETM(m, (163./36.*g1_2 + 257./24.*g2_2 + 10.*g3_2 - 9.*lambda - 63./4.*tr_dD - 21./4.*tr_eE - 63./4.*tr_uU)*Dd[k] - 93./8.*DdDd[k] + 15./4.*DdUu[k] + (-43./18.*g1_2 - 257./24.*g2_2 - 10.*g3_2 + 9.*lambda + 63./4.*tr_dD + 21./4.*tr_eE + 63./4.*tr_uU)*Uu[k] - 15./4.*UuDd[k] + 93./8.*UuUu[k])
    slotT<0>(a, CHq3, m);
    SETM(m, -3.*Dd[k])
    slot<1>(a, CHq3_pDdx, m);
    SETM(m, (-29./432.*g1_2 + 15./16.*g2_2)*D[k] + DdD[k] - 1./4.*UuD[k])
    slotT<0>(a, Cledq_tr01ex, m);
    SETM(m, -1./6.*Dd[k] + 1./4.*Uu[k])
    slot<1>(a, Cledq_tr01ex_pDx, m);
    SETM(m, (29./216.*g1_2 - 15./8.*g2_2)*D[k] - DdD[k] + 1./2.*UuD[k])
    slotT<0>(a, Cqd1_tr03dx_T, m);
    SETM(m, (31./324.*g1_2 - 5./2.*g2_2)*D[k] - 4./3.*DdD[k] + 2./3.*UuD[k])
    slotT<0>(a, Cqd8_tr03dx_T, m);
    SETM(m, -1./2.*DdU[k] + (-169./216.*g1_2 + 15./8.*g2_2)*U[k] + UuU[k])
    slotT<0>(a, Cqu1_tr03ux_T, m);
    SETM(m, -2./3.*DdU[k] + (-365./324.*g1_2 + 5./2.*g2_2)*U[k] + 4./3.*UuU[k])
    slotT<0>(a, Cqu8_tr03ux_T, m);
    SETM(m, (169./144.*g1_2 - 45./16.*g2_2)*u[k] + 3./4.*uDd[k] - 3.*uUu[k])
    slot<1>(a, Cquqd1_tr23dx, m);
    { Mat x;
      SETM(x, 3./8.*Cledq_tr01eEex[k] - 7./4.*Cqd1_tr03dDdx_T[k] + 1./4.*Cqd1_tr03dUux_T[k] - 19./12.*Cqd8_tr03dDdx_T[k] - 5./12.*Cqd8_tr03dUux_T[k])
      { Mat y;
        SETM(y, (-101./108.*g1_2 - 15./8.*g2_2 + 4./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*CHd[k] - 3./2.*Cdd_tr12dD[k] + 3./2.*Cdd_tr23dDx[k] + 1./108.*g1_2*Ced_tr011[k] + 1./4.*Ced_tr01eEx[k] + 1./108.*g1_2*Cld_tr011[k] + 1./4.*Cqd8_tr01Uux[k] - 1./54.*g1_2*Cud1_tr011[k] - 4./27.*g3_2*Cud8_tr011[k])
        slot<1>(x, y, d); }
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 85./24.*CHd_pDdDx[k] - 1./8.*CHd_pUuDx[k] - 1./12.*CHud_pDdUx[k] - 3./4.*CHud_pUuUx[k] + (-59./16.*g1*g2_2 + 32./9.*g1*g3_2 + 9.*g1*lambda + 9./4.*g1*tr_dD + 3./4.*g1*tr_eE + 9./4.*g1*tr_uU - 835./144.*g1_3)*CdB[k] + 5./2.*g1*CdB_pDdx[k] - 2.*g3*CdG_pUux[k] + (-3./4.*g1_2 + 3./2.*lambda)*CdH[k] + (-23./16.*g1_2*g2 - 8.*g2*g3_2 + 9.*g2*lambda + 27./4.*g2*tr_dD + 9./4.*g2*tr_eE + 27./4.*g2*tr_uU + 393./16.*g2_3)*CdW[k] + 1./54.*g1_2*Cdd_tr231_pDx[k] - 1./108.*g1_2*Cqd1_tr011_pDx[k] - 3./4.*Cqd1_tr01Ddx_pDx[k] + (1./36.*g1_2 - 8./27.*g3_2)*Cqd8_tr011_pDx[k] + (-29./144.*g1_2 + 45./16.*g2_2)*Cquqd1_tr01ux[k] + 3./4.*Cquqd1_tr01ux_pUux[k] - 3./8.*Cquqd1_tr01uDdx[k] + 9./8.*Cquqd1_tr01uUux[k] + (-23./216.*g1_2 + 9./8.*g2_2 - 8./3.*g3_2)*Cquqd1_tr12u[k] + 1./8.*Cquqd1_tr12u_pUux[k] + 9./8.*Cquqd1_tr12uDd[k] - 3./8.*Cquqd1_tr12uUu[k] + 1./72.*g1_2*Cquqd8_tr01ux[k] - 1./8.*Cquqd8_tr01uDdx[k] + 1./8.*Cquqd8_tr01uUux[k] + 9./8.*Cquqd8_tr12uDd[k] - 1./8.*Cquqd8_tr12uUu[k])
      { Mat y;
        SETM(y, 3.*g2*CdW[k] + 1./3.*Cqd1_tr12D[k] + 4./9.*Cqd8_tr12D[k] - 1./2.*Cquqd1_tr01ux[k] - 1./12.*Cquqd1_tr12u[k] - 1./9.*Cquqd8_tr12u[k])
        slotT<0>(x, y, Dd); }
      { Mat y;
        SETM(y, (37./162.*g1_2 - 16./27.*g3_2)*Cdd_tr121[k] - 1./4.*Cld_tr01Eex[k] + 3./4.*Cqd1_tr01Uux[k] - 1./4.*Cqd8_tr01Ddx[k] - 3./4.*Cud1_tr01uUx[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, -9./4.*CHq1_rDd[k] + 5./4.*CHq1_rUu[k] + 12.*g3*CdG_rd[k] + 2.*g3*CuG_ru[k] - 9./4.*g2*CuW_ru[k] + 1./4.*Clequ1_tr01ex_ru[k] + 11./54.*g1_2*Clq1_tr011[k] + 1./2.*Clq1_tr01Eex[k] + 1./6.*g2_2*Clq3_tr011[k] + 3./2.*Clq3_tr01Eex[k] + 11./54.*g1_2*Cqd1_tr231[k] - 3./2.*Cqd1_tr23dDx[k] + 1./54.*g3_2*Cqd8_tr231[k] + 11./54.*g1_2*Cqe_tr231[k] - 1./2.*Cqe_tr23eEx[k] + (5./81.*g1_2 + 2./3.*g2_2 - 46./27.*g3_2)*Cqq1_tr121[k] - 4.*Cqq1_tr12Dd[k] - 2.*Cqq1_tr12Uu[k] - 11./27.*g1_2*Cqq1_tr231[k] + 3.*Cqq1_tr23Ddx[k] - 3.*Cqq1_tr23Uux[k] + (5./27.*g1_2 - 2./3.*g2_2 - 46./9.*g3_2)*Cqq3_tr121[k] + 6.*Cqq3_tr12Uu[k] + g2_2*Cqq3_tr231[k] + 9.*Cqq3_tr23Ddx[k] + 9.*Cqq3_tr23Uux[k] + 1./2.*Cqu1_tr12U_ru[k] - 11./27.*g1_2*Cqu1_tr231[k] + 3./2.*Cqu1_tr23uUx[k] + 1./54.*g3_2*Cqu8_tr231[k] - 3./4.*Cquqd1_tr23dx_ru[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, -9./4.*CHq1_rUu[k] - 5./4.*g1*CdB_rd[k] + 9./4.*g2*CdW_rd[k] - 3.*g2*CuW_ru[k] - 1./6.*Clequ1_tr01ex_ru[k] + 25./54.*g1_2*Clq1_tr011[k] + 1./2.*Clq1_tr01Eex[k] - 1./6.*g2_2*Clq3_tr011[k] - 3./2.*Clq3_tr01Eex[k] + 25./54.*g1_2*Cqd1_tr231[k] - 3./2.*Cqd1_tr23dDx[k] - 1./54.*g3_2*Cqd8_tr231[k] + 25./54.*g1_2*Cqe_tr231[k] - 1./2.*Cqe_tr23eEx[k] + (4./81.*g1_2 - 2./3.*g2_2 + 46./27.*g3_2)*Cqq1_tr121[k] + 2.*Cqq1_tr12Dd[k] + 4.*Cqq1_tr12Uu[k] - 25./27.*g1_2*Cqq1_tr231[k] + 3.*Cqq1_tr23Ddx[k] - 3.*Cqq1_tr23Uux[k] + (4./27.*g1_2 + 2./3.*g2_2 + 46./9.*g3_2)*Cqq3_tr121[k] - 6.*Cqq3_tr12Dd[k] - g2_2*Cqq3_tr231[k] - 9.*Cqq3_tr23Ddx[k] - 9.*Cqq3_tr23Uux[k] - 1./3.*Cqu1_tr12U_ru[k] - 25./27.*g1_2*Cqu1_tr231[k] + 3./2.*Cqu1_tr23uUx[k] - 1./54.*g3_2*Cqu8_tr231[k] + 1./12.*Cquqd1_tr03dx_T_ru[k] + 1./2.*Cquqd1_tr23dx_ru[k] + 1./9.*Cquqd8_tr03dx_T_ru[k] + 1./6.*Cquqd8_tr12u_rd[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, 3.*CHq3_pUux[k] - 1./2.*Cqd1_tr03dx_T_pDx[k] - 2./3.*Cqd8_tr03dx_T_pDx[k])
      slot<1>(a, x, Uu); }
    { Mat x;
      SETM(x, -1./8.*CHu_pDdUx[k] + (-53./54.*g1_2 - 15./8.*g2_2 + 4./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*CHu_pUx[k] + 85./24.*CHu_pUuUx[k] + (-55./16.*g1*g2_2 + 64./9.*g1*g3_2 + 9.*g1*lambda + 9./4.*g1*tr_dD + 3./4.*g1*tr_eE + 9./4.*g1*tr_uU - 1777./432.*g1_3)*CuB[k] - 3./4.*g1*CuB_pDdx[k] - 1./2.*g1*CuB_pUux[k] + (43./27.*g1_2*g3 + g2_2*g3 - 160./9.*g3_3)*CuG[k] - 12.*g3*CuG_pUux[k] + (3./2.*g1_2 - 3./2.*lambda)*CuH[k] + 3./8.*Clequ1_tr01eEex[k] + (17./4.*g1_2 + 21./4.*g2_2)*Clequ3_tr01ex[k] - 5.*Clequ3_tr01eEex[k] + 7./108.*g1_2*Cqu1_tr011_pUx[k] + (19./216.*g1_2 - 9./8.*g2_2 + 8./3.*g3_2)*Cquqd1_tr03dx_T[k] - 1./8.*Cquqd1_tr03dx_T_pDdx[k] + 3./8.*Cquqd1_tr03dDdx_T[k] - 9./8.*Cquqd1_tr03dUux_T[k] - 9./8.*Cquqd1_tr23dDdx[k] + 3./8.*Cquqd1_tr23dUux[k] + (103./648.*g1_2 - 3./2.*g2_2 - 4./9.*g3_2)*Cquqd8_tr03dx_T[k] - 1./6.*Cquqd8_tr03dx_T_pDdx[k] + 1./8.*Cquqd8_tr03dDdx_T[k] - 9./8.*Cquqd8_tr03dUux_T[k] + 1./72.*g1_2*Cquqd8_tr23dx[k] - 1./8.*Cquqd8_tr23dDdx[k] + 1./8.*Cquqd8_tr23dUux[k] + (-29./81.*g1_2 + 16./27.*g3_2)*Cuu_tr121_pUx[k])
      SETM(m, 2./3.*Dd[k] - 4./9.*Uu[k])
      slotT<0>(x, Cqu8_tr12U, m);
      { Mat y;
        SETM(y, -7./108.*g1_2*Ceu_tr011[k] - 1./4.*Clu_tr01Eex[k] - 3./4.*Cqu1_tr01Ddx[k] + 3./4.*Cqu1_tr01Uux[k] + (1./36.*g1_2 + 8./27.*g3_2)*Cqu8_tr011[k] + 1./4.*Cqu8_tr01Uux[k] + 4./27.*g3_2*Cud8_tr231[k] + 3./2.*Cuu_tr12uU[k] - 3./2.*Cuu_tr23uUx[k])
        slotT<0>(x, y, U); }
      slot<1>(a, x, u); }
    { Mat x;
      SETM(x, 3./4.*CHud_pUx[k] - 4./3.*g1*CdB[k] + 28./3.*g3*CdG[k] + 3./4.*CdH[k] - 3./2.*g2*CdW[k] + 3.*Cquqd1_tr01ux[k] + 1./2.*Cquqd1_tr12u[k] + 2./3.*Cquqd8_tr12u[k])
      slot<1>(a, x, dDd); }
    { Mat x;
      SETM(x, 1./12.*CHud_pUx[k] - 3./2.*g1*CdB[k] - 2.*g3*CdG[k] + 15./2.*g2*CdW[k] - 3./4.*Cquqd1_tr01ux[k] - 1./8.*Cquqd1_tr12u[k] - 1./6.*Cquqd8_tr12u[k])
      slot<1>(a, x, dUu); }
    { Mat x;
      SETM(x, -g1*CuB[k] + 2.*g3*CuG[k] - 15./2.*g2*CuW[k] - 1./4.*Clequ1_tr01ex[k] + 1./8.*Cquqd1_tr03dx_T[k] + 1./6.*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uDd); }
    { Mat x;
      SETM(x, -11./3.*g1*CuB[k] - 28./3.*g3*CuG[k] - 3./4.*CuH[k] + 3./2.*g2*CuW[k] + Clequ1_tr01ex[k] - 1./2.*Cquqd1_tr03dx_T[k] - 2./3.*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uUu); }
    { Mat x;
      SETM(x, -1./4.*Cqu1_tr03uDdx_T[k] + 7./4.*Cqu1_tr03uUux_T[k] + 5./12.*Cqu8_tr03uDdx_T[k] + 19./12.*Cqu8_tr03uUux_T[k])
      { Mat y;
        SETM(y, 1./4.*Ceu_tr01eEx[k] - 7./108.*g1_2*Clu_tr011[k] - 1./4.*Cqu8_tr01Ddx[k] - 7./108.*g1_2*Cud1_tr231[k] + 3./4.*Cud1_tr23dDx[k] + 7./27.*g1_2*Cuu_tr231[k])
        slot<1>(x, y, u); }
      slotT<0>(a, x, U); }
    addz1(a, -20./9.*g1_2*g3_3*CG + (1./4.*g1_2*g2_2 - 2.*g1_2*lambda + 5./18.*g1_4)*CHB + (41./96.*g1_2*g2_2 + 5./36.*g1_2*lambda - 1./12.*g1_2*tr_dD - 1./36.*g1_2*tr_eE - 1./12.*g1_2*tr_uU + 181./2592.*g1_4)*CHD + 4./3.*g1_2*g3_2*CHG + 11./12.*g1_2*g2_2*CHW + (-g1*g2*lambda - 3./8.*g1*g2_3 + 11./24.*g1_3*g2)*CHWB + (7./216.*g1_2*g2_2 + 5./18.*g1_2*lambda - 1./12.*g1_2*tr_dD - 1./36.*g1_2*tr_eE - 1./12.*g1_2*tr_uU + 20./81.*g1_4)*CHbox - 7./6.*g1_2*g2_3*CW + 7./24.*g1_2*n_CHd_01dDx.r + (-4./9.*g1_2*g3_2 - 31./648.*g1_4 - 4.*g3_4)*n_CHd_011.r + 77./216.*g1_2*n_CHe_01eEx.r - 295./648.*g1_4*n_CHe_011.r + 49./216.*g1_2*n_CHl1_01Eex.r + (-1./4.*g1_2*g2_2 + 29./648.*g1_4 + 9./4.*g2_4)*n_CHl1_011.r + 1./72.*g1_2*n_CHl3_01Eex.r - 29./216.*g1_2*g2_2*n_CHl3_011.r - 7./72.*g1_2*n_CHq1_01Ddx.r - 7./24.*g1_2*n_CHq1_01Uux.r + (1./4.*g1_2*g2_2 + 4./9.*g1_2*g3_2 - 5./648.*g1_4 + 27./4.*g2_4 + 8.*g3_4)*n_CHq1_011.r - 7./24.*g1_2*n_CHq3_01Ddx.r - 1./8.*g1_2*n_CHq3_01Uux.r - 29./72.*g1_2*g2_2*n_CHq3_011.r - 49./72.*g1_2*n_CHu_01uUx.r + (8./9.*g1_2*g3_2 - 5./324.*g1_4 - 4.*g3_4)*n_CHu_011.r + 17./36.*g1_2*n_CHud_01dUx.r - 1./2.*g1*n_CdB_01dDdx.r + (3./2.*g1*g2_2 - 1./12.*g1_3)*n_CdB_01dx.r - 1./2.*g1*n_CdB_01dUux.r + (16./9.*g1_2*g3 - 16.*g3_3)*n_CdG_01dx.r + (3./4.*g1_2*g2 - 27./2.*g2_3)*n_CdW_01dx.r - 4./9.*g1_2*n_Cdd_031_12dD.r + 4./81.*g1_4*n_Cdd_031_121.r - 1./6.*g1*n_CeB_01eEex.r + (1./2.*g1*g2_2 - 1./4.*g1_3)*n_CeB_01ex.r + (-5./12.*g1_2*g2 - 9./2.*g2_3)*n_CeW_01ex.r - 4./9.*g1_2*n_Cee_011_23eEx.r + 4./27.*g1_4*n_Cee_011_231.r + 2./9.*g1_2*n_Cll_031_12Ee.r + 2./27.*g1_4*n_Cll_031_121.r + 1./6.*g3_2*n_Cqd8_01Ddx_231.r - 1./6.*g3_2*n_Cqd8_01Uux_231.r - 1./54.*g1_2*g3_2*n_Cqd8_011_231.r + (-2./9.*g1_2 + 2./3.*g3_2)*n_Cqq1_031_12Dd.r + (2./9.*g1_2 - 2./3.*g3_2)*n_Cqq1_031_12Uu.r + (-2./27.*g1_2*g3_2 + 2./81.*g1_4)*n_Cqq1_031_121.r + (-2./3.*g1_2 + 2.*g3_2)*n_Cqq3_031_12Dd.r + (2./3.*g1_2 - 2.*g3_2)*n_Cqq3_031_12Uu.r + (-2./9.*g1_2*g3_2 + 2./27.*g1_4)*n_Cqq3_031_121.r + 1./6.*g3_2*n_Cqu8_01Ddx_231.r - 1./6.*g3_2*n_Cqu8_01Uux_231.r - 1./54.*g1_2*g3_2*n_Cqu8_011_231.r + 1./2.*g1*n_CuB_01uDdx.r + 1./2.*g1*n_CuB_01uUux.r + (-3./2.*g1*g2_2 + 25./12.*g1_3)*n_CuB_01ux.r + (16./9.*g1_2*g3 + 16.*g3_3)*n_CuG_01ux.r + (-1./4.*g1_2*g2 + 27./2.*g2_3)*n_CuW_01ux.r - 8./9.*g1_2*n_Cuu_031_12uU.r + 16./81.*g1_4*n_Cuu_031_121.r, 7./24.*g1_2*n_CHd_01dDx.i + (-4./9.*g1_2*g3_2 - 31./648.*g1_4 - 4.*g3_4)*n_CHd_011.i + 77./216.*g1_2*n_CHe_01eEx.i - 295./648.*g1_4*n_CHe_011.i + 49./216.*g1_2*n_CHl1_01Eex.i + (-1./4.*g1_2*g2_2 + 29./648.*g1_4 + 9./4.*g2_4)*n_CHl1_011.i + 1./72.*g1_2*n_CHl3_01Eex.i - 29./216.*g1_2*g2_2*n_CHl3_011.i - 7./72.*g1_2*n_CHq1_01Ddx.i - 7./24.*g1_2*n_CHq1_01Uux.i + (1./4.*g1_2*g2_2 + 4./9.*g1_2*g3_2 - 5./648.*g1_4 + 27./4.*g2_4 + 8.*g3_4)*n_CHq1_011.i - 7./24.*g1_2*n_CHq3_01Ddx.i - 1./8.*g1_2*n_CHq3_01Uux.i - 29./72.*g1_2*g2_2*n_CHq3_011.i - 49./72.*g1_2*n_CHu_01uUx.i + (8./9.*g1_2*g3_2 - 5./324.*g1_4 - 4.*g3_4)*n_CHu_011.i + 17./36.*g1_2*n_CHud_01dUx.i - 1./2.*g1*n_CdB_01dDdx.i + (3./2.*g1*g2_2 - 1./12.*g1_3)*n_CdB_01dx.i - 1./2.*g1*n_CdB_01dUux.i + (16./9.*g1_2*g3 - 16.*g3_3)*n_CdG_01dx.i + (3./4.*g1_2*g2 - 27./2.*g2_3)*n_CdW_01dx.i - 4./9.*g1_2*n_Cdd_031_12dD.i + 4./81.*g1_4*n_Cdd_031_121.i - 1./6.*g1*n_CeB_01eEex.i + (1./2.*g1*g2_2 - 1./4.*g1_3)*n_CeB_01ex.i + (-5./12.*g1_2*g2 - 9./2.*g2_3)*n_CeW_01ex.i - 4./9.*g1_2*n_Cee_011_23eEx.i + 4./27.*g1_4*n_Cee_011_231.i + 2./9.*g1_2*n_Cll_031_12Ee.i + 2./27.*g1_4*n_Cll_031_121.i + 1./6.*g3_2*n_Cqd8_01Ddx_231.i - 1./6.*g3_2*n_Cqd8_01Uux_231.i - 1./54.*g1_2*g3_2*n_Cqd8_011_231.i + (-2./9.*g1_2 + 2./3.*g3_2)*n_Cqq1_031_12Dd.i + (2./9.*g1_2 - 2./3.*g3_2)*n_Cqq1_031_12Uu.i + (-2./27.*g1_2*g3_2 + 2./81.*g1_4)*n_Cqq1_031_121.i + (-2./3.*g1_2 + 2.*g3_2)*n_Cqq3_031_12Dd.i + (2./3.*g1_2 - 2.*g3_2)*n_Cqq3_031_12Uu.i + (-2./9.*g1_2*g3_2 + 2./27.*g1_4)*n_Cqq3_031_121.i + 1./6.*g3_2*n_Cqu8_01Ddx_231.i - 1./6.*g3_2*n_Cqu8_01Uux_231.i - 1./54.*g1_2*g3_2*n_Cqu8_011_231.i + 1./2.*g1*n_CuB_01uDdx.i + 1./2.*g1*n_CuB_01uUux.i + (-3./2.*g1*g2_2 + 25./12.*g1_3)*n_CuB_01ux.i + (16./9.*g1_2*g3 + 16.*g3_3)*n_CuG_01ux.i + (-1./4.*g1_2*g2 + 27./2.*g2_3)*n_CuW_01ux.i - 8./9.*g1_2*n_Cuu_031_12uU.i + 16./81.*g1_4*n_Cuu_031_121.i);
    addz(a, 2.*g3_3*CG - 4./9.*g1_2*CHB + (-101./144.*g1_2 - 9./4.*g2_2 + 4./3.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHD + 20./3.*g3_2*CHG + 9./4.*g2_2*CHW - 7./8.*g1*g2*CHWB + (-229./288.*g1_2 - 41./96.*g2_2 + 4./3.*g3_2 - 3./2.*lambda + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHbox - 57./4.*g2_3*CW - 3./8.*n_CHd_01dDx.r + 1./8.*g1_2*n_CHd_011.r - 1./8.*n_CHe_01eEx.r + 1./8.*g1_2*n_CHe_011.r + 1./8.*n_CHl1_01Eex.r + 1./8.*g1_2*n_CHl1_011.r - 3./8.*n_CHl3_01Eex.r - 29./24.*g2_2*n_CHl3_011.r + 3./8.*n_CHq1_01Ddx.r - 3./8.*n_CHq1_01Uux.r - 1./8.*g1_2*n_CHq1_011.r - 9./8.*n_CHq3_01Ddx.r - 9./8.*n_CHq3_01Uux.r - 29./8.*g2_2*n_CHq3_011.r + 3./8.*n_CHu_01uUx.r - 1./4.*g1_2*n_CHu_011.r - 3./4.*n_CHud_01dUx.r, -3./8.*n_CHd_01dDx.i + 1./8.*g1_2*n_CHd_011.i - 1./8.*n_CHe_01eEx.i + 1./8.*g1_2*n_CHe_011.i + 1./8.*n_CHl1_01Eex.i + 1./8.*g1_2*n_CHl1_011.i - 3./8.*n_CHl3_01Eex.i - 29./24.*g2_2*n_CHl3_011.i + 3./8.*n_CHq1_01Ddx.i - 3./8.*n_CHq1_01Uux.i - 1./8.*g1_2*n_CHq1_011.i - 9./8.*n_CHq3_01Ddx.i - 9./8.*n_CHq3_01Uux.i - 29./8.*g2_2*n_CHq3_011.i + 3./8.*n_CHu_01uUx.i - 1./4.*g1_2*n_CHu_011.i - 3./4.*n_CHud_01dUx.i, Dd);
    addz(a, 25./16.*CHD + 7./4.*CHbox, 0., DdDd);
    addz(a, -2.*g3_3*CG - 2./9.*g1_2*CHB + (91./144.*g1_2 + 9./4.*g2_2 - 4./3.*g3_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*CHD - 20./3.*g3_2*CHG - 9./4.*g2_2*CHW + 23./8.*g1*g2*CHWB + (-115./288.*g1_2 + 41./96.*g2_2 - 4./3.*g3_2 + 3./2.*lambda - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*CHbox + 57./4.*g2_3*CW + 3./8.*n_CHd_01dDx.r + 11./72.*g1_2*n_CHd_011.r + 1./8.*n_CHe_01eEx.r + 11./72.*g1_2*n_CHe_011.r - 1./8.*n_CHl1_01Eex.r + 11./72.*g1_2*n_CHl1_011.r + 3./8.*n_CHl3_01Eex.r + 29./24.*g2_2*n_CHl3_011.r - 3./8.*n_CHq1_01Ddx.r + 3./8.*n_CHq1_01Uux.r - 11./72.*g1_2*n_CHq1_011.r + 9./8.*n_CHq3_01Ddx.r + 9./8.*n_CHq3_01Uux.r + 29./8.*g2_2*n_CHq3_011.r - 3./8.*n_CHu_01uUx.r - 11./36.*g1_2*n_CHu_011.r + 3./4.*n_CHud_01dUx.r, 3./8.*n_CHd_01dDx.i + 11./72.*g1_2*n_CHd_011.i + 1./8.*n_CHe_01eEx.i + 11./72.*g1_2*n_CHe_011.i - 1./8.*n_CHl1_01Eex.i + 11./72.*g1_2*n_CHl1_011.i + 3./8.*n_CHl3_01Eex.i + 29./24.*g2_2*n_CHl3_011.i - 3./8.*n_CHq1_01Ddx.i + 3./8.*n_CHq1_01Uux.i - 11./72.*g1_2*n_CHq1_011.i + 9./8.*n_CHq3_01Ddx.i + 9./8.*n_CHq3_01Uux.i + 29./8.*g2_2*n_CHq3_011.i - 3./8.*n_CHu_01uUx.i - 11./36.*g1_2*n_CHu_011.i + 3./4.*n_CHud_01dUx.i, Uu);
    addz(a, -25./16.*CHD - 7./4.*CHbox, 0., UuUu);
    store(f, iCHq1, a);
}
void beta_CHq3(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, -347./324.*g1_2*g2_2*CHq1[k] + (5./12.*g1_2*g2_2 - 29./24.*g1_2*tr_dD + 19./8.*g1_2*tr_eE + 31./24.*g1_2*tr_uU - 1./6.*g1_4 - 4.*g2_2*g3_2 + 59./8.*g2_2*tr_dD + 59./24.*g2_2*tr_eE + 59./8.*g2_2*tr_uU - 239./36.*g2_4 + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 15./2.*tr_dDdD - 5./2.*tr_eEeE - 15./2.*tr_uUuU)*CHq3[k] + (-47./144.*g1*g2_2 + 8./9.*g1*g3_2 + 3.*g1*lambda + 9./4.*g1*tr_dD + 3./4.*g1*tr_eE + 9./4.*g1*tr_uU - 2509./432.*g1_3)*CdB_rd[k] + (1./16.*g1_2 + 19./144.*g2_2)*Cledq_tr01ex_pDx[k] + (3./16.*g1_2 - 19./144.*g2_2)*Clequ1_tr01ex_ru[k] + (17./162.*g1_2*g2_2 - 1./12.*g2_4)*Clq1_tr011[k] + 5./4.*g2_2*Clq1_tr01Eex[k] + (5./18.*g1_2*g2_2 + 77./36.*g2_4)*Clq3_tr011[k] + (-91./24.*g1_2 - 71./24.*g2_2)*Clq3_tr01Eex[k] + 5./2.*Clq3_tr01EeEex[k] + 17./162.*g1_2*g2_2*Cqd1_tr231[k] + 9./2.*g2_2*Cqd1_tr23dDx[k] + (-1./6.*g1_2 - 65./108.*g2_2)*Cqd8_tr03dx_T_pDx[k] - 41./162.*g2_2*g3_2*Cqd8_tr231[k] + 17./162.*g1_2*g2_2*Cqe_tr231[k] + 3./2.*g2_2*Cqe_tr23eEx[k] + (-29./486.*g1_2*g2_2 + 65./81.*g2_2*g3_2 + 35./9.*g2_4)*Cqq1_tr121[k] + (-1./24.*g1_2 - 67./24.*g2_2 - g3_2)*Cqq1_tr12Dd[k] + 9./2.*Cqq1_tr12DdDd[k] - 2.*Cqq1_tr12DdUu[k] + (-7./8.*g1_2 - 67./24.*g2_2 - g3_2)*Cqq1_tr12Uu[k] + 9./2.*Cqq1_tr12UuUu[k] + (-17./81.*g1_2*g2_2 - 1./2.*g2_4)*Cqq1_tr231[k] + 15./2.*g2_2*Cqq1_tr23Ddx[k] + 15./2.*g2_2*Cqq1_tr23Uux[k] + (-5./162.*g1_2*g2_2 - 67./27.*g2_2*g3_2 - 56./9.*g2_4)*Cqq3_tr121[k] + (1./24.*g1_2 + 331./24.*g2_2 + g3_2)*Cqq3_tr12Dd[k] - 9./2.*Cqq3_tr12DdDd[k] + 2.*Cqq3_tr12DdUu[k] + (7./8.*g1_2 + 331./24.*g2_2 + g3_2)*Cqq3_tr12Uu[k] - 9./2.*Cqq3_tr12UuUu[k] + (1./9.*g1_2*g2_2 + 6.*g2_2*g3_2 + 77./6.*g2_4)*Cqq3_tr231[k] + (5./4.*g1_2 - 71./4.*g2_2 - 34.*g3_2)*Cqq3_tr23Ddx[k] + 15.*Cqq3_tr23DdDdx[k] + (9./4.*g1_2 - 71./4.*g2_2 - 34.*g3_2)*Cqq3_tr23Uux[k] + 15.*Cqq3_tr23UuUux[k] + (3./8.*g1_2 - 19./72.*g2_2)*Cqu1_tr03ux_T_pUx[k] - 17./81.*g1_2*g2_2*Cqu1_tr231[k] + 9./2.*g2_2*Cqu1_tr23uUx[k] - 41./162.*g2_2*g3_2*Cqu8_tr231[k] + (-1./18.*g1_2 + 17./36.*g2_2 - 8./3.*g3_2)*Cquqd1_tr12u_rd[k] + (-9./16.*g1_2 + 19./48.*g2_2)*Cquqd1_tr23dx_ru[k] - 1./24.*g2_2*Cquqd8_tr01ux_rd[k] + (-2./27.*g1_2 + 109./216.*g2_2 + 4./9.*g3_2)*Cquqd8_tr12u_rd[k] - 1./24.*g2_2*Cquqd8_tr23dx_ru[k])
    SETM(m, (203./216.*g1_2 + 34./9.*g2_2 + 10./3.*g3_2 - 3.*lambda - 21./4.*tr_dD - 7./4.*tr_eE - 21./4.*tr_uU)*Dd[k] - 25./8.*DdDd[k] - 5./4.*DdUu[k] + (-25./216.*g1_2 - 34./9.*g2_2 - 10./3.*g3_2 + 3.*lambda + 21./4.*tr_dD + 7./4.*tr_eE + 21./4.*tr_uU)*Uu[k] + 5./4.*UuDd[k] + 25./8.*UuUu[k])
    slotT<0>(a, CHq1, m);
    SETM(m, (497./144.*g1_2 + 165./16.*g2_2 - 10./3.*g3_2 - 9.*lambda - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*Dd[k] + 31./8.*DdDd[k] + 1./2.*DdUu[k] + (41./144.*g1_2 + 165./16.*g2_2 - 10./3.*g3_2 - 9.*lambda - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*Uu[k] + 1./2.*UuDd[k] + 31./8.*UuUu[k])
    slotT<0>(a, CHq3, m);
    SETM(m, (43./27.*g1_2*g3 + 29./9.*g2_2*g3 + 160./9.*g3_3)*d[k] - 8./3.*g3*dDd[k] + 2.*g3*dUu[k])
    slot<1>(a, CdG, m);
    SETM(m, (163./144.*g1*g2_2 - 40./9.*g1*g3_2 - 3.*g1*lambda - 9./4.*g1*tr_dD - 3./4.*g1*tr_eE - 9./4.*g1*tr_uU + 2333./432.*g1_3)*u[k] + 5./4.*g1*uDd[k] - 19./12.*g1*uUu[k])
    slot<1>(a, CuB, m);
    SETM(m, (31./27.*g1_2*g3 + 29./9.*g2_2*g3 + 160./9.*g3_3)*u[k] + 2.*g3*uDd[k] - 8./3.*g3*uUu[k])
    slot<1>(a, CuG, m);
    SETM(m, (-163./144.*g1_2*g2 - 16./3.*g2*g3_2 + 9.*g2*lambda - 9./4.*g2*tr_dD - 3./4.*g2*tr_eE - 9./4.*g2*tr_uU - 87./16.*g2_3)*u[k] - 15./4.*g2*uDd[k] + 3./4.*g2*uUu[k])
    slot<1>(a, CuW, m);
    SETM(m, 3.*Dd[k] - 3.*Uu[k])
    slotT<0>(a, Cqq3_tr12Uu, m);
    { Mat x;
      SETM(x, 1./8.*Cledq_tr01eEex[k] + (-1./8.*g1_2 - 19./72.*g2_2)*Cqd1_tr03dx_T[k] - 1./4.*Cqd1_tr03dDdx_T[k] - 1./4.*Cqd1_tr03dUux_T[k] + 5./12.*Cqd8_tr03dDdx_T[k] + 5./12.*Cqd8_tr03dUux_T[k])
      SETM(m, -1./6.*Dd[k] + 1./4.*Uu[k])
      slot<1>(x, Cledq_tr01ex, m);
      { Mat y;
        SETM(y, (49./432.*g1_2 + 3./16.*g2_2 - 4./3.*g3_2)*CHd[k] + 1./2.*Cdd_tr12dD[k] + 3./2.*Cdd_tr23dDx[k] + 1./108.*g1_2*Ced_tr011[k] + 1./4.*Ced_tr01eEx[k] - 1./4.*Cld_tr01Eex[k] - 3./4.*Cqd1_tr01Ddx[k] - 1./54.*g1_2*Cud1_tr011[k])
        slot<1>(x, y, d); }
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 1./24.*CHd_pDdDx[k] - 5./8.*CHd_pUuDx[k] - 1./12.*CHud_pDdUx[k] + (-13./72.*g1_2 + 3./8.*g2_2 - 8./3.*g3_2)*CHud_pUx[k] - 1./2.*CHud_pUuUx[k] - 2./3.*g3*CdG_pUux[k] + (-1./4.*g1_2 + 3./2.*lambda)*CdH[k] + (-31./144.*g1_2*g2 - 16./3.*g2*g3_2 + 9.*g2*lambda - 9./4.*g2*tr_dD - 3./4.*g2*tr_eE - 9./4.*g2*tr_uU - 87./16.*g2_3)*CdW[k] + 11./4.*g2*CdW_pUux[k] + (1./162.*g1_2 - 16./27.*g3_2)*Cdd_tr121_pDx[k] + (3./16.*g1_2 + 19./48.*g2_2)*Cquqd1_tr01ux[k] + 3./8.*Cquqd1_tr01uDdx[k] + 3./8.*Cquqd1_tr01uUux[k] - 9./8.*Cquqd1_tr12uDd[k] - 3./8.*Cquqd1_tr12uUu[k] + 1./8.*Cquqd8_tr01uDdx[k] + 1./8.*Cquqd8_tr01uUux[k] + 1./6.*Cquqd8_tr12u_pUux[k] - 9./8.*Cquqd8_tr12uDd[k] - 1./8.*Cquqd8_tr12uUu[k] - 4./27.*g3_2*Cud8_tr011_pDx[k])
      { Mat y;
        SETM(y, 3./2.*g2*CdW[k] + 1./3.*Cqd1_tr12D[k] + 4./9.*Cqd8_tr12D[k] - 1./2.*Cquqd1_tr01ux[k] - 1./9.*Cquqd8_tr12u[k])
        slotT<0>(x, y, Dd); }
      { Mat y;
        SETM(y, 1./54.*g1_2*Cdd_tr231[k] + 1./108.*g1_2*Cld_tr011[k] - 1./108.*g1_2*Cqd1_tr011[k] + 3./4.*Cqd1_tr01Uux[k] - 8./27.*g3_2*Cqd8_tr011[k] - 3./4.*Cud1_tr01uUx[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, -7./4.*CHq3_pDdx[k] - 1./2.*Cqd1_tr03dx_T_pDx[k] - 2./3.*Cqd8_tr03dx_T_pDx[k])
      slot<1>(a, x, Uu); }
    { Mat x;
      SETM(x, -1./12.*g1*CuB_pDdx[k] - 2./3.*g3*CuG_pDdx[k] + (-1./2.*g1_2 + 3./2.*lambda)*CuH[k] + 7./108.*g1_2*Ceu_tr011_pUx[k] - 1./8.*Clequ1_tr01eEex[k] + (-11./4.*g1_2 - 29./12.*g2_2)*Clequ3_tr01ex[k] + Clequ3_tr01eEex[k] - 7./108.*g1_2*Cqu1_tr011_pUx[k] - 8./27.*g3_2*Cqu8_tr011_pUx[k] + (-1./18.*g1_2 + 17./36.*g2_2 - 8./3.*g3_2)*Cquqd1_tr03dx_T[k] - 3./8.*Cquqd1_tr03dDdx_T[k] - 9./8.*Cquqd1_tr03dUux_T[k] + 3./4.*Cquqd1_tr23dx_pDdx[k] + 3./8.*Cquqd1_tr23dDdx[k] + 3./8.*Cquqd1_tr23dUux[k] + (-2./27.*g1_2 + 109./216.*g2_2 + 4./9.*g3_2)*Cquqd8_tr03dx_T[k] - 1./8.*Cquqd8_tr03dDdx_T[k] - 9./8.*Cquqd8_tr03dUux_T[k] + 1./8.*Cquqd8_tr23dDdx[k] + 1./8.*Cquqd8_tr23dUux[k] + Cud1_tr03dUx_T_pDx[k] + 4./3.*Cud8_tr03dUx_T_pDx[k])
      SETM(m, 5./8.*DdU[k] + (7./432.*g1_2 - 3./16.*g2_2 + 4./3.*g3_2)*U[k] - 1./24.*UuU[k])
      slotT<0>(x, CHu, m);
      SETM(m, -2./3.*Dd[k] + 4./9.*Uu[k])
      slotT<0>(x, Cqu8_tr12U, m);
      { Mat y;
        SETM(y, -1./4.*Ceu_tr01eEx[k] + (-7./81.*g1_2 - 16./27.*g3_2)*Cuu_tr121[k] + 1./2.*Cuu_tr12uU[k] + 3./2.*Cuu_tr23uUx[k])
        slotT<0>(x, y, U); }
      slot<1>(a, x, u); }
    { Mat x;
      SETM(x, -1./2.*CHud_pUx[k] + 11./12.*g1*CdB[k] + 3./4.*g2*CdW[k])
      slot<1>(a, x, dDd); }
    { Mat x;
      SETM(x, -1./12.*CHud_pUx[k] - 3./4.*g1*CdB[k] + 3./4.*CdH[k] - 15./4.*g2*CdW[k] + 3./4.*Cquqd1_tr01ux[k] + 1./8.*Cquqd1_tr12u[k] + 1./6.*Cquqd8_tr12u[k])
      slot<1>(a, x, dUu); }
    { Mat x;
      SETM(x, -1./12.*g1*CdB_rd[k] + 3./2.*g2*CuW_ru[k] + 1./6.*Clequ1_tr01ex_ru[k] - 25./54.*g1_2*Clq1_tr011[k] - 1./2.*Clq1_tr01Eex[k] - 5./6.*g2_2*Clq3_tr011[k] + 1./2.*Clq3_tr01Eex[k] - 25./54.*g1_2*Cqd1_tr231[k] + 3./2.*Cqd1_tr23dDx[k] + 1./54.*g3_2*Cqd8_tr231[k] - 25./54.*g1_2*Cqe_tr231[k] + 1./2.*Cqe_tr23eEx[k] + (-4./81.*g1_2 - 1./3.*g2_2 - 46./27.*g3_2)*Cqq1_tr121[k] + Cqq1_tr12Dd[k] - Cqq1_tr12Uu[k] + 25./27.*g1_2*Cqq1_tr231[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq1_tr23Uux[k] + (-4./27.*g1_2 + 1./3.*g2_2 - 46./9.*g3_2)*Cqq3_tr121[k] + 3.*Cqq3_tr12Dd[k] - 5.*g2_2*Cqq3_tr231[k] + 3.*Cqq3_tr23Ddx[k] + 3.*Cqq3_tr23Uux[k] + 1./3.*Cqu1_tr12U_ru[k] + 25./27.*g1_2*Cqu1_tr231[k] - 3./2.*Cqu1_tr23uUx[k] + 1./54.*g3_2*Cqu8_tr231[k] + 3./4.*Cquqd1_tr01ux_rd[k] - 1./12.*Cquqd1_tr03dx_T_ru[k] + 1./8.*Cquqd1_tr12u_rd[k] - 1./2.*Cquqd1_tr23dx_ru[k] - 1./9.*Cquqd8_tr03dx_T_ru[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, 3./4.*CuH[k] - 1./4.*Clequ1_tr01ex[k] + 1./8.*Cquqd1_tr03dx_T[k] + 3./4.*Cquqd1_tr23dx[k] + 1./6.*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, uDd); }
    { Mat x;
      SETM(x, 11./4.*g2*CuW_ru[k] - 1./4.*Clequ1_tr01ex_ru[k] + 11./54.*g1_2*Clq1_tr011[k] + 1./2.*Clq1_tr01Eex[k] - 5./6.*g2_2*Clq3_tr011[k] + 1./2.*Clq3_tr01Eex[k] + 11./54.*g1_2*Cqd1_tr231[k] - 3./2.*Cqd1_tr23dDx[k] + 1./54.*g3_2*Cqd8_tr231[k] + 11./54.*g1_2*Cqe_tr231[k] - 1./2.*Cqe_tr23eEx[k] + (5./81.*g1_2 - 1./3.*g2_2 - 46./27.*g3_2)*Cqq1_tr121[k] - Cqq1_tr12Dd[k] + Cqq1_tr12Uu[k] - 11./27.*g1_2*Cqq1_tr231[k] + 3.*Cqq1_tr23Ddx[k] - 3.*Cqq1_tr23Uux[k] + (5./27.*g1_2 + 1./3.*g2_2 - 46./9.*g3_2)*Cqq3_tr121[k] - 3.*Cqq3_tr12Dd[k] - 5.*g2_2*Cqq3_tr231[k] + 3.*Cqq3_tr23Ddx[k] + 3.*Cqq3_tr23Uux[k] - 1./2.*Cqu1_tr12U_ru[k] - 11./27.*g1_2*Cqu1_tr231[k] + 3./2.*Cqu1_tr23uUx[k] + 1./54.*g3_2*Cqu8_tr231[k] + 1./8.*Cquqd1_tr03dx_T_ru[k] - 1./12.*Cquqd1_tr12u_rd[k] + 1./6.*Cquqd8_tr03dx_T_ru[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, 1./4.*Cledq_tr01ex[k] - 1./2.*Cqd1_tr03dx_T[k] - 2./3.*Cqd8_tr03dx_T[k])
      slotT<0>(a, x, UuD); }
    { Mat x;
      SETM(x, -1./4.*Cqu1_tr03uDdx_T[k] - 1./4.*Cqu1_tr03uUux_T[k] + (1./2.*g1_2 - 65./108.*g2_2)*Cqu8_tr03ux_T[k] + 5./12.*Cqu8_tr03uDdx_T[k] + 5./12.*Cqu8_tr03uUux_T[k])
      { Mat y;
        SETM(y, 7./108.*g1_2*Clu_tr011[k] + 1./4.*Clu_tr01Eex[k] + 3./4.*Cqu1_tr01Ddx[k] - 3./4.*Cqu1_tr01Uux[k] + 7./108.*g1_2*Cud1_tr231[k] - 3./4.*Cud1_tr23dDx[k] - 4./27.*g3_2*Cud8_tr231[k] - 7./27.*g1_2*Cuu_tr231[k])
        slot<1>(x, y, u); }
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, -1./2.*Cqu1_tr03ux_T[k] - 2./3.*Cqu8_tr03ux_T[k])
      slotT<0>(a, x, DdU); }
    addz1(a, -20./3.*g2_2*g3_3*CG + 1./4.*g1_2*g2_2*CHB + 59./432.*g1_2*g2_2*CHD + 4.*g2_2*g3_2*CHG + (1./4.*g1_2*g2_2 - 6.*g2_2*lambda + 71./6.*g2_4)*CHW + (-g1*g2*lambda - 11./24.*g1*g2_3 + 5./24.*g1_3*g2)*CHWB + (7./216.*g1_2*g2_2 + 5./6.*g2_2*lambda - 1./4.*g2_2*tr_dD - 1./12.*g2_2*tr_eE - 1./4.*g2_2*tr_uU + 3./8.*g2_4)*CHbox + (-3./4.*g1_2*g2_3 + 9./2.*g2_3*tr_dD + 3./2.*g2_3*tr_eE + 9./2.*g2_3*tr_uU + 10./3.*g2_5)*CW + 5./24.*g2_2*n_CHd_01dDx.r + 29./216.*g1_2*g2_2*n_CHd_011.r + 5./72.*g2_2*n_CHe_01eEx.r + 29./216.*g1_2*g2_2*n_CHe_011.r - 11./72.*g2_2*n_CHl1_01Eex.r + 29./216.*g1_2*g2_2*n_CHl1_011.r - 23./24.*g2_2*n_CHl3_01Eex.r + (-1./4.*g1_2*g2_2 + 59./24.*g2_4)*n_CHl3_011.r - 11./24.*g2_2*n_CHq1_01Ddx.r + 11./24.*g2_2*n_CHq1_01Uux.r - 29./216.*g1_2*g2_2*n_CHq1_011.r - 23./8.*g2_2*n_CHq3_01Ddx.r - 23./8.*g2_2*n_CHq3_01Uux.r + (7./12.*g1_2*g2_2 + 4.*g2_2*g3_2 + 59./8.*g2_4)*n_CHq3_011.r - 5./24.*g2_2*n_CHu_01uUx.r - 29./108.*g1_2*g2_2*n_CHu_011.r + 5./12.*g2_2*n_CHud_01dUx.r - 13./12.*g1*g2_2*n_CdB_01dx.r + 16./3.*g2_2*g3*n_CdG_01dx.r + 3./2.*g2*n_CdW_01dDdx.r - 25./4.*g2_3*n_CdW_01dx.r + 3./2.*g2*n_CdW_01dUux.r - 5./4.*g1*g2_2*n_CeB_01ex.r + 1./2.*g2*n_CeW_01eEex.r - 25./12.*g2_3*n_CeW_01ex.r - 2./3.*g2_2*n_Cll_031_12Ee.r + 2./9.*g2_4*n_Cll_031_121.r - 2.*g2_2*n_Cqq1_031_12Dd.r - 2.*g2_2*n_Cqq1_031_12Uu.r + 2./3.*g2_4*n_Cqq1_031_121.r + 2.*g2_2*n_Cqq3_031_12Dd.r + 2.*g2_2*n_Cqq3_031_12Uu.r - 2./3.*g2_4*n_Cqq3_031_121.r - 7./12.*g1*g2_2*n_CuB_01ux.r + 16./3.*g2_2*g3*n_CuG_01ux.r + 3./2.*g2*n_CuW_01uDdx.r + 3./2.*g2*n_CuW_01uUux.r + (-5.*g1_2*g2 - 25./4.*g2_3)*n_CuW_01ux.r, 5./24.*g2_2*n_CHd_01dDx.i + 29./216.*g1_2*g2_2*n_CHd_011.i + 5./72.*g2_2*n_CHe_01eEx.i + 29./216.*g1_2*g2_2*n_CHe_011.i - 11./72.*g2_2*n_CHl1_01Eex.i + 29./216.*g1_2*g2_2*n_CHl1_011.i - 23./24.*g2_2*n_CHl3_01Eex.i + (-1./4.*g1_2*g2_2 + 59./24.*g2_4)*n_CHl3_011.i - 11./24.*g2_2*n_CHq1_01Ddx.i + 11./24.*g2_2*n_CHq1_01Uux.i - 29./216.*g1_2*g2_2*n_CHq1_011.i - 23./8.*g2_2*n_CHq3_01Ddx.i - 23./8.*g2_2*n_CHq3_01Uux.i + (7./12.*g1_2*g2_2 + 4.*g2_2*g3_2 + 59./8.*g2_4)*n_CHq3_011.i - 5./24.*g2_2*n_CHu_01uUx.i - 29./108.*g1_2*g2_2*n_CHu_011.i + 5./12.*g2_2*n_CHud_01dUx.i - 13./12.*g1*g2_2*n_CdB_01dx.i + 16./3.*g2_2*g3*n_CdG_01dx.i + 3./2.*g2*n_CdW_01dDdx.i - 25./4.*g2_3*n_CdW_01dx.i + 3./2.*g2*n_CdW_01dUux.i - 5./4.*g1*g2_2*n_CeB_01ex.i + 1./2.*g2*n_CeW_01eEex.i - 25./12.*g2_3*n_CeW_01ex.i - 2./3.*g2_2*n_Cll_031_12Ee.i + 2./9.*g2_4*n_Cll_031_121.i - 2.*g2_2*n_Cqq1_031_12Dd.i - 2.*g2_2*n_Cqq1_031_12Uu.i + 2./3.*g2_4*n_Cqq1_031_121.i + 2.*g2_2*n_Cqq3_031_12Dd.i + 2.*g2_2*n_Cqq3_031_12Uu.i - 2./3.*g2_4*n_Cqq3_031_121.i - 7./12.*g1*g2_2*n_CuB_01ux.i + 16./3.*g2_2*g3*n_CuG_01ux.i + 3./2.*g2*n_CuW_01uDdx.i + 3./2.*g2*n_CuW_01uUux.i + (-5.*g1_2*g2 - 25./4.*g2_3)*n_CuW_01ux.i);
    addz(a, 2.*g3_3*CG - 1./36.*g1_2*CHB + (-1./3.*g1_2 + 1./4.*lambda)*CHD + 20./3.*g3_2*CHG - 5./24.*g1*g2*CHWB + (-49./288.*g1_2 - 51./32.*g2_2 + 4./3.*g3_2 - 3./2.*lambda + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHbox - 3.*g2_3*CW + 3./8.*n_CHd_01dDx.r + 1./8.*g1_2*n_CHd_011.r + 1./8.*n_CHe_01eEx.r + 1./8.*g1_2*n_CHe_011.r - 1./8.*n_CHl1_01Eex.r + 1./8.*g1_2*n_CHl1_011.r + 3./8.*n_CHl3_01Eex.r - 3./8.*g2_2*n_CHl3_011.r - 3./8.*n_CHq1_01Ddx.r + 3./8.*n_CHq1_01Uux.r - 1./8.*g1_2*n_CHq1_011.r + 9./8.*n_CHq3_01Ddx.r + 9./8.*n_CHq3_01Uux.r - 9./8.*g2_2*n_CHq3_011.r - 3./8.*n_CHu_01uUx.r - 1./4.*g1_2*n_CHu_011.r + 3./4.*n_CHud_01dUx.r, 3./8.*n_CHd_01dDx.i + 1./8.*g1_2*n_CHd_011.i + 1./8.*n_CHe_01eEx.i + 1./8.*g1_2*n_CHe_011.i - 1./8.*n_CHl1_01Eex.i + 1./8.*g1_2*n_CHl1_011.i + 3./8.*n_CHl3_01Eex.i - 3./8.*g2_2*n_CHl3_011.i - 3./8.*n_CHq1_01Ddx.i + 3./8.*n_CHq1_01Uux.i - 1./8.*g1_2*n_CHq1_011.i + 9./8.*n_CHq3_01Ddx.i + 9./8.*n_CHq3_01Uux.i - 9./8.*g2_2*n_CHq3_011.i - 3./8.*n_CHu_01uUx.i - 1./4.*g1_2*n_CHu_011.i + 3./4.*n_CHud_01dUx.i, Dd);
    addz(a, 7./16.*CHD + 5./8.*CHbox, 0., DdDd);
    addz(a, -5./8.*CHD - 3./4.*CHbox, 0., DdUu);
    addz(a, 2.*g3_3*CG + 11./36.*g1_2*CHB + (-1./18.*g1_2 + 1./4.*lambda)*CHD + 20./3.*g3_2*CHG - 1./24.*g1*g2*CHWB + (7./288.*g1_2 - 51./32.*g2_2 + 4./3.*g3_2 - 3./2.*lambda + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHbox - 3.*g2_3*CW + 3./8.*n_CHd_01dDx.r - 11./72.*g1_2*n_CHd_011.r + 1./8.*n_CHe_01eEx.r - 11./72.*g1_2*n_CHe_011.r - 1./8.*n_CHl1_01Eex.r - 11./72.*g1_2*n_CHl1_011.r + 3./8.*n_CHl3_01Eex.r - 3./8.*g2_2*n_CHl3_011.r - 3./8.*n_CHq1_01Ddx.r + 3./8.*n_CHq1_01Uux.r + 11./72.*g1_2*n_CHq1_011.r + 9./8.*n_CHq3_01Ddx.r + 9./8.*n_CHq3_01Uux.r - 9./8.*g2_2*n_CHq3_011.r - 3./8.*n_CHu_01uUx.r + 11./36.*g1_2*n_CHu_011.r + 3./4.*n_CHud_01dUx.r, 3./8.*n_CHd_01dDx.i - 11./72.*g1_2*n_CHd_011.i + 1./8.*n_CHe_01eEx.i - 11./72.*g1_2*n_CHe_011.i - 1./8.*n_CHl1_01Eex.i - 11./72.*g1_2*n_CHl1_011.i + 3./8.*n_CHl3_01Eex.i - 3./8.*g2_2*n_CHl3_011.i - 3./8.*n_CHq1_01Ddx.i + 3./8.*n_CHq1_01Uux.i + 11./72.*g1_2*n_CHq1_011.i + 9./8.*n_CHq3_01Ddx.i + 9./8.*n_CHq3_01Uux.i - 9./8.*g2_2*n_CHq3_011.i - 3./8.*n_CHu_01uUx.i + 11./36.*g1_2*n_CHu_011.i + 3./4.*n_CHud_01dUx.i, Uu);
    addz(a, 7./16.*CHD + 5./8.*CHbox, 0., UuUu);
    store(f, iCHq3, a);
}
void beta_CHu(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (3./2.*g1_2*g2_2 - 41./24.*g1_2*tr_dD + 53./24.*g1_2*tr_eE + 19./24.*g1_2*tr_uU - 1237./486.*g1_4 - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 9.*tr_dDdD + 3.*tr_dUuD - 3.*tr_eEeE - 9.*tr_uUuU)*CHu[k] + (13./8.*g1*g2_2 - 32./9.*g1*g3_2 + 18.*g1*lambda + 9./2.*g1*tr_dD + 3./2.*g1*tr_eE + 9./2.*g1*tr_uU - 1019./72.*g1_3)*CuB_pux[k] + (75./8.*g1_2*g2 - 16.*g2*g3_2 - 18.*g2*lambda - 27./2.*g2*tr_dD - 9./2.*g2*tr_eE - 27./2.*g2*tr_uU - 69./8.*g2_3)*CuW_pux[k] - 161./243.*g1_4*Ceu_tr011[k] + (205./24.*g1_2 - 3./8.*g2_2)*Ceu_tr01eEx[k] - 3.*Ceu_tr01eEeEx[k] + (-181./216.*g1_2 + 3./8.*g2_2)*Clequ1_tr01ex_pux[k] + (-3./4.*g1_2*g2_2 - 887./972.*g1_4)*Clu_tr011[k] + (-1./24.*g1_2 + 3./8.*g2_2)*Clu_tr01Eex[k] + 3.*Clu_tr01EeEex[k] + (3./4.*g1_2*g2_2 + 4./3.*g1_2*g3_2 - 913./972.*g1_4)*Cqu1_tr011[k] + (181./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Cqu1_tr01Ddx[k] + 9.*Cqu1_tr01DdDdx[k] + (143./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Cqu1_tr01Uux[k] - 9.*Cqu1_tr01UuUux[k] + (-181./108.*g1_2 + 3./4.*g2_2)*Cqu1_tr12U_pux[k] + (-416./243.*g1_2*g3_2 + 1./3.*g3_2*tr_uU)*Cqu8_tr011[k] + 2./3.*g3_2*Cqu8_tr01Ddx[k] + (1./9.*g1_2 - 2./3.*g3_2)*Cqu8_tr01Uux[k] - 1./2.*Cqu8_tr01UuUux[k] + (76./81.*g1_2 + 8./9.*g3_2)*Cquqd8_tr03dx_T_pux[k] + (-4./3.*g1_2*g3_2 + 91./243.*g1_4)*Cud1_tr231[k] + (5./8.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Cud1_tr23dDx[k] - 9.*Cud1_tr23dDdDx[k] + 3./2.*Cud1_tr23dUuDx[k] + (-91./243.*g1_2*g3_2 + 1./6.*g3_2*tr_uU)*Cud8_tr231[k] - 22./3.*g3_2*Cud8_tr23dDx[k] + (152./243.*g1_2*g3_2 - 928./729.*g1_4 + 2./3.*g3_2*tr_uU)*Cuu_tr121[k] - 3.*Cuu_tr12uDdU[k] + (199./36.*g1_2 - 15./4.*g2_2 - 2.*g3_2)*Cuu_tr12uU[k] + 10.*Cuu_tr12uUuU[k] + (4.*g1_2*g3_2 - 256./243.*g1_4)*Cuu_tr231[k] - 3.*Cuu_tr23uDdUx[k] + (47./4.*g1_2 + 9./4.*g2_2 - 34.*g3_2)*Cuu_tr23uUx[k] + 18.*Cuu_tr23uUuUx[k])
    SETM(m, 3.*uDdU[k] + (1739./216.*g1_2 + 93./8.*g2_2 + 4./3.*g3_2 - 18.*lambda - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*uU[k] - 31./4.*uUuU[k])
    slotT<0>(a, CHu, m);
    SETM(m, -21./4.*dDdU[k] + (16./27.*g1_2 + 4.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*dU[k] + 1./2.*dUuU[k])
    slot<1>(a, CHud, m);
    { Mat x;
      SETM(x, -CHd_rdU[k] - 2./3.*Cqd1_tr03dx_T_rU[k] + 2.*Cud1_tr03dUx_T[k] + 8./3.*Cud8_tr03dUx_T[k])
      slotT<0>(a, x, uD); }
    { Mat x;
      SETM(x, -17./3.*g1*CdB_rdU[k] - 40./3.*g3*CdG_rdU[k] + 7.*g1*CuB_ruU[k] + (-22./9.*g1_2*g3 + 10.*g2_2*g3 + 320./9.*g3_3)*CuG[k] + (3./4.*g1_2 - 9./4.*g2_2 + 3.*lambda)*CuH[k] + 1./6.*Clequ1_tr01ex_ruU[k] - 3./4.*Clequ1_tr01eEex[k] + (-27./2.*g1_2 - 3./2.*g2_2)*Clequ3_tr01ex[k] + 8.*Clequ3_tr01eEex[k] + 13./54.*g1_2*Cqd1_tr231_rU[k] - 8./27.*g3_2*Cqd8_tr231_rU[k] + (-49./162.*g1_2 - 1./6.*g2_2 - 32./27.*g3_2)*Cqq1_tr121_rU[k] + (-49./54.*g1_2 + 1./6.*g2_2 - 32./9.*g3_2)*Cqq3_tr121_rU[k] + (-235./81.*g1_2 + g2_2)*Cqu8_tr12U[k] + 4./9.*Cqu8_tr12U_ruU[k] + (1./9.*g1_2 - 8./27.*g3_2)*Cqu8_tr231_rU[k] + Cquqd1_tr01ux_rdU[k] + (19./27.*g1_2 - 16./3.*g3_2)*Cquqd1_tr03dx_T[k] - 1./2.*Cquqd1_tr03dDdx_T[k] - 3./2.*Cquqd1_tr03dUux_T[k] + 1./6.*Cquqd1_tr12u_rdU[k] + (181./72.*g1_2 - 9./8.*g2_2)*Cquqd1_tr23dx[k] + 9./4.*Cquqd1_tr23dDdx[k] - 3./4.*Cquqd1_tr23dUux[k] - 2./3.*Cquqd8_tr03dDdx_T[k] - 2.*Cquqd8_tr03dUux_T[k] + 2./9.*Cquqd8_tr12u_rdU[k])
      { Mat y;
        SETM(y, (-97./108.*g1_2 - 6.*g2_2 + 8./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*CHq1[k] + 3./2.*Clq3_tr01Eex[k] + 3./2.*Cqd1_tr23dDx[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq1_tr23Uux[k] + 9.*Cqq3_tr23Ddx[k] - 3./2.*Cqu1_tr23uUx[k] - 1./2.*Cqu8_tr23uUx[k])
        slot<1>(x, y, U); }
      slotT<0>(a, x, u); }
    { Mat x;
      SETM(x, 43./12.*CHq1_rU[k] + 37./4.*CHq3_rU[k] + 1./6.*g1*CuB[k] - 8./3.*g3*CuG[k] - 21./2.*g2*CuW[k] + 1./2.*Clequ1_tr01ex[k] - 1./4.*Cquqd1_tr03dx_T[k] - 3./2.*Cquqd1_tr23dx[k] - 1./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, uDd); }
    { Mat x;
      SETM(x, 47./12.*CHq1_rU[k] - 23./4.*CHq3_rU[k] - 1./3.*g1*CuB[k] + 4./3.*g3*CuG[k] + 3./2.*CuH[k] + 9.*g2*CuW[k] - Clequ1_tr01ex[k] - Cqu1_tr12U[k] - 4./3.*Cqu8_tr12U[k] + 1./2.*Cquqd1_tr03dx_T[k] + 3.*Cquqd1_tr23dx[k] + 2./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, uUu); }
    { Mat x;
      SETM(x, 3./2.*Cqu1_tr03uDdx_T[k] - 5./2.*Cqu1_tr03uUux_T[k] + 2.*Cqu8_tr03uDdx_T[k] - 1./3.*Cqu8_tr03uUux_T[k])
      SETM(m, 1./3.*uD[k])
      slotT<0>(x, Cledq_tr01ex, m);
      SETM(m, -8./9.*uD[k])
      slotT<0>(x, Cqd8_tr03dx_T, m);
      { Mat y;
        SETM(y, (7./24.*g1_2 + 7./24.*g2_2 + 8.*g3_2)*CHq3[k] + 13./54.*g1_2*Clq1_tr011[k] - 1./2.*Clq1_tr01Eex[k] - 1./6.*g2_2*Clq3_tr011[k] + 13./54.*g1_2*Cqe_tr231[k] + 1./2.*Cqe_tr23eEx[k] + 3.*Cqq1_tr12Dd[k] - 13./27.*g1_2*Cqq1_tr231[k] + 3.*Cqq3_tr12Dd[k] - 6.*Cqq3_tr12Uu[k] - g2_2*Cqq3_tr231[k] + 9.*Cqq3_tr23Uux[k] - 13./27.*g1_2*Cqu1_tr231[k])
        slotT<0>(x, y, u); }
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, -9./4.*CHu_puUx[k] + 12.*g3*CuG_pux[k] + 1./3.*Cqu1_tr12U_pux[k] - 1./12.*Cquqd1_tr03dx_T_pux[k] - 1./2.*Cquqd1_tr23dx_pux[k] - 1./9.*Cquqd8_tr03dx_T_pux[k])
      slot<1>(a, x, uU); }
    { Mat x;
      SETM(x, 1./4.*CHud_rdU[k] - 10./27.*g1_2*Ceu_tr011[k] - Ceu_tr01eEx[k] - 10./27.*g1_2*Clu_tr011[k] + Clu_tr01Eex[k] + 10./27.*g1_2*Cqu1_tr011[k] + 3.*Cqu1_tr01Ddx[k] - 3.*Cqu1_tr01Uux[k] + 2./27.*g3_2*Cqu8_tr011[k] - 10./27.*g1_2*Cud1_tr231[k] - 3.*Cud1_tr23dDx[k] + 1./27.*g3_2*Cud8_tr231[k] + (52./81.*g1_2 - 92./27.*g3_2)*Cuu_tr121[k] - 4.*Cuu_tr12uU[k] + 40./27.*g1_2*Cuu_tr231[k] + 6.*Cuu_tr23uUx[k])
      slotT<0>(a, x, uU); }
    addz1(a, -80./9.*g1_2*g3_3*CG + (g1_2*g2_2 - 8.*g1_2*lambda + 25./9.*g1_4)*CHB + (41./24.*g1_2*g2_2 + 5./9.*g1_2*lambda - 1./3.*g1_2*tr_dD - 1./9.*g1_2*tr_eE - 1./3.*g1_2*tr_uU + 181./648.*g1_4)*CHD + 16./3.*g1_2*g3_2*CHG + 2./3.*g1_2*g2_2*CHW + (-4.*g1*g2*lambda - 9./2.*g1*g2_3 + 11./6.*g1_3*g2)*CHWB + (7./54.*g1_2*g2_2 + 10./9.*g1_2*lambda - 1./3.*g1_2*tr_dD - 1./9.*g1_2*tr_eE - 1./3.*g1_2*tr_uU + 80./81.*g1_4)*CHbox - 4./3.*g1_2*g2_3*CW + 7./6.*g1_2*n_CHd_01dDx.r + (-16./9.*g1_2*g3_2 + 149./162.*g1_4 + 4.*g3_4)*n_CHd_011.r + 77./54.*g1_2*n_CHe_01eEx.r + 245./162.*g1_4*n_CHe_011.r + 49./54.*g1_2*n_CHl1_01Eex.r + (-g1_2*g2_2 - 241./162.*g1_4)*n_CHl1_011.r + 1./18.*g1_2*n_CHl3_01Eex.r - 29./54.*g1_2*g2_2*n_CHl3_011.r - 7./18.*g1_2*n_CHq1_01Ddx.r - 7./6.*g1_2*n_CHq1_01Uux.r + (g1_2*g2_2 + 16./9.*g1_2*g3_2 - 95./162.*g1_4 - 8.*g3_4)*n_CHq1_011.r - 7./6.*g1_2*n_CHq3_01Ddx.r - 1./2.*g1_2*n_CHq3_01Uux.r - 29./18.*g1_2*g2_2*n_CHq3_011.r - 49./18.*g1_2*n_CHu_01uUx.r + (32./9.*g1_2*g3_2 + 355./81.*g1_4 + 4.*g3_4)*n_CHu_011.r + 17./9.*g1_2*n_CHud_01dUx.r - 2.*g1*n_CdB_01dDdx.r + (6.*g1*g2_2 - 11./3.*g1_3)*n_CdB_01dx.r - 2.*g1*n_CdB_01dUux.r + (64./9.*g1_2*g3 + 16.*g3_3)*n_CdG_01dx.r + 3.*g1_2*g2*n_CdW_01dx.r - 16./9.*g1_2*n_Cdd_031_12dD.r + 16./81.*g1_4*n_Cdd_031_121.r - 2./3.*g1*n_CeB_01eEex.r + (2.*g1*g2_2 - 11.*g1_3)*n_CeB_01ex.r - 5./3.*g1_2*g2*n_CeW_01ex.r - 16./9.*g1_2*n_Cee_011_23eEx.r + 16./27.*g1_4*n_Cee_011_231.r + 8./9.*g1_2*n_Cll_031_12Ee.r + 8./27.*g1_4*n_Cll_031_121.r - 8./9.*g1_2*n_Cqq1_031_12Dd.r + 8./9.*g1_2*n_Cqq1_031_12Uu.r + 8./81.*g1_4*n_Cqq1_031_121.r - 8./3.*g1_2*n_Cqq3_031_12Dd.r + 8./3.*g1_2*n_Cqq3_031_12Uu.r + 8./27.*g1_4*n_Cqq3_031_121.r + 1./3.*g3_2*n_Cqu8_011_23uUx.r - 2./27.*g1_2*g3_2*n_Cqu8_011_231.r + 2.*g1*n_CuB_01uDdx.r + 2.*g1*n_CuB_01uUux.r + (-6.*g1*g2_2 - 25./3.*g1_3)*n_CuB_01ux.r + (64./9.*g1_2*g3 - 16.*g3_3)*n_CuG_01ux.r - g1_2*g2*n_CuW_01ux.r + 1./6.*g3_2*n_Cud8_01uUx_231.r - 1./27.*g1_2*g3_2*n_Cud8_011_231.r + (-32./9.*g1_2 + 2./3.*g3_2)*n_Cuu_031_12uU.r + (-4./27.*g1_2*g3_2 + 64./81.*g1_4)*n_Cuu_031_121.r, 7./6.*g1_2*n_CHd_01dDx.i + (-16./9.*g1_2*g3_2 + 149./162.*g1_4 + 4.*g3_4)*n_CHd_011.i + 77./54.*g1_2*n_CHe_01eEx.i + 245./162.*g1_4*n_CHe_011.i + 49./54.*g1_2*n_CHl1_01Eex.i + (-g1_2*g2_2 - 241./162.*g1_4)*n_CHl1_011.i + 1./18.*g1_2*n_CHl3_01Eex.i - 29./54.*g1_2*g2_2*n_CHl3_011.i - 7./18.*g1_2*n_CHq1_01Ddx.i - 7./6.*g1_2*n_CHq1_01Uux.i + (g1_2*g2_2 + 16./9.*g1_2*g3_2 - 95./162.*g1_4 - 8.*g3_4)*n_CHq1_011.i - 7./6.*g1_2*n_CHq3_01Ddx.i - 1./2.*g1_2*n_CHq3_01Uux.i - 29./18.*g1_2*g2_2*n_CHq3_011.i - 49./18.*g1_2*n_CHu_01uUx.i + (32./9.*g1_2*g3_2 + 355./81.*g1_4 + 4.*g3_4)*n_CHu_011.i + 17./9.*g1_2*n_CHud_01dUx.i - 2.*g1*n_CdB_01dDdx.i + (6.*g1*g2_2 - 11./3.*g1_3)*n_CdB_01dx.i - 2.*g1*n_CdB_01dUux.i + (64./9.*g1_2*g3 + 16.*g3_3)*n_CdG_01dx.i + 3.*g1_2*g2*n_CdW_01dx.i - 16./9.*g1_2*n_Cdd_031_12dD.i + 16./81.*g1_4*n_Cdd_031_121.i - 2./3.*g1*n_CeB_01eEex.i + (2.*g1*g2_2 - 11.*g1_3)*n_CeB_01ex.i - 5./3.*g1_2*g2*n_CeW_01ex.i - 16./9.*g1_2*n_Cee_011_23eEx.i + 16./27.*g1_4*n_Cee_011_231.i + 8./9.*g1_2*n_Cll_031_12Ee.i + 8./27.*g1_4*n_Cll_031_121.i - 8./9.*g1_2*n_Cqq1_031_12Dd.i + 8./9.*g1_2*n_Cqq1_031_12Uu.i + 8./81.*g1_4*n_Cqq1_031_121.i - 8./3.*g1_2*n_Cqq3_031_12Dd.i + 8./3.*g1_2*n_Cqq3_031_12Uu.i + 8./27.*g1_4*n_Cqq3_031_121.i + 1./3.*g3_2*n_Cqu8_011_23uUx.i - 2./27.*g1_2*g3_2*n_Cqu8_011_231.i + 2.*g1*n_CuB_01uDdx.i + 2.*g1*n_CuB_01uUux.i + (-6.*g1*g2_2 - 25./3.*g1_3)*n_CuB_01ux.i + (64./9.*g1_2*g3 - 16.*g3_3)*n_CuG_01ux.i - g1_2*g2*n_CuW_01ux.i + 1./6.*g3_2*n_Cud8_01uUx_231.i - 1./27.*g1_2*g3_2*n_Cud8_011_231.i + (-32./9.*g1_2 + 2./3.*g3_2)*n_Cuu_031_12uU.i + (-4./27.*g1_2*g3_2 + 64./81.*g1_4)*n_Cuu_031_121.i);
    addz(a, CHD - 2.*CHbox, 0., uDdU);
    addz(a, 4.*g3_3*CG + 23./18.*g1_2*CHB + (-7./9.*g1_2 - 9./2.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHD + 40./3.*g3_2*CHG - 11./4.*g1*g2*CHWB + (-625./144.*g1_2 - 29./48.*g2_2 + 8./3.*g3_2 - 3.*lambda + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHbox + 3./2.*g2_3*CW - 3./4.*n_CHd_01dDx.r + 13./12.*g1_2*n_CHd_011.r - 1./4.*n_CHe_01eEx.r + 13./12.*g1_2*n_CHe_011.r + 1./4.*n_CHl1_01Eex.r + 13./12.*g1_2*n_CHl1_011.r - 3./4.*n_CHl3_01Eex.r + 1./12.*g2_2*n_CHl3_011.r + 3./4.*n_CHq1_01Ddx.r - 3./4.*n_CHq1_01Uux.r - 13./12.*g1_2*n_CHq1_011.r - 9./4.*n_CHq3_01Ddx.r - 9./4.*n_CHq3_01Uux.r + 1./4.*g2_2*n_CHq3_011.r + 3./4.*n_CHu_01uUx.r - 13./6.*g1_2*n_CHu_011.r - 3./2.*n_CHud_01dUx.r, -3./4.*n_CHd_01dDx.i + 13./12.*g1_2*n_CHd_011.i - 1./4.*n_CHe_01eEx.i + 13./12.*g1_2*n_CHe_011.i + 1./4.*n_CHl1_01Eex.i + 13./12.*g1_2*n_CHl1_011.i - 3./4.*n_CHl3_01Eex.i + 1./12.*g2_2*n_CHl3_011.i + 3./4.*n_CHq1_01Ddx.i - 3./4.*n_CHq1_01Uux.i - 13./12.*g1_2*n_CHq1_011.i - 9./4.*n_CHq3_01Ddx.i - 9./4.*n_CHq3_01Uux.i + 1./4.*g2_2*n_CHq3_011.i + 3./4.*n_CHu_01uUx.i - 13./6.*g1_2*n_CHu_011.i - 3./2.*n_CHud_01dUx.i, uU);
    addz(a, 5./2.*CHD + 5./2.*CHbox, 0., uUuU);
    store(f, iCHu, a);
}
void beta_CHd(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (3./2.*g1_2*g2_2 - 41./24.*g1_2*tr_dD + 53./24.*g1_2*tr_eE + 19./24.*g1_2*tr_uU - 127./486.*g1_4 - 9./8.*g2_2*tr_dD - 3./8.*g2_2*tr_eE - 9./8.*g2_2*tr_uU + 20.*g3_2*tr_dD + 20.*g3_2*tr_uU - 9.*tr_dDdD + 3.*tr_dUuD - 3.*tr_eEeE - 9.*tr_uUuU)*CHd[k] + (-76./243.*g1_2*g3_2 + 116./729.*g1_4 - 2./3.*g3_2*tr_dD)*Cdd_tr121[k] + (-35./36.*g1_2 + 15./4.*g2_2 + 2.*g3_2)*Cdd_tr12dD[k] - 10.*Cdd_tr12dDdD[k] + 3.*Cdd_tr12dUuD[k] + (-2.*g1_2*g3_2 + 32./243.*g1_4)*Cdd_tr231[k] + (-11./4.*g1_2 - 9./4.*g2_2 + 34.*g3_2)*Cdd_tr23dDx[k] - 18.*Cdd_tr23dDdDx[k] + 3.*Cdd_tr23dUuDx[k] - 182./243.*g1_4*Ced_tr011[k] + (13./24.*g1_2 - 3./8.*g2_2)*Ced_tr01eEx[k] - 3.*Ced_tr01eEeEx[k] + (-3./4.*g1_2*g2_2 + 487./972.*g1_4)*Cld_tr011[k] + (-61./24.*g1_2 + 3./8.*g2_2)*Cld_tr01Eex[k] + 3.*Cld_tr01EeEex[k] + (3./4.*g1_2*g2_2 + 4./3.*g1_2*g3_2 + 89./972.*g1_4)*Cqd1_tr011[k] + (-47./24.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Cqd1_tr01Ddx[k] + 9.*Cqd1_tr01DdDdx[k] + (-61./24.*g1_2 - 9./8.*g2_2 + 20.*g3_2)*Cqd1_tr01Uux[k] - 9.*Cqd1_tr01UuUux[k] + (41./108.*g1_2 - 3./4.*g2_2)*Cqd1_tr12D_pdx[k] + (-89./243.*g1_2*g3_2 - 1./3.*g3_2*tr_dD)*Cqd8_tr011[k] + (-1./18.*g1_2 + 2./3.*g3_2)*Cqd8_tr01Ddx[k] + 1./2.*Cqd8_tr01DdDdx[k] - 2./3.*g3_2*Cqd8_tr01Uux[k] + (68./81.*g1_2 - g2_2)*Cqd8_tr12D_pdx[k] + (-17./27.*g1_2 + 16./3.*g3_2)*Cquqd1_tr12u_pdx[k] + (8./3.*g1_2*g3_2 + 184./243.*g1_4)*Cud1_tr011[k] - 3./2.*Cud1_tr01uDdUx[k] + (-57./8.*g1_2 + 9./8.*g2_2 - 20.*g3_2)*Cud1_tr01uUx[k] + 9.*Cud1_tr01uUuUx[k] + (37./486.*g1_2*g3_2 - 1./6.*g3_2*tr_dD)*Cud8_tr011[k] + 22./3.*g3_2*Cud8_tr01uUx[k])
    SETM(m, (1219./216.*g1_2 + 93./8.*g2_2 + 4./3.*g3_2 - 18.*lambda - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*dD[k] - 31./4.*dDdD[k] + 3.*dUuD[k])
    slotT<0>(a, CHd, m);
    SETM(m, -1./2.*dDdU[k] + (-71./27.*g1_2 - 4.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*dU[k] + 21./4.*dUuU[k])
    slotT<0>(a, CHud, m);
    SETM(m, (-41./216.*g1_2 + 3./8.*g2_2)*D[k] - DdD[k] + 1./2.*UuD[k])
    slot<1>(a, Cledq_tr01ex, m);
    { Mat x;
      SETM(x, -9./4.*CHd_rdD[k] + (-22./81.*g1_2 + 92./27.*g3_2)*Cdd_tr121[k] + 4.*Cdd_tr12dD[k] + 8./27.*g1_2*Cdd_tr231[k] - 6.*Cdd_tr23dDx[k] + 4./27.*g1_2*Ced_tr011[k] - Ced_tr01eEx[k] + 4./27.*g1_2*Cld_tr011[k] + Cld_tr01Eex[k] + 1./6.*Cledq_tr01ex_rD[k] - 4./27.*g1_2*Cqd1_tr011[k] + 3.*Cqd1_tr01Ddx[k] - 3.*Cqd1_tr01Uux[k] - 2./27.*g3_2*Cqd8_tr011[k] - 8./27.*g1_2*Cud1_tr011[k] + 3.*Cud1_tr01uUx[k] - 1./27.*g3_2*Cud8_tr011[k])
      slotT<0>(a, x, dD); }
    { Mat x;
      SETM(x, 43./12.*CHq1_rUuD[k] - 37./4.*CHq3_rUuD[k] + (-7./8.*g1*g2_2 + 32./9.*g1*g3_2 + 18.*g1*lambda + 9./2.*g1*tr_dD + 3./2.*g1*tr_eE + 9./2.*g1*tr_uU - 2665./216.*g1_3)*CdB[k] + 4.*g1*CdB_rdD[k] + (-22./27.*g1_2*g3 - 10.*g2_2*g3 - 320./9.*g3_3)*CdG[k] + (3./4.*g1_2 + 9./4.*g2_2 - 3.*lambda)*CdH[k] + (-149./24.*g1_2*g2 + 16.*g2*g3_2 + 18.*g2*lambda + 27./2.*g2*tr_dD + 9./2.*g2*tr_eE + 27./2.*g2*tr_uU + 69./8.*g2_3)*CdW[k] - 7./3.*g1*CuB_ruD[k] + 40./3.*g3*CuG_ruD[k] + 1./3.*Clequ1_tr01ex_ruD[k] + 1./6.*g2_2*Clq3_tr011_rD[k] - 3./2.*Cqd1_tr12UuD[k] + 5./54.*g1_2*Cqd1_tr231_rD[k] - 2.*Cqd8_tr12UuD[k] + (-41./54.*g1_2 - 1./6.*g2_2 + 32./9.*g3_2)*Cqq3_tr121_rD[k] - 3.*Cqq3_tr12Uu_rD[k] + 2./3.*Cqu1_tr12U_ruD[k] + 8./9.*Cqu8_tr12U_ruD[k] + (-41./72.*g1_2 + 9./8.*g2_2)*Cquqd1_tr01ux[k] + 3./4.*Cquqd1_tr01uDdx[k] - 9./4.*Cquqd1_tr01uUux[k] - 1./6.*Cquqd1_tr03dx_T_ruD[k] + 3./2.*Cquqd1_tr12uDd[k] + 1./2.*Cquqd1_tr12uUu[k] - Cquqd1_tr23dx_ruD[k] - 2./9.*Cquqd8_tr03dx_T_ruD[k] + (-68./81.*g1_2 - 8./9.*g3_2)*Cquqd8_tr12u[k] + 2.*Cquqd8_tr12uDd[k] + 2./3.*Cquqd8_tr12uUu[k])
      { Mat y;
        SETM(y, (-179./108.*g1_2 - 6.*g2_2 + 8./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*CHq1[k] + (17./24.*g1_2 - 7./24.*g2_2 - 8.*g3_2)*CHq3[k] + 5./54.*g1_2*Clq1_tr011[k] + 3./2.*Cqd1_tr23dDx[k] + 1./2.*Cqd8_tr23dDx[k] + 1./2.*Cqe_tr23eEx[k] + (-41./162.*g1_2 + 1./6.*g2_2 + 32./27.*g3_2)*Cqq1_tr121[k] - 5./27.*g1_2*Cqq1_tr231[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq1_tr23Uux[k] + 6.*Cqq3_tr12Dd[k] + g2_2*Cqq3_tr231[k] - 9.*Cqq3_tr23Uux[k] - 5./27.*g1_2*Cqu1_tr231[k] - 3./2.*Cqu1_tr23uUx[k])
        slot<1>(x, y, D); }
      { Mat y;
        SETM(y, -12.*g3*CdG[k] - 1./3.*Cqd1_tr12D[k] - 4./9.*Cqd8_tr12D[k] + 1./2.*Cquqd1_tr01ux[k] + 1./12.*Cquqd1_tr12u[k] + 1./9.*Cquqd8_tr12u[k])
        slot<1>(x, y, dD); }
      slotT<0>(a, x, d); }
    { Mat x;
      SETM(x, 47./12.*CHq1_rD[k] + 23./4.*CHq3_rD[k] - 2./3.*g1*CdB[k] - 4./3.*g3*CdG[k] - 3./2.*CdH[k] - 9.*g2*CdW[k] + Cqd1_tr12D[k] + 4./3.*Cqd8_tr12D[k] - 3.*Cquqd1_tr01ux[k] - 1./2.*Cquqd1_tr12u[k] - 2./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, dDd); }
    { Mat x;
      SETM(x, -CHu_ruD[k] - 1./4.*CHud_rdD[k] - 2.*Cud1_tr12uD[k] - 8./3.*Cud8_tr12uD[k])
      slotT<0>(a, x, dU); }
    { Mat x;
      SETM(x, 5./6.*g1*CdB[k] + 8./3.*g3*CdG[k] + 21./2.*g2*CdW[k] + 3./2.*Cquqd1_tr01ux[k] + 1./4.*Cquqd1_tr12u[k] + 1./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, dUu); }
    { Mat x;
      SETM(x, -3./4.*Cledq_tr01eEex[k] + 5./2.*Cqd1_tr03dDdx_T[k] + 1./3.*Cqd8_tr03dDdx_T[k])
      { Mat y;
        SETM(y, -1./2.*Clq1_tr01Eex[k] - 3./2.*Clq3_tr01Eex[k] + (-1./18.*g1_2 + 8./27.*g3_2)*Cqd8_tr231[k] + 5./54.*g1_2*Cqe_tr231[k] - 3.*Cqq1_tr12Uu[k] - 9.*Cqq3_tr23Ddx[k] + 8./27.*g3_2*Cqu8_tr231[k])
        slotT<0>(x, y, d); }
      slot<1>(a, x, D); }
    addz1(a, 40./9.*g1_2*g3_3*CG + (-1./2.*g1_2*g2_2 + 4.*g1_2*lambda - 13./18.*g1_4)*CHB + (-41./48.*g1_2*g2_2 - 5./18.*g1_2*lambda + 1./6.*g1_2*tr_dD + 1./18.*g1_2*tr_eE + 1./6.*g1_2*tr_uU - 181./1296.*g1_4)*CHD - 8./3.*g1_2*g3_2*CHG - 1./3.*g1_2*g2_2*CHW + (2.*g1*g2*lambda + 9./4.*g1*g2_3 - 11./12.*g1_3*g2)*CHWB + (-7./108.*g1_2*g2_2 - 5./9.*g1_2*lambda + 1./6.*g1_2*tr_dD + 1./18.*g1_2*tr_eE + 1./6.*g1_2*tr_uU - 40./81.*g1_4)*CHbox + 2./3.*g1_2*g2_3*CW - 7./12.*g1_2*n_CHd_01dDx.r + (8./9.*g1_2*g3_2 + 67./324.*g1_4 + 4.*g3_4)*n_CHd_011.r - 77./108.*g1_2*n_CHe_01eEx.r + 403./324.*g1_4*n_CHe_011.r - 49./108.*g1_2*n_CHl1_01Eex.r + (1./2.*g1_2*g2_2 - 83./324.*g1_4)*n_CHl1_011.r - 1./36.*g1_2*n_CHl3_01Eex.r + 29./108.*g1_2*g2_2*n_CHl3_011.r + 7./36.*g1_2*n_CHq1_01Ddx.r + 7./12.*g1_2*n_CHq1_01Uux.r + (-1./2.*g1_2*g2_2 - 8./9.*g1_2*g3_2 - 13./324.*g1_4 - 8.*g3_4)*n_CHq1_011.r + 7./12.*g1_2*n_CHq3_01Ddx.r + 1./4.*g1_2*n_CHq3_01Uux.r + 29./36.*g1_2*g2_2*n_CHq3_011.r + 49./36.*g1_2*n_CHu_01uUx.r + (-16./9.*g1_2*g3_2 + 77./162.*g1_4 + 4.*g3_4)*n_CHu_011.r - 17./18.*g1_2*n_CHud_01dUx.r + g1*n_CdB_01dDdx.r + (-3.*g1*g2_2 - 1./6.*g1_3)*n_CdB_01dx.r + g1*n_CdB_01dUux.r + (-32./9.*g1_2*g3 + 16.*g3_3)*n_CdG_01dx.r - 3./2.*g1_2*g2*n_CdW_01dx.r + (8./9.*g1_2 - 2./3.*g3_2)*n_Cdd_031_12dD.r + (2./27.*g1_2*g3_2 - 8./81.*g1_4)*n_Cdd_031_121.r + 1./3.*g1*n_CeB_01eEex.r + (-g1*g2_2 - 1./2.*g1_3)*n_CeB_01ex.r + 5./6.*g1_2*g2*n_CeW_01ex.r + 8./9.*g1_2*n_Cee_011_23eEx.r - 8./27.*g1_4*n_Cee_011_231.r - 4./9.*g1_2*n_Cll_031_12Ee.r - 4./27.*g1_4*n_Cll_031_121.r - 1./3.*g3_2*n_Cqd8_011_23dDx.r + 1./27.*g1_2*g3_2*n_Cqd8_011_231.r + 4./9.*g1_2*n_Cqq1_031_12Dd.r - 4./9.*g1_2*n_Cqq1_031_12Uu.r - 4./81.*g1_4*n_Cqq1_031_121.r + 4./3.*g1_2*n_Cqq3_031_12Dd.r - 4./3.*g1_2*n_Cqq3_031_12Uu.r - 4./27.*g1_4*n_Cqq3_031_121.r - g1*n_CuB_01uDdx.r - g1*n_CuB_01uUux.r + (3.*g1*g2_2 - 35./6.*g1_3)*n_CuB_01ux.r + (-32./9.*g1_2*g3 - 16.*g3_3)*n_CuG_01ux.r + 1./2.*g1_2*g2*n_CuW_01ux.r - 1./6.*g3_2*n_Cud8_011_23dDx.r + 1./54.*g1_2*g3_2*n_Cud8_011_231.r + 16./9.*g1_2*n_Cuu_031_12uU.r - 32./81.*g1_4*n_Cuu_031_121.r, -7./12.*g1_2*n_CHd_01dDx.i + (8./9.*g1_2*g3_2 + 67./324.*g1_4 + 4.*g3_4)*n_CHd_011.i - 77./108.*g1_2*n_CHe_01eEx.i + 403./324.*g1_4*n_CHe_011.i - 49./108.*g1_2*n_CHl1_01Eex.i + (1./2.*g1_2*g2_2 - 83./324.*g1_4)*n_CHl1_011.i - 1./36.*g1_2*n_CHl3_01Eex.i + 29./108.*g1_2*g2_2*n_CHl3_011.i + 7./36.*g1_2*n_CHq1_01Ddx.i + 7./12.*g1_2*n_CHq1_01Uux.i + (-1./2.*g1_2*g2_2 - 8./9.*g1_2*g3_2 - 13./324.*g1_4 - 8.*g3_4)*n_CHq1_011.i + 7./12.*g1_2*n_CHq3_01Ddx.i + 1./4.*g1_2*n_CHq3_01Uux.i + 29./36.*g1_2*g2_2*n_CHq3_011.i + 49./36.*g1_2*n_CHu_01uUx.i + (-16./9.*g1_2*g3_2 + 77./162.*g1_4 + 4.*g3_4)*n_CHu_011.i - 17./18.*g1_2*n_CHud_01dUx.i + g1*n_CdB_01dDdx.i + (-3.*g1*g2_2 - 1./6.*g1_3)*n_CdB_01dx.i + g1*n_CdB_01dUux.i + (-32./9.*g1_2*g3 + 16.*g3_3)*n_CdG_01dx.i - 3./2.*g1_2*g2*n_CdW_01dx.i + (8./9.*g1_2 - 2./3.*g3_2)*n_Cdd_031_12dD.i + (2./27.*g1_2*g3_2 - 8./81.*g1_4)*n_Cdd_031_121.i + 1./3.*g1*n_CeB_01eEex.i + (-g1*g2_2 - 1./2.*g1_3)*n_CeB_01ex.i + 5./6.*g1_2*g2*n_CeW_01ex.i + 8./9.*g1_2*n_Cee_011_23eEx.i - 8./27.*g1_4*n_Cee_011_231.i - 4./9.*g1_2*n_Cll_031_12Ee.i - 4./27.*g1_4*n_Cll_031_121.i - 1./3.*g3_2*n_Cqd8_011_23dDx.i + 1./27.*g1_2*g3_2*n_Cqd8_011_231.i + 4./9.*g1_2*n_Cqq1_031_12Dd.i - 4./9.*g1_2*n_Cqq1_031_12Uu.i - 4./81.*g1_4*n_Cqq1_031_121.i + 4./3.*g1_2*n_Cqq3_031_12Dd.i - 4./3.*g1_2*n_Cqq3_031_12Uu.i - 4./27.*g1_4*n_Cqq3_031_121.i - g1*n_CuB_01uDdx.i - g1*n_CuB_01uUux.i + (3.*g1*g2_2 - 35./6.*g1_3)*n_CuB_01ux.i + (-32./9.*g1_2*g3 - 16.*g3_3)*n_CuG_01ux.i + 1./2.*g1_2*g2*n_CuW_01ux.i - 1./6.*g3_2*n_Cud8_011_23dDx.i + 1./54.*g1_2*g3_2*n_Cud8_011_231.i + 16./9.*g1_2*n_Cuu_031_12uU.i - 32./81.*g1_4*n_Cuu_031_121.i);
    addz(a, -4.*g3_3*CG + 13./18.*g1_2*CHB + (47./36.*g1_2 + 9./2.*g2_2 - 8./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHD - 40./3.*g3_2*CHG + 7./4.*g1*g2*CHWB + (377./144.*g1_2 + 29./48.*g2_2 - 8./3.*g3_2 + 3.*lambda - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHbox - 3./2.*g2_3*CW + 3./4.*n_CHd_01dDx.r - 19./36.*g1_2*n_CHd_011.r + 1./4.*n_CHe_01eEx.r - 19./36.*g1_2*n_CHe_011.r - 1./4.*n_CHl1_01Eex.r - 19./36.*g1_2*n_CHl1_011.r + 3./4.*n_CHl3_01Eex.r - 1./12.*g2_2*n_CHl3_011.r - 3./4.*n_CHq1_01Ddx.r + 3./4.*n_CHq1_01Uux.r + 19./36.*g1_2*n_CHq1_011.r + 9./4.*n_CHq3_01Ddx.r + 9./4.*n_CHq3_01Uux.r - 1./4.*g2_2*n_CHq3_011.r - 3./4.*n_CHu_01uUx.r + 19./18.*g1_2*n_CHu_011.r + 3./2.*n_CHud_01dUx.r, 3./4.*n_CHd_01dDx.i - 19./36.*g1_2*n_CHd_011.i + 1./4.*n_CHe_01eEx.i - 19./36.*g1_2*n_CHe_011.i - 1./4.*n_CHl1_01Eex.i - 19./36.*g1_2*n_CHl1_011.i + 3./4.*n_CHl3_01Eex.i - 1./12.*g2_2*n_CHl3_011.i - 3./4.*n_CHq1_01Ddx.i + 3./4.*n_CHq1_01Uux.i + 19./36.*g1_2*n_CHq1_011.i + 9./4.*n_CHq3_01Ddx.i + 9./4.*n_CHq3_01Uux.i - 1./4.*g2_2*n_CHq3_011.i - 3./4.*n_CHu_01uUx.i + 19./18.*g1_2*n_CHu_011.i + 3./2.*n_CHud_01dUx.i, dD);
    addz(a, -5./2.*CHD - 5./2.*CHbox, 0., dDdD);
    addz(a, -CHD + 2.*CHbox, 0., dUuD);
    store(f, iCHd, a);
}
void beta_CHud(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHWB = c.CHWB, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, lambda = c.lambda, tr_dD = c.tr_dD, tr_dDdD = c.tr_dDdD, tr_dUuD = c.tr_dUuD, tr_eE = c.tr_eE, tr_eEeE = c.tr_eEeE, tr_uU = c.tr_uU, tr_uUuU = c.tr_uUuU;
    Mat a; Mat m;
    SETM(a, (-4.*g1_2*g3_2 + 79./12.*g1_2*tr_dD + 31./4.*g1_2*tr_eE + 139./12.*g1_2*tr_uU + 95./12.*g1_4 - 9./4.*g2_2*tr_dD - 3./4.*g2_2*tr_eE - 9./4.*g2_2*tr_uU + 40.*g3_2*tr_dD + 40.*g3_2*tr_uU - 27./2.*tr_dDdD - 15.*tr_dUuD - 9./2.*tr_eEeE - 27./2.*tr_uUuU)*CHud[k] + (-5./18.*g1_2 + 32./3.*g3_2)*Cquqd1_c_tr03D_rD[k] + (47./6.*g1_2 + 15./2.*g2_2 - 32.*g3_2)*Cud1_tr12uD[k] - 7.*Cud1_tr12uDdD[k] - 7.*Cud1_tr12uUuD[k] + (94./9.*g1_2 + 10.*g2_2 + 280./3.*g3_2)*Cud8_tr12uD[k] - 28./3.*Cud8_tr12uDdD[k] - 28./3.*Cud8_tr12uUuD[k])
    SETM(m, (-11./54.*g1_2 - 8.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*uD[k] + 6.*uDdD[k] + 15./2.*uUuD[k])
    slotT<0>(a, CHd, m);
    SETM(m, -5./27.*g1_2*u[k] + 4./3.*uDd[k] - 16./3.*uUu[k])
    slotT<0>(a, CHq1_rD, m);
    SETM(m, (-131./54.*g1_2 + 8.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*uD[k] - 15./2.*uDdD[k] - 6.*uUuD[k])
    slot<1>(a, CHu, m);
    SETM(m, -1./4.*uDdU[k] + (707./72.*g1_2 + 93./8.*g2_2 - 8./3.*g3_2 - 18.*lambda - 27./2.*tr_dD - 9./2.*tr_eE - 27./2.*tr_uU)*uU[k] + 9./4.*uUuU[k])
    slotT<0>(a, CHud, m);
    SETM(m, (455./72.*g1_2 + 93./8.*g2_2 - 8./3.*g3_2 - 18.*lambda - 27./2.*tr_dD - 9./2.*tr_eE - 27./2.*tr_uU)*dD[k] + 9./4.*dDdD[k] - 1./4.*dUuD[k])
    slot<1>(a, CHud, m);
    SETM(m, (77./12.*g1_2*g2 + 32.*g2*g3_2 + 36.*g2*lambda + 27.*g2*tr_dD + 9.*g2*tr_eE + 27.*g2*tr_uU + 69./4.*g2_3)*u[k] + 3.*g2*uUu[k])
    slotT<0>(a, CdW, m);
    SETM(m, (5./4.*g1*g2_2 + 160./9.*g1*g3_2 + 9.*g1*tr_dD + 3.*g1*tr_eE + 9.*g1*tr_uU - 2927./108.*g1_3)*D[k] + 17./3.*g1*DdD[k] + 2./3.*g1*UuD[k])
    slot<1>(a, CuB_c_T, m);
    SETM(m, (-124./27.*g1_2*g3 - 20.*g2_2*g3 - 640./9.*g3_3)*D[k] + 16./3.*g3*DdD[k] - 8./3.*g3*UuD[k])
    slot<1>(a, CuG_c_T, m);
    { Mat x;
      SETM(x, -1./2.*CHd_rdD[k] + (64./81.*g1_2 - 32./27.*g3_2)*Cdd_tr121[k] - 4.*Cdd_tr12dD[k] + 124./27.*g1_2*Cdd_tr231[k] + 62./27.*g1_2*Ced_tr011[k] + 62./27.*g1_2*Cld_tr011[k] - 62./27.*g1_2*Cqd1_tr011[k] - 112./27.*g3_2*Cqd8_tr011[k] - 124./27.*g1_2*Cud1_tr011[k] - 56./27.*g3_2*Cud8_tr011[k])
      { Mat y;
        SETM(y, 16./3.*g3*CdG_c_T[k] - 3.*g2*CdW_c_T[k] - 2./3.*Cledq_tr01ex[k] - 2.*Cquqd1_c_tr01U_T[k] - 1./3.*Cquqd1_c_tr12Ux_T[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, uD); }
    { Mat x;
      SETM(x, 16./3.*CHq1_rDdD[k] - 4./3.*CHq1_rUuD[k] - 8.*CHq3_rDdD[k] + CHq3_rUuD[k] + (-25./4.*g1*g2_2 - 32./9.*g1*g3_2 - 9.*g1*tr_dD - 3.*g1*tr_eE - 9.*g1*tr_uU + 2563./108.*g1_3)*CdB[k] - 13./3.*g1*CdB_rdD[k] + (-172./27.*g1_2*g3 - 20.*g2_2*g3 - 640./9.*g3_3)*CdG[k] + (9./2.*g2_2 - 6.*lambda)*CdH[k] + (3./4.*g1_2 + 3./4.*g2_2)*Cledq_c_tr01E_T[k] + 2./3.*Clequ1_tr01ex_ruD[k] + (-3./2.*g1_2 - 3./2.*g2_2)*Cqd1_tr12D[k] - 2./3.*Cqd1_tr12D_rdD[k] + 2.*Cqd1_tr12UuD[k] + (-2.*g1_2 - 2.*g2_2)*Cqd8_tr12D[k] + 8./3.*Cqd8_tr12UuD[k] + (8./27.*g1_2 - 2./3.*g2_2 + 128./9.*g3_2)*Cqq3_tr121_rD[k] + 16./9.*Cqu8_tr12U_ruD[k] + 32./27.*g3_2*Cqu8_tr231_rD[k] + (9./4.*g1_2 + 9./4.*g2_2)*Cquqd1_tr01ux[k] - 9.*Cquqd1_tr01uDdx[k] - 1./3.*Cquqd1_tr03dx_T_ruD[k] + (13./18.*g1_2 + 32./3.*g3_2)*Cquqd1_tr12u[k] + 3.*Cquqd1_tr12uDd[k] + 3.*Cquqd1_tr12uUu[k] + (26./27.*g1_2 - 16./9.*g3_2)*Cquqd8_tr12u[k] + 4.*Cquqd8_tr12uDd[k] + 4.*Cquqd8_tr12uUu[k])
      { Mat y;
        SETM(y, (5./6.*g1_2 - 7./6.*g2_2 - 32.*g3_2)*CHq3[k] - 8./27.*g1_2*Clq1_tr011[k] - 6.*Clq3_tr01Eex[k] - 6.*Cqq1_tr12Dd[k] + 16./27.*g1_2*Cqq1_tr231[k] + 6.*Cqq3_tr12Dd[k] + 6.*Cqq3_tr12Uu[k])
        slot<1>(x, y, D); }
      slotT<0>(a, x, u); }
    { Mat x;
      SETM(x, CHq3_rD[k] - 4./3.*g1*CdB[k] - 8./3.*g3*CdG[k])
      slotT<0>(a, x, uDd); }
    { Mat x;
      SETM(x, -8.*CHq3_rD[k] - 13./3.*g1*CdB[k] + 16./3.*g3*CdG[k] - 3.*CdH[k] - Cledq_c_tr01E_T[k] + 2.*Cqd1_tr12D[k] + 8./3.*Cqd8_tr12D[k] - 3.*Cquqd1_tr01ux[k] - 1./2.*Cquqd1_tr12u[k] - 2./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, uUu); }
    { Mat x;
      SETM(x, 1./2.*CHu_ruD[k] + 1./6.*Cquqd1_c_tr03D_rD[k] + 2.*Cud1_tr12uD[k] + 8./3.*Cud8_tr12uD[k])
      slotT<0>(a, x, uU); }
    { Mat x;
      SETM(x, -3.*CHud_puUx[k] + 2.*Cud1_tr12uD[k] + 8./3.*Cud8_tr12uD[k])
      { Mat y;
        SETM(y, -8./3.*g3*CdG[k] + 3.*g2*CdW[k] + 1./3.*Cledq_c_tr01E_T[k] - 8./9.*Cqd8_tr12D[k] + Cquqd1_tr01ux[k] + 1./6.*Cquqd1_tr12u[k] + 2./9.*Cquqd8_tr12u[k])
        slotT<0>(x, y, u); }
      slot<1>(a, x, dD); }
    { Mat x;
      SETM(x, (9./2.*g2_2 - 6.*lambda)*CuH_c_T[k] + (29./12.*g1_2*g2 + 32.*g2*g3_2 + 36.*g2*lambda + 27.*g2*tr_dD + 9.*g2*tr_eE + 27.*g2*tr_uU + 69./4.*g2_3)*CuW_c_T[k] + (1./4.*g1_2 - 3./4.*g2_2)*Clequ1_c_tr01E_T[k] + (11.*g1_2 + 3.*g2_2)*Clequ3_c_tr01E_T[k] - 24.*Clequ3_c_tr01EeE_T[k] + (1./2.*g1_2 - 3./2.*g2_2)*Cqu1_tr03ux_T[k] + 2.*Cqu1_tr03uDdx_T[k] + (2./3.*g1_2 - 2.*g2_2)*Cqu8_tr03ux_T[k] + 8./3.*Cqu8_tr03uDdx_T[k] + 3.*Cquqd1_c_tr03DdD[k] + 3.*Cquqd1_c_tr03UuD[k] + (-3./4.*g1_2 + 9./4.*g2_2)*Cquqd1_c_tr23D_T[k] - 9.*Cquqd1_c_tr23UuD_T[k] + (-10./27.*g1_2 - 16./9.*g3_2)*Cquqd8_c_tr03D[k] + 4.*Cquqd8_c_tr03DdD[k] + 4.*Cquqd8_c_tr03UuD[k])
      { Mat y;
        SETM(y, 11./3.*g1*CdB_c_T[k] + 4./3.*Cqd1_tr03dx_T[k] + 16./9.*Cqd8_tr03dx_T[k] - 4./9.*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, uD); }
      { Mat y;
        SETM(y, 11./3.*g1*CuB_c_T[k] - 8./3.*g3*CuG_c_T[k] + 3.*g2*CuW_c_T[k] - 1./3.*Clequ1_c_tr01E_T[k] - 2./3.*Cqu1_tr03ux_T[k] - 8./9.*Cqu8_tr03ux_T[k] + Cquqd1_c_tr23D_T[k] + 2./9.*Cquqd8_c_tr03D[k])
        slotT<0>(x, y, uU); }
      { Mat y;
        SETM(y, 2./3.*g2_2*Clq3_tr011[k] - 8./27.*g1_2*Cqd1_tr231[k] + 32./27.*g3_2*Cqd8_tr231[k] - 8./27.*g1_2*Cqe_tr231[k] + (8./81.*g1_2 + 2./3.*g2_2 + 128./27.*g3_2)*Cqq1_tr121[k] - 6.*Cqq1_tr12Uu[k] + 4.*g2_2*Cqq3_tr231[k] - 36.*Cqq3_tr23Ddx[k] - 36.*Cqq3_tr23Uux[k] + 16./27.*g1_2*Cqu1_tr231[k])
        slotT<0>(x, y, u); }
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, -7./3.*g1*CuB_pux[k] + 16./3.*g3*CuG_pux[k] - 3.*g2*CuW_pux[k] - 34./27.*g1_2*Ceu_tr011[k] - 34./27.*g1_2*Clu_tr011[k] + 34./27.*g1_2*Cqu1_tr011[k] + 4./3.*Cqu1_tr12U_pux[k] - 112./27.*g3_2*Cqu8_tr011[k] - 2.*Cquqd1_tr23dx_pux[k] - 4./9.*Cquqd8_tr03dx_T_pux[k] - 34./27.*g1_2*Cud1_tr231[k] - 56./27.*g3_2*Cud8_tr231[k] + (112./81.*g1_2 - 32./27.*g3_2)*Cuu_tr121[k] - 4.*Cuu_tr12uU[k] + 136./27.*g1_2*Cuu_tr231[k])
      slot<1>(a, x, uD); }
    { Mat x;
      SETM(x, -3.*CuH_c_T[k] + 3.*g2*CuW_c_T[k] + Clequ1_c_tr01E_T[k] + 2.*Cqu1_tr03ux_T[k] + 8./3.*Cqu8_tr03ux_T[k] - 1./2.*Cquqd1_c_tr03D[k] - 3.*Cquqd1_c_tr23D_T[k] - 2./3.*Cquqd8_c_tr03D[k])
      slot<1>(a, x, DdD); }
    addz(a, -16.*g3_3*CG - 10./9.*g1_2*CHB + (1./6.*g1_2 - 27./4.*g2_2 + 16./3.*g3_2 - 3.*lambda + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHD - 160./3.*g3_2*CHG - 3.*g1*g2*CHWB + (-11./12.*g1_2 + 29./12.*g2_2 - 32./3.*g3_2 + 12.*lambda - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*CHbox - 6.*g2_3*CW + 3.*n_CHd_01dDx.r + 1./9.*g1_2*n_CHd_011.r + n_CHe_01eEx.r + 1./9.*g1_2*n_CHe_011.r - n_CHl1_01Eex.r + 1./9.*g1_2*n_CHl1_011.r + 3.*n_CHl3_01Eex.r - 1./3.*g2_2*n_CHl3_011.r - 3.*n_CHq1_01Ddx.r + 3.*n_CHq1_01Uux.r - 1./9.*g1_2*n_CHq1_011.r + 9.*n_CHq3_01Ddx.r + 9.*n_CHq3_01Uux.r - g2_2*n_CHq3_011.r - 3.*n_CHu_01uUx.r - 2./9.*g1_2*n_CHu_011.r + 6.*n_CHud_01dUx.r - 12.*n_CHud_c_01uD.r, 4./3.*g1_2*CHBtilde - 2.*g1*g2*CHWtildeB + 3.*n_CHd_01dDx.i + 1./9.*g1_2*n_CHd_011.i + n_CHe_01eEx.i + 1./9.*g1_2*n_CHe_011.i - n_CHl1_01Eex.i + 1./9.*g1_2*n_CHl1_011.i + 3.*n_CHl3_01Eex.i - 1./3.*g2_2*n_CHl3_011.i - 3.*n_CHq1_01Ddx.i + 3.*n_CHq1_01Uux.i - 1./9.*g1_2*n_CHq1_011.i + 9.*n_CHq3_01Ddx.i + 9.*n_CHq3_01Uux.i - g2_2*n_CHq3_011.i - 3.*n_CHu_01uUx.i - 2./9.*g1_2*n_CHu_011.i + 6.*n_CHud_01dUx.i - 12.*n_CHud_c_01uD.i, uD);
    addz(a, 11./4.*CHD - CHbox, 0., uDdD);
    addz(a, 11./4.*CHD - CHbox, 0., uUuD);
    store(f, iCHud, a);
}
void beta_Cll(double *f)
{
    const double CHB = c.CHB, CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-15./16.*g1_2*g2_2 - 101./96.*g1_4 - 385./96.*g2_4)*Cll[k])
    SETM(m, (-41./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Cll, m);
    SETM(m, -5./4.*Ee[k])
    slot<1>(b, Cll_pEex, m);
    { Ten x;
      SETM(m, 1./4.*E[k])
      setslotT<2>(x, Cee_pEx_re, m);
      SETM(m, (-13./32.*g1_2 - 23./32.*g2_2 + 9./8.*tr_dD + 3./8.*tr_eE + 9./8.*tr_uU)*E[k] + 3./4.*EeE[k])
      slotT<2>(x, Cle, m);
      slot<3>(b, x, e); }
    SETM(a, 3./4.*CHl1[k] - 1./8.*CHl3[k])
    outer(b, a, EeEe);
    SETM(a, (19./32.*g1_2 - 35./32.*g2_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHl1[k] + (-19./32.*g1_2 + 39./32.*g2_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*CHl3[k] - 1./2.*CHl3_pEex[k] - 3.*g2*CeW_re[k] - 3./8.*Cld_tr23dDx[k] - 1./8.*Cle_tr23eEx[k] + 1./4.*Cll_tr23Eex[k] + 3./8.*Clq1_tr23Ddx[k] - 3./8.*Clq1_tr23Uux[k] - 3./8.*Clq3_tr23Ddx[k] - 3./8.*Clq3_tr23Uux[k] + 3./8.*Clu_tr23uUx[k])
    addz1(a, -1./8.*g1_2*CHB + 3./8.*g2_2*CHW + 1./2.*g1*g2*CHWB + 3./8.*g2_3*CW + (1./12.*g1_2 - 1./12.*g2_2)*n_CHl3_011.r, (1./12.*g1_2 - 1./12.*g2_2)*n_CHl3_011.i);
    outer(b, a, Ee);
    SETM(a, (-415./432.*g1_2*g2_2 + 1./4.*g1_2*tr_dD + 1./12.*g1_2*tr_eE + 1./4.*g1_2*tr_uU - 17./432.*g1_4)*CHl1[k] + (-1./144.*g1_2 - 29./144.*g2_2)*CHl1_pEex[k] + (-7./16.*g1_2*g2_2 + 1./12.*g1_2*tr_eE + 1./4.*g2_2*tr_dD + 1./4.*g2_2*tr_uU - 71./144.*g2_4)*CHl3[k] + (-17./48.*g1_2 + 11./48.*g2_2)*CHl3_pEex[k] + (25./216.*g1_2*g2_2 + 2./3.*g1_2*g3_2 - 133./216.*g1_4)*Cld_tr231[k] - 1./4.*g1_2*Cld_tr23dDx[k] + (-5./18.*g1_2 - 1./18.*g2_2)*Cle_tr03ex_T_pEx[k] + (25./216.*g1_2*g2_2 - 277./216.*g1_4)*Cle_tr231[k] - 5./12.*g1_2*Cle_tr23eEx[k] + (-22./27.*g1_2*g2_2 + 43./108.*g1_4 - 1./36.*g2_4)*Cll_tr121[k] + (-1./2.*g1_2 + 1./3.*g2_2)*Cll_tr12Ee[k] + (13./27.*g1_2*g2_2 + 37./54.*g1_4 + 17./6.*g2_4)*Cll_tr231[k] - 2./3.*g1_2*Cll_tr23Eex[k] + (-53./108.*g1_2*g2_2 - 2./3.*g1_2*g3_2 + 23./108.*g1_4 + 7./2.*g2_4)*Clq1_tr231[k] + 1./2.*g1_2*Clq1_tr23Uux[k] + (-7./12.*g1_2*g2_2 - 2.*g2_2*g3_2 - 37./12.*g2_4)*Clq3_tr231[k] + 1./2.*g2_2*Clq3_tr23Ddx[k] + 1./2.*g2_2*Clq3_tr23Uux[k] + (-25./108.*g1_2*g2_2 - 4./3.*g1_2*g3_2 - 263./108.*g1_4)*Clu_tr231[k] + 3./4.*g1_2*Clu_tr23uUx[k])
    { Mat x;
      SETM(x, (1./8.*g1*g2_2 - 27./8.*g1_3)*CeB[k] - 1./2.*g1*CeB_pEex[k] + (-11./8.*g1_2*g2 + 1./8.*g2_3)*CeW[k] - 1./3.*g1_2*Cee_tr231_pEx[k] + (5./12.*g1_2 + 1./12.*g2_2)*Cledq_tr23Dx[k] + (-5./12.*g1_2 - 1./12.*g2_2)*Clequ1_tr23ux[k] + (19./12.*g1_2 + 1./4.*g2_2)*Clequ3_tr23ux[k])
      slot<1>(a, x, e); }
    addz1(a, 1./12.*g1_4*CHB - 1./12.*g2_4*CHW + (-1./24.*g1*g2_3 + 1./8.*g1_3*g2)*CHWB + (1./16.*g1_2*g2_3 + 95./48.*g2_5)*CW + (-1./36.*g1_2*g2_2 + 1./36.*g2_4)*n_CHl3_011.r + 1./12.*g1_3*n_CdB_01dx.r + 1./4.*g2_3*n_CdW_01dx.r + 1./27.*g1_4*n_Cdd_031_121.r + 1./4.*g1_3*n_CeB_01ex.r + 1./12.*g2_3*n_CeW_01ex.r + 1./9.*g1_4*n_Cee_011_231.r + (-1./18.*g1_2*g2_2 + 1./18.*g1_4)*n_Cll_031_121.r + (-1./6.*g1_2*g2_2 + 1./6.*g2_4)*n_Clq3_011_231.r + (1./54.*g1_4 - 1./6.*g2_4)*n_Cqq1_031_121.r + (1./18.*g1_4 + 1./6.*g2_4)*n_Cqq3_031_121.r - 5./12.*g1_3*n_CuB_01ux.r + 1./4.*g2_3*n_CuW_01ux.r + 4./27.*g1_4*n_Cuu_031_121.r, (-1./36.*g1_2*g2_2 + 1./36.*g2_4)*n_CHl3_011.i + 1./12.*g1_3*n_CdB_01dx.i + 1./4.*g2_3*n_CdW_01dx.i + 1./27.*g1_4*n_Cdd_031_121.i + 1./4.*g1_3*n_CeB_01ex.i + 1./12.*g2_3*n_CeW_01ex.i + 1./9.*g1_4*n_Cee_011_231.i + (-1./18.*g1_2*g2_2 + 1./18.*g1_4)*n_Cll_031_121.i + (-1./6.*g1_2*g2_2 + 1./6.*g2_4)*n_Clq3_011_231.i + (1./54.*g1_4 - 1./6.*g2_4)*n_Cqq1_031_121.i + (1./18.*g1_4 + 1./6.*g2_4)*n_Cqq3_031_121.i - 5./12.*g1_3*n_CuB_01ux.i + 1./4.*g2_3*n_CuW_01ux.i + 4./27.*g1_4*n_Cuu_031_121.i);
    outer1(b, a);
    zero(s);
    SETM(a, 1./4.*CHl3_T[k])
    outer(s, EeEe, a);
    SETM(a, 1./8.*g2_2*CHl1_T[k] - 1./8.*CHl1_T_rEex[k] + (19./16.*g1_2 - 33./16.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHl3_T[k] + 5./8.*CHl3_T_rEex[k] + 1./2.*Cle_tr03ex_rEx[k] + 3./4.*Cll_tr12Ee_T[k] + 3./4.*Clq3_tr23Ddx_T[k] + 3./4.*Clq3_tr23Uux_T[k])
    { Mat x;
      SETM(x, 3.*g1*CeB_T[k] + 3./2.*g2*CeW_T[k] - 9./8.*Cledq_tr23Dx_T[k] + 9./8.*Clequ1_tr23ux_T[k])
      slot<0>(a, x, e); }
    outer(s, Ee, a);
    SETM(a, 91./216.*g1_2*g2_2*CHl1_T[k] + 29./72.*g2_2*CHl1_T_rEex[k] + (7./24.*g1_2*g2_2 - 1./2.*g2_2*tr_dD - 1./2.*g2_2*tr_uU + 13./36.*g2_4)*CHl3_T[k] - 11./24.*g2_2*CHl3_T_rEex[k] - 25./108.*g1_2*g2_2*Cld_tr231_T[k] + 1./9.*g2_2*Cle_tr03ex_rEx[k] - 25./108.*g1_2*g2_2*Cle_tr231_T[k] + (115./54.*g1_2*g2_2 + 73./18.*g2_4)*Cll_tr121_T[k] - 2./3.*g2_2*Cll_tr12Ee_T[k] + (-25./54.*g1_2*g2_2 - 7./6.*g2_4)*Cll_tr231_T[k] + (25./108.*g1_2*g2_2 - 1./4.*g2_4)*Clq1_tr231_T[k] + (-13./12.*g1_2*g2_2 + 4.*g2_2*g3_2 + 83./12.*g2_4)*Clq3_tr231_T[k] - g2_2*Clq3_tr23Ddx_T[k] - g2_2*Clq3_tr23Uux_T[k] + 25./54.*g1_2*g2_2*Clu_tr231_T[k])
    { Mat x;
      SETM(x, -1./4.*g1*g2_2*CeB_T[k] + (4.*g1_2*g2 - 1./4.*g2_3)*CeW_T[k] - 1./6.*g2_2*Cledq_tr23Dx_T[k] + 1./6.*g2_2*Clequ1_tr23ux_T[k] - 1./2.*g2_2*Clequ3_tr23ux_T[k])
      slot<0>(a, x, e); }
    outer1r(s, a);
    zero(a);
    addz1(a, -3./4.*g2_2*CHW + 1./8.*g1*g2*CHWB - 3./4.*g2_3*CW + 1./6.*g2_2*n_CHl3_011.r, 1./6.*g2_2*n_CHl3_011.i);
    outer(s, a, Ee_T);
    zero(a);
    addz1(a, 1./6.*g2_4*CHW + 1./12.*g1*g2_3*CHWB + (-21./8.*g1_2*g2_3 + 5./3.*g2_5)*CW - 1./18.*g2_4*n_CHl3_011.r - 1./2.*g2_3*n_CdW_01dx.r - 1./6.*g2_3*n_CeW_01ex.r - 1./3.*g2_4*n_Clq3_011_231.r + 1./3.*g2_4*n_Cqq1_031_121.r - 1./3.*g2_4*n_Cqq3_031_121.r - 1./2.*g2_3*n_CuW_01ux.r, -1./18.*g2_4*n_CHl3_011.i - 1./2.*g2_3*n_CdW_01dx.i - 1./6.*g2_3*n_CeW_01ex.i - 1./3.*g2_4*n_Clq3_011_231.i + 1./3.*g2_4*n_Cqq1_031_121.i - 1./3.*g2_4*n_Cqq3_031_121.i - 1./2.*g2_3*n_CuW_01ux.i);
    outer1(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -5./8.*g2_2*Cle_sEx_te[k] + (-39./8.*g1_2*g2_2 + 49./12.*g2_4)*Cll[k])
    SETM(m, 7./8.*Ee[k])
    slotT<0>(s, Cle_sEx_te, m);
    slotT<2>(s, Cll_pEex, Ee);
    SETM(m, -3./8.*Ee[k])
    slot<3>(s, Cll_pEex, m);
    permute<0, 3, 2, 1>(b, s);
    store(f, iCll, b);
}
void beta_Cqq1(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHG = c.CHG, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-3./8.*g1_2*g2_2 - 35./72.*g1_2*g3_2 + 17./288.*g1_4 + 9./4.*g2_2*g3_2 - 63./32.*g2_4 - 71./24.*g3_4)*Cqq1[k] - 3./16.*Cqq1_pDdx_tDd[k] + (-13./16.*g1_2*g2_2 - 123./8.*g2_2*g3_2 + 49./8.*g2_4)*Cqq3[k] + (-47./96.*g1_2 - 33./32.*g2_2 + 3./2.*g3_2 + 9./8.*tr_dD + 3./8.*tr_eE + 9./8.*tr_uU)*Cqu1_sUx_tu[k] + (47./576.*g1_2 + 11./64.*g2_2 - 3./16.*tr_dD - 1./16.*tr_eE - 3./16.*tr_uU)*Cqu8_sUx_tu[k])
    SETM(m, (199./144.*g1_2 + 33./16.*g2_2 - 5./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (43./144.*g1_2 + 33./16.*g2_2 - 5./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqq1, m);
    SETM(m, -5./4.*Dd[k] + Uu[k])
    slot<1>(b, Cqq1_pDdx, m);
    SETM(m, -5./4.*Uu[k])
    slot<1>(b, Cqq1_pUux, m);
    SETM(m, -9./16.*Dd[k] + 3./2.*Uu[k])
    slot<3>(b, Cqq3_pDdx, m);
    SETM(m, (-37./192.*g1_2 - 21./64.*g2_2 + 17./16.*g3_2 + 3./16.*tr_dD + 1./16.*tr_eE + 3./16.*tr_uU)*u[k] + 1./16.*uDd[k] + 1./16.*uUu[k])
    slot<1>(b, Cquqd1_td, m);
    SETM(m, 1./16.*dDd[k] + 1./16.*dUu[k])
    slot<3>(b, Cquqd1_ru, m);
    { Ten x;
      SETT(x, (55./576.*g1_2 + 11./64.*g2_2 - 3./16.*tr_dD - 1./16.*tr_eE - 3./16.*tr_uU)*Cqd8_sDx[k] - 1./8.*Cqd8_sDdDx[k] + 1./24.*Cqd8_sUuDx[k] - 7./96.*Cqd8_pDdx_sDx[k] + 1./96.*Cqd8_pUux_sDx[k] - 1./96.*Cquqd8_ruDd[k] - 1./96.*Cquqd8_ruUu[k])
      SETM(m, 1./8.*D[k])
      slotT<2>(x, Cdd_pDx_rd, m);
      SETM(m, (-55./96.*g1_2 - 33./32.*g2_2 + 3./2.*g3_2 + 9./8.*tr_dD + 3./8.*tr_eE + 9./8.*tr_uU)*D[k] + 3./4.*DdD[k] - 1./4.*UuD[k])
      slotT<2>(x, Cqd1, m);
      { Ten y;
        SETT(y, 5./16.*Cquqd1_sDdx[k] + 1./16.*Cquqd1_sUux[k] + 1./16.*Cquqd1_pDdx[k] + 5./16.*Cquqd1_pUux[k] + (37./1152.*g1_2 + 7./128.*g2_2 + 25./96.*g3_2 - 1./32.*tr_dD - 1./96.*tr_eE - 1./32.*tr_uU)*Cquqd8[k] - 5./96.*Cquqd8_sDdx[k] - 1./96.*Cquqd8_sUux[k] - 1./96.*Cquqd8_pDdx[k] - 5./96.*Cquqd8_pUux[k] + 1./16.*Cud1_pUx_sDx[k] - 1./96.*Cud8_pUx_sDx[k])
        slot<1>(x, y, u); }
      slot<3>(b, x, d); }
    { Ten x;
      SETT(x, 7./16.*Cqd1_sDx_td[k] - 1./2.*Cqq1_tUu[k] + 1./2.*Cqq1_sDdx[k] - 7./8.*Cqq1_sUux[k] + 3./2.*Cqq3_sDdx[k] + 21./8.*Cqq3_sUux[k] - 1./16.*Cqu1_sUx_tu[k] + 1./96.*Cqu8_sUx_tu[k])
      slotT<0>(b, x, Dd); }
    { Ten x;
      SETT(x, -1./16.*Cqd1_sDx_td[k] - 3./16.*Cqq1_tUu[k] + 1./2.*Cqq1_sUux[k] - 9./16.*Cqq3_tUu[k] + 3./2.*Cqq3_sUux[k] + 7./16.*Cqu1_sUx_tu[k])
      slotT<0>(b, x, Uu); }
    { Ten x;
      SETT(x, -1./4.*Cqu1_sDdUx[k] + 3./4.*Cqu1_sUuUx[k] + 1./24.*Cqu8_sDdUx[k] - 1./8.*Cqu8_sUuUx[k] - 7./96.*Cqu8_pUux_sUx[k])
      SETM(m, 1./8.*U[k])
      slotT<2>(x, Cuu_pUx_ru, m);
      slot<3>(b, x, u); }
    { Ten x;
      SETT(x, -1./96.*Cquqd8_tdDd[k] - 1./96.*Cquqd8_tdUu[k])
      slot<1>(b, x, u); }
    SETM(a, -3./4.*CHq1[k])
    outer(b, a, UuUu);
    SETM(a, (89./288.*g1_2 + 33./32.*g2_2 - 25./24.*g3_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*CHq1[k] + 1./16.*CHq1_pDdx[k] + 1./16.*CHq1_pUux[k] + 3./16.*g2_2*CHq3[k] + 3./16.*CHq3_pDdx[k] - 3./16.*CHq3_pUux[k] + 3./8.*g1*CdB_rd[k] + 3./4.*g3*CdG_rd[k] - 9./8.*g2*CdW_rd[k] - 3./4.*g1*CuB_ru[k] - 3./4.*g3*CuG_ru[k] - 9./4.*g2*CuW_ru[k] + 1./16.*Cledq_tr01ex_pDx[k] + 3./16.*Clequ1_tr01ex_ru[k] - 1./8.*Clq1_tr01Eex[k] + 3./8.*Cqd1_tr23dDx[k] + 1./8.*Cqe_tr23eEx[k] - 3./8.*Cqq1_tr12Dd[k] + 3./8.*Cqq1_tr12Uu[k] - 3./4.*Cqq1_tr23Ddx[k] + 3./4.*Cqq1_tr23Uux[k] - 9./8.*Cqq3_tr12Dd[k] + 9./8.*Cqq3_tr12Uu[k] + 1./4.*Cqu1_tr03ux_T_pUx[k] - 3./8.*Cqu1_tr23uUx[k] + 1./3.*Cqu8_tr03ux_T_pUx[k] + 3./16.*Cquqd1_tr01ux_rd[k] - 3./32.*Cquqd1_tr03dx_T_ru[k] + 1./32.*Cquqd1_tr12u_rd[k] - 9./16.*Cquqd1_tr23dx_ru[k] - 1./8.*Cquqd8_tr03dx_T_ru[k] + 1./24.*Cquqd8_tr12u_rd[k])
    addz1(a, -3./8.*g3_3*CG + 1./72.*g1_2*CHB + 1./6.*g3_2*CHG + 3./16.*g1*g2*CHWB, 0.);
    outer(b, a, Uu);
    SETM(a, 3./4.*CHq1[k])
    outer(b, a, DdDd);
    SETM(a, (-173./288.*g1_2 - 33./32.*g2_2 + 25./24.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHq1[k] - 1./16.*CHq1_pDdx[k] - 1./16.*CHq1_pUux[k] + 3./16.*g2_2*CHq3[k] - 3./16.*CHq3_pDdx[k] + 3./16.*CHq3_pUux[k] - 3./4.*g3*CdG_rd[k] - 9./4.*g2*CdW_rd[k] + 3./8.*g1*CuB_ru[k] + 3./4.*g3*CuG_ru[k] - 9./8.*g2*CuW_ru[k] - 3./16.*Cledq_tr01ex_pDx[k] - 1./16.*Clequ1_tr01ex_ru[k] + 1./8.*Clq1_tr01Eex[k] + 1./4.*Cqd1_tr03dx_T_pDx[k] - 3./8.*Cqd1_tr23dDx[k] + 1./3.*Cqd8_tr03dx_T_pDx[k] - 1./8.*Cqe_tr23eEx[k] + 3./8.*Cqq1_tr12Dd[k] - 3./8.*Cqq1_tr12Uu[k] + 3./4.*Cqq1_tr23Ddx[k] - 3./4.*Cqq1_tr23Uux[k] + 9./8.*Cqq3_tr12Dd[k] - 9./8.*Cqq3_tr12Uu[k] + 3./8.*Cqu1_tr23uUx[k] - 9./16.*Cquqd1_tr01ux_rd[k] + 1./32.*Cquqd1_tr03dx_T_ru[k] - 3./32.*Cquqd1_tr12u_rd[k] + 3./16.*Cquqd1_tr23dx_ru[k] + 1./24.*Cquqd8_tr03dx_T_ru[k] - 1./8.*Cquqd8_tr12u_rd[k])
    addz1(a, -3./8.*g3_3*CG - 5./72.*g1_2*CHB + 1./6.*g3_2*CHG - 3./16.*g1*g2*CHWB, 0.);
    outer(b, a, Dd);
    SETM(a, (1./4.*g1_2*g2_2 + 91./1944.*g1_2*g3_2 - 1./12.*g1_2*tr_dD - 1./36.*g1_2*tr_eE - 1./12.*g1_2*tr_uU + 881./11664.*g1_4)*CHq1[k] + (59./1296.*g1_2 - 7./108.*g3_2)*CHq1_pDdx[k] + (31./1296.*g1_2 + 7./108.*g3_2)*CHq1_pUux[k] + (-23./648.*g1_2*g2_2 + 23./108.*g2_2*g3_2 - 5./16.*g2_4)*CHq3[k] + (59./432.*g1_2 - 7./36.*g3_2)*CHq3_pDdx[k] + (-31./432.*g1_2 - 7./36.*g3_2)*CHq3_pUux[k] + (11./27.*g1*g3_2 - 35./648.*g1_3)*CdB_rd[k] + (-11./81.*g1_2*g3 + 40./27.*g3_3)*CdG_rd[k] + (-7./72.*g1_2*g2 - 1./6.*g2*g3_2)*CdW_rd[k] + (25./81.*g1_2*g3 + 40./27.*g3_3)*CuG_ru[k] + (11./72.*g1_2*g2 - 1./6.*g2*g3_2)*CuW_ru[k] + (-7./324.*g1_2 - 1./27.*g3_2)*Cledq_tr01ex_pDx[k] + (-1./8.*g1_2*g2_2 - 25./972.*g1_2*g3_2 - 1./2916.*g1_4 + 9./8.*g2_4)*Clq1_tr011[k] + 1./9.*g1_2*Clq1_tr01Eex[k] + (-7./648.*g1_2*g2_2 + 17./54.*g2_2*g3_2 + 1./8.*g2_4)*Clq3_tr011[k] + (7./162.*g1_2 + 2./27.*g3_2)*Cqd1_tr03dx_T_pDx[k] + (-241./972.*g1_2*g3_2 - 443./5832.*g1_4 - 61./36.*g3_4)*Cqd1_tr231[k] + 1./12.*g1_2*Cqd1_tr23dDx[k] + (85./1944.*g1_2 + 5./324.*g3_2)*Cqd8_tr03dx_T_pDx[k] + (673./11664.*g1_2*g3_2 - 25./1944.*g3_4)*Cqd8_tr231[k] + (1./216.*g1_2 + 1./18.*g3_2)*Cqd8_tr23dDx[k] + (-25./972.*g1_2*g3_2 - 2027./5832.*g1_4)*Cqe_tr231[k] + 5./36.*g1_2*Cqe_tr23eEx[k] + (-29./324.*g1_2*g2_2 - 52./729.*g1_2*g3_2 + 43./8748.*g1_4 + 29./54.*g2_2*g3_2 + 2.*g2_4 - 47./243.*g3_4)*Cqq1_tr121[k] + (-1./54.*g1_2 + 5./18.*g3_2)*Cqq1_tr12Dd[k] + (-2./27.*g1_2 + 5./18.*g3_2)*Cqq1_tr12Uu[k] + (1./4.*g1_2*g2_2 + 187./486.*g1_2*g3_2 + 37./1458.*g1_4 + 27./4.*g2_4 + 79./9.*g3_4)*Cqq1_tr231[k] - 1./3.*g1_2*Cqq1_tr23Uux[k] + (83./324.*g1_2*g2_2 - 52./243.*g1_2*g3_2 + 43./2916.*g1_4 - 83./54.*g2_2*g3_2 + 5./2.*g2_4 - 47./81.*g3_4)*Cqq3_tr121[k] + (-1./18.*g1_2 + 5./6.*g3_2)*Cqq3_tr12Dd[k] + (-2./9.*g1_2 + 5./6.*g3_2)*Cqq3_tr12Uu[k] + (-43./108.*g1_2*g2_2 + 17./9.*g2_2*g3_2 + 3./4.*g2_4)*Cqq3_tr231[k] + (-11./162.*g1_2 + 2./27.*g3_2)*Cqu1_tr03ux_T_pUx[k] + (241./486.*g1_2*g3_2 - 313./2916.*g1_4 - 61./36.*g3_4)*Cqu1_tr231[k] - 1./4.*g1_2*Cqu1_tr23uUx[k] + (1./216.*g1_2 - 1./36.*g3_2)*Cqu8_tr011_pUx_ru[k] + (-203./1944.*g1_2 + 5./324.*g3_2)*Cqu8_tr03ux_T_pUx[k] + (-2837./11664.*g1_2*g3_2 - 25./1944.*g3_4)*Cqu8_tr231[k] + (1./216.*g1_2 + 1./18.*g3_2)*Cqu8_tr23uUx[k] + (7./1296.*g1_2 + 1./108.*g3_2)*Cquqd1_tr03dx_T_ru[k] + (-11./1296.*g1_2 + 1./108.*g3_2)*Cquqd1_tr12u_rd[k] + (11./108.*g1_2 - 1./9.*g3_2)*Cquqd1_tr23dx_ru[k] + (-17./3888.*g1_2 - 19./648.*g3_2)*Cquqd8_tr12u_rd[k] + (-2./27.*g1_2 + 1./9.*g3_2)*Cuu_tr121_pUx_ru[k])
    { Mat x;
      SETM(x, 1./6.*g1*CdB_pDdx[k] - 1./12.*g1*CdB_pUux[k] - 1./6.*g3*CdG_pDdx[k] + 1./12.*g3*CdG_pUux[k] + (1./27.*g1_2 + 1./9.*g3_2)*Cdd_tr121_pDx[k] + (1./216.*g1_2 - 1./36.*g3_2)*Cqd8_tr011_pDx[k] + (-7./108.*g1_2 - 1./9.*g3_2)*Cquqd1_tr01ux[k] + (1./432.*g1_2 - 1./72.*g3_2)*Cquqd8_tr01ux[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, (-1./27.*g1*g3_2 + 211./648.*g1_3)*CuB[k] - 1./12.*g1*CuB_pDdx[k] + 1./6.*g1*CuB_pUux[k] + 1./12.*g3*CuG_pDdx[k] - 1./6.*g3*CuG_pUux[k] + (-11./324.*g1_2 + 1./27.*g3_2)*Clequ1_tr01ex[k] + 1./4.*g1_2*Clequ3_tr01ex[k] + (55./3888.*g1_2 - 19./648.*g3_2)*Cquqd8_tr03dx_T[k] + (1./432.*g1_2 - 1./72.*g3_2)*Cquqd8_tr23dx[k])
      slot<1>(a, x, u); }
    addz1(a, (-97./432.*g1_2*g3_3 + 331./72.*g3_5)*CG + 1./108.*g1_4*CHB + 1./72.*g1_3*g2*CHWB + (-5./36.*g1_2*g2_3 + 5./6.*g2_3*g3_2 + 45./16.*g2_5)*CW + 1./108.*g1_3*n_CdB_01dx.r + 1./9.*g3_3*n_CdG_01dx.r + (1./243.*g1_4 - 1./27.*g3_4)*n_Cdd_031_121.r + 1./36.*g1_3*n_CeB_01ex.r + 1./81.*g1_4*n_Cee_011_231.r + 1./162.*g1_4*n_Cll_031_121.r + (-1./324.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqd8_011_231.r + (-1./81.*g1_2*g3_2 + 1./486.*g1_4)*n_Cqq1_031_121.r + (-1./27.*g1_2*g3_2 + 1./162.*g1_4)*n_Cqq3_031_121.r + (-1./324.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqu8_011_231.r - 5./108.*g1_3*n_CuB_01ux.r + 1./9.*g3_3*n_CuG_01ux.r + (4./243.*g1_4 - 1./27.*g3_4)*n_Cuu_031_121.r, 1./108.*g1_3*n_CdB_01dx.i + 1./9.*g3_3*n_CdG_01dx.i + (1./243.*g1_4 - 1./27.*g3_4)*n_Cdd_031_121.i + 1./36.*g1_3*n_CeB_01ex.i + 1./81.*g1_4*n_Cee_011_231.i + 1./162.*g1_4*n_Cll_031_121.i + (-1./324.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqd8_011_231.i + (-1./81.*g1_2*g3_2 + 1./486.*g1_4)*n_Cqq1_031_121.i + (-1./27.*g1_2*g3_2 + 1./162.*g1_4)*n_Cqq3_031_121.i + (-1./324.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqu8_011_231.i - 5./108.*g1_3*n_CuB_01ux.i + 1./9.*g3_3*n_CuG_01ux.i + (4./243.*g1_4 - 1./27.*g3_4)*n_Cuu_031_121.i);
    outer1(b, a);
    zero(s);
    SETM(a, -7./16.*g3_2*CHq1_T[k] + 21./16.*g3_2*CHq3_T[k] - 3./4.*g3*CdG_T_pd[k] - 3./2.*g3*CuG_T_pu[k])
    outer(s, Uu, a);
    SETM(a, 7./16.*g3_2*CHq1_T[k] + 21./16.*g3_2*CHq3_T[k] - 3./2.*g3*CdG_T_pd[k] - 3./4.*g3*CuG_T_pu[k])
    outer(s, Dd, a);
    SETM(a, -91./1296.*g1_2*g3_2*CHq1_T[k] - 91./144.*g2_2*g3_2*CHq3_T[k] + (-1./9.*g1_2*g3 - 2./9.*g3_3)*CdG_T_pd[k] + (2./9.*g1_2*g3 - 2./9.*g3_3)*CuG_T_pu[k] + 25./648.*g1_2*g3_2*Clq1_tr011_T[k] - 25./72.*g2_2*g3_2*Clq3_tr011_T[k] + (25./648.*g1_2*g3_2 - 11./24.*g3_4)*Cqd1_tr231_T[k] + (71./864.*g1_2*g3_2 + 1./32.*g2_2*g3_2 + 97./1296.*g3_4)*Cqd8_tr231_T[k] - 1./12.*g3_2*Cqd8_tr23dDx_T[k] + 25./648.*g1_2*g3_2*Cqe_tr231_T[k] + (115./972.*g1_2*g3_2 + 115./36.*g2_2*g3_2 + 623./162.*g3_4)*Cqq1_tr121_T[k] - 5./12.*g3_2*Cqq1_tr12Dd_T[k] - 5./12.*g3_2*Cqq1_tr12Uu_T[k] + (-25./324.*g1_2*g3_2 - 7./6.*g3_4)*Cqq1_tr231_T[k] + (115./324.*g1_2*g3_2 + 65./36.*g2_2*g3_2 + 623./54.*g3_4)*Cqq3_tr121_T[k] - 5./4.*g3_2*Cqq3_tr12Dd_T[k] - 5./4.*g3_2*Cqq3_tr12Uu_T[k] - 25./12.*g2_2*g3_2*Cqq3_tr231_T[k] - 1./9.*g3_2*Cqu1_tr03ux_rUx[k] + (-25./324.*g1_2*g3_2 - 11./24.*g3_4)*Cqu1_tr231_T[k] - 5./216.*g3_2*Cqu8_tr03ux_rUx[k] + (-67./864.*g1_2*g3_2 + 1./32.*g2_2*g3_2 + 97./1296.*g3_4)*Cqu8_tr231_T[k] - 1./12.*g3_2*Cqu8_tr23uUx_T[k])
    { Mat x;
      SETM(x, 7./72.*g3_2*CHq1_T[k] + 7./24.*g3_2*CHq3_T[k] + 1./4.*g3*CdG_T_pd[k] - 1./8.*g3*CuG_T_pu[k])
      slotT<1>(a, x, Dd); }
    { Mat x;
      SETM(x, -7./72.*g3_2*CHq1_T[k] + 7./24.*g3_2*CHq3_T[k] - 1./8.*g3*CdG_T_pd[k] + 1./4.*g3*CuG_T_pu[k])
      slotT<1>(a, x, Uu); }
    { Mat x;
      SETM(x, 1./18.*g1*g3_2*CdB_T[k] + 5./2.*g2*g3_2*CdW_T[k] - 1./6.*g3_2*Cdd_tr121_T_rDx[k] + 1./6.*g3_2*Cquqd1_tr01ux_T[k] - 1./72.*g3_2*Cquqd1_tr12u_T[k] + 1./48.*g3_2*Cquqd8_tr01ux_T[k] + 19./432.*g3_2*Cquqd8_tr12u_T[k])
      slot<0>(a, x, d); }
    { Mat x;
      SETM(x, 13./18.*g1*g3_2*CuB_T[k] + 5./2.*g2*g3_2*CuW_T[k] - 1./18.*g3_2*Clequ1_tr01ex_T[k] + 1./24.*g3_2*Cqu8_tr011_T_rUx[k] - 1./72.*g3_2*Cquqd1_tr03dx[k] + 1./6.*g3_2*Cquqd1_tr23dx_T[k] + 19./432.*g3_2*Cquqd8_tr03dx[k] + 1./48.*g3_2*Cquqd8_tr23dx_T[k] - 1./6.*g3_2*Cuu_tr121_T_rUx[k])
      slot<0>(a, x, u); }
    { Mat x;
      SETM(x, 1./18.*g3_2*Cledq_tr01ex_T[k] - 1./9.*g3_2*Cqd1_tr03dx[k] + 1./24.*g3_2*Cqd8_tr011_T_pd[k] - 5./216.*g3_2*Cqd8_tr03dx[k])
      slotT<1>(a, x, D); }
    outer1r(s, a);
    zero(a);
    addz1(a, 9./16.*g3_3*CG - 1./4.*g3_2*CHG, 0.);
    outer(s, a, Uu_T);
    zero(a);
    addz1(a, 9./16.*g3_3*CG - 1./4.*g3_2*CHG, 0.);
    outer(s, a, Dd_T);
    zero(a);
    addz1(a, (-7./32.*g1_2*g3_3 - 189./32.*g2_2*g3_3 + 29./48.*g3_5)*CG - 83./16.*g2_3*g3_2*CW - 1./6.*g3_3*n_CdG_01dx.r + 1./18.*g3_4*n_Cdd_031_121.r - 1./36.*g3_4*n_Cqd8_011_231.r - 1./36.*g3_4*n_Cqu8_011_231.r - 1./6.*g3_3*n_CuG_01ux.r + 1./18.*g3_4*n_Cuu_031_121.r, -1./6.*g3_3*n_CdG_01dx.i + 1./18.*g3_4*n_Cdd_031_121.i - 1./36.*g3_4*n_Cqd8_011_231.i - 1./36.*g3_4*n_Cqu8_011_231.i - 1./6.*g3_3*n_CuG_01ux.i + 1./18.*g3_4*n_Cuu_031_121.i);
    outer1(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./4.*g3_2*Cqd1_sDx_td[k] + (-13./48.*g1_2*g3_2 - 117./16.*g2_2*g3_2 + 15./16.*g3_4)*Cqq1[k] - 3./2.*g3_2*Cqq1_pDdx[k] - 3./2.*g3_2*Cqq1_pUux[k] + (-13./16.*g1_2*g3_2 + 9./16.*g2_2*g3_2 + 45./16.*g3_4)*Cqq3[k])
    SETM(m, -9./2.*g3_2*Dd[k] - 9./2.*g3_2*Uu[k])
    slotT<0>(s, Cqq3, m);
    { Ten x;
      SETT(x, (-55./384.*g1_2 - 63./128.*g2_2 - 1./3.*g3_2 + 9./32.*tr_dD + 3./32.*tr_eE + 9./32.*tr_uU)*Cqd8_sDx[k] + 3./16.*Cqd8_sDdDx[k] - 1./16.*Cqd8_sUuDx[k] + 7./16.*Cqd8_pDdx_sDx[k] + 1./32.*Cqd8_pUux_sDx[k] - 1./32.*Cquqd8_ruDd[k] - 1./32.*Cquqd8_ruUu[k])
      slot<3>(s, x, d); }
    { Ten x;
      SETT(x, -1./4.*g3_2*Cqu1_sUx[k] - 1./16.*Cqu8_sDdUx[k] + (-47./384.*g1_2 - 63./128.*g2_2 - 1./3.*g3_2 + 9./32.*tr_dD + 3./32.*tr_eE + 9./32.*tr_uU)*Cqu8_sUx[k] + 3./16.*Cqu8_sUuUx[k] + 1./32.*Cqu8_pDdx_sUx[k] + 7./16.*Cqu8_pUux_sUx[k])
      slot<3>(s, x, u); }
    { Ten x;
      SETT(x, -1./32.*Cquqd8_tdDd[k] - 1./32.*Cquqd8_tdUu[k])
      { Ten y;
        SETT(y, -13./16.*g3_2*Cquqd1[k] + (37./384.*g1_2 + 21./128.*g2_2 - 29./96.*g3_2 - 3./32.*tr_dD - 1./32.*tr_eE - 3./32.*tr_uU)*Cquqd8[k] + 5./64.*Cquqd8_sDdx[k] + 1./16.*Cquqd8_sUux[k] + 1./16.*Cquqd8_pDdx[k] + 5./64.*Cquqd8_pUux[k] - 1./32.*Cud8_pUx_sDx[k])
        slot<3>(x, y, d); }
      slot<1>(s, x, u); }
    permute<0, 3, 2, 1>(b, s);
    store(f, iCqq1, b);
}
void beta_Cqq3(double *f)
{
    const double CG = c.CG, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-13./48.*g1_2*g2_2 - 41./8.*g2_2*g3_2 + 49./24.*g2_4)*Cqq1[k] - 3./16.*Cqq1_pDdx_tDd[k] + (1./6.*g1_2*g2_2 - 35./72.*g1_2*g3_2 + 17./288.*g1_4 - g2_2*g3_2 - 581./96.*g2_4 - 71./24.*g3_4)*Cqq3[k])
    SETM(m, (199./144.*g1_2 + 33./16.*g2_2 - 5./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (43./144.*g1_2 + 33./16.*g2_2 - 5./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqq3, m);
    SETM(m, -Uu[k])
    slot<1>(b, Cqq3_pDdx, m);
    SETM(m, -1./16.*dDd[k] - 1./16.*dUu[k])
    slot<3>(b, Cquqd1_ru, m);
    SETM(m, (-37./1152.*g1_2 - 7./128.*g2_2 - 25./96.*g3_2 + 1./32.*tr_dD + 1./96.*tr_eE + 1./32.*tr_uU)*d[k] + 1./96.*dDd[k] + 1./96.*dUu[k])
    slot<3>(b, Cquqd8_ru, m);
    { Ten x;
      SETT(x, -5./16.*g2_2*Cqd1_sDx[k] + 5./96.*g2_2*Cqd8_sDx[k] - 7./96.*Cqd8_pDdx_sDx[k] - 1./96.*Cqd8_pUux_sDx[k] + 1./96.*Cquqd8_ruDd[k] + 1./96.*Cquqd8_ruUu[k])
      SETM(m, 1./8.*D[k])
      slotT<2>(x, Cdd_pDx_rd, m);
      SETM(m, (37./192.*g1_2 + 21./64.*g2_2 - 17./16.*g3_2 - 3./16.*tr_dD - 1./16.*tr_eE - 3./16.*tr_uU)*u[k] - 1./16.*uDd[k] - 1./16.*uUu[k])
      slot<1>(x, Cquqd1, m);
      { Ten y;
        SETT(y, 1./16.*Cquqd1_sUux[k] + 1./16.*Cquqd1_pDdx[k] - 1./96.*Cquqd8_sUux[k] - 1./96.*Cquqd8_pDdx[k] - 1./16.*Cud1_pUx_sDx[k] + 1./96.*Cud8_pUx_sDx[k])
        slot<1>(x, y, u); }
      slot<3>(b, x, d); }
    { Ten x;
      SETT(x, 7./16.*Cqd1_sDx_td[k] + 1./2.*Cqq1_tUu[k] + 1./2.*Cqq1_sDdx[k] + 7./8.*Cqq1_sUux[k] - 1./2.*Cqq3_sDdx[k] - 21./8.*Cqq3_sUux[k])
      SETM(m, -9./16.*Dd[k] + 1./2.*Uu[k])
      slot<3>(x, Cqq3, m);
      slotT<0>(b, x, Dd); }
    { Ten x;
      SETT(x, 1./16.*Cqd1_sDx_td[k] - 3./16.*Cqq1_tUu[k] + 1./2.*Cqq1_sUux[k] - 9./16.*Cqq3_tUu[k] - 1./2.*Cqq3_sUux[k] - 7./96.*Cqu8_sUx_tu[k])
      slotT<0>(b, x, Uu); }
    { Ten x;
      { Ten y;
        SETT(y, -5./16.*g2_2*Cqu1[k] + 1./16.*Cqu1_pDdx[k] + 7./16.*Cqu1_pUux[k] + 5./96.*g2_2*Cqu8[k] - 1./96.*Cqu8_pDdx[k] + 1./8.*Cuu_pUx_ru[k])
        setslot<3>(x, y, u); }
      slotT<2>(b, x, U); }
    SETM(a, 1./8.*CHq3[k])
    outer(b, a, UuUu);
    SETM(a, -1./16.*g2_2*CHq1[k] - 1./16.*CHq1_pDdx[k] + 1./16.*CHq1_pUux[k] + (-89./288.*g1_2 - 33./32.*g2_2 + 25./24.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHq3[k] + 5./16.*CHq3_pDdx[k] + 5./16.*CHq3_pUux[k] - 3./8.*g1*CdB_rd[k] - 3./4.*g3*CdG_rd[k] + 9./8.*g2*CdW_rd[k] + 3./4.*g2*CuW_ru[k] - 1./16.*Cledq_tr01ex_pDx[k] + 1./8.*Clq3_tr01Eex[k] + 3./8.*Cqq1_tr12Dd[k] + 3./8.*Cqq1_tr12Uu[k] - 3./8.*Cqq3_tr12Dd[k] - 3./8.*Cqq3_tr12Uu[k] + 3./4.*Cqq3_tr23Ddx[k] + 3./4.*Cqq3_tr23Uux[k] + 1./4.*Cqu1_tr03ux_T_pUx[k] + 1./3.*Cqu8_tr03ux_T_pUx[k] - 3./16.*Cquqd1_tr01ux_rd[k] - 3./32.*Cquqd1_tr03dx_T_ru[k] - 1./32.*Cquqd1_tr12u_rd[k] - 1./24.*Cquqd8_tr12u_rd[k])
    { Mat x;
      SETM(x, -3./4.*g1*CuB[k] - 3./4.*g3*CuG[k] + 3./16.*Clequ1_tr01ex[k] - 9./16.*Cquqd1_tr23dx[k] - 1./8.*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, u); }
    addz1(a, -3./8.*g2_2*CHW - 1./48.*g1*g2*CHWB - 3./8.*g2_3*CW, 0.);
    outer(b, a, Uu);
    SETM(a, 1./2.*CHq3[k])
    outer(b, a, DdUu);
    SETM(a, 1./8.*CHq3[k])
    outer(b, a, DdDd);
    SETM(a, 1./16.*g2_2*CHq1[k] - 1./16.*CHq1_pDdx[k] + 1./16.*CHq1_pUux[k] + (-173./288.*g1_2 - 33./32.*g2_2 + 25./24.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*CHq3[k] + 5./16.*CHq3_pDdx[k] + 5./16.*CHq3_pUux[k] - 3./4.*g3*CdG_rd[k] + 3./4.*g2*CdW_rd[k] - 3./16.*Cledq_tr01ex_pDx[k] + 1./16.*Clequ1_tr01ex_ru[k] + 1./8.*Clq3_tr01Eex[k] + 1./4.*Cqd1_tr03dx_T_pDx[k] + 1./3.*Cqd8_tr03dx_T_pDx[k] + 3./8.*Cqq1_tr12Dd[k] + 3./8.*Cqq1_tr12Uu[k] - 3./8.*Cqq3_tr12Dd[k] - 3./8.*Cqq3_tr12Uu[k] + 3./4.*Cqq3_tr23Ddx[k] + 3./4.*Cqq3_tr23Uux[k] - 9./16.*Cquqd1_tr01ux_rd[k] - 3./32.*Cquqd1_tr12u_rd[k] - 3./16.*Cquqd1_tr23dx_ru[k] - 1./8.*Cquqd8_tr12u_rd[k])
    { Mat x;
      SETM(x, -3./8.*g1*CuB[k] - 3./4.*g3*CuG[k] + 9./8.*g2*CuW[k] - 1./32.*Cquqd1_tr03dx_T[k] - 1./24.*Cquqd8_tr03dx_T[k])
      slot<1>(a, x, u); }
    addz1(a, -3./8.*g2_2*CHW - 5./48.*g1*g2*CHWB - 3./8.*g2_3*CW, 0.);
    outer(b, a, Dd);
    SETM(a, -91./1296.*g1_2*g2_2*CHq1[k] + 29./144.*g2_2*CHq1_pDdx[k] - 29./144.*g2_2*CHq1_pUux[k] + (103./432.*g1_2*g2_2 + 5./72.*g2_2*g3_2 - 1./4.*g2_2*tr_dD - 1./12.*g2_2*tr_eE - 1./4.*g2_2*tr_uU + 19./72.*g2_4)*CHq3[k] - 11./48.*g2_2*CHq3_pDdx[k] - 11./48.*g2_2*CHq3_pUux[k] - 5./72.*g1*g2_2*CdB_rd[k] + 1./9.*g2_2*g3*CdG_rd[k] + (-2./9.*g1_2*g2 + 5./6.*g2*g3_2 - 1./8.*g2_3)*CdW_rd[k] + 7./72.*g1*g2_2*CuB_ru[k] + 1./9.*g2_2*g3*CuG_ru[k] - 1./36.*g2_2*Cledq_tr01ex_pDx[k] - 1./12.*g2_2*Clequ3_tr01ex_ru[k] + (25./648.*g1_2*g2_2 - 1./24.*g2_4)*Clq1_tr011[k] + (-23./216.*g1_2*g2_2 - 1./36.*g2_2*g3_2 + 95./72.*g2_4)*Clq3_tr011[k] - 1./6.*g2_2*Clq3_tr01Eex[k] + 1./18.*g2_2*Cqd1_tr03dx_T_pDx[k] + 25./648.*g1_2*g2_2*Cqd1_tr231[k] - 11./216.*g2_2*Cqd8_tr03dx_T_pDx[k] - 173./1296.*g2_2*g3_2*Cqd8_tr231[k] + 25./648.*g1_2*g2_2*Cqe_tr231[k] + (115./972.*g1_2*g2_2 - 79./162.*g2_2*g3_2 + 79./36.*g2_4)*Cqq1_tr121[k] - 1./3.*g2_2*Cqq1_tr12Dd[k] - 1./3.*g2_2*Cqq1_tr12Uu[k] + (-25./324.*g1_2*g2_2 - 1./4.*g2_4)*Cqq1_tr231[k] + (-11./324.*g1_2*g2_2 - 61./54.*g2_2*g3_2 - 121./36.*g2_4)*Cqq3_tr121[k] + 1./3.*g2_2*Cqq3_tr12Dd[k] + 1./3.*g2_2*Cqq3_tr12Uu[k] + (7./12.*g1_2*g2_2 + 17./6.*g2_2*g3_2 + 95./12.*g2_4)*Cqq3_tr231[k] - g2_2*Cqq3_tr23Ddx[k] - g2_2*Cqq3_tr23Uux[k] + 1./18.*g2_2*Cqu1_tr03ux_T_pUx[k] - 25./324.*g1_2*g2_2*Cqu1_tr231[k] - 11./216.*g2_2*Cqu8_tr03ux_T_pUx[k] - 173./1296.*g2_2*g3_2*Cqu8_tr231[k] - 1./12.*g2_2*Cquqd1_tr01ux_rd[k] + 7./144.*g2_2*Cquqd1_tr03dx_T_ru[k] + 7./144.*g2_2*Cquqd1_tr12u_rd[k] - 1./12.*g2_2*Cquqd1_tr23dx_ru[k] - 1./48.*g2_2*Cquqd8_tr01ux_rd[k] + 1./432.*g2_2*Cquqd8_tr12u_rd[k])
    SETM(m, 1./4.*g2*d[k])
    slot<1>(a, CdW_pUux, m);
    { Mat x;
      SETM(x, (4./9.*g1_2*g2 + 5./6.*g2*g3_2 - 1./8.*g2_3)*CuW[k] + 1./4.*g2*CuW_pDdx[k] + 1./36.*g2_2*Clequ1_tr01ex[k] + 1./432.*g2_2*Cquqd8_tr03dx_T[k] - 1./48.*g2_2*Cquqd8_tr23dx[k])
      slot<1>(a, x, u); }
    addz1(a, -97./48.*g2_2*g3_3*CG + 1./12.*g2_4*CHW + 1./24.*g1*g2_3*CHWB + (-7./48.*g1_2*g2_3 + 7./8.*g2_3*g3_2 + 5./6.*g2_5)*CW - 1./4.*g2_3*n_CdW_01dx.r - 1./12.*g2_3*n_CeW_01ex.r + 1./18.*g2_4*n_Cll_031_121.r + 1./6.*g2_4*n_Cqq1_031_121.r - 1./6.*g2_4*n_Cqq3_031_121.r - 1./4.*g2_3*n_CuW_01ux.r, -1./4.*g2_3*n_CdW_01dx.i - 1./12.*g2_3*n_CeW_01ex.i + 1./18.*g2_4*n_Cll_031_121.i + 1./6.*g2_4*n_Cqq1_031_121.i - 1./6.*g2_4*n_Cqq3_031_121.i - 1./4.*g2_3*n_CuW_01ux.i);
    outer1(b, a);
    zero(s);
    SETM(a, -7./16.*g3_2*CHq1_T[k] - 7./16.*g3_2*CHq3_T[k] + 3./4.*g3*CdG_T_pd[k])
    outer(s, Uu, a);
    SETM(a, 7./16.*g3_2*CHq1_T[k] - 7./16.*g3_2*CHq3_T[k] + 3./4.*g3*CuG_T_pu[k])
    outer(s, Dd, a);
    SETM(a, -91./1296.*g1_2*g3_2*CHq1_T[k] - 31./144.*g2_2*g3_2*CHq3_T[k] + (-1./9.*g1_2*g3 - 2./9.*g3_3)*CdG_T_pd[k] + 25./648.*g1_2*g3_2*Clq1_tr011_T[k] - 37./72.*g2_2*g3_2*Clq3_tr011_T[k] + (25./648.*g1_2*g3_2 - 11./24.*g3_4)*Cqd1_tr231_T[k] + (71./864.*g1_2*g3_2 - 1./96.*g2_2*g3_2 + 97./1296.*g3_4)*Cqd8_tr231_T[k] - 1./12.*g3_2*Cqd8_tr23dDx_T[k] + 25./648.*g1_2*g3_2*Cqe_tr231_T[k] + (115./972.*g1_2*g3_2 - 77./36.*g2_2*g3_2 + 623./162.*g3_4)*Cqq1_tr121_T[k] - 5./12.*g3_2*Cqq1_tr12Dd_T[k] - 5./12.*g3_2*Cqq1_tr12Uu_T[k] + (-25./324.*g1_2*g3_2 - 7./6.*g3_4)*Cqq1_tr231_T[k] + (115./324.*g1_2*g3_2 + 89./36.*g2_2*g3_2 + 623./54.*g3_4)*Cqq3_tr121_T[k] - 5./4.*g3_2*Cqq3_tr12Dd_T[k] - 5./4.*g3_2*Cqq3_tr12Uu_T[k] - 37./12.*g2_2*g3_2*Cqq3_tr231_T[k] - 1./9.*g3_2*Cqu1_tr03ux_rUx[k] + (-25./324.*g1_2*g3_2 - 11./24.*g3_4)*Cqu1_tr231_T[k] - 5./216.*g3_2*Cqu8_tr03ux_rUx[k] + (-67./864.*g1_2*g3_2 - 1./96.*g2_2*g3_2 + 97./1296.*g3_4)*Cqu8_tr231_T[k] - 1./12.*g3_2*Cqu8_tr23uUx_T[k])
    SETM(m, 7./72.*g3_2*Dd[k] - 7./72.*g3_2*Uu[k])
    slotT<1>(a, CHq1_T, m);
    SETM(m, 7./24.*g3_2*Dd[k] + 7./24.*g3_2*Uu[k])
    slotT<1>(a, CHq3_T, m);
    { Mat x;
      SETM(x, 1./18.*g1*g3_2*CdB_T[k] - 1./2.*g2*g3_2*CdW_T[k] - 1./6.*g3_2*Cdd_tr121_T_rDx[k] + 1./6.*g3_2*Cquqd1_tr01ux_T[k] - 1./72.*g3_2*Cquqd1_tr12u_T[k] + 1./48.*g3_2*Cquqd8_tr01ux_T[k] + 19./432.*g3_2*Cquqd8_tr12u_T[k])
      SETM(m, 1./4.*g3*Dd[k] - 1./8.*g3*Uu[k])
      slotT<1>(x, CdG_T, m);
      slot<0>(a, x, d); }
    { Mat x;
      SETM(x, 13./18.*g1*g3_2*CuB_T[k] + (2./9.*g1_2*g3 - 2./9.*g3_3)*CuG_T[k] - 1./2.*g2*g3_2*CuW_T[k] - 1./18.*g3_2*Clequ1_tr01ex_T[k] + 1./24.*g3_2*Cqu8_tr011_T_rUx[k] - 1./72.*g3_2*Cquqd1_tr03dx[k] + 1./6.*g3_2*Cquqd1_tr23dx_T[k] + 19./432.*g3_2*Cquqd8_tr03dx[k] + 1./48.*g3_2*Cquqd8_tr23dx_T[k] - 1./6.*g3_2*Cuu_tr121_T_rUx[k])
      SETM(m, -1./8.*g3*Dd[k] + 1./4.*g3*Uu[k])
      slotT<1>(x, CuG_T, m);
      slot<0>(a, x, u); }
    { Mat x;
      SETM(x, 1./18.*g3_2*Cledq_tr01ex_T[k] - 1./9.*g3_2*Cqd1_tr03dx[k] + 1./24.*g3_2*Cqd8_tr011_T_pd[k] - 5./216.*g3_2*Cqd8_tr03dx[k])
      slotT<1>(a, x, D); }
    outer1r(s, a);
    zero(a);
    addz1(a, 9./16.*g3_3*CG - 1./4.*g3_2*CHG, 0.);
    outer(s, a, Uu_T);
    zero(a);
    addz1(a, 9./16.*g3_3*CG - 1./4.*g3_2*CHG, 0.);
    outer(s, a, Dd_T);
    zero(a);
    addz1(a, (-7./32.*g1_2*g3_3 + 63./32.*g2_2*g3_3 + 29./48.*g3_5)*CG + 1./16.*g2_3*g3_2*CW - 1./6.*g3_3*n_CdG_01dx.r + 1./18.*g3_4*n_Cdd_031_121.r - 1./36.*g3_4*n_Cqd8_011_231.r - 1./36.*g3_4*n_Cqu8_011_231.r - 1./6.*g3_3*n_CuG_01ux.r + 1./18.*g3_4*n_Cuu_031_121.r, -1./6.*g3_3*n_CdG_01dx.i + 1./18.*g3_4*n_Cdd_031_121.i - 1./36.*g3_4*n_Cqd8_011_231.i - 1./36.*g3_4*n_Cqu8_011_231.i - 1./6.*g3_3*n_CuG_01ux.i + 1./18.*g3_4*n_Cuu_031_121.i);
    outer1(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, (-13./48.*g1_2*g3_2 - 33./16.*g2_2*g3_2 + 15./16.*g3_4)*Cqq1[k] - 3./2.*g3_2*Cqq1_pDdx[k] - 3./2.*g3_2*Cqq1_pUux[k] + (13./48.*g1_2*g3_2 - 87./16.*g2_2*g3_2 - 15./16.*g3_4)*Cqq3[k] - 1./4.*g3_2*Cqu1_sUx_tu[k] + (-47./384.*g1_2 - 23./128.*g2_2 - 1./3.*g3_2 + 9./32.*tr_dD + 3./32.*tr_eE + 9./32.*tr_uU)*Cqu8_sUx_tu[k])
    SETM(m, 3./2.*g3_2*Dd[k] + 3./2.*g3_2*Uu[k])
    slotT<0>(s, Cqq3, m);
    SETM(m, (-37./384.*g1_2 - 21./128.*g2_2 + 29./96.*g3_2 + 3./32.*tr_dD + 1./32.*tr_eE + 3./32.*tr_uU)*d[k] + 1./32.*dDd[k] + 1./32.*dUu[k])
    slot<3>(s, Cquqd8_ru, m);
    { Ten x;
      SETT(x, -1./4.*g3_2*Cqd1_sDx[k] + (-55./384.*g1_2 - 23./128.*g2_2 - 1./3.*g3_2 + 9./32.*tr_dD + 3./32.*tr_eE + 9./32.*tr_uU)*Cqd8_sDx[k] + 3./16.*Cqd8_sDdDx[k] - 1./16.*Cqd8_sUuDx[k] - 1./32.*Cqd8_pUux_sDx[k] + 1./32.*Cquqd8_ruDd[k] + 1./32.*Cquqd8_ruUu[k])
      { Ten y;
        SETT(y, 13./16.*g3_2*Cquqd1[k] + 5./64.*Cquqd8_sDdx[k] + 5./64.*Cquqd8_pUux[k] + 1./32.*Cud8_pUx_sDx[k])
        slot<1>(x, y, u); }
      slot<3>(s, x, d); }
    { Ten x;
      SETT(x, -1./16.*Cqu8_sDdUx[k] + 3./16.*Cqu8_sUuUx[k] - 1./32.*Cqu8_pDdx_sUx[k])
      slot<3>(s, x, u); }
    permute<0, 3, 2, 1>(b, s);
    store(f, iCqq3, b);
}
void beta_Clq1(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 1./2.*Ced_pEx_re_sDx_td[k] + (9./4.*g1_2*g2_2 + 2.*g1_2*g3_2 - 31./144.*g1_4 - 63./16.*g2_4)*Clq1[k] + (-9./8.*g1_2*g2_2 - 18.*g2_2*g3_2 + 49./4.*g2_4)*Clq3[k])
    SETM(m, (-109./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*D[k] + 3./2.*DdD[k] - 1./2.*UuD[k])
    slotT<2>(b, Cld_td, m);
    SETM(m, (23./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Clq1, m);
    SETM(m, (7./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (427./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<2>(b, Clq1, m);
    SETM(m, -5./4.*Ee[k])
    slot<1>(b, Clq1_pEex, m);
    SETM(m, -3./8.*Dd[k] + 3./2.*Uu[k])
    slot<3>(b, Clq3_pEex, m);
    { Ten x;
      SETT(x, 5./8.*Cld_sDx_td[k] - 1./8.*Clq1_tDd[k] - 1./2.*Clq1_tUu[k] - 1./4.*Clu_sUx_tu[k])
      { Ten y;
        SETT(y, -5./8.*Cledq_sDx[k] - 5./8.*Clequ1_tu[k] + 2.*Clequ3_tu[k])
        slot<1>(x, y, e); }
      slotT<0>(b, x, Ee); }
    { Ten x;
      SETM(m, (-5./288.*g1_2 + 9./32.*g2_2 - 4./3.*g3_2 - 3./8.*tr_dD - 1./8.*tr_eE - 3./8.*tr_uU)*D[k] - 1./8.*DdD[k] - 1./8.*UuD[k])
      setslotT<2>(x, Cledq, m);
      SETM(m, -5./8.*Dd[k] + 1./8.*Uu[k])
      slot<3>(x, Cledq_sDx, m);
      SETM(m, (79./72.*g1_2 + 3./4.*g2_2 - 4./3.*g3_2 - 3./8.*tr_dD - 1./8.*tr_eE - 3./8.*tr_uU)*u[k] - 1./8.*uDd[k] - 1./8.*uUu[k])
      slot<3>(x, Clequ1, m);
      SETM(m, 1./8.*Dd[k] - 5./8.*Uu[k])
      slotT<2>(x, Clequ1_tu, m);
      SETM(m, (-161./18.*g1_2 - 3./2.*g2_2 + 20./3.*g3_2 + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*u[k] + uDd[k] + 2.*uUu[k])
      slot<3>(x, Clequ3, m);
      SETM(m, -3./2.*Dd[k] + 2.*Uu[k])
      slotT<2>(x, Clequ3_tu, m);
      slot<1>(b, x, e); }
    { Ten x;
      SETT(x, -1./8.*Cledq_sDx[k] - 1./8.*Clequ1_tu[k] + 2.*Clequ3_tu[k])
      slot<1>(b, x, eEe); }
    { Ten x;
      SETT(x, -5./4.*Clq1_tDd[k] + Clq1_tUu[k] + Clq1_pEex[k] + 3.*Clq3_pEex[k])
      slotT<2>(b, x, Dd); }
    { Ten x;
      SETT(x, -5./4.*Clq1_tUu[k] - Clq1_pEex[k] + 3.*Clq3_pEex[k])
      slotT<2>(b, x, Uu); }
    { Ten x;
      SETM(m, -1./2.*DdU[k] + (-133./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*U[k] + 3./2.*UuU[k])
      setslotT<2>(x, Clu, m);
      slot<3>(b, x, u); }
    SETM(a, 3./2.*CHq1[k])
    outer(b, EeEe, a);
    SETM(a, (-47./48.*g1_2 - 33./16.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHq1[k] - 1./8.*CHq1_pDdx[k] - 1./8.*CHq1_pUux[k] + 3./8.*g2_2*CHq3[k] - 3./8.*CHq3_pDdx[k] + 3./8.*CHq3_pUux[k] + 2.*g1*CdB_rd[k] - 2.*g3*CdG_rd[k] - 9./2.*g2*CdW_rd[k] - 13./8.*g1*CuB_ru[k] + 2.*g3*CuG_ru[k] - 21./8.*g2*CuW_ru[k] - 1./8.*Cledq_tr01ex_pDx[k] - 1./8.*Clequ1_tr01ex_ru[k] + 1./4.*Clq1_tr01Eex[k] - 3./4.*Cqd1_tr23dDx[k] - 1./4.*Cqe_tr23eEx[k] + 3./4.*Cqq1_tr12Dd[k] - 3./4.*Cqq1_tr12Uu[k] + 3./2.*Cqq1_tr23Ddx[k] - 3./2.*Cqq1_tr23Uux[k] + 9./4.*Cqq3_tr12Dd[k] - 9./4.*Cqq3_tr12Uu[k] + 3./4.*Cqu1_tr23uUx[k] - 3./8.*Cquqd1_tr01ux_rd[k] + 1./16.*Cquqd1_tr03dx_T_ru[k] - 1./16.*Cquqd1_tr12u_rd[k] + 3./8.*Cquqd1_tr23dx_ru[k] + 1./12.*Cquqd8_tr03dx_T_ru[k] - 1./12.*Cquqd8_tr12u_rd[k])
    outer(b, Ee, a);
    SETM(a, (-3./2.*g1_2*g2_2 + 1./2.*g1_2*tr_dD + 1./6.*g1_2*tr_eE + 1./2.*g1_2*tr_uU - 1061./1944.*g1_4)*CHq1[k] - 59./216.*g1_2*CHq1_pDdx[k] - 31./216.*g1_2*CHq1_pUux[k] + (23./108.*g1_2*g2_2 - 5./8.*g2_4)*CHq3[k] - 59./72.*g1_2*CHq3_pDdx[k] + 31./72.*g1_2*CHq3_pUux[k] + (-8./3.*g1*g3_2 - 109./108.*g1_3)*CdB_rd[k] + 34./27.*g1_2*g3*CdG_rd[k] + 7./12.*g1_2*g2*CdW_rd[k] + (-8./3.*g1*g3_2 + 77./108.*g1_3)*CuB_ru[k] + 7./54.*g1_2*Cledq_tr01ex_pDx[k] + (3./4.*g1_2*g2_2 + 469./486.*g1_4 + 9./4.*g2_4)*Clq1_tr011[k] - 2./3.*g1_2*Clq1_tr01Eex[k] + (7./108.*g1_2*g2_2 + 1./4.*g2_4)*Clq3_tr011[k] - 7./27.*g1_2*Cqd1_tr03dx_T_pDx[k] + (4./3.*g1_2*g3_2 - 241./972.*g1_4)*Cqd1_tr231[k] - 1./2.*g1_2*Cqd1_tr23dDx[k] - 85./324.*g1_2*Cqd8_tr03dx_T_pDx[k] - 164./243.*g1_2*g3_2*Cqd8_tr231[k] - 1./36.*g1_2*Cqd8_tr23dDx[k] + 47./972.*g1_4*Cqe_tr231[k] - 5./6.*g1_2*Cqe_tr23eEx[k] + (29./54.*g1_2*g2_2 - 11./243.*g1_2*g3_2 + 245./1458.*g1_4 + 4.*g2_4)*Cqq1_tr121[k] + 1./9.*g1_2*Cqq1_tr12Dd[k] + 4./9.*g1_2*Cqq1_tr12Uu[k] + (-3./2.*g1_2*g2_2 - 2.*g1_2*g3_2 + 143./243.*g1_4 + 27./2.*g2_4)*Cqq1_tr231[k] + 2.*g1_2*Cqq1_tr23Uux[k] + (-83./54.*g1_2*g2_2 - 11./81.*g1_2*g3_2 + 245./486.*g1_4 + 5.*g2_4)*Cqq3_tr121[k] + 1./3.*g1_2*Cqq3_tr12Dd[k] + 4./3.*g1_2*Cqq3_tr12Uu[k] + (43./18.*g1_2*g2_2 + 3./2.*g2_4)*Cqq3_tr231[k] + 11./27.*g1_2*Cqu1_tr03ux_T_pUx[k] + (-8./3.*g1_2*g3_2 - 947./486.*g1_4)*Cqu1_tr231[k] + 3./2.*g1_2*Cqu1_tr23uUx[k] - 1./36.*g1_2*Cqu8_tr011_pUx_ru[k] + 203./324.*g1_2*Cqu8_tr03ux_T_pUx[k] + 430./243.*g1_2*g3_2*Cqu8_tr231[k] - 1./36.*g1_2*Cqu8_tr23uUx[k] - 7./216.*g1_2*Cquqd1_tr03dx_T_ru[k] + 4./9.*g1_2*Cuu_tr121_pUx_ru[k])
    { Mat x;
      SETM(x, -g1*CdB_pDdx[k] + 1./2.*g1*CdB_pUux[k] - 2./9.*g1_2*Cdd_tr121_pDx[k] - 1./36.*g1_2*Cqd8_tr011_pDx[k] + 7./18.*g1_2*Cquqd1_tr01ux[k] + 11./216.*g1_2*Cquqd1_tr12u[k] - 1./72.*g1_2*Cquqd8_tr01ux[k] + 17./648.*g1_2*Cquqd8_tr12u[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, 1./2.*g1*CuB_pDdx[k] - g1*CuB_pUux[k] - 74./27.*g1_2*g3*CuG[k] - 11./12.*g1_2*g2*CuW[k] + 11./54.*g1_2*Clequ1_tr01ex[k] - 3./2.*g1_2*Clequ3_tr01ex[k] - 11./18.*g1_2*Cquqd1_tr23dx[k] - 55./648.*g1_2*Cquqd8_tr03dx_T[k] - 1./72.*g1_2*Cquqd8_tr23dx[k])
      slot<1>(a, x, u); }
    outer1r(b, a);
    SETM(a, -3./2.*CHl1[k])
    outer(b, a, UuUu);
    SETM(a, (289./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHl1[k] + 1./8.*CHl1_pEex[k] + 3./8.*g2_2*CHl3[k] + 3./8.*CHl3_pEex[k] - 1./24.*g1*CeB_re[k] - 21./8.*g2*CeW_re[k] + 3./4.*Cld_tr23dDx[k] + 1./4.*Cle_tr23eEx[k] + 3./8.*Cledq_tr23Dx_re[k] - 3./8.*Clequ1_tr23ux_re[k] - 3./4.*Cll_tr12Ee[k] - 1./2.*Cll_tr23Eex[k] - 3./4.*Clq1_tr23Ddx[k] + 3./4.*Clq1_tr23Uux[k] - 3./4.*Clu_tr23uUx[k])
    addz1(a, -1./12.*g1_2*CHB - 9./8.*g1*g2*CHWB, 0.);
    outer(b, a, Uu);
    SETM(a, 3./2.*CHl1[k])
    outer(b, a, DdDd);
    SETM(a, (-85./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHl1[k] - 1./8.*CHl1_pEex[k] + 3./8.*g2_2*CHl3[k] - 3./8.*CHl3_pEex[k] + g1*CeB_re[k] - 9./2.*g2*CeW_re[k] - 3./4.*Cld_tr23dDx[k] - 1./4.*Cle_tr23eEx[k] - 3./8.*Cledq_tr23Dx_re[k] + 3./8.*Clequ1_tr23ux_re[k] + 3./4.*Cll_tr12Ee[k] + 1./2.*Cll_tr23Eex[k] + 3./4.*Clq1_tr23Ddx[k] - 3./4.*Clq1_tr23Uux[k] + 3./4.*Clu_tr23uUx[k])
    addz1(a, 5./12.*g1_2*CHB + 9./8.*g1*g2*CHWB, 0.);
    outer(b, a, Dd);
    SETM(a, (1./2.*g1_2*g2_2 - 1./6.*g1_2*tr_dD - 1./18.*g1_2*tr_eE - 1./6.*g1_2*tr_uU + 77./648.*g1_4)*CHl1[k] + 1./216.*g1_2*CHl1_pEex[k] + (7./36.*g1_2*g2_2 - 1./18.*g1_2*tr_eE - 5./8.*g2_4)*CHl3[k] + 17./72.*g1_2*CHl3_pEex[k] + 11./12.*g1_3*CeB_re[k] - 5./12.*g1_2*g2*CeW_re[k] + (-4./9.*g1_2*g3_2 + 73./324.*g1_4 - 4.*g3_4)*Cld_tr231[k] + 1./6.*g1_2*Cld_tr23dDx[k] + 5./27.*g1_2*Cle_tr03ex_T_pEx[k] + 73./324.*g1_4*Cle_tr231[k] + 5./18.*g1_2*Cle_tr23eEx[k] - 5./18.*g1_2*Cledq_tr23Dx_re[k] + 5./18.*g1_2*Clequ1_tr23ux_re[k] + (-1./6.*g1_2*g2_2 + 53./162.*g1_4 + 4.*g2_4)*Cll_tr121[k] + 1./3.*g1_2*Cll_tr12Ee[k] + (-1./6.*g1_2*g2_2 + 23./81.*g1_4 + 9./2.*g2_4)*Cll_tr231[k] + 4./9.*g1_2*Cll_tr23Eex[k] + (1./4.*g1_2*g2_2 + 4./9.*g1_2*g3_2 - 11./162.*g1_4 + 27./4.*g2_4 + 8.*g3_4)*Clq1_tr231[k] - 1./3.*g1_2*Clq1_tr23Uux[k] + (3./4.*g1_2*g2_2 + 3./4.*g2_4)*Clq3_tr231[k] + (8./9.*g1_2*g3_2 + 107./162.*g1_4 - 4.*g3_4)*Clu_tr231[k] - 1./2.*g1_2*Clu_tr23uUx[k])
    { Mat x;
      SETM(x, 1./3.*g1*CeB_pEex[k] + 2./9.*g1_2*Cee_tr231_pEx[k] - 19./18.*g1_2*Clequ3_tr23ux[k])
      slot<1>(a, x, e); }
    addz1(a, 20./9.*g1_2*g3_3*CG - 1./9.*g1_4*CHB - 1./6.*g1_3*g2*CHWB + (5./3.*g1_2*g2_3 + 45./4.*g2_5)*CW + 1./54.*g1_2*g2_2*n_CHl3_011.r - 1./9.*g1_3*n_CdB_01dx.r - 4./81.*g1_4*n_Cdd_031_121.r - 1./3.*g1_3*n_CeB_01ex.r - 4./27.*g1_4*n_Cee_011_231.r + (1./27.*g1_2*g2_2 - 2./27.*g1_4)*n_Cll_031_121.r + 1./9.*g1_2*g2_2*n_Clq3_011_231.r + 1./54.*g1_2*g3_2*n_Cqd8_011_231.r + (2./27.*g1_2*g3_2 - 2./81.*g1_4)*n_Cqq1_031_121.r + (2./9.*g1_2*g3_2 - 2./27.*g1_4)*n_Cqq3_031_121.r + 1./54.*g1_2*g3_2*n_Cqu8_011_231.r + 5./9.*g1_3*n_CuB_01ux.r - 16./81.*g1_4*n_Cuu_031_121.r, 1./54.*g1_2*g2_2*n_CHl3_011.i - 1./9.*g1_3*n_CdB_01dx.i - 4./81.*g1_4*n_Cdd_031_121.i - 1./3.*g1_3*n_CeB_01ex.i - 4./27.*g1_4*n_Cee_011_231.i + (1./27.*g1_2*g2_2 - 2./27.*g1_4)*n_Cll_031_121.i + 1./9.*g1_2*g2_2*n_Clq3_011_231.i + 1./54.*g1_2*g3_2*n_Cqd8_011_231.i + (2./27.*g1_2*g3_2 - 2./81.*g1_4)*n_Cqq1_031_121.i + (2./9.*g1_2*g3_2 - 2./27.*g1_4)*n_Cqq3_031_121.i + 1./54.*g1_2*g3_2*n_Cqu8_011_231.i + 5./9.*g1_3*n_CuB_01ux.i - 16./81.*g1_4*n_Cuu_031_121.i);
    addz(a, 1./12.*g1_2*CHB - 3./8.*g1*g2*CHWB - 1./18.*g1_2*n_CHl3_011.r, -1./18.*g1_2*n_CHl3_011.i, Ee);
    outer1(b, a);
    SETM(m, (-5./16.*g1_2 - 33./16.*g2_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*E[k] + 3./2.*EeE[k])
    setslotT<2>(s, Cqe_te, m);
    SETM(m, 5./8.*Dd[k] - 1./4.*Uu[k])
    slotT<0>(s, Cqe_sEx_te, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iClq1, b);
}
void beta_Clq3(double *f)
{
    const double CG = c.CG, CHW = c.CHW, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g2_5 = c.g2_5, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 1./2.*Ced_pEx_re_sDx_td[k] - 5./8.*g2_2*Cld_sDx_td[k] + (-3./8.*g1_2*g2_2 - 6.*g2_2*g3_2 + 49./12.*g2_4)*Clq1[k] + (-g1_2*g2_2 + 2.*g1_2*g3_2 - 31./144.*g1_4 - 581./48.*g2_4)*Clq3[k] - 5./8.*g2_2*Clu_sUx_tu[k])
    SETM(m, (23./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Clq3, m);
    SETM(m, (7./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (427./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<2>(b, Clq3, m);
    { Ten x;
      SETT(x, 5./8.*Cld_sDx_td[k] - 1./8.*Clq1_tDd[k] + 1./2.*Clq1_tUu[k] + 1./4.*Clu_sUx_tu[k])
      SETM(m, Dd[k] + Uu[k])
      slotT<2>(x, Clq1, m);
      SETM(m, -Dd[k] - 3.*Uu[k])
      slotT<2>(x, Clq3, m);
      SETM(m, -3./8.*Dd[k] + 1./2.*Uu[k])
      slot<3>(x, Clq3, m);
      slotT<0>(b, x, Ee); }
    { Ten x;
      SETM(m, (-5./288.*g1_2 + 17./32.*g2_2 - 4./3.*g3_2 - 3./8.*tr_dD - 1./8.*tr_eE - 3./8.*tr_uU)*D[k] - 1./8.*DdD[k] - 1./8.*UuD[k])
      setslotT<2>(x, Cledq, m);
      SETM(m, (-79./72.*g1_2 - 3./4.*g2_2 + 4./3.*g3_2 + 3./8.*tr_dD + 1./8.*tr_eE + 3./8.*tr_uU)*u[k] + 1./8.*uDd[k] + 1./8.*uUu[k])
      slot<3>(x, Clequ1, m);
      SETM(m, (161./18.*g1_2 + 3./2.*g2_2 - 20./3.*g3_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*u[k] - uDd[k] - 2.*uUu[k])
      slot<3>(x, Clequ3, m);
      { Ten y;
        SETT(y, 1./8.*Clequ1_tu[k] - 3./2.*Clequ3_tu[k])
        slotT<2>(x, y, Dd); }
      slot<1>(b, x, e); }
    { Ten x;
      SETM(m, -1./8.*e[k])
      setslot<1>(x, Cledq_sDx, m);
      SETM(m, -Dd[k])
      slotT<2>(x, Clq3, m);
      slot<3>(b, x, Uu); }
    { Ten x;
      SETT(x, -1./8.*Cledq_sDx[k] + 1./8.*Clequ1_tu[k] - 2.*Clequ3_tu[k])
      slot<1>(b, x, eEe); }
    SETM(a, 1./4.*CHq3[k])
    outer(b, EeEe, a);
    SETM(a, 1./8.*g2_2*CHq1[k] + (-47./48.*g1_2 - 33./16.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHq3[k] + 5./8.*CHq3_pDdx[k] + 5./8.*CHq3_pUux[k] + 2.*g1*CdB_rd[k] - 2.*g3*CdG_rd[k] + 3./2.*g2*CdW_rd[k] + 13./8.*g1*CuB_ru[k] - 2.*g3*CuG_ru[k] + 21./8.*g2*CuW_ru[k] - 1./8.*Cledq_tr01ex_pDx[k] + 1./8.*Clequ1_tr01ex_ru[k] + 1./4.*Clq3_tr01Eex[k] + 3./4.*Cqq1_tr12Dd[k] + 3./4.*Cqq1_tr12Uu[k] - 3./4.*Cqq3_tr12Dd[k] - 3./4.*Cqq3_tr12Uu[k] + 3./2.*Cqq3_tr23Ddx[k] + 3./2.*Cqq3_tr23Uux[k] - 3./8.*Cquqd1_tr01ux_rd[k] - 1./16.*Cquqd1_tr03dx_T_ru[k] - 1./16.*Cquqd1_tr12u_rd[k] - 3./8.*Cquqd1_tr23dx_ru[k] - 1./12.*Cquqd8_tr03dx_T_ru[k] - 1./12.*Cquqd8_tr12u_rd[k])
    SETM(m, -1./8.*Dd[k] + 1./8.*Uu[k])
    slotT<0>(a, CHq1, m);
    outer(b, Ee, a);
    SETM(a, 89./648.*g1_2*g2_2*CHq1[k] + 29./72.*g2_2*CHq1_pDdx[k] - 29./72.*g2_2*CHq1_pUux[k] + (41./72.*g1_2*g2_2 - 1./2.*g2_2*tr_dD - 1./6.*g2_2*tr_eE - 1./2.*g2_2*tr_uU + 19./36.*g2_4)*CHq3[k] - 11./24.*g2_2*CHq3_pDdx[k] - 11./24.*g2_2*CHq3_pUux[k] - 5./36.*g1*g2_2*CdB_rd[k] + 2./9.*g2_2*g3*CdG_rd[k] + (8./9.*g1_2*g2 + 8./3.*g2*g3_2 - 1./4.*g2_3)*CdW_rd[k] + 7./36.*g1*g2_2*CuB_ru[k] + (-16./9.*g1_2*g2 + 8./3.*g2*g3_2 - 1./4.*g2_3)*CuW_ru[k] - 1./18.*g2_2*Cledq_tr01ex_pDx[k] - 1./6.*g2_2*Clequ3_tr01ex_ru[k] + (61./324.*g1_2*g2_2 - 1./12.*g2_4)*Clq1_tr011[k] + (7./4.*g1_2*g2_2 + 95./36.*g2_4)*Clq3_tr011[k] - 1./3.*g2_2*Clq3_tr01Eex[k] + 1./9.*g2_2*Cqd1_tr03dx_T_pDx[k] + 61./324.*g1_2*g2_2*Cqd1_tr231[k] - 11./108.*g2_2*Cqd8_tr03dx_T_pDx[k] - 41./162.*g2_2*g3_2*Cqd8_tr231[k] + 61./324.*g1_2*g2_2*Cqe_tr231[k] + (-461./486.*g1_2*g2_2 + 65./81.*g2_2*g3_2 + 79./18.*g2_4)*Cqq1_tr121[k] - 2./3.*g2_2*Cqq1_tr12Dd[k] - 2./3.*g2_2*Cqq1_tr12Uu[k] + (-61./162.*g1_2*g2_2 - 1./2.*g2_4)*Cqq1_tr231[k] + (13./162.*g1_2*g2_2 - 67./27.*g2_2*g3_2 - 121./18.*g2_4)*Cqq3_tr121[k] + 2./3.*g2_2*Cqq3_tr12Dd[k] + 2./3.*g2_2*Cqq3_tr12Uu[k] + (-55./18.*g1_2*g2_2 + 6.*g2_2*g3_2 + 95./6.*g2_4)*Cqq3_tr231[k] - 2.*g2_2*Cqq3_tr23Ddx[k] - 2.*g2_2*Cqq3_tr23Uux[k] + 1./9.*g2_2*Cqu1_tr03ux_T_pUx[k] - 61./162.*g1_2*g2_2*Cqu1_tr231[k] - 11./108.*g2_2*Cqu8_tr03ux_T_pUx[k] - 41./162.*g2_2*g3_2*Cqu8_tr231[k] - 1./6.*g2_2*Cquqd1_tr01ux_rd[k] + 7./72.*g2_2*Cquqd1_tr12u_rd[k] - 1./6.*g2_2*Cquqd1_tr23dx_ru[k] - 1./24.*g2_2*Cquqd8_tr01ux_rd[k] + 1./216.*g2_2*Cquqd8_tr03dx_T_ru[k] + 1./216.*g2_2*Cquqd8_tr12u_rd[k])
    SETM(m, 1./2.*g2*Uu[k])
    slotT<0>(a, CdW_rd, m);
    { Mat x;
      SETM(x, 2./9.*g2_2*g3*CuG[k] + 1./2.*g2*CuW_pDdx[k] + 1./18.*g2_2*Clequ1_tr01ex[k] + 7./72.*g2_2*Cquqd1_tr03dx_T[k] - 1./24.*g2_2*Cquqd8_tr23dx[k])
      slot<1>(a, x, u); }
    outer1r(b, a);
    SETM(a, 1./4.*CHl3[k])
    outer(b, a, UuUu);
    SETM(a, -1./8.*g2_2*CHl1[k] - 1./8.*CHl1_pEex[k] + (-289./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHl3[k] + 5./8.*CHl3_pEex[k] + 1./24.*g1*CeB_re[k] + 21./8.*g2*CeW_re[k] - 3./8.*Cledq_tr23Dx_re[k] + 3./8.*Clequ1_tr23ux_re[k] + 3./4.*Cll_tr12Ee[k] + 3./4.*Clq3_tr23Ddx[k] + 3./4.*Clq3_tr23Uux[k])
    addz1(a, -3./4.*g2_2*CHW - 1./24.*g1*g2*CHWB - 3./4.*g2_3*CW, 0.);
    outer(b, a, Uu);
    SETM(a, CHl3[k])
    outer(b, a, DdUu);
    SETM(a, 1./4.*CHl3[k])
    outer(b, a, DdDd);
    SETM(a, 1./8.*g2_2*CHl1[k] - 1./8.*CHl1_pEex[k] + (-85./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHl3[k] + 5./8.*CHl3_pEex[k] + g1*CeB_re[k] + 3./2.*g2*CeW_re[k] - 3./8.*Cledq_tr23Dx_re[k] + 3./8.*Clequ1_tr23ux_re[k] + 3./4.*Cll_tr12Ee[k] + 3./4.*Clq3_tr23Ddx[k] + 3./4.*Clq3_tr23Uux[k])
    addz1(a, -3./4.*g2_2*CHW - 5./24.*g1*g2*CHWB - 3./4.*g2_3*CW, 0.);
    outer(b, a, Dd);
    SETM(a, 31./216.*g1_2*g2_2*CHl1[k] + 29./72.*g2_2*CHl1_pEex[k] + (41./72.*g1_2*g2_2 - 1./2.*g2_2*tr_dD - 1./2.*g2_2*tr_uU + 13./36.*g2_4)*CHl3[k] - 11./24.*g2_2*CHl3_pEex[k] - 1./4.*g1*g2_2*CeB_re[k] - 1./4.*g2_3*CeW_re[k] - 37./108.*g1_2*g2_2*Cld_tr231[k] + 1./9.*g2_2*Cle_tr03ex_T_pEx[k] - 37./108.*g1_2*g2_2*Cle_tr231[k] - 1./6.*g2_2*Cledq_tr23Dx_re[k] + 1./6.*g2_2*Clequ1_tr23ux_re[k] - 1./2.*g2_2*Clequ3_tr23ux_re[k] + (-77./54.*g1_2*g2_2 + 73./18.*g2_4)*Cll_tr121[k] - 2./3.*g2_2*Cll_tr12Ee[k] + (-37./54.*g1_2*g2_2 - 7./6.*g2_4)*Cll_tr231[k] + (37./108.*g1_2*g2_2 - 1./4.*g2_4)*Clq1_tr231[k] + (7./12.*g1_2*g2_2 + 4.*g2_2*g3_2 + 83./12.*g2_4)*Clq3_tr231[k] - g2_2*Clq3_tr23Ddx[k] - g2_2*Clq3_tr23Uux[k] + 37./54.*g1_2*g2_2*Clu_tr231[k])
    addz1(a, -20./3.*g2_2*g3_3*CG + 1./3.*g2_4*CHW + 1./6.*g1*g2_3*CHWB + (7./4.*g1_2*g2_3 + 10./3.*g2_5)*CW - 1./18.*g2_4*n_CHl3_011.r - g2_3*n_CdW_01dx.r - 1./3.*g2_3*n_CeW_01ex.r + 1./9.*g2_4*n_Cll_031_121.r - 1./3.*g2_4*n_Clq3_011_231.r + 2./3.*g2_4*n_Cqq1_031_121.r - 2./3.*g2_4*n_Cqq3_031_121.r - g2_3*n_CuW_01ux.r, -1./18.*g2_4*n_CHl3_011.i - g2_3*n_CdW_01dx.i - 1./3.*g2_3*n_CeW_01ex.i + 1./9.*g2_4*n_Cll_031_121.i - 1./3.*g2_4*n_Clq3_011_231.i + 2./3.*g2_4*n_Cqq1_031_121.i - 2./3.*g2_4*n_Cqq3_031_121.i - g2_3*n_CuW_01ux.i);
    addz(a, -3./4.*g2_2*CHW + 1./8.*g1*g2*CHWB - 3./4.*g2_3*CW + 1./6.*g2_2*n_CHl3_011.r, 1./6.*g2_2*n_CHl3_011.i, Ee);
    outer1(b, a);
    SETT(s, -5./8.*g2_2*Cqe_sEx_te[k])
    SETM(m, 5./8.*Dd[k] + 1./4.*Uu[k])
    slotT<0>(s, Cqe_sEx_te, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iClq3, b);
}
void beta_Cee(double *f)
{
    const double CHB = c.CHB, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3_2 = c.g3_2, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    SETT(b, -307./24.*g1_4*Cee[k])
    SETM(m, (-59./16.*g1_2 + 51./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*eE[k] - 1./8.*eEeE[k])
    slotT<0>(b, Cee, m);
    { Ten x;
      SETM(m, -eE[k])
      setslot<1>(x, Cee, m);
      slotT<2>(x, Cee, eE);
      slotT<0>(b, x, eE); }
    { Ten x;
      SETT(x, (-25./32.*g1_2 - 51./32.*g2_2 + 9./8.*tr_dD + 3./8.*tr_eE + 9./8.*tr_uU)*Cle_pex[k] + 3./8.*Cle_peEex[k])
      { Ten y;
        SETT(y, 7./8.*Cle_seEx[k] + 1./4.*Cll_sex_tE[k])
        slotT<0>(x, y, e); }
      slot<1>(b, x, E); }
    SETM(a, -3./8.*CHe[k])
    outer(b, a, eEeE);
    SETM(a, (-43./32.*g1_2 + 51./32.*g2_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*CHe[k] + 1./8.*CHe_peEx[k] + 15./4.*g1*CeB_pex[k] - 9./4.*g2*CeW_pex[k] + 3./8.*Ced_tr23dDx[k] + Cee_tr23eEx[k] - 3./8.*Ceu_tr23uUx[k] - 1./8.*Cle_tr01Eex[k] + 1./2.*Cle_tr12E_pex[k] - 9./8.*Cledq_tr23Dx_pex[k] + 9./8.*Clequ1_tr23ux_pex[k] - 3./8.*Cqe_tr01Ddx[k] + 3./8.*Cqe_tr01Uux[k])
    addz1(a, -5./4.*g1_2*CHB - 3./8.*g1*g2*CHWB - 1./12.*g1_2*n_CHe_011.r, -1./12.*g1_2*n_CHe_011.i);
    outer(b, a, eE);
    SETM(a, (-3./4.*g1_2*g2_2 + 1./4.*g1_2*tr_dD + 1./4.*g1_2*tr_uU + 67./108.*g1_4)*CHe[k] - 31./72.*g1_2*CHe_peEx[k] - 5.*g1_3*CeB_pex[k] + 5./2.*g1_2*g2*CeW_pex[k] + (2./3.*g1_2*g3_2 - 1./54.*g1_4)*Ced_tr231[k] - 1./4.*g1_2*Ced_tr23dDx[k] + 154./27.*g1_4*Cee_tr231[k] - 7./3.*g1_2*Cee_tr23eEx[k] + (-4./3.*g1_2*g3_2 + 64./27.*g1_4)*Ceu_tr231[k] + 3./4.*g1_2*Ceu_tr23uUx[k] + (3./8.*g1_2*g2_2 - 445./216.*g1_4)*Cle_tr011[k] - 1./4.*g1_2*Cle_tr01Eex[k] + 1./6.*g1_2*Cledq_tr23Dx_pex[k] - 1./6.*g1_2*Clequ1_tr23ux_pex[k] + (-3./8.*g1_2*g2_2 - 2./3.*g1_2*g3_2 - 11./216.*g1_4)*Cqe_tr011[k] + 1./2.*g1_2*Cqe_tr01Uux[k])
    { Mat x;
      SETM(x, -1./2.*g1*CeB_reE[k] - 5./18.*g1_2*Cle_tr12E[k] + 1./12.*g1_2*Cle_tr231_rE[k] + 1./6.*g1_2*Clequ3_tr23ux[k] - 1./3.*g1_2*Cll_tr121_rE[k])
      slotT<0>(a, x, e); }
    addz1(a, 1./6.*g1_4*CHB + 1./4.*g1_3*g2*CHWB + 1./36.*g1_4*n_CHe_011.r + 1./6.*g1_3*n_CdB_01dx.r + 2./27.*g1_4*n_Cdd_031_121.r + 1./2.*g1_3*n_CeB_01ex.r - 1./18.*g1_4*n_Ced_011_231.r + 1./9.*g1_4*n_Ceu_011_231.r - 1./18.*g1_4*n_Cle_011_231.r + 1./9.*g1_4*n_Cll_031_121.r + 1./18.*g1_4*n_Cqe_011_231.r + 1./27.*g1_4*n_Cqq1_031_121.r + 1./9.*g1_4*n_Cqq3_031_121.r - 5./6.*g1_3*n_CuB_01ux.r + 8./27.*g1_4*n_Cuu_031_121.r, 1./36.*g1_4*n_CHe_011.i + 1./6.*g1_3*n_CdB_01dx.i + 2./27.*g1_4*n_Cdd_031_121.i + 1./2.*g1_3*n_CeB_01ex.i - 1./18.*g1_4*n_Ced_011_231.i + 1./9.*g1_4*n_Ceu_011_231.i - 1./18.*g1_4*n_Cle_011_231.i + 1./9.*g1_4*n_Cll_031_121.i + 1./18.*g1_4*n_Cqe_011_231.i + 1./27.*g1_4*n_Cqq1_031_121.i + 1./9.*g1_4*n_Cqq3_031_121.i - 5./6.*g1_3*n_CuB_01ux.i + 8./27.*g1_4*n_Cuu_031_121.i);
    outer1(b, a);
    store(f, iCee, b);
}
void beta_Cuu(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHG = c.CHG, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-70./9.*g1_2*g3_2 - 13./3.*g1_4 - 71./24.*g3_4)*Cuu[k])
    SETM(m, (-67./48.*g1_2 - 51./16.*g2_2 + 3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*u[k] + 1./4.*uDd[k] + 3./4.*uUu[k])
    slotT<0>(b, Cqu1_rU, m);
    SETM(m, (67./288.*g1_2 + 17./32.*g2_2 - 3./8.*tr_dD - 1./8.*tr_eE - 3./8.*tr_uU)*u[k] - 1./24.*uDd[k] - 1./8.*uUu[k])
    slotT<0>(b, Cqu8_rU, m);
    SETM(m, -1./4.*uDdU[k] + (-47./72.*g1_2 + 51./8.*g2_2 - 10./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<0>(b, Cuu, m);
    SETM(m, -5./4.*uU[k])
    slot<1>(b, Cuu_puUx, m);
    SETM(m, 2.*uU[k])
    slotT<2>(b, Cuu_puUx, m);
    SETM(m, -3./4.*uU[k])
    slot<3>(b, Cuu_puUx, m);
    { Ten x;
      SETT(x, 7./8.*Cquqd1_sux_tdU[k] - 7./48.*Cquqd8_sux_tdU[k])
      { Ten y;
        SETT(y, 1./2.*Cqq1_sux_tU[k] + 3./2.*Cqq3_sux_tU[k] + 7./4.*Cqu1_suUx[k] - 7./24.*Cqu8_suUx[k])
        slot<1>(x, y, U); }
      slotT<0>(b, x, u); }
    { Ten x;
      SETT(x, 1./48.*Cud8_suDx[k])
      SETM(m, -1./8.*uD[k])
      slotT<2>(x, Cud1, m);
      slot<3>(b, x, dU); }
    SETM(a, 3./4.*CHu[k])
    outer(b, a, uUuU);
    SETM(a, (31./144.*g1_2 - 51./16.*g2_2 + 25./12.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHu[k] - 1./4.*CHu_puUx[k] - 3./4.*CHud_rdU[k] - 9./2.*g1*CuB_pux[k] - 3.*g3*CuG_pux[k] - 9./2.*g2*CuW_pux[k] - 1./4.*Ceu_tr01eEx[k] + 3./4.*Clequ1_tr01ex_pux[k] + 1./4.*Clu_tr01Eex[k] + 3./4.*Cqu1_tr01Ddx[k] - 3./4.*Cqu1_tr01Uux[k] + Cqu1_tr12U_pux[k] + 4./3.*Cqu8_tr12U_pux[k] - 3./8.*Cquqd1_tr03dx_T_pux[k] - 1./2.*Cquqd8_tr03dx_T_pux[k] - 3./4.*Cud1_tr23dDx[k] + 3./2.*Cuu_tr12uU[k] + 3./2.*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, -9./4.*Cquqd1_tr23dx[k])
      slotT<0>(a, x, u); }
    addz1(a, -3./4.*g3_3*CG - 11./9.*g1_2*CHB + 1./3.*g3_2*CHG - 1./2.*g1*g2*CHWB, 0.);
    outer(b, a, uU);
    SETM(a, (g1_2*g2_2 + 91./486.*g1_2*g3_2 - 1./3.*g1_2*tr_dD - 1./9.*g1_2*tr_eE - 1./3.*g1_2*tr_uU - 121./729.*g1_4)*CHu[k] + (101./162.*g1_2 - 7./54.*g3_2)*CHu_puUx[k] + (55./162.*g1_2 + 1./54.*g3_2)*CHud_rdU[k] + (52./27.*g1*g3_2 + 106./81.*g1_3)*CuB_pux[k] + (-25./243.*g1_2*g3_2 + 578./729.*g1_4)*Ceu_tr011[k] + 5./9.*g1_2*Ceu_tr01eEx[k] + (-1./2.*g1_2*g2_2 - 25./243.*g1_2*g3_2 - 2003./1458.*g1_4)*Clu_tr011[k] + 4./9.*g1_2*Clu_tr01Eex[k] + (-4./27.*g1_2 + 2./9.*g3_2)*Cqq1_tr121_pux_rU[k] + (1./2.*g1_2*g2_2 + 241./243.*g1_2*g3_2 - 1093./1458.*g1_4 - 61./18.*g3_4)*Cqu1_tr011[k] - 2./3.*g1_2*Cqu1_tr01Uux[k] + (-5783./5832.*g1_2*g3_2 - 1./8.*g2_2*g3_2 - 79./972.*g3_4)*Cqu8_tr011[k] + 1./12.*g3_2*Cqu8_tr01Ddx[k] + (2./27.*g1_2 + 1./18.*g3_2)*Cqu8_tr01Uux[k] + (-92./243.*g1_2 + 5./162.*g3_2)*Cqu8_tr12U_pux[k] + (7./162.*g1_2 - 1./27.*g3_2)*Cquqd1_tr03dx_T_pux[k] + (-241./243.*g1_2*g3_2 + 434./729.*g1_4 + 73./36.*g3_4)*Cud1_tr231[k] + 1./3.*g1_2*Cud1_tr23dDx[k] + (-485./2916.*g1_2*g3_2 - 709./1944.*g3_4)*Cud8_tr231[k] + 1./12.*g3_2*Cud8_tr23dDx[k] + (-616./729.*g1_2*g3_2 + 2752./2187.*g1_4 - 74./243.*g3_4)*Cuu_tr121[k] + (-34./27.*g1_2 + 5./9.*g3_2)*Cuu_tr12uU[k] + (748./243.*g1_2*g3_2 + 2368./729.*g1_4 + 79./18.*g3_4)*Cuu_tr231[k] - 2.*g1_2*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, 2./3.*g1*CuB_ruU[k] + (80./81.*g1_2*g3 + 80./27.*g3_3)*CuG[k] - 1./6.*g3*CuG_ruU[k] + (14./9.*g1_2*g2 - 4./3.*g2*g3_2)*CuW[k] + (2./81.*g1_2 + 2./27.*g3_2)*Clequ1_tr01ex[k] + 2./3.*g1_2*Clequ3_tr01ex[k] + (-4./9.*g1_2 + 2./3.*g3_2)*Cqq3_tr121_rU[k] + (4./81.*g1_2 + 4./27.*g3_2)*Cqu1_tr12U[k] + (2./27.*g1_2 - 1./36.*g3_2)*Cqu8_tr231_rU[k] + (-2./27.*g1_2 - 2./9.*g3_2)*Cquqd1_tr23dx[k] + (14./243.*g1_2 - 4./81.*g3_2)*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    addz1(a, (-97./27.*g1_2*g3_3 + 331./72.*g3_5)*CG + 4./27.*g1_4*CHB + 2./9.*g1_3*g2*CHWB + 4./27.*g1_3*n_CdB_01dx.r + 1./9.*g3_3*n_CdG_01dx.r + (16./243.*g1_4 - 1./27.*g3_4)*n_Cdd_031_121.r + 4./9.*g1_3*n_CeB_01ex.r + 16./81.*g1_4*n_Cee_011_231.r + 8./81.*g1_4*n_Cll_031_121.r + (8./243.*g1_4 - 2./27.*g3_4)*n_Cqq1_031_121.r + (8./81.*g1_4 - 2./9.*g3_4)*n_Cqq3_031_121.r + (-4./81.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqu8_011_231.r - 20./27.*g1_3*n_CuB_01ux.r + 1./9.*g3_3*n_CuG_01ux.r + (-2./81.*g1_2*g3_2 + 1./108.*g3_4)*n_Cud8_011_231.r + (-8./81.*g1_2*g3_2 + 64./243.*g1_4)*n_Cuu_031_121.r, 4./27.*g1_3*n_CdB_01dx.i + 1./9.*g3_3*n_CdG_01dx.i + (16./243.*g1_4 - 1./27.*g3_4)*n_Cdd_031_121.i + 4./9.*g1_3*n_CeB_01ex.i + 16./81.*g1_4*n_Cee_011_231.i + 8./81.*g1_4*n_Cll_031_121.i + (8./243.*g1_4 - 2./27.*g3_4)*n_Cqq1_031_121.i + (8./81.*g1_4 - 2./9.*g3_4)*n_Cqq3_031_121.i + (-4./81.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqu8_011_231.i - 20./27.*g1_3*n_CuB_01ux.i + 1./9.*g3_3*n_CuG_01ux.i + (-2./81.*g1_2*g3_2 + 1./108.*g3_4)*n_Cud8_011_231.i + (-8./81.*g1_2*g3_2 + 64./243.*g1_4)*n_Cuu_031_121.i);
    outer1(b, a);
    zero(s);
    SETM(a, 7./4.*g3_2*CHu_T[k])
    SETM(m, -3.*g3*u[k])
    slotT<1>(a, CuG_T, m);
    outer(s, uU, a);
    SETM(a, -91./162.*g1_2*g3_2*CHu_T[k] + 7./18.*g3_2*CHu_T_ruUx[k] + 25./81.*g1_2*g3_2*Ceu_tr011_T[k] + 25./81.*g1_2*g3_2*Clu_tr011_T[k] + (-25./81.*g1_2*g3_2 - 11./6.*g3_4)*Cqu1_tr011_T[k] + (-97./216.*g1_2*g3_2 + 3./8.*g2_2*g3_2 + 151./324.*g3_4)*Cqu8_tr011_T[k] - 1./4.*g3_2*Cqu8_tr01Ddx_T[k] - 1./6.*g3_2*Cqu8_tr01Uux_T[k] + (25./81.*g1_2*g3_2 - 1./12.*g3_4)*Cud1_tr231_T[k] + (-1./4.*g1_2*g3_2 + 781./648.*g3_4)*Cud8_tr231_T[k] - 1./4.*g3_2*Cud8_tr23dDx_T[k] + (920./243.*g1_2*g3_2 + 650./81.*g3_4)*Cuu_tr121_T[k] - 5./3.*g3_2*Cuu_tr12uU_T[k] + (-100./81.*g1_2*g3_2 - 7./6.*g3_4)*Cuu_tr231_T[k])
    SETM(m, -1./18.*g3_2*dU[k])
    slot<0>(a, CHud_T, m);
    { Mat x;
      SETM(x, 44./9.*g1*g3_2*CuB_T[k] + (8./9.*g1_2*g3 - 8./9.*g3_3)*CuG_T[k] + 4.*g2*g3_2*CuW_T[k] - 2./9.*g3_2*Clequ1_tr01ex_T[k] - 4./9.*g3_2*Cqu1_tr12U_T[k] - 5./54.*g3_2*Cqu8_tr12U_T[k] + 1./9.*g3_2*Cquqd1_tr03dx[k] + 2./3.*g3_2*Cquqd1_tr23dx_T[k] + 4./27.*g3_2*Cquqd8_tr03dx[k])
      SETM(m, 1./2.*g3*uU[k])
      slot<0>(x, CuG_T, m);
      slotT<1>(a, x, u); }
    { Mat x;
      { Mat y;
        SETM(y, -2./3.*g3_2*Cqq1_tr121_T[k] - 2.*g3_2*Cqq3_tr121_T[k] + 1./12.*g3_2*Cqu8_tr231_T[k])
        setslotT<1>(x, y, u); }
      slot<0>(a, x, U); }
    outer1r(s, a);
    zero(a);
    addz1(a, 9./4.*g3_3*CG - g3_2*CHG, 0.);
    outer(s, a, uU_T);
    zero(a);
    addz1(a, (-7.*g1_2*g3_3 + 29./24.*g3_5)*CG - 1./3.*g3_3*n_CdG_01dx.r + 1./9.*g3_4*n_Cdd_031_121.r + 2./9.*g3_4*n_Cqq1_031_121.r + 2./3.*g3_4*n_Cqq3_031_121.r - 1./18.*g3_4*n_Cqu8_011_231.r - 1./3.*g3_3*n_CuG_01ux.r - 1./36.*g3_4*n_Cud8_011_231.r, -1./3.*g3_3*n_CdG_01dx.i + 1./9.*g3_4*n_Cdd_031_121.i + 2./9.*g3_4*n_Cqq1_031_121.i + 2./3.*g3_4*n_Cqq3_031_121.i - 1./18.*g3_4*n_Cqu8_011_231.i - 1./3.*g3_3*n_CuG_01ux.i - 1./36.*g3_4*n_Cud8_011_231.i);
    outer1(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, (-26./3.*g1_2*g3_2 + 15./8.*g3_4)*Cuu[k] - 6.*g3_2*Cuu_puUx[k])
    SETM(m, (-67./96.*g1_2 - 51./32.*g2_2 - 4./3.*g3_2 + 9./8.*tr_dD + 3./8.*tr_eE + 9./8.*tr_uU)*u[k] + 1./8.*uDd[k] + 3./8.*uUu[k])
    slotT<0>(s, Cqu8_rU, m);
    SETM(m, -1./16.*dU[k])
    slot<3>(s, Cud8_suDx, m);
    { Ten x;
      SETT(x, -g3_2*Cqu1_rU[k] + 7./16.*Cquqd8_sux_tdU[k])
      SETM(m, 7./8.*U[k])
      slot<1>(x, Cqu8_suUx, m);
      slotT<0>(s, x, u); }
    permute<0, 3, 2, 1>(b, s);
    store(f, iCuu, b);
}
void beta_Cdd(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHG = c.CHG, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-35./18.*g1_2*g3_2 - 1./36.*g1_4 - 71./24.*g3_4)*Cdd[k] + 1./48.*Cud8_pdUx_ruD[k])
    SETM(m, (181./72.*g1_2 + 51./8.*g2_2 - 10./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<0>(b, Cdd, m);
    SETM(m, -5./4.*dD[k])
    slot<1>(b, Cdd_pdDx, m);
    SETM(m, 2.*dD[k])
    slotT<2>(b, Cdd_pdDx, m);
    SETM(m, -3./4.*dD[k])
    slot<3>(b, Cdd_pdDx, m);
    SETM(m, -1./8.*uD[k])
    slot<1>(b, Cud1_pdUx, m);
    { Ten x;
      SETT(x, -7./24.*Cqd8_pdx_sdDx[k] - 1./8.*Cqd8_pdDdx[k])
      SETM(m, (-59./48.*g1_2 - 51./16.*g2_2 + 3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*d[k] + 3./4.*dDd[k])
      slotT<0>(x, Cqd1, m);
      { Ten y;
        SETT(y, 7./4.*Cqd1_sdDx[k] + (59./288.*g1_2 + 17./32.*g2_2 - 3./8.*tr_dD - 1./8.*tr_eE - 3./8.*tr_uU)*Cqd8[k] + 1./2.*Cqq1_sdx_tD[k] + 3./2.*Cqq3_sdx_tD[k])
        slotT<0>(x, y, d); }
      slot<1>(b, x, D); }
    { Ten x;
      SETT(x, 7./8.*Cquqd1_ruD_sdx[k] - 7./48.*Cquqd8_ruD_sdx[k])
      { Ten y;
        SETT(y, 1./4.*Cqd1[k] - 1./24.*Cqd8[k])
        slot<1>(x, y, UuD); }
      slotT<0>(b, x, d); }
    SETM(a, -3./4.*CHd[k])
    outer(b, a, dDdD);
    SETM(a, (149./144.*g1_2 + 51./16.*g2_2 - 25./12.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHd[k] + 1./4.*CHd_pdDx[k] - 3./4.*CHud_pdUx[k] + 3./2.*g1*CdB_pdx[k] - 3.*g3*CdG_pdx[k] - 9./2.*g2*CdW_pdx[k] + 3./2.*Cdd_tr12dD[k] + 3./2.*Cdd_tr23dDx[k] + 1./4.*Ced_tr01eEx[k] - 1./4.*Cld_tr01Eex[k] - 3./4.*Cledq_tr01ex_rD[k] - 3./4.*Cqd1_tr01Ddx[k] + 3./4.*Cqd1_tr01Uux[k] + Cqd1_tr12D_pdx[k] + 4./3.*Cqd8_tr12D_pdx[k] - 9./4.*Cquqd1_tr01ux_pdx[k] - 3./8.*Cquqd1_tr12u_pdx[k] - 1./2.*Cquqd8_tr12u_pdx[k] - 3./4.*Cud1_tr01uUx[k])
    addz1(a, -3./4.*g3_3*CG - 7./18.*g1_2*CHB + 1./3.*g3_2*CHG - 1./4.*g1*g2*CHWB, 0.);
    outer(b, a, dD);
    SETM(a, (-1./2.*g1_2*g2_2 - 91./972.*g1_2*g3_2 + 1./6.*g1_2*tr_dD + 1./18.*g1_2*tr_eE + 1./6.*g1_2*tr_uU - 76./729.*g1_4)*CHd[k] + (-73./324.*g1_2 + 7./54.*g3_2)*CHd_pdDx[k] + (59./324.*g1_2 + 1./54.*g3_2)*CHud_pdUx[k] + (-32./27.*g1*g3_2 + 28./81.*g1_3)*CdB_pdx[k] + (-16./81.*g1_2*g3 + 80./27.*g3_3)*CdG_pdx[k] + (-154./729.*g1_2*g3_2 + 172./2187.*g1_4 - 74./243.*g3_4)*Cdd_tr121[k] + (-7./27.*g1_2 + 5./9.*g3_2)*Cdd_tr12dD[k] + (187./243.*g1_2*g3_2 + 148./729.*g1_4 + 79./18.*g3_4)*Cdd_tr231[k] - 1./3.*g1_2*Cdd_tr23dDx[k] + (25./486.*g1_2*g3_2 + 434./729.*g1_4)*Ced_tr011[k] - 5./18.*g1_2*Ced_tr01eEx[k] + (1./4.*g1_2*g2_2 + 25./486.*g1_2*g3_2 - 937./2916.*g1_4)*Cld_tr011[k] - 2./9.*g1_2*Cld_tr01Eex[k] + (-5./81.*g1_2 - 2./27.*g3_2)*Cledq_tr01ex_rD[k] + (-1./4.*g1_2*g2_2 - 241./486.*g1_2*g3_2 - 287./2916.*g1_4 - 61./18.*g3_4)*Cqd1_tr011[k] + 1./3.*g1_2*Cqd1_tr01Uux[k] + (127./5832.*g1_2*g3_2 - 1./8.*g2_2*g3_2 - 79./972.*g3_4)*Cqd8_tr011[k] + (1./54.*g1_2 + 1./18.*g3_2)*Cqd8_tr01Ddx[k] + 1./12.*g3_2*Cqd8_tr01Uux[k] + (-1./324.*g1_2 - 1./27.*g3_2)*Cquqd1_tr12u_pdx[k] + (-1./243.*g1_2 - 4./81.*g3_2)*Cquqd8_tr12u_pdx[k] + (-241./243.*g1_2*g3_2 + 122./729.*g1_4 + 73./36.*g3_4)*Cud1_tr011[k] + 1./2.*g1_2*Cud1_tr01uUx[k] + (115./2916.*g1_2*g3_2 - 709./1944.*g3_4)*Cud8_tr011[k] + 1./12.*g3_2*Cud8_tr01uUx[k])
    { Mat x;
      SETM(x, -1./3.*g1*CdB_rdD[k] - 1./6.*g3*CdG_rdD[k] + (-1./9.*g1_2*g2 - 4./3.*g2*g3_2)*CdW[k] + (10./81.*g1_2 + 4./27.*g3_2)*Cqd1_tr12D[k] + (13./243.*g1_2 + 5./162.*g3_2)*Cqd8_tr12D[k] + (1./54.*g1_2 - 1./36.*g3_2)*Cqd8_tr231_rD[k] + (2./27.*g1_2 + 2./9.*g3_2)*Cqq1_tr121_rD[k] + (2./9.*g1_2 + 2./3.*g3_2)*Cqq3_tr121_rD[k] + (-5./27.*g1_2 - 2./9.*g3_2)*Cquqd1_tr01ux[k])
      slotT<0>(a, x, d); }
    addz1(a, (-97./108.*g1_2*g3_3 + 331./72.*g3_5)*CG + 1./27.*g1_4*CHB + 1./18.*g1_3*g2*CHWB + 1./27.*g1_3*n_CdB_01dx.r + 1./9.*g3_3*n_CdG_01dx.r + (-2./81.*g1_2*g3_2 + 4./243.*g1_4)*n_Cdd_031_121.r + 1./9.*g1_3*n_CeB_01ex.r + 4./81.*g1_4*n_Cee_011_231.r + 2./81.*g1_4*n_Cll_031_121.r + (-1./81.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqd8_011_231.r + (2./243.*g1_4 - 2./27.*g3_4)*n_Cqq1_031_121.r + (2./81.*g1_4 - 2./9.*g3_4)*n_Cqq3_031_121.r - 5./27.*g1_3*n_CuB_01ux.r + 1./9.*g3_3*n_CuG_01ux.r + (-1./162.*g1_2*g3_2 + 1./108.*g3_4)*n_Cud8_011_231.r + (16./243.*g1_4 - 1./27.*g3_4)*n_Cuu_031_121.r, 1./27.*g1_3*n_CdB_01dx.i + 1./9.*g3_3*n_CdG_01dx.i + (-2./81.*g1_2*g3_2 + 4./243.*g1_4)*n_Cdd_031_121.i + 1./9.*g1_3*n_CeB_01ex.i + 4./81.*g1_4*n_Cee_011_231.i + 2./81.*g1_4*n_Cll_031_121.i + (-1./81.*g1_2*g3_2 + 1./54.*g3_4)*n_Cqd8_011_231.i + (2./243.*g1_4 - 2./27.*g3_4)*n_Cqq1_031_121.i + (2./81.*g1_4 - 2./9.*g3_4)*n_Cqq3_031_121.i - 5./27.*g1_3*n_CuB_01ux.i + 1./9.*g3_3*n_CuG_01ux.i + (-1./162.*g1_2*g3_2 + 1./108.*g3_4)*n_Cud8_011_231.i + (16./243.*g1_4 - 1./27.*g3_4)*n_Cuu_031_121.i);
    outer1(b, a);
    zero(s);
    SETM(a, -7./4.*g3_2*CHd_T[k])
    SETM(m, -3.*g3*d[k])
    slotT<1>(a, CdG_T, m);
    outer(s, dD, a);
    SETM(a, 91./324.*g1_2*g3_2*CHd_T[k] - 7./18.*g3_2*CHd_T_rdDx[k] + (230./243.*g1_2*g3_2 + 650./81.*g3_4)*Cdd_tr121_T[k] - 5./3.*g3_2*Cdd_tr12dD_T[k] + (-25./81.*g1_2*g3_2 - 7./6.*g3_4)*Cdd_tr231_T[k] - 25./162.*g1_2*g3_2*Ced_tr011_T[k] - 25./162.*g1_2*g3_2*Cld_tr011_T[k] + (25./162.*g1_2*g3_2 - 11./6.*g3_4)*Cqd1_tr011_T[k] + (65./216.*g1_2*g3_2 + 3./8.*g2_2*g3_2 + 151./324.*g3_4)*Cqd8_tr011_T[k] - 1./6.*g3_2*Cqd8_tr01Ddx_T[k] - 1./4.*g3_2*Cqd8_tr01Uux_T[k] + (25./81.*g1_2*g3_2 - 1./12.*g3_4)*Cud1_tr011_T[k] + (-7./36.*g1_2*g3_2 + 781./648.*g3_4)*Cud8_tr011_T[k] - 1./4.*g3_2*Cud8_tr01uUx_T[k])
    SETM(m, -1./18.*g3_2*dU[k])
    slotT<1>(a, CHud_T, m);
    SETM(m, 2./9.*g3_2*D[k])
    slot<0>(a, Cledq_tr01ex_T, m);
    { Mat x;
      SETM(x, -16./9.*g1*g3_2*CdB_T[k] + (-4./9.*g1_2*g3 - 8./9.*g3_3)*CdG_T[k] + 4.*g2*g3_2*CdW_T[k] - 4./9.*g3_2*Cqd1_tr12D_T[k] - 5./54.*g3_2*Cqd8_tr12D_T[k] + 2./3.*g3_2*Cquqd1_tr01ux_T[k] + 1./9.*g3_2*Cquqd1_tr12u_T[k] + 4./27.*g3_2*Cquqd8_tr12u_T[k])
      SETM(m, 1./2.*g3*dD[k])
      slot<0>(x, CdG_T, m);
      { Mat y;
        SETM(y, 1./12.*g3_2*Cqd8_tr231_T[k] - 2./3.*g3_2*Cqq1_tr121_T[k] - 2.*g3_2*Cqq3_tr121_T[k])
        slot<0>(x, y, D); }
      slotT<1>(a, x, d); }
    outer1r(s, a);
    zero(a);
    addz1(a, 9./4.*g3_3*CG - g3_2*CHG, 0.);
    outer(s, a, dD_T);
    zero(a);
    addz1(a, (-7./4.*g1_2*g3_3 + 29./24.*g3_5)*CG - 1./3.*g3_3*n_CdG_01dx.r - 1./18.*g3_4*n_Cqd8_011_231.r + 2./9.*g3_4*n_Cqq1_031_121.r + 2./3.*g3_4*n_Cqq3_031_121.r - 1./3.*g3_3*n_CuG_01ux.r - 1./36.*g3_4*n_Cud8_011_231.r + 1./9.*g3_4*n_Cuu_031_121.r, -1./3.*g3_3*n_CdG_01dx.i - 1./18.*g3_4*n_Cqd8_011_231.i + 2./9.*g3_4*n_Cqq1_031_121.i + 2./3.*g3_4*n_Cqq3_031_121.i - 1./3.*g3_3*n_CuG_01ux.i - 1./36.*g3_4*n_Cud8_011_231.i + 1./9.*g3_4*n_Cuu_031_121.i);
    outer1(s, a);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, (-13./6.*g1_2*g3_2 + 15./8.*g3_4)*Cdd[k] - 6.*g3_2*Cdd_pdDx[k] - 1./16.*Cud8_pdUx_ruD[k])
    { Ten x;
      SETT(x, 7./16.*Cquqd8_ruD_sdx[k])
      SETM(m, -g3_2*D[k])
      slot<1>(x, Cqd1, m);
      SETM(m, (-59./96.*g1_2 - 51./32.*g2_2 - 4./3.*g3_2 + 9./8.*tr_dD + 3./8.*tr_eE + 9./8.*tr_uU)*D[k] + 1./8.*UuD[k])
      slot<1>(x, Cqd8, m);
      slotT<0>(s, x, d); }
    { Ten x;
      SETT(x, 7./8.*Cqd8_pdx_sdDx[k] + 3./8.*Cqd8_pdDdx[k])
      slot<1>(s, x, D); }
    permute<0, 3, 2, 1>(b, s);
    store(f, iCdd, b);
}
void beta_Ceu(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (16.*g1_2*g3_2 + 37./9.*g1_4)*Ceu[k])
    SETM(m, -1./4.*uD[k])
    slotT<2>(b, Ced_tdU, m);
    SETM(m, (21./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slotT<0>(b, Ceu, m);
    SETM(m, -1./4.*uDdU[k] + (193./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<2>(b, Ceu, m);
    SETM(m, -5./4.*eE[k])
    slot<1>(b, Ceu_peEx, m);
    SETM(m, -2.*uU[k])
    slot<3>(b, Ceu_peEx, m);
    SETM(m, (53./36.*g1_2 + 27./4.*g2_2 - 16./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*u[k] - 3./4.*uDd[k] - 1./4.*uUu[k])
    slotT<2>(b, Clequ1_pex, m);
    SETM(m, (35./8.*g1_2 - 51./8.*g2_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*e[k] + 3./2.*eEe[k])
    slotT<0>(b, Clu_rE, m);
    { Ten x;
      SETT(x, -4.*Ceu_peEx[k])
      SETM(m, -5./4.*uU[k])
      slot<3>(x, Ceu, m);
      slotT<2>(b, x, uU); }
    { Ten x;
      SETT(x, -3./4.*Cledq_suDx_tU[k])
      SETM(m, (56./9.*g1_2 - 60.*g2_2 + 80./3.*g3_2 + 24.*tr_dD + 8.*tr_eE + 24.*tr_uU)*u[k] + 8.*uDd[k] + 4.*uUu[k])
      slotT<2>(x, Clequ3, m);
      SETM(m, -E[k])
      slot<1>(x, Clu_suUx, m);
      slotT<0>(b, x, e); }
    { Ten x;
      { Ten y;
        SETT(y, -5./4.*Clequ1_tuU[k] - 5./4.*Clequ1_reE[k] + 4.*Clequ3_tuU[k] + 4.*Clequ3_reE[k])
        setslotT<0>(x, y, e); }
      { Ten y;
        SETT(y, -1./4.*Clequ1[k] + 4.*Clequ3[k])
        slotT<0>(x, y, eEe); }
      slotT<2>(b, x, u); }
    SETM(a, -3./2.*CHu[k])
    outer(b, eEeE, a);
    SETM(a, (31./24.*g1_2 + 51./8.*g2_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHu[k] + 1./2.*CHu_puUx[k] + 3./2.*CHud_rdU[k] - 19./2.*g1*CuB_pux[k] + 1./2.*Ceu_tr01eEx[k] - 1./2.*Clequ1_tr01ex_pux[k] - 1./2.*Clu_tr01Eex[k] - 3./2.*Cqu1_tr01Ddx[k] + 3./2.*Cqu1_tr01Uux[k] + 3./2.*Cquqd1_tr23dx_pux[k] + 1./3.*Cquqd8_tr03dx_T_pux[k] + 3./2.*Cud1_tr23dDx[k] - 3.*Cuu_tr12uU[k] - 3.*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, 8.*g3*CuG[k] - 3./2.*g2*CuW[k] + 1./4.*Cquqd1_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer(b, eE, a);
    SETM(a, (-3.*g1_2*g2_2 + g1_2*tr_dD + 1./3.*g1_2*tr_eE + g1_2*tr_uU - 329./243.*g1_4)*CHu[k] - 101./54.*g1_2*CHu_puUx[k] - 55./54.*g1_2*CHud_rdU[k] + 1672./243.*g1_4*Ceu_tr011[k] - 5./3.*g1_2*Ceu_tr01eEx[k] + (3./2.*g1_2*g2_2 - 787./486.*g1_4)*Clu_tr011[k] - 4./3.*g1_2*Clu_tr01Eex[k] + 4./9.*g1_2*Cqq1_tr121_pux_rU[k] + (-3./2.*g1_2*g2_2 - 8./3.*g1_2*g3_2 + 643./486.*g1_4)*Cqu1_tr011[k] + 2.*g1_2*Cqu1_tr01Uux[k] - 4./27.*g1_2*Cqu1_tr12U_pux[k] + 832./243.*g1_2*g3_2*Cqu8_tr011[k] - 2./9.*g1_2*Cqu8_tr01Uux[k] + 2./9.*g1_2*Cquqd1_tr23dx_pux[k] - 14./81.*g1_2*Cquqd8_tr03dx_T_pux[k] + (8./3.*g1_2*g3_2 + 196./243.*g1_4)*Cud1_tr231[k] - g1_2*Cud1_tr23dDx[k] + 182./243.*g1_2*g3_2*Cud8_tr231[k] + (-304./243.*g1_2*g3_2 + 8768./729.*g1_4)*Cuu_tr121[k] + 34./9.*g1_2*Cuu_tr12uU[k] + (-8.*g1_2*g3_2 + 4832./243.*g1_4)*Cuu_tr231[k] + 6.*g1_2*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, (-32./3.*g1*g3_2 + 74./27.*g1_3)*CuB[k] - 2.*g1*CuB_ruU[k] - 104./27.*g1_2*g3*CuG[k] - 14./3.*g1_2*g2*CuW[k] - 2./27.*g1_2*Clequ1_tr01ex[k] - 2.*g1_2*Clequ3_tr01ex[k] + 4./3.*g1_2*Cqq3_tr121_rU[k] + 92./81.*g1_2*Cqu8_tr12U[k] - 2./9.*g1_2*Cqu8_tr231_rU[k] - 7./54.*g1_2*Cquqd1_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer1r(b, a);
    SETM(a, 3./2.*CHe[k])
    outer(b, a, uUuU);
    SETM(a, (-169./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHe[k] - 1./2.*CHe_peEx[k] + 17./6.*g1*CeB_pex[k] - 3./2.*g2*CeW_pex[k] - 3./2.*Ced_tr23dDx[k] - 4.*Cee_tr23eEx[k] + 3./2.*Ceu_tr23uUx[k] + 1./2.*Cle_tr01Eex[k] + 3./2.*Cledq_tr23Dx_pex[k] - 3./2.*Clequ1_tr23ux_pex[k] + 3./2.*Cqe_tr01Ddx[k] - 3./2.*Cqe_tr01Uux[k])
    addz1(a, 11./3.*g1_2*CHB + 3./2.*g1*g2*CHWB, 0.);
    outer(b, a, uU);
    SETM(a, (2.*g1_2*g2_2 - 2./3.*g1_2*tr_dD - 2./3.*g1_2*tr_uU + 16./81.*g1_4)*CHe[k] + 31./27.*g1_2*CHe_peEx[k] + (-16./9.*g1_2*g3_2 + 244./81.*g1_4 + 4.*g3_4)*Ced_tr231[k] + 2./3.*g1_2*Ced_tr23dDx[k] + 1888./81.*g1_4*Cee_tr231[k] + 56./9.*g1_2*Cee_tr23eEx[k] + (32./9.*g1_2*g3_2 + 88./81.*g1_4 + 4.*g3_4)*Ceu_tr231[k] - 2.*g1_2*Ceu_tr23uUx[k] + (-g1_2*g2_2 + 235./81.*g1_4)*Cle_tr011[k] + 2./3.*g1_2*Cle_tr01Eex[k] + 20./27.*g1_2*Cle_tr12E_pex[k] + (g1_2*g2_2 + 16./9.*g1_2*g3_2 - 139./81.*g1_4 - 8.*g3_4)*Cqe_tr011[k] - 4./3.*g1_2*Cqe_tr01Uux[k])
    { Mat x;
      SETM(x, 4./3.*g1*CeB_reE[k] - 20./3.*g1_2*g2*CeW[k] - 2./9.*g1_2*Cle_tr231_rE[k] - 4./9.*g1_2*Cledq_tr23Dx[k] + 4./9.*g1_2*Clequ1_tr23ux[k] - 4./9.*g1_2*Clequ3_tr23ux[k] + 8./9.*g1_2*Cll_tr121_rE[k])
      slotT<0>(a, x, e); }
    addz1(a, 160./9.*g1_2*g3_3*CG - 8./9.*g1_4*CHB - 4./3.*g1_3*g2*CHWB - 2./27.*g1_4*n_CHe_011.r - 8./9.*g1_3*n_CdB_01dx.r - 32./81.*g1_4*n_Cdd_031_121.r - 8./3.*g1_3*n_CeB_01ex.r + 4./27.*g1_4*n_Ced_011_231.r - 16./27.*g1_4*n_Cee_011_231.r - 8./27.*g1_4*n_Ceu_011_231.r + 4./27.*g1_4*n_Cle_011_231.r - 16./27.*g1_4*n_Cll_031_121.r - 4./27.*g1_4*n_Cqe_011_231.r - 16./81.*g1_4*n_Cqq1_031_121.r - 16./27.*g1_4*n_Cqq3_031_121.r + 4./27.*g1_2*g3_2*n_Cqu8_011_231.r + 40./9.*g1_3*n_CuB_01ux.r + 2./27.*g1_2*g3_2*n_Cud8_011_231.r + (8./27.*g1_2*g3_2 - 128./81.*g1_4)*n_Cuu_031_121.r, -2./27.*g1_4*n_CHe_011.i - 8./9.*g1_3*n_CdB_01dx.i - 32./81.*g1_4*n_Cdd_031_121.i - 8./3.*g1_3*n_CeB_01ex.i + 4./27.*g1_4*n_Ced_011_231.i - 16./27.*g1_4*n_Cee_011_231.i - 8./27.*g1_4*n_Ceu_011_231.i + 4./27.*g1_4*n_Cle_011_231.i - 16./27.*g1_4*n_Cll_031_121.i - 4./27.*g1_4*n_Cqe_011_231.i - 16./81.*g1_4*n_Cqq1_031_121.i - 16./27.*g1_4*n_Cqq3_031_121.i + 4./27.*g1_2*g3_2*n_Cqu8_011_231.i + 40./9.*g1_3*n_CuB_01ux.i + 2./27.*g1_2*g3_2*n_Cud8_011_231.i + (8./27.*g1_2*g3_2 - 128./81.*g1_4)*n_Cuu_031_121.i);
    addz(a, 10./3.*g1_2*CHB + g1*g2*CHWB + 2./9.*g1_2*n_CHe_011.r, 2./9.*g1_2*n_CHe_011.i, eE);
    outer1(b, a);
    { Ten x;
      SETM(m, (179./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*u[k] + 1./2.*uDd[k] + 3./2.*uUu[k])
      setslotT<0>(x, Cqe, m);
      SETM(m, -eE[k])
      slotT<2>(x, Cqe_pux, m);
      setslot<1>(s, x, U); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCeu, b);
}
void beta_Ced(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-8.*g1_2*g3_2 - 127./18.*g1_4)*Ced[k])
    SETM(m, (-27./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slotT<0>(b, Ced, m);
    SETM(m, (277./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Ced, m);
    SETM(m, -5./4.*eE[k])
    slot<1>(b, Ced_peEx, m);
    SETM(m, -1./2.*dD[k])
    slot<3>(b, Ced_peEx, m);
    SETM(m, (-1./8.*g1_2 - 51./8.*g2_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*e[k] + 3./2.*eEe[k])
    slotT<0>(b, Cld_rE, m);
    { Ten x;
      SETT(x, 4.*Ced_peEx[k])
      SETM(m, -5./4.*dD[k])
      slot<3>(x, Ced, m);
      slotT<2>(b, x, dD); }
    { Ten x;
      SETM(m, -1./4.*uD[k])
      setslot<3>(x, Ceu, m);
      slotT<2>(b, x, dU); }
    { Ten x;
      SETT(x, 5./2.*Cld_rE_sdDx[k])
      SETM(m, (-125./72.*g1_2 + 33./8.*g2_2 - 16./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*D[k] - 1./4.*DdD[k] - 3./4.*UuD[k])
      slot<3>(x, Cledq, m);
      { Ten y;
        { Ten z;
          SETT(z, -3./4.*Clequ1[k] - 2.*Clequ3[k])
          setslot<3>(y, z, uD); }
        { Ten z;
          SETT(z, 2.*Clq1_rE[k] + 6.*Clq3_rE[k])
          slot<3>(y, z, D); }
        slotT<2>(x, y, d); }
      slotT<0>(b, x, e); }
    { Ten x;
      SETM(m, -1./4.*eEe[k])
      setslotT<0>(x, Cledq, m);
      { Ten y;
        SETT(y, -5./4.*Cledq_sdDx[k] - 5./4.*Cledq_reE[k])
        slotT<0>(x, y, e); }
      slot<3>(b, x, D); }
    SETM(a, -3./2.*CHd[k])
    outer(b, eEeE, a);
    SETM(a, (-65./24.*g1_2 + 51./8.*g2_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHd[k] + 1./2.*CHd_pdDx[k] - 3./2.*CHud_pdUx[k] + 11.*g1*CdB_pdx[k] - 8.*g3*CdG_pdx[k] - 9.*g2*CdW_pdx[k] + 3.*Cdd_tr12dD[k] + 3.*Cdd_tr23dDx[k] + 1./2.*Ced_tr01eEx[k] - 1./2.*Cld_tr01Eex[k] - 1./2.*Cledq_tr01ex_rD[k] - 3./2.*Cqd1_tr01Ddx[k] + 3./2.*Cqd1_tr01Uux[k] - 3./2.*Cquqd1_tr01ux_pdx[k] - 1./4.*Cquqd1_tr12u_pdx[k] - 1./3.*Cquqd8_tr12u_pdx[k] - 3./2.*Cud1_tr01uUx[k])
    outer(b, eE, a);
    SETM(a, (-3.*g1_2*g2_2 + g1_2*tr_dD + 1./3.*g1_2*tr_eE + g1_2*tr_uU - 62./243.*g1_4)*CHd[k] - 73./54.*g1_2*CHd_pdDx[k] + 59./54.*g1_2*CHud_pdUx[k] + (-32./3.*g1*g3_2 + 128./27.*g1_3)*CdB_pdx[k] - 2./3.*g1_2*g2*CdW_pdx[k] + (152./243.*g1_2*g3_2 + 1496./729.*g1_4)*Cdd_tr121[k] - 14./9.*g1_2*Cdd_tr12dD[k] + (4.*g1_2*g3_2 + 1016./243.*g1_4)*Cdd_tr231[k] - 2.*g1_2*Cdd_tr23dDx[k] + 1876./243.*g1_4*Ced_tr011[k] - 5./3.*g1_2*Ced_tr01eEx[k] + (3./2.*g1_2*g2_2 - 1837./486.*g1_4)*Cld_tr011[k] - 4./3.*g1_2*Cld_tr01Eex[k] - 10./27.*g1_2*Cledq_tr01ex_rD[k] + (-3./2.*g1_2*g2_2 - 8./3.*g1_2*g3_2 - 683./486.*g1_4)*Cqd1_tr011[k] + 2.*g1_2*Cqd1_tr01Uux[k] + 178./243.*g1_2*g3_2*Cqd8_tr011[k] + 1./9.*g1_2*Cqd8_tr01Ddx[k] + 26./81.*g1_2*Cqd8_tr12D_pdx[k] - 10./9.*g1_2*Cquqd1_tr01ux_pdx[k] - 1./54.*g1_2*Cquqd1_tr12u_pdx[k] - 2./81.*g1_2*Cquqd8_tr12u_pdx[k] + (-16./3.*g1_2*g3_2 + 1468./243.*g1_4)*Cud1_tr011[k] + 3.*g1_2*Cud1_tr01uUx[k] - 37./243.*g1_2*g3_2*Cud8_tr011[k])
    { Mat x;
      SETM(x, -2.*g1*CdB_rdD[k] - 56./27.*g1_2*g3*CdG[k] + 20./27.*g1_2*Cqd1_tr12D[k] + 1./9.*g1_2*Cqd8_tr231_rD[k] + 4./9.*g1_2*Cqq1_tr121_rD[k] + 4./3.*g1_2*Cqq3_tr121_rD[k])
      slotT<0>(a, x, d); }
    outer1r(b, a);
    SETM(a, -3./2.*CHe[k])
    outer(b, a, dDdD);
    SETM(a, (181./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHe[k] + 1./2.*CHe_peEx[k] + 7.*g1*CeB_pex[k] - 9.*g2*CeW_pex[k] + 3./2.*Ced_tr23dDx[k] + 4.*Cee_tr23eEx[k] - 3./2.*Ceu_tr23uUx[k] - 1./2.*Cle_tr01Eex[k] - 3./2.*Cledq_tr23Dx_pex[k] + 3./2.*Clequ1_tr23ux_pex[k] - 3./2.*Cqe_tr01Ddx[k] + 3./2.*Cqe_tr01Uux[k])
    addz1(a, -7./3.*g1_2*CHB - 3./2.*g1*g2*CHWB, 0.);
    outer(b, a, dD);
    SETM(a, (-g1_2*g2_2 + 1./3.*g1_2*tr_dD + 1./3.*g1_2*tr_uU + 37./81.*g1_4)*CHe[k] - 31./54.*g1_2*CHe_peEx[k] + 10./3.*g1_2*g2*CeW_pex[k] + (8./9.*g1_2*g3_2 - 50./81.*g1_4 + 4.*g3_4)*Ced_tr231[k] - 1./3.*g1_2*Ced_tr23dDx[k] - 8./81.*g1_4*Cee_tr231[k] - 28./9.*g1_2*Cee_tr23eEx[k] + (-16./9.*g1_2*g3_2 + 136./81.*g1_4 + 4.*g3_4)*Ceu_tr231[k] + g1_2*Ceu_tr23uUx[k] + (1./2.*g1_2*g2_2 - 361./162.*g1_4)*Cle_tr011[k] - 1./3.*g1_2*Cle_tr01Eex[k] + 2./9.*g1_2*Cledq_tr23Dx_pex[k] + (-1./2.*g1_2*g2_2 - 8./9.*g1_2*g3_2 + 49./162.*g1_4 - 8.*g3_4)*Cqe_tr011[k] + 2./3.*g1_2*Cqe_tr01Uux[k])
    { Mat x;
      SETM(x, -4.*g1_3*CeB[k] - 2./3.*g1*CeB_reE[k] - 10./27.*g1_2*Cle_tr12E[k] + 1./9.*g1_2*Cle_tr231_rE[k] - 2./9.*g1_2*Clequ1_tr23ux[k] + 2./9.*g1_2*Clequ3_tr23ux[k] - 4./9.*g1_2*Cll_tr121_rE[k])
      slotT<0>(a, x, e); }
    addz1(a, -80./9.*g1_2*g3_3*CG + 4./9.*g1_4*CHB + 2./3.*g1_3*g2*CHWB + 1./27.*g1_4*n_CHe_011.r + 4./9.*g1_3*n_CdB_01dx.r + (-4./27.*g1_2*g3_2 + 16./81.*g1_4)*n_Cdd_031_121.r + 4./3.*g1_3*n_CeB_01ex.r - 2./27.*g1_4*n_Ced_011_231.r + 8./27.*g1_4*n_Cee_011_231.r + 4./27.*g1_4*n_Ceu_011_231.r - 2./27.*g1_4*n_Cle_011_231.r + 8./27.*g1_4*n_Cll_031_121.r - 2./27.*g1_2*g3_2*n_Cqd8_011_231.r + 2./27.*g1_4*n_Cqe_011_231.r + 8./81.*g1_4*n_Cqq1_031_121.r + 8./27.*g1_4*n_Cqq3_031_121.r - 20./9.*g1_3*n_CuB_01ux.r - 1./27.*g1_2*g3_2*n_Cud8_011_231.r + 64./81.*g1_4*n_Cuu_031_121.r, 1./27.*g1_4*n_CHe_011.i + 4./9.*g1_3*n_CdB_01dx.i + (-4./27.*g1_2*g3_2 + 16./81.*g1_4)*n_Cdd_031_121.i + 4./3.*g1_3*n_CeB_01ex.i - 2./27.*g1_4*n_Ced_011_231.i + 8./27.*g1_4*n_Cee_011_231.i + 4./27.*g1_4*n_Ceu_011_231.i - 2./27.*g1_4*n_Cle_011_231.i + 8./27.*g1_4*n_Cll_031_121.i - 2./27.*g1_2*g3_2*n_Cqd8_011_231.i + 2./27.*g1_4*n_Cqe_011_231.i + 8./81.*g1_4*n_Cqq1_031_121.i + 8./27.*g1_4*n_Cqq3_031_121.i - 20./9.*g1_3*n_CuB_01ux.i - 1./27.*g1_2*g3_2*n_Cud8_011_231.i + 64./81.*g1_4*n_Cuu_031_121.i);
    addz(a, -5./3.*g1_2*CHB - 1./2.*g1*g2*CHWB - 1./9.*g1_2*n_CHe_011.r, -1./9.*g1_2*n_CHe_011.i, eE);
    outer1(b, a);
    SETM(m, (-265./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*D[k] + 1./2.*UuD[k])
    setslot<1>(s, Cqe_pdx, m);
    { Ten x;
      SETM(m, 3./2.*dDd[k])
      setslotT<0>(x, Cqe, m);
      SETM(m, 5./2.*eE[k])
      slotT<2>(x, Cqe_pdx, m);
      slot<1>(s, x, D); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCed, b);
}
void beta_Cud1(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (32./3.*g1_2*g3_2 - 1./9.*g1_4 - 14./3.*g3_4)*Cud1[k] + (-4./27.*g1_2*g3_2 + 5./3.*g3_4)*Cud8[k] - 8./3.*g3_2*Cud8_sdDx[k])
    SETM(m, -1./2.*uD[k])
    slotT<0>(b, Cdd_rdU, m);
    SETM(m, (3./8.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*u[k] + 1./2.*uDd[k] + 3./2.*uUu[k])
    slotT<0>(b, Cqd1_rU, m);
    SETM(m, (-7./24.*g1_2 - 51./8.*g2_2 + 32./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*u[k] + 3./4.*uDd[k] + 1./4.*uUu[k])
    slotT<0>(b, Cquqd1_sdx, m);
    SETM(m, 26./9.*g3_2*d[k])
    slotT<2>(b, Cquqd8_pux, m);
    SETM(m, -1./4.*uDdU[k] + (97./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<0>(b, Cud1, m);
    SETM(m, (37./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Cud1, m);
    SETM(m, -5./4.*dD[k])
    slot<3>(b, Cud1_sdDx, m);
    SETM(m, -1./2.*uD[k])
    slot<3>(b, Cuu_sdUx, m);
    { Ten x;
      SETM(m, 1./4.*dDd[k] + 3./4.*dUu[k])
      setslotT<2>(x, Cquqd1, m);
      SETM(m, 5./4.*dD[k])
      slot<3>(x, Cquqd1_sdx, m);
      SETM(m, 5./4.*d[k])
      slotT<2>(x, Cquqd1_ruU, m);
      { Ten y;
        SETT(y, -1./2.*Cqd1_sdDx[k] - 8./9.*g3_2*Cqd8[k] + Cqq1_sdx_tD[k] - 3.*Cqq3_sdx_tD[k])
        slot<1>(x, y, U); }
      slotT<0>(b, x, u); }
    { Ten x;
      SETT(x, -7./2.*Cud1_sdDx[k] - 8./3.*g3_2*Cud8[k])
      SETM(m, -5./4.*uU[k])
      slot<1>(x, Cud1, m);
      SETM(m, -2.*dD[k])
      slot<3>(x, Cud1, m);
      slotT<0>(b, x, uU); }
    SETM(a, 3./2.*CHd[k])
    outer(b, uUuU, a);
    SETM(a, (-89./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHd[k] - 1./2.*CHd_pdDx[k] + 3./2.*CHud_pdUx[k] + 6.*g1*CdB_pdx[k] + 8.*g3*CdG_pdx[k] - 3.*Cdd_tr12dD[k] - 3.*Cdd_tr23dDx[k] - 1./2.*Ced_tr01eEx[k] + 1./2.*Cld_tr01Eex[k] + 1./2.*Cledq_tr01ex_rD[k] + 3./2.*Cqd1_tr01Ddx[k] - 3./2.*Cqd1_tr01Uux[k] + 3./2.*Cquqd1_tr01ux_pdx[k] + 1./4.*Cquqd1_tr12u_pdx[k] + 1./3.*Cquqd8_tr12u_pdx[k] + 3./2.*Cud1_tr01uUx[k])
    outer(b, uU, a);
    SETM(a, (2.*g1_2*g2_2 - 2./3.*g1_2*tr_dD - 2./9.*g1_2*tr_eE - 2./3.*g1_2*tr_uU + 574./729.*g1_4)*CHd[k] + 73./81.*g1_2*CHd_pdDx[k] - 59./81.*g1_2*CHud_pdUx[k] + (112./81.*g1_2*g3 + 16./3.*g3_3)*CdG_pdx[k] + 4./9.*g1_2*g2*CdW_pdx[k] + (-304./729.*g1_2*g3_2 + 2768./2187.*g1_4 + 128./27.*g3_4)*Cdd_tr121[k] + 28./27.*g1_2*Cdd_tr12dD[k] + (-8./3.*g1_2*g3_2 + 1568./729.*g1_4 + 8.*g3_4)*Cdd_tr231[k] + 4./3.*g1_2*Cdd_tr23dDx[k] + 1288./729.*g1_4*Ced_tr011[k] + 10./9.*g1_2*Ced_tr01eEx[k] + (-g1_2*g2_2 - 413./729.*g1_4)*Cld_tr011[k] + 8./9.*g1_2*Cld_tr01Eex[k] + 20./81.*g1_2*Cledq_tr01ex_rD[k] + (g1_2*g2_2 + 16./9.*g1_2*g3_2 - 307./729.*g1_4 - 8.*g3_4)*Cqd1_tr011[k] - 4./3.*g1_2*Cqd1_tr01Uux[k] + (-356./729.*g1_2*g3_2 + 4./27.*g3_4)*Cqd8_tr011[k] - 2./27.*g1_2*Cqd8_tr01Ddx[k] + 20./27.*g1_2*Cquqd1_tr01ux_pdx[k] + 4./243.*g1_2*Cquqd8_tr12u_pdx[k] + (32./9.*g1_2*g3_2 + 3184./729.*g1_4 + 4.*g3_4)*Cud1_tr011[k] - 2.*g1_2*Cud1_tr01uUx[k] + (74./729.*g1_2*g3_2 + 2./27.*g3_4)*Cud8_tr011[k])
    { Mat x;
      SETM(x, (64./9.*g1*g3_2 + 104./81.*g1_3)*CdB[k] + 4./3.*g1*CdB_rdD[k] - 40./81.*g1_2*Cqd1_tr12D[k] - 52./243.*g1_2*Cqd8_tr12D[k] - 2./27.*g1_2*Cqd8_tr231_rD[k] - 8./27.*g1_2*Cqq1_tr121_rD[k] - 8./9.*g1_2*Cqq3_tr121_rD[k] + 1./81.*g1_2*Cquqd1_tr12u[k])
      slotT<0>(a, x, d); }
    outer1r(b, a);
    SETM(a, -3./2.*CHu[k])
    outer(b, a, dDdD);
    SETM(a, (101./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHu[k] + 1./2.*CHu_puUx[k] + 3./2.*CHud_rdU[k] + 8.*g3*CuG_pux[k] + 1./2.*Ceu_tr01eEx[k] - 1./2.*Clequ1_tr01ex_pux[k] - 1./2.*Clu_tr01Eex[k] - 3./2.*Cqu1_tr01Ddx[k] + 3./2.*Cqu1_tr01Uux[k] + 1./4.*Cquqd1_tr03dx_T_pux[k] + 3./2.*Cquqd1_tr23dx_pux[k] + 1./3.*Cquqd8_tr03dx_T_pux[k] + 3./2.*Cud1_tr23dDx[k] - 3.*Cuu_tr12uU[k] - 3.*Cuu_tr23uUx[k])
    addz1(a, 14./9.*g1_2*CHB + g1*g2*CHWB, 0.);
    outer(b, a, dD);
    SETM(a, (-g1_2*g2_2 + 1./3.*g1_2*tr_dD + 1./9.*g1_2*tr_eE + 1./3.*g1_2*tr_uU - 149./729.*g1_4)*CHu[k] - 101./162.*g1_2*CHu_puUx[k] - 55./162.*g1_2*CHud_rdU[k] + (-32./9.*g1*g3_2 + 2./81.*g1_3)*CuB_pux[k] + (-104./81.*g1_2*g3 + 16./3.*g3_3)*CuG_pux[k] - 14./9.*g1_2*g2*CuW_pux[k] + 772./729.*g1_4*Ceu_tr011[k] - 5./9.*g1_2*Ceu_tr01eEx[k] - 2./81.*g1_2*Clequ1_tr01ex_pux[k] + (1./2.*g1_2*g2_2 + 329./1458.*g1_4)*Clu_tr011[k] - 4./9.*g1_2*Clu_tr01Eex[k] + 4./27.*g1_2*Cqq1_tr121_pux_rU[k] + (-1./2.*g1_2*g2_2 - 8./9.*g1_2*g3_2 + 823./1458.*g1_4 - 8.*g3_4)*Cqu1_tr011[k] + 2./3.*g1_2*Cqu1_tr01Uux[k] + (832./729.*g1_2*g3_2 + 4./27.*g3_4)*Cqu8_tr011[k] - 2./27.*g1_2*Cqu8_tr01Uux[k] - 7./162.*g1_2*Cquqd1_tr03dx_T_pux[k] + (8./9.*g1_2*g3_2 - 56./729.*g1_4 + 4.*g3_4)*Cud1_tr231[k] - 1./3.*g1_2*Cud1_tr23dDx[k] + (182./729.*g1_2*g3_2 + 2./27.*g3_4)*Cud8_tr231[k] + (-304./729.*g1_2*g3_2 + 4160./2187.*g1_4 + 128./27.*g3_4)*Cuu_tr121[k] + 34./27.*g1_2*Cuu_tr12uU[k] + (-8./3.*g1_2*g3_2 + 1952./729.*g1_4 + 8.*g3_4)*Cuu_tr231[k] + 2.*g1_2*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, -2./3.*g1*CuB_ruU[k] - 2./3.*g1_2*Clequ3_tr01ex[k] + 4./9.*g1_2*Cqq3_tr121_rU[k] - 4./81.*g1_2*Cqu1_tr12U[k] + 92./243.*g1_2*Cqu8_tr12U[k] - 2./27.*g1_2*Cqu8_tr231_rU[k] + 2./27.*g1_2*Cquqd1_tr23dx[k] - 14./243.*g1_2*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    addz1(a, (320./27.*g1_2*g3_3 + 20.*g3_5)*CG - 8./27.*g1_4*CHB - 4./9.*g1_3*g2*CHWB - 8./27.*g1_3*n_CdB_01dx.r + (8./81.*g1_2*g3_2 - 32./243.*g1_4)*n_Cdd_031_121.r - 8./9.*g1_3*n_CeB_01ex.r - 32./81.*g1_4*n_Cee_011_231.r - 16./81.*g1_4*n_Cll_031_121.r + 4./81.*g1_2*g3_2*n_Cqd8_011_231.r - 16./243.*g1_4*n_Cqq1_031_121.r - 16./81.*g1_4*n_Cqq3_031_121.r + 4./81.*g1_2*g3_2*n_Cqu8_011_231.r + 40./27.*g1_3*n_CuB_01ux.r + 4./81.*g1_2*g3_2*n_Cud8_011_231.r + (8./81.*g1_2*g3_2 - 128./243.*g1_4)*n_Cuu_031_121.r, -8./27.*g1_3*n_CdB_01dx.i + (8./81.*g1_2*g3_2 - 32./243.*g1_4)*n_Cdd_031_121.i - 8./9.*g1_3*n_CeB_01ex.i - 32./81.*g1_4*n_Cee_011_231.i - 16./81.*g1_4*n_Cll_031_121.i + 4./81.*g1_2*g3_2*n_Cqd8_011_231.i - 16./243.*g1_4*n_Cqq1_031_121.i - 16./81.*g1_4*n_Cqq3_031_121.i + 4./81.*g1_2*g3_2*n_Cqu8_011_231.i + 40./27.*g1_3*n_CuB_01ux.i + 4./81.*g1_2*g3_2*n_Cud8_011_231.i + (8./81.*g1_2*g3_2 - 128./243.*g1_4)*n_Cuu_031_121.i);
    addz(a, 11./9.*g1_2*CHB + 1./2.*g1*g2*CHWB, 0., uU);
    outer1(b, a);
    zero(s);
    SETM(a, -CHd_T_pdU[k] + CHu_T_rdUx[k] + 2.*Cud1_tr03dUx[k] + 8./3.*Cud8_tr03dUx[k])
    { Mat x;
      SETM(x, g1*CuB_T[k] - 16.*g3*CuG_T[k] - 3.*g2*CuW_T[k] + 2./3.*Clequ1_tr01ex_T[k] + 2./3.*Cqu1_tr12U_T[k] + 8./9.*Cqu8_tr12U_T[k] - 1./3.*Cquqd1_tr03dx[k] - 2.*Cquqd1_tr23dx_T[k] - 4./9.*Cquqd8_tr03dx[k])
      slotT<1>(a, x, d); }
    { Mat x;
      SETM(x, -2./3.*Cledq_tr01ex_T[k] + 2./3.*Cqd1_tr03dx[k] + 8./9.*Cqd8_tr03dx[k])
      slot<0>(a, x, U); }
    outer(s, uD, a);
    SETM(a, -1./2.*CHud[k])
    outer(s, a, dUuU_T);
    SETM(a, (77./108.*g1_2 + 17./4.*g2_2 - 88./9.*g3_2 - 2.*tr_dD - 2./3.*tr_eE - 2.*tr_uU)*CHud[k] - 1./3.*CHud_rdD[k] - 1./3.*CHud_puUx[k])
    { Mat x;
      SETM(x, -5.*g1*CdB[k] - 16.*g3*CdG[k] - 3.*g2*CdW[k] - 2.*Cquqd1_tr01ux[k] - 1./3.*Cquqd1_tr12u[k] - 4./9.*Cquqd8_tr12u[k])
      slotT<0>(a, x, u); }
    outer(s, a, dU_T);
    SETM(a, -1./2.*CHud[k])
    outer(s, a, dDdU_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, 1./6.*Cdd_puDx_tdU[k] + 1./3.*Cqq1_pux_rD_sdx_tU[k] + 3.*Cqq3_pux_rD_sdx_tU[k] + 1./6.*Cuu_ruD_sdUx[k])
    permute<0, 3, 2, 1>(b, s);
    SETT(s, 5./2.*Cud1_pdUx_suDx[k] + 10./3.*Cud8_pdUx_suDx[k])
    SETM(m, -1./12.*dDd[k] - 1./4.*dUu[k])
    slotT<0>(s, Cquqd1_sux, m);
    SETM(m, (7./72.*g1_2 + 17./8.*g2_2 - 28./3.*g3_2 - 1./2.*tr_dD - 1./6.*tr_eE - 1./2.*tr_uU)*u[k] - 1./4.*uDd[k] - 1./12.*uUu[k])
    slotT<2>(s, Cquqd1_pdx, m);
    SETM(m, -1./9.*dDd[k] - 1./3.*dUu[k])
    slotT<0>(s, Cquqd8_sux, m);
    { Ten x;
      SETM(m, (7./54.*g1_2 + 17./6.*g2_2 - 28./9.*g3_2 - 2./3.*tr_dD - 2./9.*tr_eE - 2./3.*tr_uU)*u[k] - 1./3.*uDd[k] - 1./9.*uUu[k])
      setslotT<2>(x, Cquqd8, m);
      { Ten y;
        SETT(y, 4./3.*Cqd1_rU[k] + 16./9.*Cqd8_rU[k])
        slotT<2>(x, y, uD); }
      { Ten y;
        SETT(y, 4./3.*Cqu1_rU[k] + 16./9.*Cqu8_rU[k])
        slot<3>(x, y, uD); }
      { Ten y;
        SETT(y, 1./6.*Cquqd1_tdD[k] + 1./6.*Cquqd1_ruU[k] + 2./9.*Cquqd8_tdD[k] + 2./9.*Cquqd8_ruU[k])
        slotT<2>(x, y, u); }
      slotT<0>(s, x, d); }
    permute<2, 1, 0, 3>(b, s);
    SETM(m, 3./2.*dDd[k])
    setslotT<0>(s, Cqu1_rD, m);
    { Ten x;
      SETT(x, -8./9.*g3_2*Cqu8_rD[k])
      SETM(m, (-5./8.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*D[k] + 1./2.*UuD[k])
      slot<1>(x, Cqu1, m);
      SETM(m, -1./2.*D[k])
      slot<1>(x, Cqu1_suUx, m);
      slotT<0>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCud1, b);
}
void beta_Cud8(double *f)
{
    const double CG = c.CG, CHG = c.CHG, g1 = c.g1, g1_2 = c.g1_2, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-2./3.*g1_2*g3_2 + 15./2.*g3_4)*Cud1[k] - 12.*g3_2*Cud1_sdDx[k] + (-47./18.*g1_2*g3_2 - 1./9.*g1_4 - 43./6.*g3_4)*Cud8[k])
    SETM(m, -4.*g3_2*u[k])
    slotT<0>(b, Cqd1_rU, m);
    SETM(m, (3./8.*g1_2 - 51./8.*g2_2 - 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*u[k] + 1./2.*uDd[k] + 3./2.*uUu[k])
    slotT<0>(b, Cqd8_rU, m);
    SETM(m, (-7./24.*g1_2 - 51./8.*g2_2 + 29./6.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*d[k] + 1./4.*dDd[k] + 3./4.*dUu[k])
    slotT<2>(b, Cquqd8_pux, m);
    SETM(m, -1./4.*uDdU[k] + (97./72.*g1_2 + 51./8.*g2_2 - 4./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<0>(b, Cud8, m);
    SETM(m, (37./72.*g1_2 + 51./8.*g2_2 - 4./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Cud8, m);
    { Ten x;
      SETT(x, -5./4.*Cud8_tdD[k])
      SETM(m, -1./2.*u[k])
      slotT<0>(x, Cqd8_rU, m);
      slotT<2>(b, x, dD); }
    { Ten x;
      SETM(m, 3./4.*uDd[k] + 1./4.*uUu[k])
      setslotT<0>(x, Cquqd8, m);
      { Ten y;
        SETT(y, 13.*g3_2*Cquqd1[k] + 5./4.*Cquqd8_tdD[k] + 5./4.*Cquqd8_ruU[k])
        slotT<0>(x, y, u); }
      slotT<2>(b, x, d); }
    { Ten x;
      SETT(x, -12.*g3_2*Cud1[k] - 2.*Cud8_tdD[k] - 7./2.*Cud8_sdDx[k])
      SETM(m, -5./4.*uU[k])
      slot<1>(x, Cud8, m);
      slotT<0>(b, x, uU); }
    SETM(a, 7.*g3_2*CHd[k] + 12.*g3*CdG_pdx[k])
    outer(b, uU, a);
    SETM(a, -44./81.*g1_2*g3_2*CHd[k] - 14./9.*g3_2*CHd_pdDx[k] - 2./9.*g3_2*CHud_pdUx[k] + 152./9.*g1*g3_2*CdB_pdx[k] + 16.*g2*g3_2*CdW_pdx[k] + (-2536./243.*g1_2*g3_2 + 2600./81.*g3_4)*Cdd_tr121[k] - 20./3.*g3_2*Cdd_tr12dD[k] + (-208./81.*g1_2*g3_2 - 14./3.*g3_4)*Cdd_tr231[k] - 104./81.*g1_2*g3_2*Ced_tr011[k] - 104./81.*g1_2*g3_2*Cld_tr011[k] + 8./9.*g3_2*Cledq_tr01ex_rD[k] + (104./81.*g1_2*g3_2 - 22./3.*g3_4)*Cqd1_tr011[k] + (-55./54.*g1_2*g3_2 + 3./2.*g2_2*g3_2 + 151./81.*g3_4)*Cqd8_tr011[k] - 2./3.*g3_2*Cqd8_tr01Ddx[k] - g3_2*Cqd8_tr01Uux[k] + 8./3.*g3_2*Cquqd1_tr01ux_pdx[k] + 16./27.*g3_2*Cquqd8_tr12u_pdx[k] + (208./81.*g1_2*g3_2 - 1./3.*g3_4)*Cud1_tr011[k] + (28./9.*g1_2*g3_2 + 781./162.*g3_4)*Cud8_tr011[k] - g3_2*Cud8_tr01uUx[k])
    { Mat x;
      SETM(x, (20./9.*g1_2*g3 - 32./9.*g3_3)*CdG[k] + 2.*g3*CdG_rdD[k] - 16./9.*g3_2*Cqd1_tr12D[k] - 10./27.*g3_2*Cqd8_tr12D[k] + 1./3.*g3_2*Cqd8_tr231_rD[k] - 8./3.*g3_2*Cqq1_tr121_rD[k] - 8.*g3_2*Cqq3_tr121_rD[k] + 4./9.*g3_2*Cquqd1_tr12u[k])
      slotT<0>(a, x, d); }
    outer1r(b, a);
    SETM(a, -7.*g3_2*CHu[k] + 12.*g3*CuG_pux[k])
    addz1(a, 9.*g3_3*CG - 4.*g3_2*CHG, 0.);
    outer(b, a, dD);
    SETM(a, -47./81.*g1_2*g3_2*CHu[k] + 14./9.*g3_2*CHu_puUx[k] - 2./9.*g3_2*CHud_rdU[k] - 40./9.*g1*g3_2*CuB_pux[k] + (-4./9.*g1_2*g3 - 32./9.*g3_3)*CuG_pux[k] + 154./81.*g1_2*g3_2*Ceu_tr011[k] + 154./81.*g1_2*g3_2*Clu_tr011[k] + (-154./81.*g1_2*g3_2 - 22./3.*g3_4)*Cqu1_tr011[k] + (-13./54.*g1_2*g3_2 + 3./2.*g2_2*g3_2 + 151./81.*g3_4)*Cqu8_tr011[k] - g3_2*Cqu8_tr01Ddx[k] - 2./3.*g3_2*Cqu8_tr01Uux[k] + 4./9.*g3_2*Cquqd1_tr03dx_T_pux[k] + (154./81.*g1_2*g3_2 - 1./3.*g3_4)*Cud1_tr231[k] + (7./9.*g1_2*g3_2 + 781./162.*g3_4)*Cud8_tr231[k] - g3_2*Cud8_tr23dDx[k] + (-3232./243.*g1_2*g3_2 + 2600./81.*g3_4)*Cuu_tr121[k] - 20./3.*g3_2*Cuu_tr12uU[k] + (-616./81.*g1_2*g3_2 - 14./3.*g3_4)*Cuu_tr231[k])
    { Mat x;
      SETM(x, 2.*g3*CuG_ruU[k] + 16.*g2*g3_2*CuW[k] - 8./9.*g3_2*Clequ1_tr01ex[k] - 8./3.*g3_2*Cqq1_tr121_rU[k] - 8.*g3_2*Cqq3_tr121_rU[k] - 16./9.*g3_2*Cqu1_tr12U[k] - 10./27.*g3_2*Cqu8_tr12U[k] + 1./3.*g3_2*Cqu8_tr231_rU[k] + 8./3.*g3_2*Cquqd1_tr23dx[k] + 16./27.*g3_2*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    addz1(a, (28.*g1_2*g3_3 + 29./3.*g3_5)*CG - 8./3.*g3_3*n_CdG_01dx.r + 4./9.*g3_4*n_Cdd_031_121.r - 2./9.*g3_4*n_Cqd8_011_231.r + 16./9.*g3_4*n_Cqq1_031_121.r + 16./3.*g3_4*n_Cqq3_031_121.r - 2./9.*g3_4*n_Cqu8_011_231.r - 8./3.*g3_3*n_CuG_01ux.r - 2./9.*g3_4*n_Cud8_011_231.r + 4./9.*g3_4*n_Cuu_031_121.r, -8./3.*g3_3*n_CdG_01dx.i + 4./9.*g3_4*n_Cdd_031_121.i - 2./9.*g3_4*n_Cqd8_011_231.i + 16./9.*g3_4*n_Cqq1_031_121.i + 16./3.*g3_4*n_Cqq3_031_121.i - 2./9.*g3_4*n_Cqu8_011_231.i - 8./3.*g3_3*n_CuG_01ux.i - 2./9.*g3_4*n_Cud8_011_231.i + 4./9.*g3_4*n_Cuu_031_121.i);
    addz(a, 9.*g3_3*CG - 4.*g3_2*CHG, 0., uU);
    outer1(b, a);
    zero(s);
    SETM(a, -6.*CHd_T_pdU[k] + 6.*CHu_T_rdUx[k] + 12.*Cud1_tr03dUx[k] + 16.*Cud8_tr03dUx[k])
    { Mat x;
      SETM(x, 6.*g1*CuB_T[k] - 24.*g3*CuG_T[k] - 18.*g2*CuW_T[k] + 4.*Clequ1_tr01ex_T[k] + 4.*Cqu1_tr12U_T[k] + 16./3.*Cqu8_tr12U_T[k] - 2.*Cquqd1_tr03dx[k] - 12.*Cquqd1_tr23dx_T[k] - 8./3.*Cquqd8_tr03dx[k])
      slotT<1>(a, x, d); }
    { Mat x;
      SETM(x, -4.*Cledq_tr01ex_T[k] + 4.*Cqd1_tr03dx[k] + 16./3.*Cqd8_tr03dx[k])
      slot<0>(a, x, U); }
    outer(s, uD, a);
    SETM(a, -3.*CHud[k])
    outer(s, a, dUuU_T);
    SETM(a, (77./18.*g1_2 + 51./2.*g2_2 - 50./3.*g3_2 - 12.*tr_dD - 4.*tr_eE - 12.*tr_uU)*CHud[k] - 2.*CHud_rdD[k] - 2.*CHud_puUx[k])
    { Mat x;
      SETM(x, -30.*g1*CdB[k] - 24.*g3*CdG[k] - 18.*g2*CdW[k] - 12.*Cquqd1_tr01ux[k] - 2.*Cquqd1_tr12u[k] - 8./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, u); }
    outer(s, a, dU_T);
    SETM(a, -3.*CHud[k])
    outer(s, a, dDdU_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, Cdd_puDx_tdU[k] + 2.*Cqq1_pux_rD_sdx_tU[k] + 18.*Cqq3_pux_rD_sdx_tU[k] + Cuu_ruD_sdUx[k])
    permute<0, 3, 2, 1>(b, s);
    SETT(s, 15.*Cud1_pdUx_suDx[k] - 5./2.*Cud8_pdUx_suDx[k])
    SETM(m, -1./2.*dDd[k] - 3./2.*dUu[k])
    slotT<0>(s, Cquqd1_sux, m);
    SETM(m, (-7./72.*g1_2 - 17./8.*g2_2 - 25./6.*g3_2 + 1./2.*tr_dD + 1./6.*tr_eE + 1./2.*tr_uU)*d[k] + 1./12.*dDd[k] + 1./4.*dUu[k])
    slotT<0>(s, Cquqd8_sux, m);
    { Ten x;
      SETM(m, (7./12.*g1_2 + 51./4.*g2_2 - 17.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*u[k] - 3./2.*uDd[k] - 1./2.*uUu[k])
      setslotT<2>(x, Cquqd1, m);
      SETM(m, 1./4.*uDd[k] + 1./12.*uUu[k])
      slotT<2>(x, Cquqd8, m);
      { Ten y;
        SETT(y, 8.*Cqd1_rU[k] - 4./3.*Cqd8_rU[k])
        slotT<2>(x, y, uD); }
      { Ten y;
        SETT(y, 8.*Cqu1_rU[k] - 4./3.*Cqu8_rU[k])
        slot<3>(x, y, uD); }
      { Ten y;
        SETT(y, Cquqd1_tdD[k] + Cquqd1_ruU[k] - 1./6.*Cquqd8_tdD[k] - 1./6.*Cquqd8_ruU[k])
        slotT<2>(x, y, u); }
      slotT<0>(s, x, d); }
    permute<2, 1, 0, 3>(b, s);
    SETM(m, 3./2.*dDd[k])
    setslotT<0>(s, Cqu8_rD, m);
    { Ten x;
      SETT(x, -4.*g3_2*Cqu1_rD[k])
      SETM(m, (-5./8.*g1_2 - 51./8.*g2_2 - 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*D[k] + 1./2.*UuD[k])
      slot<1>(x, Cqu8, m);
      SETM(m, -1./2.*D[k])
      slot<1>(x, Cqu8_suUx, m);
      slotT<0>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCud8, b);
}
void beta_Cle(double *f)
{
    const double CHB = c.CHB, CHD = c.CHD, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (27./4.*g1_2*g2_2 + 529./12.*g1_4)*Cle[k])
    SETM(m, (37./2.*g1_2 - 21./2.*g2_2 + 12.*tr_dD + 4.*tr_eE + 12.*tr_uU)*E[k] + 8.*EeE[k])
    slotT<0>(b, Cee_re, m);
    SETM(m, -2.*eE[k])
    slotT<2>(b, Cee_pEx_re, m);
    SETM(m, (103./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Cle, m);
    SETM(m, (13./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slotT<2>(b, Cle, m);
    SETM(m, -5./4.*eE[k])
    slot<3>(b, Cle_seEx, m);
    { Ten x;
      SETT(x, -5./4.*Cle_seEx[k] - 3./2.*Cll_sex_tE[k])
      SETM(m, -3./2.*Ee[k])
      slot<1>(x, Cle, m);
      SETM(m, 2.*eE[k])
      slot<3>(x, Cle, m);
      slotT<0>(b, x, Ee); }
    { Ten x;
      SETM(m, (5./4.*g1_2 - 39./4.*g2_2 + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*e[k] + 3.*eEe[k])
      setslotT<2>(x, Cll, m);
      slot<3>(b, x, E); }
    SETM(a, 7./4.*CHe[k])
    outer(b, EeEe, a);
    SETM(a, (-325./48.*g1_2 - 33./16.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHe[k] - 1./4.*CHe_peEx[k] - 3.*g1*CeB_pex[k] + 1./6.*g1_2*Ced_tr231[k] - 3./4.*Ced_tr23dDx[k] + 2./3.*g1_2*Cee_tr231[k] - 2.*Cee_tr23eEx[k] - 1./3.*g1_2*Ceu_tr231[k] + 3./4.*Ceu_tr23uUx[k] + 1./6.*g1_2*Cle_tr011[k] + 1./4.*Cle_tr01Eex[k] + Cle_tr12E_pex[k] - 3./4.*Cledq_tr23Dx_pex[k] + 3./4.*Clequ1_tr23ux_pex[k] - 1./6.*g1_2*Cqe_tr011[k] + 3./4.*Cqe_tr01Ddx[k] - 3./4.*Cqe_tr01Uux[k])
    SETM(m, -1./2.*e[k])
    slotT<0>(a, CHl3_rE, m);
    outer(b, Ee, a);
    SETM(a, (-3./2.*g1_2*g2_2 + 1./2.*g1_2*tr_dD + 1./2.*g1_2*tr_uU - 109./108.*g1_4)*CHe[k] - 31./36.*g1_2*CHe_peEx[k] - g1_3*CeB_pex[k] + (5.*g1_2*g2 - 9.*g2_3)*CeW_pex[k] + (4./3.*g1_2*g3_2 - 1./27.*g1_4)*Ced_tr231[k] - 1./2.*g1_2*Ced_tr23dDx[k] - 178./27.*g1_4*Cee_tr231[k] - 14./3.*g1_2*Cee_tr23eEx[k] + (-8./3.*g1_2*g3_2 - 115./27.*g1_4)*Ceu_tr231[k] + 3./2.*g1_2*Ceu_tr23uUx[k] + (3./4.*g1_2*g2_2 - 10./27.*g1_4 + 9./4.*g2_4)*Cle_tr011[k] - 1./2.*g1_2*Cle_tr01Eex[k] + (-3./4.*g1_2*g2_2 - 4./3.*g1_2*g3_2 - 23./27.*g1_4 + 27./4.*g2_4)*Cqe_tr011[k] + g1_2*Cqe_tr01Uux[k])
    { Mat x;
      SETM(x, 1./6.*g2_2*CHl3_rE[k] - g1*CeB_reE[k] - 5./9.*g1_2*Cle_tr12E[k] + 1./6.*g1_2*Cle_tr231_rE[k] + 1./3.*g1_2*Cledq_tr23Dx[k] - 1./3.*g1_2*Clequ1_tr23ux[k] + 1./3.*g1_2*Clequ3_tr23ux[k] + (-2./3.*g1_2 + 1./3.*g2_2)*Cll_tr121_rE[k] + g2_2*Clq3_tr231_rE[k])
      slotT<0>(a, x, e); }
    outer1r(b, a);
    SETM(a, -3./2.*CHl1[k] - 1./2.*CHl3[k])
    outer(b, a, eEeE);
    SETM(a, (53./8.*g1_2 + 51./8.*g2_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHl1[k] + 1./4.*CHl1_pEex[k] + 14./3.*g2_2*CHl3[k] + 3./4.*CHl3_pEex[k] + 3./2.*Cld_tr23dDx[k] + Cle_tr03ex_T_pEx[k] + 1./2.*Cle_tr23eEx[k] + 1./3.*g2_2*Cll_tr121[k] - 3./2.*Cll_tr12Ee[k] - Cll_tr23Eex[k] - 3./2.*Clq1_tr23Ddx[k] + 3./2.*Clq1_tr23Uux[k] + g2_2*Clq3_tr231[k] - 3./2.*Clu_tr23uUx[k])
    { Mat x;
      SETM(x, 1./4.*CHe_pEx[k] - 3./2.*g1*CeB[k] + 9./2.*g2*CeW[k] - 3./4.*Cledq_tr23Dx[k] + 3./4.*Clequ1_tr23ux[k])
      slot<1>(a, x, e); }
    addz1(a, -5./2.*g1_2*CHB - 3./4.*g1*g2*CHWB - 1./6.*g1_2*n_CHe_011.r, -1./6.*g1_2*n_CHe_011.i);
    outer(b, a, eE);
    SETM(a, (-3.*g1_2*g2_2 + g1_2*tr_dD + 1./3.*g1_2*tr_eE + g1_2*tr_uU - 92./27.*g1_4)*CHl1[k] - 1./36.*g1_2*CHl1_pEex[k] + (-7./6.*g1_2*g2_2 + 1./3.*g1_2*tr_eE)*CHl3[k] - 17./12.*g1_2*CHl3_pEex[k] + 9./2.*g1_3*CeB_re[k] + 5./2.*g1_2*g2*CeW_re[k] + (8./3.*g1_2*g3_2 + 109./27.*g1_4)*Cld_tr231[k] - g1_2*Cld_tr23dDx[k] - 10./9.*g1_2*Cle_tr03ex_T_pEx[k] + 199./27.*g1_4*Cle_tr231[k] - 5./3.*g1_2*Cle_tr23eEx[k] + 5./3.*g1_2*Cledq_tr23Dx_re[k] - 5./3.*g1_2*Clequ1_tr23ux_re[k] + (g1_2*g2_2 - 65./27.*g1_4)*Cll_tr121[k] - 2.*g1_2*Cll_tr12Ee[k] + (g1_2*g2_2 + 20./27.*g1_4)*Cll_tr231[k] - 8./3.*g1_2*Cll_tr23Eex[k] + (-3./2.*g1_2*g2_2 - 8./3.*g1_2*g3_2 - 112./27.*g1_4)*Clq1_tr231[k] + 2.*g1_2*Clq1_tr23Uux[k] - 9./2.*g1_2*g2_2*Clq3_tr231[k] + (-16./3.*g1_2*g3_2 - 128./27.*g1_4)*Clu_tr231[k] + 3.*g1_2*Clu_tr23uUx[k])
    { Mat x;
      SETM(x, -1./12.*g1_2*CHe_pEx[k] - 2.*g1*CeB_pEex[k] + 1./6.*g1_2*Ced_tr231_pEx[k] - 2./3.*g1_2*Cee_tr231_pEx[k] - 1./3.*g1_2*Ceu_tr231_pEx[k] + 1./6.*g1_2*Cle_tr011_pEx[k] + 19./3.*g1_2*Clequ3_tr23ux[k] - 1./6.*g1_2*Cqe_tr011_pEx[k])
      slot<1>(a, x, e); }
    addz1(a, 2./3.*g1_4*CHB + g1_3*g2*CHWB - 5.*g1_2*g2_3*CW + 1./18.*g1_4*n_CHe_011.r - 1./9.*g1_2*g2_2*n_CHl3_011.r + 2./3.*g1_3*n_CdB_01dx.r + 8./27.*g1_4*n_Cdd_031_121.r + 2.*g1_3*n_CeB_01ex.r - 1./9.*g1_4*n_Ced_011_231.r + 4./9.*g1_4*n_Cee_011_231.r + 2./9.*g1_4*n_Ceu_011_231.r - 1./9.*g1_4*n_Cle_011_231.r + (-2./9.*g1_2*g2_2 + 4./9.*g1_4)*n_Cll_031_121.r - 2./3.*g1_2*g2_2*n_Clq3_011_231.r + 1./9.*g1_4*n_Cqe_011_231.r + 4./27.*g1_4*n_Cqq1_031_121.r + 4./9.*g1_4*n_Cqq3_031_121.r - 10./3.*g1_3*n_CuB_01ux.r + 32./27.*g1_4*n_Cuu_031_121.r, 1./18.*g1_4*n_CHe_011.i - 1./9.*g1_2*g2_2*n_CHl3_011.i + 2./3.*g1_3*n_CdB_01dx.i + 8./27.*g1_4*n_Cdd_031_121.i + 2.*g1_3*n_CeB_01ex.i - 1./9.*g1_4*n_Ced_011_231.i + 4./9.*g1_4*n_Cee_011_231.i + 2./9.*g1_4*n_Ceu_011_231.i - 1./9.*g1_4*n_Cle_011_231.i + (-2./9.*g1_2*g2_2 + 4./9.*g1_4)*n_Cll_031_121.i - 2./3.*g1_2*g2_2*n_Clq3_011_231.i + 1./9.*g1_4*n_Cqe_011_231.i + 4./27.*g1_4*n_Cqq1_031_121.i + 4./9.*g1_4*n_Cqq3_031_121.i - 10./3.*g1_3*n_CuB_01ux.i + 32./27.*g1_4*n_Cuu_031_121.i);
    addz(a, -1./2.*g1_2*CHB + 9./4.*g1*g2*CHWB + 1./3.*g1_2*n_CHl3_011.r, 1./3.*g1_2*n_CHl3_011.i, Ee);
    outer1(b, a);
    zero(s);
    SETM(m, 7./4.*e[k])
    setslot<0>(a, CHe_T, m);
    { Mat x;
      SETM(x, -3./4.*CHl1_T[k] - 7./4.*CHl3_T[k])
      slotT<1>(a, x, e); }
    outer(s, EeE, a);
    SETM(a, (9.*g1_2 + 3.*g2_2 - tr_eE)*Cle_tr03ex[k] - 6.*Cle_tr03eEex[k])
    SETM(m, (155./72.*g1_2 - 3./8.*g2_2)*e[k] + 3./2.*eEe[k])
    slot<0>(a, CHe_T, m);
    SETM(m, (67./72.*g1_2 - 15./8.*g2_2)*e[k] - 3.*eEe[k])
    slotT<1>(a, CHl1_T, m);
    { Mat x;
      SETM(x, 7./9.*g1_2*Ced_tr231_T[k] - 9./2.*Ced_tr23dDx_T[k] + 34./9.*g1_2*Cee_tr231_T[k] - 2.*Cee_tr23eEx_T[k] - 14./9.*g1_2*Ceu_tr231_T[k] + 7./9.*g1_2*Cle_tr011_T[k] - 2.*Cle_tr01Eex_T[k] - 7./9.*g1_2*Cqe_tr011_T[k] - 9./2.*Cqe_tr01Ddx_T[k])
      SETM(m, 1./2.*eE[k])
      slotT<1>(x, CHe_T, m);
      slot<0>(a, x, e); }
    { Mat x;
      SETM(x, (-3./8.*g1_2 + 73./24.*g2_2)*CHl3_T[k] - 4./9.*g1_2*Cld_tr231_T[k] - 9./2.*Cld_tr23dDx_T[k] - 4./9.*g1_2*Cle_tr231_T[k] - 2.*Cle_tr23eEx_T[k] + (11./9.*g1_2 + 1./3.*g2_2)*Cll_tr121_T[k] - 8./9.*g1_2*Cll_tr231_T[k] - 2.*Cll_tr23Eex_T[k] + 4./9.*g1_2*Clq1_tr231_T[k] - 9./2.*Clq1_tr23Ddx_T[k] + 4.*g2_2*Clq3_tr231_T[k] - 27./2.*Clq3_tr23Ddx_T[k] + 8./9.*g1_2*Clu_tr231_T[k])
      SETM(m, -Ee[k])
      slot<0>(x, CHl1_T, m);
      slotT<1>(a, x, e); }
    outer(s, E, a);
    SETM(a, 3.*CeH[k])
    addz(a, 3./4.*CHD - 3./2.*CHbox, 0., E);
    outer(s, a, eEe_T);
    SETM(a, (-39./8.*g1*g2_2 + 12.*g1*tr_dD + 27./2.*g1*tr_uU + 441./8.*g1_3)*CeB[k] + 3./2.*g1*CeB_reE[k] + 3.*g1*CeB_pEex[k] - 3.*lambda*CeH[k] + (-75./8.*g1_2*g2 - 27./2.*g2*tr_uU + 69./8.*g2_3)*CeW[k] - 3./2.*g2*CeW_reE[k] + (-205./24.*g1_2 - 9./8.*g2_2 - 20.*g3_2 + 3./2.*tr_eE)*Cledq_tr23Dx[k] + 27./4.*Cledq_tr23DdDx[k] - 3./4.*Cledq_tr23UuDx[k] + (73./6.*g1_2 + 9./2.*g2_2 + 20.*g3_2 - 3./2.*tr_eE)*Clequ1_tr23ux[k] + 3./4.*Clequ1_tr23uDdx[k] - 27./4.*Clequ1_tr23uUux[k] + (165./2.*g1_2 + 99./2.*g2_2)*Clequ3_tr23ux[k])
    addz(a, 9./2.*g1_2*CHB + (-1./36.*g1_2 - 1./2.*lambda)*CHD + 3./2.*g2_2*CHW - 9./2.*g1*g2*CHWB + (-1./36.*g1_2 - 1./12.*g2_2 + 2.*lambda)*CHbox + 21./4.*g2_3*CW - n_CHd_01dDx.r + 1./9.*g1_2*n_CHd_011.r - 1./3.*n_CHe_01eEx.r + 1./9.*g1_2*n_CHe_011.r + 1./3.*n_CHl1_01Eex.r + 1./9.*g1_2*n_CHl1_011.r + n_CHl3_01Eex.r - 1./3.*g2_2*n_CHl3_011.r + n_CHq1_01Ddx.r - n_CHq1_01Uux.r - 1./9.*g1_2*n_CHq1_011.r + 3.*n_CHq3_01Ddx.r + 3.*n_CHq3_01Uux.r - g2_2*n_CHq3_011.r + n_CHu_01uUx.r - 2./9.*g1_2*n_CHu_011.r - 2.*n_CHud_01dUx.r - 13.*g1*n_CdB_01dx.r - 8.*g3*n_CdG_01dx.r + 9.*g2*n_CdW_01dx.r - 3.*g1*n_CeB_01ex.r + 3.*g2*n_CeW_01ex.r + 3./2.*n_Cledq_01ex_23Dx.r - 3./2.*n_Clequ1_01ex_23ux.r + 3.*n_Cqd1_03dx_12D.r + 4.*n_Cqd8_03dx_12D.r + 3.*n_Cqu1_03ux_12U.r + 4.*n_Cqu8_03ux_12U.r - 5./2.*g1*n_CuB_01ux.r - 8.*g3*n_CuG_01ux.r - 9./2.*g2*n_CuW_01ux.r, -n_CHd_01dDx.i + 1./9.*g1_2*n_CHd_011.i - 1./3.*n_CHe_01eEx.i + 1./9.*g1_2*n_CHe_011.i + 1./3.*n_CHl1_01Eex.i + 1./9.*g1_2*n_CHl1_011.i + n_CHl3_01Eex.i - 1./3.*g2_2*n_CHl3_011.i + n_CHq1_01Ddx.i - n_CHq1_01Uux.i - 1./9.*g1_2*n_CHq1_011.i + 3.*n_CHq3_01Ddx.i + 3.*n_CHq3_01Uux.i - g2_2*n_CHq3_011.i + n_CHu_01uUx.i - 2./9.*g1_2*n_CHu_011.i - 2.*n_CHud_01dUx.i - 13.*g1*n_CdB_01dx.i - 8.*g3*n_CdG_01dx.i + 9.*g2*n_CdW_01dx.i - 3.*g1*n_CeB_01ex.i + 3.*g2*n_CeW_01ex.i + 3./2.*n_Cledq_01ex_23Dx.i - 3./2.*n_Clequ1_01ex_23ux.i + 3.*n_Cqd1_03dx_12D.i + 4.*n_Cqd8_03dx_12D.i + 3.*n_Cqu1_03ux_12U.i + 4.*n_Cqu8_03ux_12U.i - 5./2.*g1*n_CuB_01ux.i - 8.*g3*n_CuG_01ux.i - 9./2.*g2*n_CuW_01ux.i, E);
    outer(s, a, e_T);
    permute<0, 3, 1, 2>(b, s);
    SETM(m, (11./8.*g1_2 - 15./8.*g2_2 + 15./2.*tr_dD + 5./2.*tr_eE + 15./2.*tr_uU)*E[k] + 5./2.*EeE[k])
    setslot<1>(s, Cll_sex, m);
    { Ten x;
      { Ten y;
        SETT(y, -Cll_sex[k])
        SETM(m, -2.*e[k])
        slot<3>(y, Cle, m);
        setslotT<0>(x, y, Ee); }
      slot<1>(s, x, E); }
    permute<0, 3, 2, 1>(b, s);
    SETM(m, (-11./8.*g1_2 + 15./8.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*E[k] + 1./2.*EeE[k])
    setslotT<2>(s, Cle_pex, m);
    { Ten x;
      SETT(x, 1./4.*Cle_peEex[k])
      SETM(m, -5./4.*eE[k])
      slot<3>(x, Cle_pex, m);
      slotT<2>(s, x, E); }
    permute<2, 1, 0, 3>(b, s);
    SETM(m, -1./4.*e[k])
    setslotT<0>(s, Cle_rE_sEx_te, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iCle, b);
}
void beta_Clu(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-9./2.*g1_2*g2_2 - 8.*g1_2*g3_2 - 287./9.*g1_4)*Clu[k])
    SETM(m, -1./4.*uD[k])
    slotT<2>(b, Cld_tdU, m);
    SETM(m, (53./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*u[k] + 1./2.*uDd[k] + 3./2.*uUu[k])
    slotT<2>(b, Clq1_tU, m);
    SETM(m, (-57./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Clu, m);
    SETM(m, -1./4.*uDdU[k] + (-23./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<2>(b, Clu, m);
    SETM(m, -5./4.*uU[k])
    slot<3>(b, Clu_suUx, m);
    { Ten x;
      SETT(x, 3./8.*Cledq_suDx_tU[k])
      SETM(m, (-47./16.*g1_2 - 33./16.*g2_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*E[k] + 3./2.*EeE[k])
      slotT<0>(x, Ceu, m);
      SETM(m, -2.*uU[k])
      slotT<2>(x, Ceu_pEx, m);
      SETM(m, (62./9.*g1_2 + 3./2.*g2_2 + 8./3.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*u[k] + 3./8.*uDd[k] + 1./8.*uUu[k])
      slotT<2>(x, Clequ1, m);
      SETM(m, (-74./9.*g1_2 - 36.*g2_2 - 8./3.*g3_2 + 30.*tr_dD + 10.*tr_eE + 30.*tr_uU)*u[k] + uDd[k] + 5.*uUu[k])
      slotT<2>(x, Clequ3, m);
      slot<1>(b, x, e); }
    { Ten x;
      { Ten y;
        SETT(y, 5./8.*Clequ1_tuU[k] + 5./4.*Clequ1_pEex[k] - Clequ3_tuU[k] - 2.*Clequ3_pEex[k])
        setslot<1>(x, y, e); }
      { Ten y;
        SETT(y, 1./4.*Clequ1[k] + 10.*Clequ3[k])
        slot<1>(x, y, eEe); }
      { Ten y;
        SETT(y, -2.*Clq1_pEex[k] + 33./4.*g2_2*Clq3[k] + 6.*Clq3_pEex[k])
        slot<3>(x, y, U); }
      slotT<2>(b, x, u); }
    { Ten x;
      SETT(x, -Clu_suUx[k])
      SETM(m, -5./4.*Ee[k])
      slot<1>(x, Clu, m);
      SETM(m, -7./2.*uU[k])
      slot<3>(x, Clu, m);
      slotT<0>(b, x, Ee); }
    SETM(a, 3./2.*CHu[k])
    outer(b, EeEe, a);
    SETM(a, (179./48.*g1_2 - 33./16.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHu[k] - 1./4.*CHu_puUx[k] - 3./4.*CHud_rdU[k] - 41./4.*g1*CuB_pux[k] - 4.*g3*CuG_pux[k] - 57./4.*g2*CuW_pux[k] - 1./4.*Ceu_tr01eEx[k] + 1./4.*Clequ1_tr01ex_pux[k] + 1./4.*Clu_tr01Eex[k] + 3./4.*Cqu1_tr01Ddx[k] - 3./4.*Cqu1_tr01Uux[k] - 1./8.*Cquqd1_tr03dx_T_pux[k] - 3./4.*Cquqd1_tr23dx_pux[k] - 1./6.*Cquqd8_tr03dx_T_pux[k] - 3./4.*Cud1_tr23dDx[k] + 3./2.*Cuu_tr12uU[k] + 3./2.*Cuu_tr23uUx[k])
    outer(b, Ee, a);
    SETM(a, (-3./2.*g1_2*g2_2 + 1./2.*g1_2*tr_dD + 1./6.*g1_2*tr_eE + 1./2.*g1_2*tr_uU + 200./243.*g1_4)*CHu[k] - 101./108.*g1_2*CHu_puUx[k] - 55./108.*g1_2*CHud_rdU[k] - 1001./486.*g1_4*Ceu_tr011[k] - 5./6.*g1_2*Ceu_tr01eEx[k] + (3./4.*g1_2*g2_2 + 107./243.*g1_4 + 9./4.*g2_4)*Clu_tr011[k] - 2./3.*g1_2*Clu_tr01Eex[k] + (-3./4.*g1_2*g2_2 - 4./3.*g1_2*g3_2 + 586./243.*g1_4 + 27./4.*g2_4)*Cqu1_tr011[k] + g1_2*Cqu1_tr01Uux[k] + 416./243.*g1_2*g3_2*Cqu8_tr011[k] - 1./9.*g1_2*Cqu8_tr01Uux[k] + 1./9.*g1_2*Cquqd1_tr23dx_pux[k] + (4./3.*g1_2*g3_2 - 1019./486.*g1_4)*Cud1_tr231[k] - 1./2.*g1_2*Cud1_tr23dDx[k] + 91./243.*g1_2*g3_2*Cud8_tr231[k] + (-152./243.*g1_2*g3_2 + 496./729.*g1_4)*Cuu_tr121[k] + 17./9.*g1_2*Cuu_tr12uU[k] + (-4.*g1_2*g3_2 + 472./243.*g1_4)*Cuu_tr231[k] + 3.*g1_2*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, (-16./3.*g1*g3_2 - 44./27.*g1_3)*CuB[k] - g1*CuB_ruU[k] - 52./27.*g1_2*g3*CuG[k] + (-7./3.*g1_2*g2 - 9.*g2_3)*CuW[k] - 1./27.*g1_2*Clequ1_tr01ex[k] - g1_2*Clequ3_tr01ex[k] + 2./9.*g1_2*Cqq1_tr121_rU[k] + 2./3.*g1_2*Cqq3_tr121_rU[k] - 2./27.*g1_2*Cqu1_tr12U[k] + 46./81.*g1_2*Cqu8_tr12U[k] - 1./9.*g1_2*Cqu8_tr231_rU[k] - 7./108.*g1_2*Cquqd1_tr03dx_T[k] - 7./81.*g1_2*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer1r(b, a);
    SETM(a, 3./2.*CHl1[k])
    outer(b, a, uUuU);
    SETM(a, (299./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHl1[k] - 1./4.*CHl1_pEex[k] + 9./2.*g2_2*CHl3[k] - 3./4.*CHl3_pEex[k] + 101./12.*g1*CeB_re[k] - 39./4.*g2*CeW_re[k] - 3./2.*Cld_tr23dDx[k] - 1./2.*Cle_tr23eEx[k] - 3./4.*Cledq_tr23Dx_re[k] + 3./4.*Clequ1_tr23ux_re[k] + 3./2.*Cll_tr12Ee[k] + Cll_tr23Eex[k] + 3./2.*Clq1_tr23Ddx[k] - 3./2.*Clq1_tr23Uux[k] + 3./2.*Clu_tr23uUx[k])
    addz1(a, 11./6.*g1_2*CHB + 3./4.*g1*g2*CHWB, 0.);
    outer(b, a, uU);
    SETM(a, (2.*g1_2*g2_2 - 2./3.*g1_2*tr_dD - 2./9.*g1_2*tr_eE - 2./3.*g1_2*tr_uU - 71./81.*g1_4)*CHl1[k] + 1./54.*g1_2*CHl1_pEex[k] + (7./9.*g1_2*g2_2 - 2./9.*g1_2*tr_eE)*CHl3[k] + 17./18.*g1_2*CHl3_pEex[k] + 31./3.*g1_3*CeB_re[k] + (-16./9.*g1_2*g3_2 + 292./81.*g1_4 + 4.*g3_4)*Cld_tr231[k] + 2./3.*g1_2*Cld_tr23dDx[k] + 20./27.*g1_2*Cle_tr03ex_T_pEx[k] + 472./81.*g1_4*Cle_tr231[k] + 10./9.*g1_2*Cle_tr23eEx[k] - 10./9.*g1_2*Cledq_tr23Dx_re[k] + 10./9.*g1_2*Clequ1_tr23ux_re[k] + (-2./3.*g1_2*g2_2 + 10./81.*g1_4)*Cll_tr121[k] + 4./3.*g1_2*Cll_tr12Ee[k] + (-2./3.*g1_2*g2_2 + 80./81.*g1_4)*Cll_tr231[k] + 16./9.*g1_2*Cll_tr23Eex[k] + (g1_2*g2_2 + 16./9.*g1_2*g3_2 - 196./81.*g1_4 - 8.*g3_4)*Clq1_tr231[k] - 4./3.*g1_2*Clq1_tr23Uux[k] + 3.*g1_2*g2_2*Clq3_tr231[k] + (32./9.*g1_2*g3_2 + 316./81.*g1_4 + 4.*g3_4)*Clu_tr231[k] - 2.*g1_2*Clu_tr23uUx[k])
    { Mat x;
      SETM(x, 4./3.*g1*CeB_pEex[k] - 5./3.*g1_2*g2*CeW[k] + 8./9.*g1_2*Cee_tr231_pEx[k] - 38./9.*g1_2*Clequ3_tr23ux[k])
      slot<1>(a, x, e); }
    addz1(a, 80./9.*g1_2*g3_3*CG - 4./9.*g1_4*CHB - 2./3.*g1_3*g2*CHWB + 10./3.*g1_2*g2_3*CW + 2./27.*g1_2*g2_2*n_CHl3_011.r - 4./9.*g1_3*n_CdB_01dx.r - 16./81.*g1_4*n_Cdd_031_121.r - 4./3.*g1_3*n_CeB_01ex.r - 16./27.*g1_4*n_Cee_011_231.r + (4./27.*g1_2*g2_2 - 8./27.*g1_4)*n_Cll_031_121.r + 4./9.*g1_2*g2_2*n_Clq3_011_231.r - 8./81.*g1_4*n_Cqq1_031_121.r - 8./27.*g1_4*n_Cqq3_031_121.r + 2./27.*g1_2*g3_2*n_Cqu8_011_231.r + 20./9.*g1_3*n_CuB_01ux.r + 1./27.*g1_2*g3_2*n_Cud8_011_231.r + (4./27.*g1_2*g3_2 - 64./81.*g1_4)*n_Cuu_031_121.r, 2./27.*g1_2*g2_2*n_CHl3_011.i - 4./9.*g1_3*n_CdB_01dx.i - 16./81.*g1_4*n_Cdd_031_121.i - 4./3.*g1_3*n_CeB_01ex.i - 16./27.*g1_4*n_Cee_011_231.i + (4./27.*g1_2*g2_2 - 8./27.*g1_4)*n_Cll_031_121.i + 4./9.*g1_2*g2_2*n_Clq3_011_231.i - 8./81.*g1_4*n_Cqq1_031_121.i - 8./27.*g1_4*n_Cqq3_031_121.i + 2./27.*g1_2*g3_2*n_Cqu8_011_231.i + 20./9.*g1_3*n_CuB_01ux.i + 1./27.*g1_2*g3_2*n_Cud8_011_231.i + (4./27.*g1_2*g3_2 - 64./81.*g1_4)*n_Cuu_031_121.i);
    addz(a, 1./3.*g1_2*CHB - 3./2.*g1*g2*CHWB - 2./9.*g1_2*n_CHl3_011.r, -2./9.*g1_2*n_CHl3_011.i, Ee);
    outer1(b, a);
    { Ten x;
      SETM(m, -3./2.*U[k])
      setslot<1>(x, Cqe_sEx_te, m);
      setslotT<0>(s, x, u); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iClu, b);
}
void beta_Cld(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (9./4.*g1_2*g2_2 + 4.*g1_2*g3_2 + 475./36.*g1_4)*Cld[k])
    SETM(m, (39./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Cld, m);
    SETM(m, (61./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Cld, m);
    SETM(m, -5./4.*Ee[k])
    slot<1>(b, Cld_pEex, m);
    SETM(m, 2.*dD[k])
    slot<3>(b, Cld_pEex, m);
    SETM(m, -1./4.*uD[k])
    slot<3>(b, Clu_sdUx, m);
    { Ten x;
      SETT(x, (13./16.*g1_2 - 33./16.*g2_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*Ced_pEx[k] + 3./2.*Ced_pEeEx[k])
      SETM(m, 1./8.*DdD[k] + 3./8.*UuD[k])
      slot<3>(x, Cledq, m);
      { Ten y;
        SETT(y, 5./8.*Cledq_sdDx[k] + 5./4.*Cledq_pEex[k])
        slot<3>(x, y, D); }
      { Ten y;
        { Ten z;
          SETT(z, 3./8.*Clequ1[k] - 4.*Clequ3[k])
          setslotT<2>(y, z, d); }
        slot<3>(x, y, uD); }
      slot<1>(b, x, e); }
    { Ten x;
      SETT(x, -7./4.*Cld_pEex[k])
      SETM(m, -1./4.*e[k])
      slot<1>(x, Ced_pEx, m);
      SETM(m, -5./4.*dD[k])
      slot<3>(x, Cld, m);
      slotT<2>(b, x, dD); }
    { Ten x;
      SETM(m, (-163./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*e[k] + 1./4.*eEe[k])
      setslot<1>(x, Cledq, m);
      SETM(m, (-283./72.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*d[k] + 3./2.*dDd[k])
      slotT<2>(x, Clq1, m);
      { Ten y;
        SETT(y, -1./4.*Clq1_pEex[k] + 33./4.*g2_2*Clq3[k] - 3./4.*Clq3_pEex[k])
        slotT<2>(x, y, d); }
      slot<3>(b, x, D); }
    { Ten x;
      SETM(m, 1./2.*d[k])
      setslotT<2>(x, Clq1, m);
      slot<3>(b, x, UuD); }
    SETM(a, 3./2.*CHd[k])
    outer(b, EeEe, a);
    SETM(a, (-121./48.*g1_2 - 33./16.*g2_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHd[k] - 1./4.*CHd_pdDx[k] + 3./4.*CHud_pdUx[k] - g1*CdB_pdx[k] + 4.*g3*CdG_pdx[k] - 3./2.*Cdd_tr12dD[k] - 3./2.*Cdd_tr23dDx[k] - 1./4.*Ced_tr01eEx[k] + 1./4.*Cld_tr01Eex[k] + 1./4.*Cledq_tr01ex_rD[k] + 3./4.*Cqd1_tr01Ddx[k] - 3./4.*Cqd1_tr01Uux[k] + 3./4.*Cquqd1_tr01ux_pdx[k] + 1./8.*Cquqd1_tr12u_pdx[k] + 1./6.*Cquqd8_tr12u_pdx[k] + 3./4.*Cud1_tr01uUx[k])
    outer(b, Ee, a);
    SETM(a, (-3./2.*g1_2*g2_2 + 1./2.*g1_2*tr_dD + 1./6.*g1_2*tr_eE + 1./2.*g1_2*tr_uU - 853./972.*g1_4)*CHd[k] - 73./108.*g1_2*CHd_pdDx[k] + 59./108.*g1_2*CHud_pdUx[k] + (-16./3.*g1*g3_2 - 17./27.*g1_3)*CdB_pdx[k] - 28./27.*g1_2*g3*CdG_pdx[k] + (76./243.*g1_2*g3_2 - 224./729.*g1_4)*Cdd_tr121[k] - 7./9.*g1_2*Cdd_tr12dD[k] + (2.*g1_2*g3_2 + 22./243.*g1_4)*Cdd_tr231[k] - g1_2*Cdd_tr23dDx[k] - 34./243.*g1_4*Ced_tr011[k] - 5./6.*g1_2*Ced_tr01eEx[k] + (3./4.*g1_2*g2_2 + 209./243.*g1_4 + 9./4.*g2_4)*Cld_tr011[k] - 2./3.*g1_2*Cld_tr01Eex[k] - 5./27.*g1_2*Cledq_tr01ex_rD[k] + (-3./4.*g1_2*g2_2 - 4./3.*g1_2*g3_2 - 110./243.*g1_4 + 27./4.*g2_4)*Cqd1_tr011[k] + g1_2*Cqd1_tr01Uux[k] + 10./27.*g1_2*Cqd1_tr12D_pdx[k] + 89./243.*g1_2*g3_2*Cqd8_tr011[k] + 1./18.*g1_2*Cqd8_tr01Ddx[k] - 5./9.*g1_2*Cquqd1_tr01ux_pdx[k] + (-8./3.*g1_2*g3_2 - 967./243.*g1_4)*Cud1_tr011[k] + 3./2.*g1_2*Cud1_tr01uUx[k] - 37./486.*g1_2*g3_2*Cud8_tr011[k])
    { Mat x;
      SETM(x, -g1*CdB_rdD[k] + (-1./3.*g1_2*g2 - 9.*g2_3)*CdW[k] + 13./81.*g1_2*Cqd8_tr12D[k] + 1./18.*g1_2*Cqd8_tr231_rD[k] + 2./9.*g1_2*Cqq1_tr121_rD[k] + 2./3.*g1_2*Cqq3_tr121_rD[k] - 1./108.*g1_2*Cquqd1_tr12u[k] - 1./81.*g1_2*Cquqd8_tr12u[k])
      slotT<0>(a, x, d); }
    outer1r(b, a);
    SETM(a, -3./2.*CHl1[k])
    outer(b, a, dDdD);
    SETM(a, (253./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHl1[k] + 1./4.*CHl1_pEex[k] + 9./2.*g2_2*CHl3[k] + 3./4.*CHl3_pEex[k] - 3./2.*g1*CeB_re[k] + 9./2.*g2*CeW_re[k] + 3./2.*Cld_tr23dDx[k] + 1./2.*Cle_tr23eEx[k] + 3./4.*Cledq_tr23Dx_re[k] - 3./4.*Clequ1_tr23ux_re[k] - 3./2.*Cll_tr12Ee[k] - Cll_tr23Eex[k] - 3./2.*Clq1_tr23Ddx[k] + 3./2.*Clq1_tr23Uux[k] - 3./2.*Clu_tr23uUx[k])
    addz1(a, -7./6.*g1_2*CHB - 3./4.*g1*g2*CHWB, 0.);
    outer(b, a, dD);
    SETM(a, (-g1_2*g2_2 + 1./3.*g1_2*tr_dD + 1./9.*g1_2*tr_eE + 1./3.*g1_2*tr_uU - 41./81.*g1_4)*CHl1[k] - 1./108.*g1_2*CHl1_pEex[k] + (-7./18.*g1_2*g2_2 + 1./9.*g1_2*tr_eE)*CHl3[k] - 17./36.*g1_2*CHl3_pEex[k] + (8./9.*g1_2*g3_2 + 7./81.*g1_4 + 4.*g3_4)*Cld_tr231[k] - 1./3.*g1_2*Cld_tr23dDx[k] - 10./27.*g1_2*Cle_tr03ex_T_pEx[k] + 25./81.*g1_4*Cle_tr231[k] - 5./9.*g1_2*Cle_tr23eEx[k] - 5./9.*g1_2*Clequ1_tr23ux_re[k] + (1./3.*g1_2*g2_2 - 41./81.*g1_4)*Cll_tr121[k] - 2./3.*g1_2*Cll_tr12Ee[k] + (1./3.*g1_2*g2_2 - 4./81.*g1_4)*Cll_tr231[k] - 8./9.*g1_2*Cll_tr23Eex[k] + (-1./2.*g1_2*g2_2 - 8./9.*g1_2*g3_2 - 28./81.*g1_4 - 8.*g3_4)*Clq1_tr231[k] + 2./3.*g1_2*Clq1_tr23Uux[k] - 3./2.*g1_2*g2_2*Clq3_tr231[k] + (-16./9.*g1_2*g3_2 - 140./81.*g1_4 + 4.*g3_4)*Clu_tr231[k] + g1_2*Clu_tr23uUx[k])
    { Mat x;
      SETM(x, -7./6.*g1_3*CeB[k] - 2./3.*g1*CeB_pEex[k] + 5./6.*g1_2*g2*CeW[k] - 4./9.*g1_2*Cee_tr231_pEx[k] + 5./9.*g1_2*Cledq_tr23Dx[k] + 19./9.*g1_2*Clequ3_tr23ux[k])
      slot<1>(a, x, e); }
    addz1(a, -40./9.*g1_2*g3_3*CG + 2./9.*g1_4*CHB + 1./3.*g1_3*g2*CHWB - 5./3.*g1_2*g2_3*CW - 1./27.*g1_2*g2_2*n_CHl3_011.r + 2./9.*g1_3*n_CdB_01dx.r + (-2./27.*g1_2*g3_2 + 8./81.*g1_4)*n_Cdd_031_121.r + 2./3.*g1_3*n_CeB_01ex.r + 8./27.*g1_4*n_Cee_011_231.r + (-2./27.*g1_2*g2_2 + 4./27.*g1_4)*n_Cll_031_121.r - 2./9.*g1_2*g2_2*n_Clq3_011_231.r - 1./27.*g1_2*g3_2*n_Cqd8_011_231.r + 4./81.*g1_4*n_Cqq1_031_121.r + 4./27.*g1_4*n_Cqq3_031_121.r - 10./9.*g1_3*n_CuB_01ux.r - 1./54.*g1_2*g3_2*n_Cud8_011_231.r + 32./81.*g1_4*n_Cuu_031_121.r, -1./27.*g1_2*g2_2*n_CHl3_011.i + 2./9.*g1_3*n_CdB_01dx.i + (-2./27.*g1_2*g3_2 + 8./81.*g1_4)*n_Cdd_031_121.i + 2./3.*g1_3*n_CeB_01ex.i + 8./27.*g1_4*n_Cee_011_231.i + (-2./27.*g1_2*g2_2 + 4./27.*g1_4)*n_Cll_031_121.i - 2./9.*g1_2*g2_2*n_Clq3_011_231.i - 1./27.*g1_2*g3_2*n_Cqd8_011_231.i + 4./81.*g1_4*n_Cqq1_031_121.i + 4./27.*g1_4*n_Cqq3_031_121.i - 10./9.*g1_3*n_CuB_01ux.i - 1./54.*g1_2*g3_2*n_Cud8_011_231.i + 32./81.*g1_4*n_Cuu_031_121.i);
    addz(a, -1./6.*g1_2*CHB + 3./4.*g1*g2*CHWB + 1./9.*g1_2*n_CHl3_011.r, 1./9.*g1_2*n_CHl3_011.i, Ee);
    outer1(b, a);
    SETM(m, -1./2.*d[k])
    setslotT<0>(s, Cqe_rD_sEx_te, m);
    permute<2, 3, 0, 1>(b, s);
    store(f, iCld, b);
}
void beta_Cqe(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHWB = c.CHWB, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-9./4.*g1_2*g2_2 - 4.*g1_2*g3_2 - 589./36.*g1_4)*Cqe[k])
    SETM(m, (439./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-437./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqe, m);
    SETM(m, (-19./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slotT<2>(b, Cqe, m);
    SETM(m, 2.*Dd[k] - 7./2.*Uu[k])
    slotT<0>(b, Cqe_teE, m);
    SETM(m, -5./4.*Dd[k] + Uu[k])
    slot<1>(b, Cqe_pDdx, m);
    SETM(m, -5./4.*Uu[k])
    slot<1>(b, Cqe_pUux, m);
    { Ten x;
      SETT(x, -5./4.*Cqe_teE[k] - 7./4.*Cqe_pDdx[k] - Cqe_pUux[k])
      slotT<2>(b, x, eE); }
    SETM(a, -3./2.*CHe[k])
    outer(b, UuUu, a);
    SETM(a, (-305./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHe[k] + 1./4.*CHe_peEx[k] + 83./12.*g1*CeB_pex[k] - 57./4.*g2*CeW_pex[k] + 3./4.*Ced_tr23dDx[k] + 2.*Cee_tr23eEx[k] - 3./4.*Ceu_tr23uUx[k] - 1./4.*Cle_tr01Eex[k] - 3./4.*Cledq_tr23Dx_pex[k] + 3./4.*Clequ1_tr23ux_pex[k] - 3./4.*Cqe_tr01Ddx[k] + 3./4.*Cqe_tr01Uux[k])
    outer(b, Uu, a);
    SETM(a, 3./2.*CHe[k])
    outer(b, DdDd, a);
    SETM(a, (-139./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHe[k] - 1./4.*CHe_peEx[k] - 3.*g1*CeB_pex[k] - 3./4.*Ced_tr23dDx[k] - 2.*Cee_tr23eEx[k] + 3./4.*Ceu_tr23uUx[k] + 1./4.*Cle_tr01Eex[k] + 3./4.*Cledq_tr23Dx_pex[k] - 3./4.*Clequ1_tr23ux_pex[k] + 3./4.*Cqe_tr01Ddx[k] - 3./4.*Cqe_tr01Uux[k])
    outer(b, Dd, a);
    SETM(a, (1./2.*g1_2*g2_2 - 1./6.*g1_2*tr_dD - 1./6.*g1_2*tr_uU - 95./324.*g1_4)*CHe[k] + 31./108.*g1_2*CHe_peEx[k] + 5./3.*g1_3*CeB_pex[k] + (-4./9.*g1_2*g3_2 + 49./81.*g1_4 - 4.*g3_4)*Ced_tr231[k] + 1./6.*g1_2*Ced_tr23dDx[k] + 154./81.*g1_4*Cee_tr231[k] + 14./9.*g1_2*Cee_tr23eEx[k] + (8./9.*g1_2*g3_2 - 89./81.*g1_4 - 4.*g3_4)*Ceu_tr231[k] - 1./2.*g1_2*Ceu_tr23uUx[k] + (-1./4.*g1_2*g2_2 + 103./81.*g1_4 + 9./4.*g2_4)*Cle_tr011[k] + 1./6.*g1_2*Cle_tr01Eex[k] + 5./27.*g1_2*Cle_tr12E_pex[k] - 1./9.*g1_2*Cledq_tr23Dx_pex[k] + 1./9.*g1_2*Clequ1_tr23ux_pex[k] + (1./4.*g1_2*g2_2 + 4./9.*g1_2*g3_2 - 34./81.*g1_4 + 27./4.*g2_4 + 8.*g3_4)*Cqe_tr011[k] - 1./3.*g1_2*Cqe_tr01Uux[k])
    { Mat x;
      SETM(x, 1./3.*g1*CeB_reE[k] + (-5./3.*g1_2*g2 - 9.*g2_3)*CeW[k] - 1./18.*g1_2*Cle_tr231_rE[k] - 1./9.*g1_2*Clequ3_tr23ux[k] + 2./9.*g1_2*Cll_tr121_rE[k])
      slotT<0>(a, x, e); }
    outer1r(b, a);
    SETM(a, -3./2.*CHq1[k])
    outer(b, a, eEeE);
    SETM(a, (-97./24.*g1_2 + 51./8.*g2_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHq1[k] + 1./4.*CHq1_pDdx[k] + 1./4.*CHq1_pUux[k] + 9./2.*g2_2*CHq3[k] + 3./4.*CHq3_pDdx[k] - 3./4.*CHq3_pUux[k] + 1./2.*g1*CdB_rd[k] + 4.*g3*CdG_rd[k] + 9./2.*g2*CdW_rd[k] - 47./4.*g1*CuB_ru[k] - 4.*g3*CuG_ru[k] - 39./4.*g2*CuW_ru[k] + 1./4.*Cledq_tr01ex_pDx[k] + 1./4.*Clequ1_tr01ex_ru[k] - 1./2.*Clq1_tr01Eex[k] + 3./2.*Cqd1_tr23dDx[k] + 1./2.*Cqe_tr23eEx[k] - 3./2.*Cqq1_tr12Dd[k] + 3./2.*Cqq1_tr12Uu[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq1_tr23Uux[k] - 9./2.*Cqq3_tr12Dd[k] + 9./2.*Cqq3_tr12Uu[k] - 3./2.*Cqu1_tr23uUx[k] + 3./4.*Cquqd1_tr01ux_rd[k] - 1./8.*Cquqd1_tr03dx_T_ru[k] + 1./8.*Cquqd1_tr12u_rd[k] - 3./4.*Cquqd1_tr23dx_ru[k] - 1./6.*Cquqd8_tr03dx_T_ru[k] + 1./6.*Cquqd8_tr12u_rd[k])
    addz1(a, 5./6.*g1_2*CHB + 1./4.*g1*g2*CHWB + 1./18.*g1_2*n_CHe_011.r, 1./18.*g1_2*n_CHe_011.i);
    outer(b, a, eE);
    SETM(a, (-3.*g1_2*g2_2 + g1_2*tr_dD + 1./3.*g1_2*tr_eE + g1_2*tr_uU - 2./243.*g1_4)*CHq1[k] - 59./108.*g1_2*CHq1_pDdx[k] - 31./108.*g1_2*CHq1_pUux[k] + 23./54.*g1_2*g2_2*CHq3[k] - 59./36.*g1_2*CHq3_pDdx[k] + 31./36.*g1_2*CHq3_pUux[k] + (-16./3.*g1*g3_2 + 215./54.*g1_3)*CdB_rd[k] + 68./27.*g1_2*g3*CdG_rd[k] + 7./6.*g1_2*g2*CdW_rd[k] + 7./27.*g1_2*Cledq_tr01ex_pDx[k] + (3./2.*g1_2*g2_2 - 908./243.*g1_4)*Clq1_tr011[k] - 4./3.*g1_2*Clq1_tr01Eex[k] + 7./54.*g1_2*g2_2*Clq3_tr011[k] + (8./3.*g1_2*g3_2 + 325./243.*g1_4)*Cqd1_tr231[k] - g1_2*Cqd1_tr23dDx[k] - 328./243.*g1_2*g3_2*Cqd8_tr231[k] - 1./18.*g1_2*Cqd8_tr23dDx[k] + 1927./243.*g1_4*Cqe_tr231[k] - 5./3.*g1_2*Cqe_tr23eEx[k] + (29./27.*g1_2*g2_2 - 22./243.*g1_2*g3_2 - 79./729.*g1_4)*Cqq1_tr121[k] + 2./9.*g1_2*Cqq1_tr12Dd[k] + 8./9.*g1_2*Cqq1_tr12Uu[k] + (-3.*g1_2*g2_2 - 4.*g1_2*g3_2 + 124./243.*g1_4)*Cqq1_tr231[k] + 4.*g1_2*Cqq1_tr23Uux[k] + (-83./27.*g1_2*g2_2 - 22./81.*g1_2*g3_2 - 79./243.*g1_4)*Cqq3_tr121[k] + 2./3.*g1_2*Cqq3_tr12Dd[k] + 8./3.*g1_2*Cqq3_tr12Uu[k] + 43./9.*g1_2*g2_2*Cqq3_tr231[k] + 22./27.*g1_2*Cqu1_tr03ux_T_pUx[k] + (-16./3.*g1_2*g3_2 + 2536./243.*g1_4)*Cqu1_tr231[k] + 3.*g1_2*Cqu1_tr23uUx[k] - 1./18.*g1_2*Cqu8_tr011_pUx_ru[k] + 203./162.*g1_2*Cqu8_tr03ux_T_pUx[k] + 860./243.*g1_2*g3_2*Cqu8_tr231[k] - 1./18.*g1_2*Cqu8_tr23uUx[k] + 7./9.*g1_2*Cquqd1_tr01ux_rd[k] + 11./108.*g1_2*Cquqd1_tr12u_rd[k] - 1./36.*g1_2*Cquqd8_tr01ux_rd[k] - 55./324.*g1_2*Cquqd8_tr03dx_T_ru[k] + 17./324.*g1_2*Cquqd8_tr12u_rd[k] - 1./36.*g1_2*Cquqd8_tr23dx_ru[k] + 8./9.*g1_2*Cuu_tr121_pUx_ru[k])
    SETM(m, -2.*g1*Dd[k] + g1*Uu[k])
    slotT<0>(a, CdB_rd, m);
    { Mat x;
      SETM(x, (-16./3.*g1*g3_2 - 571./54.*g1_3)*CuB[k] + g1*CuB_pDdx[k] - 2.*g1*CuB_pUux[k] - 148./27.*g1_2*g3*CuG[k] - 11./6.*g1_2*g2*CuW[k] + 11./27.*g1_2*Clequ1_tr01ex[k] - 3.*g1_2*Clequ3_tr01ex[k] - 7./108.*g1_2*Cquqd1_tr03dx_T[k] - 11./9.*g1_2*Cquqd1_tr23dx[k])
      slot<1>(a, x, u); }
    { Mat x;
      SETM(x, -4./9.*g1_2*Cdd_tr121_rd[k] - 14./27.*g1_2*Cqd1_tr03dx_T[k] - 85./162.*g1_2*Cqd8_tr03dx_T[k])
      SETM(m, -1./18.*g1_2*d[k])
      slot<1>(x, Cqd8_tr011, m);
      slotT<0>(a, x, D); }
    addz1(a, 40./9.*g1_2*g3_3*CG - 2./9.*g1_4*CHB - 1./3.*g1_3*g2*CHWB + 5./3.*g1_2*g2_3*CW - 1./54.*g1_4*n_CHe_011.r - 2./9.*g1_3*n_CdB_01dx.r - 8./81.*g1_4*n_Cdd_031_121.r - 2./3.*g1_3*n_CeB_01ex.r + 1./27.*g1_4*n_Ced_011_231.r - 4./27.*g1_4*n_Cee_011_231.r - 2./27.*g1_4*n_Ceu_011_231.r + 1./27.*g1_4*n_Cle_011_231.r - 4./27.*g1_4*n_Cll_031_121.r + 1./27.*g1_2*g3_2*n_Cqd8_011_231.r - 1./27.*g1_4*n_Cqe_011_231.r + (4./27.*g1_2*g3_2 - 4./81.*g1_4)*n_Cqq1_031_121.r + (4./9.*g1_2*g3_2 - 4./27.*g1_4)*n_Cqq3_031_121.r + 1./27.*g1_2*g3_2*n_Cqu8_011_231.r + 10./9.*g1_3*n_CuB_01ux.r - 32./81.*g1_4*n_Cuu_031_121.r, -1./54.*g1_4*n_CHe_011.i - 2./9.*g1_3*n_CdB_01dx.i - 8./81.*g1_4*n_Cdd_031_121.i - 2./3.*g1_3*n_CeB_01ex.i + 1./27.*g1_4*n_Ced_011_231.i - 4./27.*g1_4*n_Cee_011_231.i - 2./27.*g1_4*n_Ceu_011_231.i + 1./27.*g1_4*n_Cle_011_231.i - 4./27.*g1_4*n_Cll_031_121.i + 1./27.*g1_2*g3_2*n_Cqd8_011_231.i - 1./27.*g1_4*n_Cqe_011_231.i + (4./27.*g1_2*g3_2 - 4./81.*g1_4)*n_Cqq1_031_121.i + (4./9.*g1_2*g3_2 - 4./27.*g1_4)*n_Cqq3_031_121.i + 1./27.*g1_2*g3_2*n_Cqu8_011_231.i + 10./9.*g1_3*n_CuB_01ux.i - 32./81.*g1_4*n_Cuu_031_121.i);
    addz(a, 5./6.*g1_2*CHB + 9./4.*g1*g2*CHWB, 0., Dd);
    addz(a, -1./6.*g1_2*CHB - 9./4.*g1*g2*CHWB, 0., Uu);
    outer1(b, a);
    { Ten x;
      SETM(m, (197./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*D[k] + 3./2.*DdD[k] - 1./2.*UuD[k])
      setslotT<2>(x, Ced, m);
      SETM(m, -1./4.*D[k])
      slotT<2>(x, Ced_peEx, m);
      setslot<3>(s, x, d); }
    { Ten x;
      SETM(m, -1./2.*DdU[k] + (-583./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*U[k] + 3./2.*UuU[k])
      setslotT<2>(x, Ceu, m);
      SETM(m, -2.*U[k])
      slotT<2>(x, Ceu_peEx, m);
      { Ten y;
        SETT(y, 5./8.*Clequ1_reE[k] - Clequ3_reE[k] - 3./2.*Clu_rE_sUx[k])
        SETM(m, -1./4.*Dd[k] + 5./4.*Uu[k])
        slotT<2>(y, Clequ1, m);
        slotT<0>(x, y, e); }
      slot<3>(s, x, u); }
    { Ten x;
      { Ten y;
        SETT(y, -1./2.*Cld_sDx_td[k] + (13./8.*g1_2 - 51./8.*g2_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*Clq1[k] + 33./4.*g2_2*Clq3[k])
        SETM(m, -1./4.*Dd[k] - 2.*Uu[k])
        slotT<2>(y, Clq1, m);
        SETM(m, -3./4.*Dd[k] + 6.*Uu[k])
        slotT<2>(y, Clq3, m);
        setslotT<0>(x, y, e); }
      slot<1>(s, x, E); }
    { Ten x;
      SETM(m, (221./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*D[k] + 1./4.*DdD[k] + 1./4.*UuD[k])
      setslotT<2>(x, Cledq, m);
      SETM(m, 5./4.*Dd[k] - 1./4.*Uu[k])
      slot<3>(x, Cledq_sDx, m);
      SETM(m, 5./8.*D[k])
      slotT<2>(x, Cledq_reE, m);
      SETM(m, (227./36.*g1_2 + 3./2.*g2_2 + 8./3.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*u[k] + 1./4.*uDd[k] + 1./4.*uUu[k])
      slot<3>(x, Clequ1, m);
      SETM(m, (-74./9.*g1_2 - 36.*g2_2 - 8./3.*g3_2 + 30.*tr_dD + 10.*tr_eE + 30.*tr_uU)*u[k] - 4.*uDd[k] + 10.*uUu[k])
      slot<3>(x, Clequ3, m);
      SETM(m, -3.*Dd[k] - 2.*Uu[k])
      slotT<2>(x, Clequ3_tu, m);
      slotT<0>(s, x, e); }
    { Ten x;
      SETT(x, 1./8.*Cledq_sDx[k] + 1./8.*Clequ1_tu[k] + 5.*Clequ3_tu[k] + 3./2.*Clq1_rE[k])
      slotT<0>(s, x, eEe); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqe, b);
}
void beta_Cqu1(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 33./2.*g2_2*Cqq3_sux_tU[k] + (3./2.*g1_2*g2_2 + 16./3.*g1_2*g3_2 + 247./27.*g1_4 - 14./3.*g3_4)*Cqu1[k] + (23./27.*g1_2*g3_2 + 3.*g2_2*g3_2 - 326./9.*g3_4)*Cqu8[k] + 8./3.*g3_2*Cqu8_suUx[k] + 4./3.*g3_2*Cqu8_pDdx[k] + 4./3.*g3_2*Cqu8_pUux[k])
    SETM(m, (-83./36.*g1_2 - 51./4.*g2_2 + 38./3.*g3_2 + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*u[k] + uDd[k] + 3.*uUu[k])
    slotT<2>(b, Cqq1_tU, m);
    SETM(m, (-41./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (523./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqu1, m);
    SETM(m, -1./4.*uDdU[k] + (73./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<2>(b, Cqu1, m);
    SETM(m, -5./4.*Dd[k] + Uu[k])
    slot<1>(b, Cqu1_pDdx, m);
    SETM(m, -3./2.*uU[k])
    slotT<2>(b, Cuu_pUx_ru, m);
    { Ten x;
      SETT(x, -1./12.*Cqd8_tdU[k])
      SETM(m, -1./4.*dU[k])
      slot<3>(x, Cqd1, m);
      slotT<2>(b, x, uD); }
    { Ten x;
      SETT(x, -5./2.*Cqq1_sux_tU[k] + 15./2.*Cqq3_sux_tU[k] - Cqu1_suUx[k])
      slotT<0>(b, x, Dd); }
    { Ten x;
      SETT(x, -3./2.*Cqq1_sux_tU[k] - 9./2.*Cqq3_sux_tU[k] - 5./4.*Cqu1_suUx[k])
      { Ten y;
        SETT(y, -5./4.*Cqu1[k] - 1./12.*Cqu8[k])
        slot<1>(x, y, Uu); }
      slotT<0>(b, x, Uu); }
    { Ten x;
      SETT(x, -5./4.*Cqu1_suUx[k] - 11./4.*Cqu1_pDdx[k] + 2.*Cqu1_pUux[k] - 1./12.*Cqu8_suUx[k])
      slot<3>(b, x, uU); }
    { Ten x;
      SETT(x, 1./8.*Cquqd1_sux_tdU[k] - 1./24.*Cquqd8_sux_tdU[k])
      SETM(m, -DdU[k] + (157./72.*g1_2 - 33./8.*g2_2 + 19./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*U[k] + 3.*UuU[k])
      slotT<0>(x, Cuu, m);
      slot<1>(b, x, u); }
    SETM(a, -3./2.*CHu[k])
    outer(b, UuUu, a);
    SETM(a, (145./48.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHu[k] + 1./4.*CHu_puUx[k] + 3./4.*CHud_rdU[k] + 1./4.*Ceu_tr01eEx[k] + 1./4.*Clequ1_tr01ex_pux[k] - 1./4.*Clu_tr01Eex[k] - 3./4.*Cqu1_tr01Ddx[k] + 3./4.*Cqu1_tr01Uux[k] + 1./18.*g3_2*Cqu8_tr011[k] - 3./4.*Cquqd1_tr23dx_pux[k] + 3./4.*Cud1_tr23dDx[k] + 1./36.*g3_2*Cud8_tr231[k] + 1./9.*g3_2*Cuu_tr121[k] - 3./2.*Cuu_tr12uU[k] - 3./2.*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, 2.*g1*CuB[k] + 4.*g3*CuG[k] + Cqu1_tr12U[k] + 4./3.*Cqu8_tr12U[k] - 1./8.*Cquqd1_tr03dx_T[k] - 1./6.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer(b, Uu, a);
    SETM(a, 3./2.*CHu[k])
    outer(b, DdDd, a);
    SETM(a, (-53./48.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHu[k] - 1./4.*CHu_puUx[k] - 3./4.*CHud_rdU[k] - 4.*g3*CuG_pux[k] - 12.*g2*CuW_pux[k] - 1./4.*Ceu_tr01eEx[k] + 1./4.*Clu_tr01Eex[k] + 3./4.*Cqu1_tr01Ddx[k] - 3./4.*Cqu1_tr01Uux[k] - 1./8.*Cquqd1_tr03dx_T_pux[k] - 3./4.*Cquqd1_tr23dx_pux[k] - 3./4.*Cud1_tr23dDx[k] + 3./2.*Cuu_tr12uU[k] + 3./2.*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, -4./3.*g1*CuB[k] + 1./4.*Clequ1_tr01ex[k] - 1./6.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer(b, Dd, a);
    SETM(a, (1./2.*g1_2*g2_2 - 1./6.*g1_2*tr_dD - 1./18.*g1_2*tr_eE - 1./6.*g1_2*tr_uU + 106./729.*g1_4)*CHu[k] + 101./324.*g1_2*CHu_puUx[k] + 55./324.*g1_2*CHud_rdU[k] + (7./9.*g1_2*g2 - 9.*g2_3)*CuW_pux[k] - 763./1458.*g1_4*Ceu_tr011[k] + 5./18.*g1_2*Ceu_tr01eEx[k] + (-1./4.*g1_2*g2_2 - 260./729.*g1_4 + 9./4.*g2_4)*Clu_tr011[k] + 2./9.*g1_2*Clu_tr01Eex[k] + (1./4.*g1_2*g2_2 + 4./9.*g1_2*g3_2 - 109./729.*g1_4 + 27./4.*g2_4 + 8.*g3_4)*Cqu1_tr011[k] - 1./3.*g1_2*Cqu1_tr01Uux[k] + (-416./729.*g1_2*g3_2 + 44./27.*g3_4)*Cqu8_tr011[k] + 1./27.*g1_2*Cqu8_tr01Uux[k] + 7./324.*g1_2*Cquqd1_tr03dx_T_pux[k] - 1./27.*g1_2*Cquqd1_tr23dx_pux[k] + (-4./9.*g1_2*g3_2 - 97./1458.*g1_4 - 4.*g3_4)*Cud1_tr231[k] + 1./6.*g1_2*Cud1_tr23dDx[k] + (-91./729.*g1_2*g3_2 + 22./27.*g3_4)*Cud8_tr231[k] + (152./729.*g1_2*g3_2 - 1072./2187.*g1_4 - 32./27.*g3_4)*Cuu_tr121[k] - 17./27.*g1_2*Cuu_tr12uU[k] + (4./3.*g1_2*g3_2 - 184./729.*g1_4 - 8.*g3_4)*Cuu_tr231[k] - g1_2*Cuu_tr23uUx[k])
    { Mat x;
      SETM(x, (16./9.*g1*g3_2 + 8./81.*g1_3)*CuB[k] + 1./3.*g1*CuB_ruU[k] + (52./81.*g1_2*g3 - 16./3.*g3_3)*CuG[k] + 1./81.*g1_2*Clequ1_tr01ex[k] + 1./3.*g1_2*Clequ3_tr01ex[k] + 1./18.*g3_2*Cqd8_tr231_rU[k] + (-2./27.*g1_2 + 2./9.*g3_2)*Cqq1_tr121_rU[k] + (-2./9.*g1_2 + 2./3.*g3_2)*Cqq3_tr121_rU[k] + 2./81.*g1_2*Cqu1_tr12U[k] - 46./243.*g1_2*Cqu8_tr12U[k] + (1./27.*g1_2 + 1./18.*g3_2)*Cqu8_tr231_rU[k] + 7./243.*g1_2*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer1r(b, a);
    SETM(a, 3./2.*CHq1[k])
    outer(b, a, uUuU);
    SETM(a, (-55./24.*g1_2 - 51./8.*g2_2 + 16./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*CHq1[k] - 1./4.*CHq1_pDdx[k] - 1./4.*CHq1_pUux[k] + 9./2.*g2_2*CHq3[k] - 3./4.*CHq3_pDdx[k] + 3./4.*CHq3_pUux[k] + 31./6.*g1*CdB_rd[k] - 4.*g3*CdG_rd[k] - 15./2.*g2*CdW_rd[k] + 1./2.*g1*CuB_ru[k] + 4.*g3*CuG_ru[k] + 9./2.*g2*CuW_ru[k] - 1./4.*Cledq_tr01ex_pDx[k] + 1./4.*Clequ1_tr01ex_ru[k] + 1./2.*Clq1_tr01Eex[k] - 3./2.*Cqd1_tr23dDx[k] + 1./18.*g3_2*Cqd8_tr231[k] - 1./2.*Cqe_tr23eEx[k] + 2./9.*g3_2*Cqq1_tr121[k] + 3./2.*Cqq1_tr12Dd[k] - 3./2.*Cqq1_tr12Uu[k] + 3.*Cqq1_tr23Ddx[k] - 3.*Cqq1_tr23Uux[k] + 2./3.*g3_2*Cqq3_tr121[k] + 9./2.*Cqq3_tr12Dd[k] - 9./2.*Cqq3_tr12Uu[k] + Cqu1_tr03ux_T_pUx[k] + 3./2.*Cqu1_tr23uUx[k] + 4./3.*Cqu8_tr03ux_T_pUx[k] + 1./18.*g3_2*Cqu8_tr231[k] - 3./4.*Cquqd1_tr01ux_rd[k] - 1./8.*Cquqd1_tr03dx_T_ru[k] - 1./8.*Cquqd1_tr12u_rd[k] - 3./4.*Cquqd1_tr23dx_ru[k] - 1./6.*Cquqd8_tr03dx_T_ru[k] - 1./6.*Cquqd8_tr12u_rd[k])
    addz1(a, -11./18.*g1_2*CHB - 1./4.*g1*g2*CHWB, 0.);
    outer(b, a, uU);
    SETM(a, (2.*g1_2*g2_2 - 2./3.*g1_2*tr_dD - 2./9.*g1_2*tr_eE - 2./3.*g1_2*tr_uU + 769./729.*g1_4)*CHq1[k] + 59./162.*g1_2*CHq1_pDdx[k] + 31./162.*g1_2*CHq1_pUux[k] - 23./81.*g1_2*g2_2*CHq3[k] + 59./54.*g1_2*CHq3_pDdx[k] - 31./54.*g1_2*CHq3_pUux[k] + (32./9.*g1*g3_2 + 145./81.*g1_3)*CdB_rd[k] + (-136./81.*g1_2*g3 - 8./3.*g3_3)*CdG_rd[k] - 7./9.*g1_2*g2*CdW_rd[k] + (32./9.*g1*g3_2 - 149./81.*g1_3)*CuB_ru[k] + (296./81.*g1_2*g3 - 8./3.*g3_3)*CuG_ru[k] - 14./81.*g1_2*Cledq_tr01ex_pDx[k] + (-g1_2*g2_2 - 1604./729.*g1_4)*Clq1_tr011[k] + 8./9.*g1_2*Clq1_tr01Eex[k] - 7./81.*g1_2*g2_2*Clq3_tr011[k] + 28./81.*g1_2*Cqd1_tr03dx_T_pDx[k] + (-16./9.*g1_2*g3_2 - 20./729.*g1_4 + 4.*g3_4)*Cqd1_tr231[k] + 2./3.*g1_2*Cqd1_tr23dDx[k] + 85./243.*g1_2*Cqd8_tr03dx_T_pDx[k] + (656./729.*g1_2*g3_2 + 22./27.*g3_4)*Cqd8_tr231[k] + 1./27.*g1_2*Cqd8_tr23dDx[k] + 16./729.*g1_4*Cqe_tr231[k] + 10./9.*g1_2*Cqe_tr23eEx[k] + (-58./81.*g1_2*g2_2 + 44./729.*g1_2*g3_2 - 202./2187.*g1_4 - 32./27.*g3_4)*Cqq1_tr121[k] - 4./27.*g1_2*Cqq1_tr12Dd[k] - 16./27.*g1_2*Cqq1_tr12Uu[k] + (2.*g1_2*g2_2 + 8./3.*g1_2*g3_2 + 112./729.*g1_4 - 16.*g3_4)*Cqq1_tr231[k] - 8./3.*g1_2*Cqq1_tr23Uux[k] + (166./81.*g1_2*g2_2 + 44./243.*g1_2*g3_2 - 202./729.*g1_4 - 32./9.*g3_4)*Cqq3_tr121[k] - 4./9.*g1_2*Cqq3_tr12Dd[k] - 16./9.*g1_2*Cqq3_tr12Uu[k] - 86./27.*g1_2*g2_2*Cqq3_tr231[k] - 44./81.*g1_2*Cqu1_tr03ux_T_pUx[k] + (32./9.*g1_2*g3_2 + 3388./729.*g1_4 + 4.*g3_4)*Cqu1_tr231[k] - 2.*g1_2*Cqu1_tr23uUx[k] + (1./27.*g1_2 + 1./18.*g3_2)*Cqu8_tr011_pUx_ru[k] - 203./243.*g1_2*Cqu8_tr03ux_T_pUx[k] + (-1720./729.*g1_2*g3_2 + 22./27.*g3_4)*Cqu8_tr231[k] + 1./27.*g1_2*Cqu8_tr23uUx[k] - 14./27.*g1_2*Cquqd1_tr01ux_rd[k] + 7./162.*g1_2*Cquqd1_tr03dx_T_ru[k] + 1./54.*g1_2*Cquqd8_tr01ux_rd[k] + 55./486.*g1_2*Cquqd8_tr03dx_T_ru[k] + 1./54.*g1_2*Cquqd8_tr23dx_ru[k] + (-16./27.*g1_2 + 1./9.*g3_2)*Cuu_tr121_pUx_ru[k])
    { Mat x;
      SETM(x, 4./3.*g1*CdB_pDdx[k] - 2./3.*g1*CdB_pUux[k] + 8./27.*g1_2*Cdd_tr121_pDx[k] + 1./27.*g1_2*Cqd8_tr011_pDx[k] - 11./162.*g1_2*Cquqd1_tr12u[k] - 17./486.*g1_2*Cquqd8_tr12u[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, -2./3.*g1*CuB_pDdx[k] + 4./3.*g1*CuB_pUux[k] + 11./9.*g1_2*g2*CuW[k] - 22./81.*g1_2*Clequ1_tr01ex[k] + 2.*g1_2*Clequ3_tr01ex[k] + 22./27.*g1_2*Cquqd1_tr23dx[k] + 1./36.*g3_2*Cud8_tr231_pUx[k])
      slot<1>(a, x, u); }
    addz1(a, (-160./27.*g1_2*g3_3 - 20.*g3_5)*CG + 4./27.*g1_4*CHB + 2./9.*g1_3*g2*CHWB - 10./9.*g1_2*g2_3*CW + 4./27.*g1_3*n_CdB_01dx.r + 16./243.*g1_4*n_Cdd_031_121.r + 4./9.*g1_3*n_CeB_01ex.r + 16./81.*g1_4*n_Cee_011_231.r + 8./81.*g1_4*n_Cll_031_121.r - 2./81.*g1_2*g3_2*n_Cqd8_011_231.r + (-8./81.*g1_2*g3_2 + 8./243.*g1_4)*n_Cqq1_031_121.r + (-8./27.*g1_2*g3_2 + 8./81.*g1_4)*n_Cqq3_031_121.r - 4./81.*g1_2*g3_2*n_Cqu8_011_231.r - 20./27.*g1_3*n_CuB_01ux.r - 1./81.*g1_2*g3_2*n_Cud8_011_231.r + (-4./81.*g1_2*g3_2 + 64./243.*g1_4)*n_Cuu_031_121.r, 4./27.*g1_3*n_CdB_01dx.i + 16./243.*g1_4*n_Cdd_031_121.i + 4./9.*g1_3*n_CeB_01ex.i + 16./81.*g1_4*n_Cee_011_231.i + 8./81.*g1_4*n_Cll_031_121.i - 2./81.*g1_2*g3_2*n_Cqd8_011_231.i + (-8./81.*g1_2*g3_2 + 8./243.*g1_4)*n_Cqq1_031_121.i + (-8./27.*g1_2*g3_2 + 8./81.*g1_4)*n_Cqq3_031_121.i - 4./81.*g1_2*g3_2*n_Cqu8_011_231.i - 20./27.*g1_3*n_CuB_01ux.i - 1./81.*g1_2*g3_2*n_Cud8_011_231.i + (-4./81.*g1_2*g3_2 + 64./243.*g1_4)*n_Cuu_031_121.i);
    addz(a, -5./9.*g1_2*CHB - 3./2.*g1*g2*CHWB, 0., Dd);
    addz(a, 1./9.*g1_2*CHB + 3./2.*g1*g2*CHWB, 0., Uu);
    outer1(b, a);
    zero(s);
    SETM(a, 1./4.*CHq1_T_rux[k] - 5./4.*CHq3_T_rux[k] - 3./4.*CHu_T_pu[k])
    outer(s, UuU, a);
    SETM(a, 1./6.*CHud_T_pdDd[k] + 1./12.*Cledq_tr01ex_T_ruDx[k] + (25./27.*g1_2 + g2_2 + 64./9.*g3_2 - tr_uU)*Cqu1_tr03ux[k] + 7./12.*Cqu1_tr03uDdx[k] - 2.*Cqu1_tr03uUux[k] + (100./81.*g1_2 + 4./3.*g2_2 + 472./27.*g3_2 - 4./3.*tr_uU)*Cqu8_tr03ux[k] + 7./9.*Cqu8_tr03uDdx[k] - 8./3.*Cqu8_tr03uUux[k])
    SETM(m, (-229./648.*g1_2 + 5./8.*g2_2 + 8./9.*g3_2)*u[k] - 1./6.*uDd[k] + uUu[k])
    slotT<1>(a, CHq1_T, m);
    SETM(m, -1./6.*Dd[k] + 1./3.*Uu[k])
    slot<0>(a, CHq1_T_rux, m);
    SETM(m, (11./72.*g1_2 + 89./72.*g2_2 - 8./3.*g3_2)*u[k] - 1./2.*uDd[k])
    slotT<1>(a, CHq3_T, m);
    SETM(m, -1./2.*Dd[k])
    slot<0>(a, CHq3_T_rux, m);
    SETM(m, (-121./648.*g1_2 + 1./8.*g2_2 - 8./9.*g3_2)*u[k] + 1./3.*uDd[k] - 1./2.*uUu[k])
    slot<0>(a, CHu_T, m);
    { Mat x;
      SETM(x, -1./6.*CHu_T_ruUx[k] - 26./81.*g1_2*Ceu_tr011_T[k] - 26./81.*g1_2*Clu_tr011_T[k] + 26./81.*g1_2*Cqu1_tr011_T[k] - 2.*Cqu1_tr01Uux_T[k] - 11./81.*g3_2*Cqu8_tr011_T[k] - 26./81.*g1_2*Cud1_tr231_T[k] - 11./162.*g3_2*Cud8_tr231_T[k] + (92./243.*g1_2 + 74./81.*g3_2)*Cuu_tr121_T[k] + 104./81.*g1_2*Cuu_tr231_T[k] - 2.*Cuu_tr23uUx_T[k])
      slot<0>(a, x, u); }
    { Mat x;
      SETM(x, (-23./216.*g1_2 - 1./8.*g2_2 + 8./9.*g3_2)*CHud_T[k] + 1./6.*CHud_T_ruUx[k] + 1./4.*Cud1_tr12uD_T[k] + 1./3.*Cud8_tr12uD_T[k])
      { Mat y;
        SETM(y, -1./3.*g1*CdB_T[k] + g2*CdW_T[k] - 1./12.*Cqd1_tr12D_T[k] - 1./9.*Cqd8_tr12D_T[k] - 1./2.*Cquqd1_tr01ux_T[k] - 1./6.*Cquqd1_tr12u_T[k] - 2./9.*Cquqd8_tr12u_T[k])
        slotT<1>(x, y, u); }
      slot<0>(a, x, d); }
    { Mat x;
      SETM(x, 16./81.*g1_2*Clq1_tr011_T[k] + 8./9.*g2_2*Clq3_tr011_T[k] + 16./81.*g1_2*Cqd1_tr231_T[k] - 11./162.*g3_2*Cqd8_tr231_T[k] + 16./81.*g1_2*Cqe_tr231_T[k] + (17./243.*g1_2 + 5./9.*g2_2 + 74./81.*g3_2)*Cqq1_tr121_T[k] + 1./2.*Cqq1_tr12Dd_T[k] - 32./81.*g1_2*Cqq1_tr231_T[k] - 2.*Cqq1_tr23Uux_T[k] + (17./81.*g1_2 - 5./9.*g2_2 + 74./27.*g3_2)*Cqq3_tr121_T[k] - 3./2.*Cqq3_tr12Dd_T[k] + 16./3.*g2_2*Cqq3_tr231_T[k] - 6.*Cqq3_tr23Uux_T[k] - 32./81.*g1_2*Cqu1_tr231_T[k] - 2.*Cqu1_tr23uUx_T[k] - 11./162.*g3_2*Cqu8_tr231_T[k])
      slotT<1>(a, x, u); }
    outer(s, U, a);
    SETM(a, -5./12.*CHq1_T_rux[k] - 5./4.*CHq3_T_rux[k] - 1./12.*CHu_T_pu[k] + 1./2.*CHud_T_pd[k])
    outer(s, DdU, a);
    SETM(a, CuH[k])
    addz(a, 1./4.*CHD - 1./2.*CHbox, 0., U);
    outer(s, a, uUu_T);
    SETM(a, 8./9.*g1*CuB[k] + 16./9.*g3*CuG[k] + 2.*g2*CuW[k])
    addz(a, -1./12.*CHD + 1./6.*CHbox, 0., U);
    outer(s, a, uDd_T);
    SETM(a, -1./3.*g1*CdB_rdU[k] + 2.*g2*CdW_rdU[k] + (35./24.*g1*g2_2 - 280./27.*g1*g3_2 - 5./2.*g1*tr_dD - 5./6.*g1*tr_eE - 4655./648.*g1_3)*CuB[k] - 5./18.*g1*CuB_ruU[k] - 5./9.*g1*CuB_pUux[k] + (-206./81.*g1_2*g3 + 2./3.*g2_2*g3 - 8.*g3*tr_dD - 8./3.*g3*tr_eE - 8.*g3*tr_uU + 760./27.*g3_3)*CuG[k] - 8./9.*g3*CuG_ruU[k] + 8./9.*g3*CuG_pDdx[k] - 16./9.*g3*CuG_pUux[k] - lambda*CuH[k] + (47./72.*g1_2*g2 - 56./3.*g2*g3_2 - 9./2.*g2*tr_dD - 3./2.*g2*tr_eE + 23./8.*g2_3)*CuW[k] - 1./2.*g2*CuW_ruU[k] + (11./9.*g1_2 + 1./2.*g2_2 + 8./3.*g3_2 - 1./2.*tr_uU)*Clequ1_tr01ex[k] - 3./4.*Clequ1_tr01eEex[k] + (55./6.*g1_2 + 11./2.*g2_2)*Clequ3_tr01ex[k] + 1./4.*Cquqd1_tr01ux_rdU[k] + (-23./144.*g1_2 - 5./16.*g2_2 - 2.*g3_2 + 1./4.*tr_uU)*Cquqd1_tr03dx_T[k] + 1./24.*Cquqd1_tr03dx_T_pDdx[k] + 3./8.*Cquqd1_tr03dDdx_T[k] - 5./24.*Cquqd1_tr03dUux_T[k] + 1./24.*Cquqd1_tr12u_rdU[k] + (-8./9.*g1_2 - 3./2.*g2_2 - 44./3.*g3_2 + 3./2.*tr_uU)*Cquqd1_tr23dx[k] + 1./4.*Cquqd1_tr23dx_pDdx[k] + 9./4.*Cquqd1_tr23dDdx[k] - 3./4.*Cquqd1_tr23dUux[k] + (-23./108.*g1_2 - 5./12.*g2_2 - 17./3.*g3_2 + 1./3.*tr_uU)*Cquqd8_tr03dx_T[k] + 1./18.*Cquqd8_tr03dx_T_pDdx[k] + 1./2.*Cquqd8_tr03dDdx_T[k] - 5./18.*Cquqd8_tr03dUux_T[k] + 1./18.*Cquqd8_tr12u_rdU[k])
    { Mat x;
      SETM(x, 17./18.*g1*CuB[k] + 1./2.*g2*CuW[k] - 1./12.*Clequ1_tr01ex[k])
      slotT<0>(a, x, Dd); }
    addz(a, -80./3.*g3_3*CG + 25./54.*g1_2*CHB + (-1./108.*g1_2 - 1./6.*lambda)*CHD + 32./9.*g3_2*CHG + 1./2.*g2_2*CHW - 5./6.*g1*g2*CHWB + (-1./108.*g1_2 - 1./36.*g2_2 + 2./3.*lambda)*CHbox + 7./4.*g2_3*CW - 1./3.*n_CHd_01dDx.r + 1./27.*g1_2*n_CHd_011.r - 1./9.*n_CHe_01eEx.r + 1./27.*g1_2*n_CHe_011.r + 1./9.*n_CHl1_01Eex.r + 1./27.*g1_2*n_CHl1_011.r + 1./3.*n_CHl3_01Eex.r - 1./9.*g2_2*n_CHl3_011.r + 1./3.*n_CHq1_01Ddx.r - 1./3.*n_CHq1_01Uux.r - 1./27.*g1_2*n_CHq1_011.r + n_CHq3_01Ddx.r + n_CHq3_01Uux.r - 1./3.*g2_2*n_CHq3_011.r + 1./3.*n_CHu_01uUx.r - 2./27.*g1_2*n_CHu_011.r - 2./3.*n_CHud_01dUx.r + 1./6.*g1*n_CdB_01dx.r - 8./3.*g3*n_CdG_01dx.r - 3./2.*g2*n_CdW_01dx.r + 1./2.*g1*n_CeB_01ex.r - 1./2.*g2*n_CeW_01ex.r + 1./3.*n_Cle_03ex_12E.r - 1./2.*n_Clequ1_01ex_23ux.r + n_Cqd1_03dx_12D.r + 4./3.*n_Cqd8_03dx_12D.r + 1./4.*n_Cquqd1_03dx_12u.r + 3./2.*n_Cquqd1_01ux_23dx.r + 1./3.*n_Cquqd8_03dx_12u.r + 5./3.*g1*n_CuB_01ux.r - 8./3.*g3*n_CuG_01ux.r + 3.*g2*n_CuW_01ux.r, -1./3.*n_CHd_01dDx.i + 1./27.*g1_2*n_CHd_011.i - 1./9.*n_CHe_01eEx.i + 1./27.*g1_2*n_CHe_011.i + 1./9.*n_CHl1_01Eex.i + 1./27.*g1_2*n_CHl1_011.i + 1./3.*n_CHl3_01Eex.i - 1./9.*g2_2*n_CHl3_011.i + 1./3.*n_CHq1_01Ddx.i - 1./3.*n_CHq1_01Uux.i - 1./27.*g1_2*n_CHq1_011.i + n_CHq3_01Ddx.i + n_CHq3_01Uux.i - 1./3.*g2_2*n_CHq3_011.i + 1./3.*n_CHu_01uUx.i - 2./27.*g1_2*n_CHu_011.i - 2./3.*n_CHud_01dUx.i + 1./6.*g1*n_CdB_01dx.i - 8./3.*g3*n_CdG_01dx.i - 3./2.*g2*n_CdW_01dx.i + 1./2.*g1*n_CeB_01ex.i - 1./2.*g2*n_CeW_01ex.i + 1./3.*n_Cle_03ex_12E.i - 1./2.*n_Clequ1_01ex_23ux.i + n_Cqd1_03dx_12D.i + 4./3.*n_Cqd8_03dx_12D.i + 1./4.*n_Cquqd1_03dx_12u.i + 3./2.*n_Cquqd1_01ux_23dx.i + 1./3.*n_Cquqd8_03dx_12u.i + 5./3.*g1*n_CuB_01ux.i - 8./3.*g3*n_CuG_01ux.i + 3.*g2*n_CuW_01ux.i, U);
    outer(s, a, u_T);
    permute<0, 3, 1, 2>(b, s);
    SETM(m, -1./2.*DdU[k] + (-125./72.*g1_2 - 103./8.*g2_2 + 29./3.*g3_2 + 15./2.*tr_dD + 5./2.*tr_eE + 15./2.*tr_uU)*U[k] + 5./2.*UuU[k])
    setslot<1>(s, Cqq3_sux, m);
    SETM(m, -1./6.*uDd[k] - 1./6.*uUu[k])
    slotT<2>(s, Cquqd1_td, m);
    SETM(m, (17./36.*g1_2 + 3./4.*g2_2 + 16./3.*g3_2 - tr_dD - 1./3.*tr_eE - tr_uU)*d[k] - 1./3.*dDd[k])
    slot<3>(s, Cquqd1_sux, m);
    SETM(m, (17./27.*g1_2 + g2_2 - 20./9.*g3_2 - 4./3.*tr_dD - 4./9.*tr_eE - 4./3.*tr_uU)*u[k] - 2./9.*uDd[k] - 2./9.*uUu[k])
    slotT<2>(s, Cquqd8_td, m);
    { Ten x;
      SETT(x, -Cqq3_pDdx_rU[k] - 4./9.*Cquqd8_tdDd[k])
      SETM(m, -1./6.*DdU[k] + (-125./216.*g1_2 + 11./8.*g2_2 + 29./9.*g3_2 + 5./2.*tr_dD + 5./6.*tr_eE + 5./2.*tr_uU)*U[k] + 5./6.*UuU[k])
      slot<1>(x, Cqq1, m);
      SETM(m, 1./3.*Dd[k] - 1./3.*Uu[k])
      slotT<0>(x, Cqq1_rU, m);
      { Ten y;
        SETT(y, 1./24.*Cquqd1_ruU[k] - 1./12.*Cquqd1_pDdx[k] + 5./24.*Cquqd1_pUux[k] - 5./72.*Cquqd8_ruU[k] - 1./9.*Cquqd8_pDdx[k] + 5./18.*Cquqd8_pUux[k])
        slot<3>(x, y, d); }
      slotT<2>(s, x, u); }
    { Ten x;
      SETT(x, -1./6.*Cuu_pUx_ruU[k])
      SETM(m, -DdU[k] + (295./216.*g1_2 - 17./8.*g2_2 + 29./9.*g3_2 + 5./2.*tr_dD + 5./6.*tr_eE + 5./2.*tr_uU)*U[k] + 5./3.*UuU[k])
      slotT<0>(x, Cuu, m);
      { Ten y;
        SETT(y, 1./6.*Cqu1_pDdx[k] - 5./6.*Cqu1_pUux[k] + 2./9.*Cqu8_pDdx[k] - 11./18.*Cqu8_pUux[k])
        slot<1>(x, y, U); }
      slot<3>(s, x, u); }
    { Ten x;
      { Ten y;
        SETT(y, 1./12.*Cud1_pUx[k] + 1./9.*Cud8_pUx[k])
        setslotT<2>(x, y, uD); }
      slot<3>(s, x, d); }
    permute<0, 3, 2, 1>(b, s);
    SETT(s, 5./24.*Cquqd8_pux_ru_tdU[k])
    { Ten x;
      SETT(x, -1./4.*Cqd1_sDx_tdU[k] - 1./12.*Cqd8_sDx_tdU[k] - 1./2.*Cqu1_sDdUx[k] - 5./12.*Cqu1_sUx_tuU[k] + 1./6.*Cqu1_sUuUx[k] - 2./3.*Cqu8_sDdUx[k] - 11./36.*Cqu8_sUx_tuU[k] + 2./9.*Cqu8_sUuUx[k] + 1./4.*Cquqd1_ru_tdU[k])
      slotT<0>(s, x, u); }
    { Ten x;
      SETM(m, (13./216.*g1_2 + 5./8.*g2_2 - 16./9.*g3_2 + 1./2.*tr_dD + 1./6.*tr_eE + 1./2.*tr_uU)*u[k] - 5./12.*uDd[k] + 1./12.*uUu[k])
      setslotT<0>(x, Cqu1, m);
      SETM(m, (13./162.*g1_2 + 5./6.*g2_2 - 352./27.*g3_2 + 2./3.*tr_dD + 2./9.*tr_eE + 2./3.*tr_uU)*u[k] - 5./9.*uDd[k] + 1./9.*uUu[k])
      slotT<0>(x, Cqu8, m);
      slotT<2>(s, x, U); }
    permute<2, 1, 0, 3>(b, s);
    { Ten x;
      SETT(x, 4./9.*g3_2*Cud8_sDx[k])
      SETM(m, (47./144.*g1_2 - 15./16.*g2_2 - 16./3.*g3_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*u[k] - 3./8.*uDd[k] - 1./8.*uUu[k])
      slotT<0>(x, Cquqd1, m);
      SETM(m, (-383./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*D[k] + 3./2.*DdD[k] - 1./2.*UuD[k])
      slotT<2>(x, Cud1, m);
      SETM(m, -5./4.*uU[k])
      slotT<0>(x, Cud1_sDx, m);
      { Ten y;
        SETT(y, -3./4.*Cqd1_rU_sDx[k] - 1./12.*Cqd8_rU_sDx[k] - 5./4.*Cquqd1_sDdx[k] + 3./4.*Cquqd1_sUux[k] - 5./8.*Cquqd1_ruU[k] - 1./24.*Cquqd8_ruU[k])
        slotT<0>(x, y, u); }
      setslot<3>(s, x, d); }
    { Ten x;
      SETT(x, -1./6.*Cqu8_rU_sUx_tu[k] + 11./3.*g3_2*Cquqd8_td[k])
      SETM(m, -1./4.*dDd[k] - 1./4.*dUu[k])
      slot<3>(x, Cquqd1, m);
      slotT<0>(s, x, u); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqu1, b);
}
void beta_Cqu8(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 20.*g3_2*Cqq1_sux_tU[k] + (23./6.*g1_2*g3_2 + 27./2.*g2_2*g3_2 - 55.*g3_4)*Cqu1[k] + 12.*g3_2*Cqu1_suUx[k] + 6.*g3_2*Cqu1_pDdx[k] + 6.*g3_2*Cqu1_pUux[k] + (3./2.*g1_2*g2_2 + 31./72.*g1_2*g3_2 + 247./27.*g1_4 + 45./8.*g2_2*g3_2 - 961./12.*g3_4)*Cqu8[k] + 10.*g3_2*Cuu_pUx_ru[k])
    SETM(m, -3./4.*uD[k])
    slotT<2>(b, Cqd8_tdU, m);
    SETM(m, (-41./144.*g1_2 + 33./16.*g2_2 + 13./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (523./144.*g1_2 + 33./16.*g2_2 + 13./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqu8, m);
    SETM(m, -1./4.*uDdU[k] + (73./72.*g1_2 + 51./8.*g2_2 + 26./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slotT<2>(b, Cqu8, m);
    SETM(m, -Dd[k] - 5./4.*Uu[k])
    slotT<0>(b, Cqu8_suUx, m);
    SETM(m, -5./4.*Dd[k] + Uu[k])
    slot<1>(b, Cqu8_pDdx, m);
    SETM(m, -7./4.*Uu[k])
    slot<1>(b, Cqu8_pUux, m);
    SETM(m, -1./8.*u[k])
    slot<1>(b, Cquqd8_sux_tdU, m);
    { Ten x;
      SETT(x, -7./4.*Cqu8_suUx[k] - 11./4.*Cqu8_pDdx[k] + 2.*Cqu8_pUux[k])
      slot<3>(b, x, uU); }
    SETM(a, 19./2.*g3_2*CHu[k] + 1./3.*g3_2*Cqu8_tr011[k] + 1./6.*g3_2*Cud8_tr231[k] + 2./3.*g3_2*Cuu_tr121[k])
    outer(b, Uu, a);
    SETM(a, -19./2.*g3_2*CHu[k] + 10.*g3*CuG_pux[k])
    outer(b, Dd, a);
    SETM(a, -31./162.*g1_2*g3_2*CHu[k] + 14./9.*g3_2*CHu_puUx[k] - 2./9.*g3_2*CHud_rdU[k] + 37./81.*g1_2*g3_2*Ceu_tr011[k] - 8./9.*g3_2*Clequ1_tr01ex_pux[k] + 37./81.*g1_2*g3_2*Clu_tr011[k] - 4./3.*g3_2*Cqq1_tr121_pux_rU[k] + (-37./81.*g1_2*g3_2 - 22./3.*g3_4)*Cqu1_tr011[k] + (7./18.*g1_2*g3_2 + 3./2.*g2_2*g3_2 + 781./81.*g3_4)*Cqu8_tr011[k] - g3_2*Cqu8_tr01Ddx[k] - 2./3.*g3_2*Cqu8_tr01Uux[k] - 10./27.*g3_2*Cqu8_tr12U_pux[k] + 4./9.*g3_2*Cquqd1_tr03dx_T_pux[k] + 8./3.*g3_2*Cquqd1_tr23dx_pux[k] + (37./81.*g1_2*g3_2 - 1./3.*g3_4)*Cud1_tr231[k] + (25./27.*g1_2*g3_2 + 601./162.*g3_4)*Cud8_tr231[k] - g3_2*Cud8_tr23dDx[k] + (-1216./243.*g1_2*g3_2 + 1700./81.*g3_4)*Cuu_tr121[k] - 20./3.*g3_2*Cuu_tr12uU[k] + (-148./81.*g1_2*g3_2 - 14./3.*g3_4)*Cuu_tr231[k])
    { Mat x;
      SETM(x, -4./9.*g1*g3_2*CuB[k] + (2./9.*g1_2*g3 - 212./9.*g3_3)*CuG[k] + 2.*g3*CuG_ruU[k] + 16.*g2*g3_2*CuW[k] + 1./3.*g3_2*Cqd8_tr231_rU[k] - 4.*g3_2*Cqq3_tr121_rU[k] - 16./9.*g3_2*Cqu1_tr12U[k] + 2./3.*g3_2*Cqu8_tr231_rU[k] + 16./27.*g3_2*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, u); }
    outer1r(b, a);
    SETM(a, -19.*g3_2*CHq1[k] + 10.*g3*CdG_rd[k] + 1./3.*g3_2*Cqd8_tr231[k] + 4./3.*g3_2*Cqq1_tr121[k] + 4.*g3_2*Cqq3_tr121[k] + 1./3.*g3_2*Cqu8_tr231[k])
    addz1(a, 9.*g3_3*CG - 4.*g3_2*CHG, 0.);
    outer(b, a, uU);
    SETM(a, 283./81.*g1_2*g3_2*CHq1[k] + 7./9.*g3_2*CHq1_pDdx[k] - 7./9.*g3_2*CHq1_pUux[k] - 23./9.*g2_2*g3_2*CHq3[k] + 7./3.*g3_2*CHq3_pDdx[k] + 7./3.*g3_2*CHq3_pUux[k] - 86./9.*g1*g3_2*CdB_rd[k] - 38./9.*g1*g3_2*CuB_ru[k] + 4./9.*g3_2*Cledq_tr01ex_pDx[k] - 4./9.*g3_2*Clequ1_tr01ex_ru[k] - 362./81.*g1_2*g3_2*Clq1_tr011[k] - 34./9.*g2_2*g3_2*Clq3_tr011[k] - 8./9.*g3_2*Cqd1_tr03dx_T_pDx[k] + (-362./81.*g1_2*g3_2 - 11./3.*g3_4)*Cqd1_tr231[k] - 5./27.*g3_2*Cqd8_tr03dx_T_pDx[k] + (-11./18.*g1_2*g3_2 + 727./162.*g3_4)*Cqd8_tr231[k] - 2./3.*g3_2*Cqd8_tr23dDx[k] - 362./81.*g1_2*g3_2*Cqe_tr231[k] + (-346./243.*g1_2*g3_2 - 58./9.*g2_2*g3_2 + 1592./81.*g3_4)*Cqq1_tr121[k] - 10./3.*g3_2*Cqq1_tr12Dd[k] - 10./3.*g3_2*Cqq1_tr12Uu[k] + (724./81.*g1_2*g3_2 - 28./3.*g3_4)*Cqq1_tr231[k] + (-346./81.*g1_2*g3_2 + 166./9.*g2_2*g3_2 + 1592./27.*g3_4)*Cqq3_tr121[k] - 10.*g3_2*Cqq3_tr12Dd[k] - 10.*g3_2*Cqq3_tr12Uu[k] - 68./3.*g2_2*g3_2*Cqq3_tr231[k] - 8./9.*g3_2*Cqu1_tr03ux_T_pUx[k] + (724./81.*g1_2*g3_2 - 11./3.*g3_4)*Cqu1_tr231[k] + 2./3.*g3_2*Cqu8_tr011_pUx_ru[k] - 5./27.*g3_2*Cqu8_tr03ux_T_pUx[k] + (28./9.*g1_2*g3_2 + 727./162.*g3_4)*Cqu8_tr231[k] - 2./3.*g3_2*Cqu8_tr23uUx[k] + 4./3.*g3_2*Cquqd1_tr23dx_ru[k] + 1./6.*g3_2*Cquqd8_tr01ux_rd[k] + 19./54.*g3_2*Cquqd8_tr12u_rd[k] + 1./6.*g3_2*Cquqd8_tr23dx_ru[k] - 2./3.*g3_2*Cuu_tr121_pUx_ru[k])
    { Mat x;
      SETM(x, (22./9.*g1_2*g3 - 106./9.*g3_3)*CdG[k] + 2.*g3*CdG_pDdx[k] - g3*CdG_pUux[k] + 2.*g2*g3_2*CdW[k] - 4./3.*g3_2*Cdd_tr121_pDx[k] + 1./3.*g3_2*Cqd8_tr011_pDx[k] + 4./3.*g3_2*Cquqd1_tr01ux[k] - 1./9.*g3_2*Cquqd1_tr12u[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, (-44./9.*g1_2*g3 - 106./9.*g3_3)*CuG[k] - g3*CuG_pDdx[k] + 2.*g3*CuG_pUux[k] + 2.*g2*g3_2*CuW[k] - 1./9.*g3_2*Cquqd1_tr03dx_T[k] + 19./54.*g3_2*Cquqd8_tr03dx_T[k] + 1./6.*g3_2*Cud8_tr231_pUx[k])
      slot<1>(a, x, u); }
    addz1(a, (14.*g1_2*g3_3 + 74./3.*g3_5)*CG - 10.*g2_3*g3_2*CW - 8./3.*g3_3*n_CdG_01dx.r + 8./9.*g3_4*n_Cdd_031_121.r - 2./9.*g3_4*n_Cqd8_011_231.r + 8./9.*g3_4*n_Cqq1_031_121.r + 8./3.*g3_4*n_Cqq3_031_121.r - 4./9.*g3_4*n_Cqu8_011_231.r - 8./3.*g3_3*n_CuG_01ux.r - 1./9.*g3_4*n_Cud8_011_231.r + 4./9.*g3_4*n_Cuu_031_121.r, -8./3.*g3_3*n_CdG_01dx.i + 8./9.*g3_4*n_Cdd_031_121.i - 2./9.*g3_4*n_Cqd8_011_231.i + 8./9.*g3_4*n_Cqq1_031_121.i + 8./3.*g3_4*n_Cqq3_031_121.i - 4./9.*g3_4*n_Cqu8_011_231.i - 8./3.*g3_3*n_CuG_01ux.i - 1./9.*g3_4*n_Cud8_011_231.i + 4./9.*g3_4*n_Cuu_031_121.i);
    addz(a, 9./2.*g3_3*CG - 2.*g3_2*CHG, 0., Dd);
    addz(a, 9./2.*g3_3*CG - 2.*g3_2*CHG, 0., Uu);
    outer1(b, a);
    zero(s);
    SETM(a, 3./2.*CHq1_T_rux[k] - 15./2.*CHq3_T_rux[k] - 9./2.*CHu_T_pu[k])
    outer(s, UuU, a);
    SETM(a, (-23./36.*g1_2 - 3./4.*g2_2 + 16./3.*g3_2)*CHud_T_pd[k] + CHud_T_pdDd[k] + 1./2.*Cledq_tr01ex_T_ruDx[k] + (50./9.*g1_2 + 6.*g2_2 + 20./3.*g3_2 - 6.*tr_uU)*Cqu1_tr03ux[k] + 7./2.*Cqu1_tr03uDdx[k] - 12.*Cqu1_tr03uUux[k] + (200./27.*g1_2 + 8.*g2_2 + 512./9.*g3_2 - 8.*tr_uU)*Cqu8_tr03ux[k] + 14./3.*Cqu8_tr03uDdx[k] - 16.*Cqu8_tr03uUux[k])
    SETM(m, (-229./108.*g1_2 + 15./4.*g2_2 + 16./3.*g3_2)*u[k] - uDd[k] + 6.*uUu[k])
    slotT<1>(a, CHq1_T, m);
    SETM(m, (11./12.*g1_2 + 89./12.*g2_2 - 16.*g3_2)*u[k] - 3.*uDd[k])
    slotT<1>(a, CHq3_T, m);
    SETM(m, -3.*Dd[k])
    slot<0>(a, CHq3_T_rux, m);
    SETM(m, (-121./108.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*u[k] + 2.*uDd[k] - 3.*uUu[k])
    slot<0>(a, CHu_T, m);
    { Mat x;
      SETM(x, 32./27.*g1_2*Clq1_tr011_T[k] + 16./3.*g2_2*Clq3_tr011_T[k] + 32./27.*g1_2*Cqd1_tr231_T[k] - 65./27.*g3_2*Cqd8_tr231_T[k] + 32./27.*g1_2*Cqe_tr231_T[k] + (34./81.*g1_2 + 10./3.*g2_2 - 68./27.*g3_2)*Cqq1_tr121_T[k] + 3.*Cqq1_tr12Dd_T[k] - 64./27.*g1_2*Cqq1_tr231_T[k] - 12.*Cqq1_tr23Uux_T[k] + (34./27.*g1_2 - 10./3.*g2_2 - 68./9.*g3_2)*Cqq3_tr121_T[k] - 9.*Cqq3_tr12Dd_T[k] + 32.*g2_2*Cqq3_tr231_T[k] - 36.*Cqq3_tr23Uux_T[k] - 64./27.*g1_2*Cqu1_tr231_T[k] - 12.*Cqu1_tr23uUx_T[k] - 65./27.*g3_2*Cqu8_tr231_T[k])
      SETM(m, -Dd[k] + 2.*Uu[k])
      slot<0>(x, CHq1_T, m);
      slotT<1>(a, x, u); }
    { Mat x;
      SETM(x, -CHu_T_ruUx[k] - 52./27.*g1_2*Ceu_tr011_T[k] - 52./27.*g1_2*Clu_tr011_T[k] + 52./27.*g1_2*Cqu1_tr011_T[k] - 12.*Cqu1_tr01Uux_T[k] - 130./27.*g3_2*Cqu8_tr011_T[k] - 52./27.*g1_2*Cud1_tr231_T[k] - 65./27.*g3_2*Cud8_tr231_T[k] + (184./81.*g1_2 - 68./27.*g3_2)*Cuu_tr121_T[k] + 208./27.*g1_2*Cuu_tr231_T[k] - 12.*Cuu_tr23uUx_T[k])
      slot<0>(a, x, u); }
    { Mat x;
      SETM(x, CHud_T_ruUx[k] + 3./2.*Cud1_tr12uD_T[k] + 2.*Cud8_tr12uD_T[k])
      { Mat y;
        SETM(y, -2.*g1*CdB_T[k] + 6.*g3*CdG_T[k] + 6.*g2*CdW_T[k] - 1./2.*Cqd1_tr12D_T[k] - 2./3.*Cqd8_tr12D_T[k] - 3.*Cquqd1_tr01ux_T[k] - Cquqd1_tr12u_T[k] - 4./3.*Cquqd8_tr12u_T[k])
        slotT<1>(x, y, u); }
      slot<0>(a, x, d); }
    outer(s, U, a);
    SETM(a, -5./2.*CHq1_T_rux[k] - 15./2.*CHq3_T_rux[k] - 1./2.*CHu_T_pu[k] + 3.*CHud_T_pd[k])
    outer(s, DdU, a);
    SETM(a, 6.*CuH[k])
    addz(a, 3./2.*CHD - 3.*CHbox, 0., U);
    outer(s, a, uUu_T);
    SETM(a, 16./3.*g1*CuB[k] - 4./3.*g3*CuG[k] + 12.*g2*CuW[k])
    addz(a, -1./2.*CHD + CHbox, 0., U);
    outer(s, a, uDd_T);
    SETM(a, -2.*g1*CdB_rdU[k] - 9.*g3*CdG_rdU[k] + 12.*g2*CdW_rdU[k] + (35./4.*g1*g2_2 - 20./9.*g1*g3_2 - 15.*g1*tr_dD - 5.*g1*tr_eE - 4655./108.*g1_3)*CuB[k] - 5./3.*g1*CuB_ruU[k] - 10./3.*g1*CuB_pUux[k] + (-223./27.*g1_2*g3 - 23.*g2_2*g3 + 6.*g3*tr_dD + 2.*g3*tr_eE + 6.*g3*tr_uU - 46./9.*g3_3)*CuG[k] + 11./3.*g3*CuG_ruU[k] - 38./3.*g3*CuG_pDdx[k] + 22./3.*g3*CuG_pUux[k] - 6.*lambda*CuH[k] + (47./12.*g1_2*g2 - 4.*g2*g3_2 - 27.*g2*tr_dD - 9.*g2*tr_eE + 69./4.*g2_3)*CuW[k] - 3.*g2*CuW_ruU[k] + 3.*g2*CuW_pDdx[k] + (22./3.*g1_2 + 3.*g2_2 - 2.*g3_2 - 3.*tr_uU)*Clequ1_tr01ex[k] - 1./2.*Clequ1_tr01ex_pDdx[k] - 9./2.*Clequ1_tr01eEex[k] + (55.*g1_2 + 33.*g2_2)*Clequ3_tr01ex[k] + 3./2.*Cquqd1_tr01ux_rdU[k] + (-23./24.*g1_2 - 15./8.*g2_2 - 12.*g3_2 + 3./2.*tr_uU)*Cquqd1_tr03dx_T[k] + 1./4.*Cquqd1_tr03dx_T_pDdx[k] + 9./4.*Cquqd1_tr03dDdx_T[k] - 5./4.*Cquqd1_tr03dUux_T[k] + 1./4.*Cquqd1_tr12u_rdU[k] + (-16./3.*g1_2 - 9.*g2_2 - 34.*g3_2 + 9.*tr_uU)*Cquqd1_tr23dx[k] + 3./2.*Cquqd1_tr23dx_pDdx[k] + 27./2.*Cquqd1_tr23dDdx[k] - 9./2.*Cquqd1_tr23dUux[k] + (-23./18.*g1_2 - 5./2.*g2_2 - 41./2.*g3_2 + 2.*tr_uU)*Cquqd8_tr03dx_T[k] + 3.*Cquqd8_tr03dDdx_T[k] - 5./3.*Cquqd8_tr03dUux_T[k] + 1./3.*Cquqd8_tr12u_rdU[k])
    { Mat x;
      SETM(x, 17./3.*g1*CuB[k] + 1./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, Dd); }
    addz(a, -79.*g3_3*CG + 25./9.*g1_2*CHB + (-1./18.*g1_2 - lambda)*CHD - 44./3.*g3_2*CHG + 3.*g2_2*CHW - 5.*g1*g2*CHWB + (-1./18.*g1_2 - 1./6.*g2_2 + 4.*lambda)*CHbox + 21./2.*g2_3*CW - 2.*n_CHd_01dDx.r + 2./9.*g1_2*n_CHd_011.r - 2./3.*n_CHe_01eEx.r + 2./9.*g1_2*n_CHe_011.r + 2./3.*n_CHl1_01Eex.r + 2./9.*g1_2*n_CHl1_011.r + 2.*n_CHl3_01Eex.r - 2./3.*g2_2*n_CHl3_011.r + 2.*n_CHq1_01Ddx.r - 2.*n_CHq1_01Uux.r - 2./9.*g1_2*n_CHq1_011.r + 6.*n_CHq3_01Ddx.r + 6.*n_CHq3_01Uux.r - 2.*g2_2*n_CHq3_011.r + 2.*n_CHu_01uUx.r - 4./9.*g1_2*n_CHu_011.r - 4.*n_CHud_01dUx.r + g1*n_CdB_01dx.r - 16.*g3*n_CdG_01dx.r - 9.*g2*n_CdW_01dx.r + 3.*g1*n_CeB_01ex.r - 3.*g2*n_CeW_01ex.r + 2.*n_Cle_03ex_12E.r - 3.*n_Clequ1_01ex_23ux.r + 6.*n_Cqd1_03dx_12D.r + 8.*n_Cqd8_03dx_12D.r + 3./2.*n_Cquqd1_03dx_12u.r + 9.*n_Cquqd1_01ux_23dx.r + 2.*n_Cquqd8_03dx_12u.r + 10.*g1*n_CuB_01ux.r - 16.*g3*n_CuG_01ux.r + 18.*g2*n_CuW_01ux.r, -2.*n_CHd_01dDx.i + 2./9.*g1_2*n_CHd_011.i - 2./3.*n_CHe_01eEx.i + 2./9.*g1_2*n_CHe_011.i + 2./3.*n_CHl1_01Eex.i + 2./9.*g1_2*n_CHl1_011.i + 2.*n_CHl3_01Eex.i - 2./3.*g2_2*n_CHl3_011.i + 2.*n_CHq1_01Ddx.i - 2.*n_CHq1_01Uux.i - 2./9.*g1_2*n_CHq1_011.i + 6.*n_CHq3_01Ddx.i + 6.*n_CHq3_01Uux.i - 2.*g2_2*n_CHq3_011.i + 2.*n_CHu_01uUx.i - 4./9.*g1_2*n_CHu_011.i - 4.*n_CHud_01dUx.i + g1*n_CdB_01dx.i - 16.*g3*n_CdG_01dx.i - 9.*g2*n_CdW_01dx.i + 3.*g1*n_CeB_01ex.i - 3.*g2*n_CeW_01ex.i + 2.*n_Cle_03ex_12E.i - 3.*n_Clequ1_01ex_23ux.i + 6.*n_Cqd1_03dx_12D.i + 8.*n_Cqd8_03dx_12D.i + 3./2.*n_Cquqd1_03dx_12u.i + 9.*n_Cquqd1_01ux_23dx.i + 2.*n_Cquqd8_03dx_12u.i + 10.*g1*n_CuB_01ux.i - 16.*g3*n_CuG_01ux.i + 18.*g2*n_CuW_01ux.i, U);
    outer(s, a, u_T);
    permute<0, 3, 1, 2>(b, s);
    { Ten x;
      SETT(x, -6.*Cqq3_pDdx_rU[k] + 1./3.*Cquqd8_tdDd[k])
      SETM(m, -DdU[k] + (-125./36.*g1_2 + 33./4.*g2_2 - 14./3.*g3_2 + 15.*tr_dD + 5.*tr_eE + 15.*tr_uU)*U[k] + 5.*UuU[k])
      slot<1>(x, Cqq1, m);
      SETM(m, 2.*Dd[k] - 2.*Uu[k])
      slotT<0>(x, Cqq1_rU, m);
      SETM(m, -3.*DdU[k] + (-125./12.*g1_2 - 309./4.*g2_2 - 14.*g3_2 + 45.*tr_dD + 15.*tr_eE + 45.*tr_uU)*U[k] + 15.*UuU[k])
      slot<1>(x, Cqq3, m);
      SETM(m, (17./6.*g1_2 + 9./2.*g2_2 + 20.*g3_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*d[k] - 2.*dDd[k])
      slot<3>(x, Cquqd1, m);
      { Ten y;
        SETT(y, 1./4.*Cquqd1_ruU[k] - 1./2.*Cquqd1_pDdx[k] + 5./4.*Cquqd1_pUux[k] - 1./24.*Cquqd8_ruU[k] + 1./12.*Cquqd8_pDdx[k] - 5./24.*Cquqd8_pUux[k])
        slot<3>(x, y, d); }
      setslotT<2>(s, x, u); }
    { Ten x;
      SETT(x, -Cuu_pUx_ruU[k])
      SETM(m, -1./6.*Dd[k] + 5./6.*Uu[k])
      slotT<0>(x, Cqu8_rU, m);
      SETM(m, -6.*DdU[k] + (295./36.*g1_2 - 51./4.*g2_2 - 14./3.*g3_2 + 15.*tr_dD + 5.*tr_eE + 15.*tr_uU)*U[k] + 10.*UuU[k])
      slotT<0>(x, Cuu, m);
      { Ten y;
        SETT(y, Cqu1_pDdx[k] - 5.*Cqu1_pUux[k])
        slot<1>(x, y, U); }
      slot<3>(s, x, u); }
    { Ten x;
      SETM(m, -uDd[k] - uUu[k])
      setslotT<2>(x, Cquqd1, m);
      SETM(m, (-17./36.*g1_2 - 3./4.*g2_2 + 11./3.*g3_2 + tr_dD + 1./3.*tr_eE + tr_uU)*u[k] + 1./6.*uDd[k] + 1./6.*uUu[k])
      slotT<2>(x, Cquqd8, m);
      { Ten y;
        SETT(y, 1./2.*Cud1_pUx[k] - 1./12.*Cud8_pUx[k])
        slotT<2>(x, y, uD); }
      slot<3>(s, x, d); }
    permute<0, 3, 2, 1>(b, s);
    SETT(s, -1./4.*Cquqd8_pux_ru_tdU[k])
    SETM(m, (13./36.*g1_2 + 15./4.*g2_2 + 4./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*u[k] - 5./2.*uDd[k] + 1./2.*uUu[k])
    slotT<0>(s, Cqu1_sUx, m);
    SETM(m, (-13./216.*g1_2 - 5./8.*g2_2 + 70./9.*g3_2 - 1./2.*tr_dD - 1./6.*tr_eE - 1./2.*tr_uU)*u[k] + 5./12.*uDd[k] - 1./12.*uUu[k])
    slotT<0>(s, Cqu8_sUx, m);
    { Ten x;
      SETT(x, -3./2.*Cqd1_sDx_tdU[k] + 1./4.*Cqd8_sDx_tdU[k] - 3.*Cqu1_sDdUx[k] - 5./2.*Cqu1_sUx_tuU[k] + Cqu1_sUuUx[k] + 1./2.*Cqu8_sDdUx[k] + 5./12.*Cqu8_sUx_tuU[k] - 1./6.*Cqu8_sUuUx[k] + 3./2.*Cquqd1_ru_tdU[k])
      slotT<0>(s, x, u); }
    permute<2, 1, 0, 3>(b, s);
    { Ten x;
      SETT(x, -Cqu8_rU_sUx_tu[k] - 1./4.*Cquqd8_tdDd[k] - 1./4.*Cquqd8_tdUu[k])
      { Ten y;
        SETT(y, -5./4.*Cqd8_rU_sDx[k] + 33./2.*g3_2*Cquqd1[k] - 5./4.*Cquqd8_sDdx[k] + 3./4.*Cquqd8_sUux[k] - 7./8.*Cquqd8_ruU[k])
        slot<3>(x, y, d); }
      setslotT<0>(s, x, u); }
    { Ten x;
      SETT(x, 2.*g3_2*Cud1_sDx[k])
      SETM(m, (47./144.*g1_2 - 15./16.*g2_2 + 43./6.*g3_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*u[k] - 3./8.*uDd[k] - 1./8.*uUu[k])
      slotT<0>(x, Cquqd8, m);
      SETM(m, (-383./144.*g1_2 - 33./16.*g2_2 - g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*D[k] + 3./2.*DdD[k] - 1./2.*UuD[k])
      slotT<2>(x, Cud8, m);
      SETM(m, -5./4.*uU[k])
      slotT<0>(x, Cud8_sDx, m);
      slot<3>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqu8, b);
}
void beta_Cqd1(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (-3./4.*g1_2*g2_2 - 8./3.*g1_2*g3_2 - 479./108.*g1_4 - 14./3.*g3_4)*Cqd1[k] + (29./27.*g1_2*g3_2 + 3.*g2_2*g3_2 - 326./9.*g3_4)*Cqd8[k] + 4./3.*g3_2*Cqd8_pDdx[k] - 1./12.*Cqd8_pDdx_rDd[k] + 33./2.*g2_2*Cqq3_sdx_tD[k] - 1./12.*Cqu8_sdUx_tuD[k])
    SETM(m, (247./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-53./144.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqd1, m);
    SETM(m, (157./72.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Cqd1, m);
    SETM(m, (-83./36.*g1_2 - 51./4.*g2_2 + 38./3.*g3_2 + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*d[k] + 3.*dDd[k])
    slotT<2>(b, Cqq1_tD, m);
    { Ten x;
      SETM(m, (-35./72.*g1_2 - 33./8.*g2_2 + 19./3.*g3_2 + 9./2.*tr_dD + 3./2.*tr_eE + 9./2.*tr_uU)*D[k] + 3.*DdD[k] - UuD[k])
      setslotT<0>(x, Cdd, m);
      slot<1>(b, x, d); }
    { Ten x;
      SETT(x, -3./2.*Cdd_pDx_rd[k] - 5./4.*Cqd1_tdD[k] + 8./3.*g3_2*Cqd8[k] - 1./12.*Cqd8_tdD[k])
      slotT<2>(b, x, dD); }
    { Ten x;
      SETT(x, 2.*Cqd1_tdD[k] - 5./4.*Cqd1_sdDx[k] - 3./2.*Cqq1_sdx_tD[k] - 9./2.*Cqq3_sdx_tD[k])
      SETM(m, -5./4.*Dd[k] + Uu[k])
      slot<1>(x, Cqd1, m);
      slotT<0>(b, x, Dd); }
    { Ten x;
      SETT(x, -11./4.*Cqd1_tdD[k] - Cqd1_sdDx[k] + 4./3.*g3_2*Cqd8[k] - 5./2.*Cqq1_sdx_tD[k] + 15./2.*Cqq3_sdx_tD[k])
      SETM(m, -5./4.*Uu[k])
      slot<1>(x, Cqd1, m);
      slotT<0>(b, x, Uu); }
    { Ten x;
      setslot<3>(x, Cqq1, UuD);
      SETM(m, (-37./144.*g1_2 - 15./16.*g2_2 - 16./3.*g3_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*u[k] - 1./4.*uDd[k] - 1./4.*uUu[k])
      slot<1>(x, Cquqd1, m);
      { Ten y;
        SETT(y, -5./8.*Cquqd1_tdD[k] + 3./4.*Cquqd1_pDdx[k] - 5./4.*Cquqd1_pUux[k] + 11./3.*g3_2*Cquqd8[k] - 1./24.*Cquqd8_tdD[k])
        slot<1>(x, y, u); }
      slotT<2>(b, x, d); }
    { Ten x;
      SETM(m, -1./4.*dU[k])
      setslotT<2>(x, Cqu1, m);
      slot<3>(b, x, uD); }
    { Ten x;
      SETT(x, -1./2.*Cud1_pDdUx[k] + (-287./144.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*Cud1_pUx[k] + 3./2.*Cud1_pUuUx[k] + 4./9.*g3_2*Cud8_pUx[k])
      SETM(m, -1./8.*dDd[k] - 3./8.*dUu[k])
      slotT<2>(x, Cquqd1, m);
      SETM(m, -5./4.*dD[k])
      slotT<2>(x, Cud1_pUx, m);
      slot<1>(b, x, u); }
    SETM(a, -3./2.*CHd[k])
    outer(b, UuUu, a);
    SETM(a, (-1./16.*g1_2 + 33./16.*g2_2 - 8./3.*g3_2 - 3./2.*tr_dD - 1./2.*tr_eE - 3./2.*tr_uU)*CHd[k] + 1./4.*CHd_pdDx[k] - 3./4.*CHud_pdUx[k] - 12.*g2*CdW_pdx[k] + 3./2.*Cdd_tr12dD[k] + 3./2.*Cdd_tr23dDx[k] + 1./4.*Ced_tr01eEx[k] - 1./4.*Cld_tr01Eex[k] - 1./4.*Cledq_tr01ex_rD[k] - 3./4.*Cqd1_tr01Ddx[k] + 3./4.*Cqd1_tr01Uux[k] - 1./6.*Cquqd8_tr12u_pdx[k] - 3./4.*Cud1_tr01uUx[k])
    { Mat x;
      SETM(x, 11./3.*g1*CdB[k] - 4.*g3*CdG[k] - 3./4.*Cquqd1_tr01ux[k] - 1./8.*Cquqd1_tr12u[k])
      slotT<0>(a, x, d); }
    outer(b, Uu, a);
    SETM(a, 3./2.*CHd[k])
    outer(b, DdDd, a);
    SETM(a, (-49./48.*g1_2 - 33./16.*g2_2 + 8./3.*g3_2 + 3./2.*tr_dD + 1./2.*tr_eE + 3./2.*tr_uU)*CHd[k] - 1./4.*CHd_pdDx[k] + 3./4.*CHud_pdUx[k] - g1*CdB_pdx[k] + 4.*g3*CdG_pdx[k] + 1./9.*g3_2*Cdd_tr121[k] - 3./2.*Cdd_tr12dD[k] - 3./2.*Cdd_tr23dDx[k] - 1./4.*Ced_tr01eEx[k] + 1./4.*Cld_tr01Eex[k] - 1./4.*Cledq_tr01ex_rD[k] + 3./4.*Cqd1_tr01Ddx[k] - 3./4.*Cqd1_tr01Uux[k] + Cqd1_tr12D_pdx[k] + 1./18.*g3_2*Cqd8_tr011[k] + 4./3.*Cqd8_tr12D_pdx[k] - 3./4.*Cquqd1_tr01ux_pdx[k] - 1./8.*Cquqd1_tr12u_pdx[k] - 1./6.*Cquqd8_tr12u_pdx[k] + 3./4.*Cud1_tr01uUx[k] + 1./36.*g3_2*Cud8_tr011[k])
    outer(b, Dd, a);
    SETM(a, (1./2.*g1_2*g2_2 - 1./6.*g1_2*tr_dD - 1./18.*g1_2*tr_eE - 1./6.*g1_2*tr_uU + 241./2916.*g1_4)*CHd[k] + 73./324.*g1_2*CHd_pdDx[k] - 59./324.*g1_2*CHud_pdUx[k] + (16./9.*g1*g3_2 - 19./81.*g1_3)*CdB_pdx[k] + (28./81.*g1_2*g3 - 16./3.*g3_3)*CdG_pdx[k] + (-76./729.*g1_2*g3_2 + 80./2187.*g1_4 - 32./27.*g3_4)*Cdd_tr121[k] + 7./27.*g1_2*Cdd_tr12dD[k] + (-2./3.*g1_2*g3_2 + 50./729.*g1_4 - 8.*g3_4)*Cdd_tr231[k] + 1./3.*g1_2*Cdd_tr23dDx[k] - 254./729.*g1_4*Ced_tr011[k] + 5./18.*g1_2*Ced_tr01eEx[k] + (-1./4.*g1_2*g2_2 + 232./729.*g1_4 + 9./4.*g2_4)*Cld_tr011[k] + 2./9.*g1_2*Cld_tr01Eex[k] + 5./81.*g1_2*Cledq_tr01ex_rD[k] + (1./4.*g1_2*g2_2 + 4./9.*g1_2*g3_2 - 7./729.*g1_4 + 27./4.*g2_4 + 8.*g3_4)*Cqd1_tr011[k] - 1./3.*g1_2*Cqd1_tr01Uux[k] - 10./81.*g1_2*Cqd1_tr12D_pdx[k] + (-89./729.*g1_2*g3_2 + 44./27.*g3_4)*Cqd8_tr011[k] - 1./54.*g1_2*Cqd8_tr01Ddx[k] + 5./27.*g1_2*Cquqd1_tr01ux_pdx[k] + (8./9.*g1_2*g3_2 - 77./729.*g1_4 - 4.*g3_4)*Cud1_tr011[k] - 1./2.*g1_2*Cud1_tr01uUx[k] + (37./1458.*g1_2*g3_2 + 22./27.*g3_4)*Cud8_tr011[k])
    { Mat x;
      SETM(x, 1./3.*g1*CdB_rdD[k] + (1./9.*g1_2*g2 - 9.*g2_3)*CdW[k] - 13./243.*g1_2*Cqd8_tr12D[k] + (-1./54.*g1_2 + 1./18.*g3_2)*Cqd8_tr231_rD[k] + (-2./27.*g1_2 + 2./9.*g3_2)*Cqq1_tr121_rD[k] + (-2./9.*g1_2 + 2./3.*g3_2)*Cqq3_tr121_rD[k] + 1./18.*g3_2*Cqu8_tr231_rD[k] + 1./324.*g1_2*Cquqd1_tr12u[k] + 1./243.*g1_2*Cquqd8_tr12u[k])
      slotT<0>(a, x, d); }
    outer1r(b, a);
    SETM(a, -3./2.*CHq1[k])
    outer(b, a, dDdD);
    SETM(a, (31./24.*g1_2 + 51./8.*g2_2 - 16./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*CHq1[k] + 1./4.*CHq1_pDdx[k] + 1./4.*CHq1_pUux[k] + 9./2.*g2_2*CHq3[k] + 3./4.*CHq3_pDdx[k] - 3./4.*CHq3_pUux[k] + 1./2.*g1*CdB_rd[k] + 4.*g3*CdG_rd[k] + 9./2.*g2*CdW_rd[k] - 17./6.*g1*CuB_ru[k] - 4.*g3*CuG_ru[k] - 15./2.*g2*CuW_ru[k] - 1./4.*Cledq_tr01ex_pDx[k] + 1./4.*Clequ1_tr01ex_ru[k] - 1./2.*Clq1_tr01Eex[k] + Cqd1_tr03dx_T_pDx[k] + 3./2.*Cqd1_tr23dDx[k] + 4./3.*Cqd8_tr03dx_T_pDx[k] + 1./18.*g3_2*Cqd8_tr231[k] + 1./2.*Cqe_tr23eEx[k] + 2./9.*g3_2*Cqq1_tr121[k] - 3./2.*Cqq1_tr12Dd[k] + 3./2.*Cqq1_tr12Uu[k] - 3.*Cqq1_tr23Ddx[k] + 3.*Cqq1_tr23Uux[k] + 2./3.*g3_2*Cqq3_tr121[k] - 9./2.*Cqq3_tr12Dd[k] + 9./2.*Cqq3_tr12Uu[k] - 3./2.*Cqu1_tr23uUx[k] + 1./18.*g3_2*Cqu8_tr231[k] - 3./4.*Cquqd1_tr01ux_rd[k] - 1./8.*Cquqd1_tr03dx_T_ru[k] - 1./8.*Cquqd1_tr12u_rd[k] - 3./4.*Cquqd1_tr23dx_ru[k] - 1./6.*Cquqd8_tr03dx_T_ru[k] - 1./6.*Cquqd8_tr12u_rd[k])
    addz1(a, 7./18.*g1_2*CHB + 1./4.*g1*g2*CHWB, 0.);
    outer(b, a, dD);
    SETM(a, (-g1_2*g2_2 + 1./3.*g1_2*tr_dD + 1./9.*g1_2*tr_eE + 1./3.*g1_2*tr_uU - 155./729.*g1_4)*CHq1[k] - 59./324.*g1_2*CHq1_pDdx[k] - 31./324.*g1_2*CHq1_pUux[k] + 23./162.*g1_2*g2_2*CHq3[k] - 59./108.*g1_2*CHq3_pDdx[k] + 31./108.*g1_2*CHq3_pUux[k] + (-16./9.*g1*g3_2 + 71./162.*g1_3)*CdB_rd[k] + (68./81.*g1_2*g3 - 8./3.*g3_3)*CdG_rd[k] + 7./18.*g1_2*g2*CdW_rd[k] + (-16./9.*g1*g3_2 - 283./162.*g1_3)*CuB_ru[k] - 11./18.*g1_2*g2*CuW_ru[k] + 7./81.*g1_2*Cledq_tr01ex_pDx[k] + 11./81.*g1_2*Clequ1_tr01ex_ru[k] - g1_2*Clequ3_tr01ex_ru[k] + (1./2.*g1_2*g2_2 - 224./729.*g1_4)*Clq1_tr011[k] - 4./9.*g1_2*Clq1_tr01Eex[k] + 7./162.*g1_2*g2_2*Clq3_tr011[k] - 14./81.*g1_2*Cqd1_tr03dx_T_pDx[k] + (8./9.*g1_2*g3_2 + 199./729.*g1_4 + 4.*g3_4)*Cqd1_tr231[k] - 1./3.*g1_2*Cqd1_tr23dDx[k] - 85./486.*g1_2*Cqd8_tr03dx_T_pDx[k] + (-328./729.*g1_2*g3_2 + 22./27.*g3_4)*Cqd8_tr231[k] - 1./54.*g1_2*Cqd8_tr23dDx[k] + 1153./729.*g1_4*Cqe_tr231[k] - 5./9.*g1_2*Cqe_tr23eEx[k] + (29./81.*g1_2*g2_2 - 22./729.*g1_2*g3_2 - 7./2187.*g1_4 - 32./27.*g3_4)*Cqq1_tr121[k] + 2./27.*g1_2*Cqq1_tr12Dd[k] + 8./27.*g1_2*Cqq1_tr12Uu[k] + (-g1_2*g2_2 - 4./3.*g1_2*g3_2 + 52./729.*g1_4 - 16.*g3_4)*Cqq1_tr231[k] + 4./3.*g1_2*Cqq1_tr23Uux[k] + (-83./81.*g1_2*g2_2 - 22./243.*g1_2*g3_2 - 7./729.*g1_4 - 32./9.*g3_4)*Cqq3_tr121[k] + 2./9.*g1_2*Cqq3_tr12Dd[k] + 8./9.*g1_2*Cqq3_tr12Uu[k] + 43./27.*g1_2*g2_2*Cqq3_tr231[k] + 22./81.*g1_2*Cqu1_tr03ux_T_pUx[k] + (-16./9.*g1_2*g3_2 + 844./729.*g1_4 + 4.*g3_4)*Cqu1_tr231[k] + g1_2*Cqu1_tr23uUx[k] + 203./486.*g1_2*Cqu8_tr03ux_T_pUx[k] + (860./729.*g1_2*g3_2 + 22./27.*g3_4)*Cqu8_tr231[k] - 1./54.*g1_2*Cqu8_tr23uUx[k] + 7./27.*g1_2*Cquqd1_tr01ux_rd[k] + 11./324.*g1_2*Cquqd1_tr12u_rd[k] + 17./972.*g1_2*Cquqd8_tr12u_rd[k] - 1./108.*g1_2*Cquqd8_tr23dx_ru[k] + 8./27.*g1_2*Cuu_tr121_pUx_ru[k])
    { Mat x;
      SETM(x, -2./3.*g1*CdB_pDdx[k] + 1./3.*g1*CdB_pUux[k] + (-4./27.*g1_2 + 1./9.*g3_2)*Cdd_tr121_pDx[k] + (-1./54.*g1_2 + 1./18.*g3_2)*Cqd8_tr011_pDx[k] - 1./108.*g1_2*Cquqd8_tr01ux[k] + 1./36.*g3_2*Cud8_tr011_pDx[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, (-148./81.*g1_2*g3 - 8./3.*g3_3)*CuG[k] - 1./54.*g1_2*Cqu8_tr011_pUx[k] - 7./324.*g1_2*Cquqd1_tr03dx_T[k] - 11./27.*g1_2*Cquqd1_tr23dx[k] - 55./972.*g1_2*Cquqd8_tr03dx_T[k])
      SETM(m, 1./3.*g1*Dd[k] - 2./3.*g1*Uu[k])
      slotT<0>(x, CuB, m);
      slot<1>(a, x, u); }
    addz1(a, (80./27.*g1_2*g3_3 - 20.*g3_5)*CG - 2./27.*g1_4*CHB - 1./9.*g1_3*g2*CHWB + 5./9.*g1_2*g2_3*CW - 2./27.*g1_3*n_CdB_01dx.r + (2./81.*g1_2*g3_2 - 8./243.*g1_4)*n_Cdd_031_121.r - 2./9.*g1_3*n_CeB_01ex.r - 8./81.*g1_4*n_Cee_011_231.r - 4./81.*g1_4*n_Cll_031_121.r + 2./81.*g1_2*g3_2*n_Cqd8_011_231.r + (4./81.*g1_2*g3_2 - 4./243.*g1_4)*n_Cqq1_031_121.r + (4./27.*g1_2*g3_2 - 4./81.*g1_4)*n_Cqq3_031_121.r + 1./81.*g1_2*g3_2*n_Cqu8_011_231.r + 10./27.*g1_3*n_CuB_01ux.r + 1./162.*g1_2*g3_2*n_Cud8_011_231.r - 32./243.*g1_4*n_Cuu_031_121.r, -2./27.*g1_3*n_CdB_01dx.i + (2./81.*g1_2*g3_2 - 8./243.*g1_4)*n_Cdd_031_121.i - 2./9.*g1_3*n_CeB_01ex.i - 8./81.*g1_4*n_Cee_011_231.i - 4./81.*g1_4*n_Cll_031_121.i + 2./81.*g1_2*g3_2*n_Cqd8_011_231.i + (4./81.*g1_2*g3_2 - 4./243.*g1_4)*n_Cqq1_031_121.i + (4./27.*g1_2*g3_2 - 4./81.*g1_4)*n_Cqq3_031_121.i + 1./81.*g1_2*g3_2*n_Cqu8_011_231.i + 10./27.*g1_3*n_CuB_01ux.i + 1./162.*g1_2*g3_2*n_Cud8_011_231.i - 32./243.*g1_4*n_Cuu_031_121.i);
    addz(a, 5./18.*g1_2*CHB + 3./4.*g1*g2*CHWB, 0., Dd);
    addz(a, -1./18.*g1_2*CHB - 3./4.*g1*g2*CHWB, 0., Uu);
    outer1(b, a);
    zero(s);
    SETM(a, 1./12.*CHd_T_pd[k] + 5./12.*CHq1_T_rdx[k] - 5./4.*CHq3_T_rdx[k])
    outer(s, UuD, a);
    SETM(a, 3./4.*CHd_T_pd[k] - 1./4.*CHq1_T_rdx[k] - 5./4.*CHq3_T_rdx[k])
    outer(s, DdD, a);
    SETM(a, (-55./72.*g1_2 - 1./8.*g2_2 - 8./3.*g3_2 + 1./2.*tr_dD)*Cledq_tr01ex_T[k] + 1./12.*Cledq_tr01ex_T_pUu[k] + 3./4.*Cledq_tr01eEex_T[k] + (1./27.*g1_2 + g2_2 + 64./9.*g3_2 - tr_dD)*Cqd1_tr03dx[k] - 2.*Cqd1_tr03dDdx[k] + 7./12.*Cqd1_tr03dUux[k] + (4./81.*g1_2 + 4./3.*g2_2 + 472./27.*g3_2 - 4./3.*tr_dD)*Cqd8_tr03dx[k] - 8./3.*Cqd8_tr03dDdx[k] + 7./9.*Cqd8_tr03dUux[k])
    SETM(m, (-91./648.*g1_2 - 1./8.*g2_2 + 8./9.*g3_2)*d[k] + 1./2.*dDd[k] - 1./3.*dUu[k])
    slot<0>(a, CHd_T, m);
    SETM(m, (161./648.*g1_2 - 5./8.*g2_2 - 8./9.*g3_2)*d[k] - dDd[k] + 1./6.*dUu[k])
    slotT<1>(a, CHq1_T, m);
    SETM(m, -1./3.*Dd[k] + 1./6.*Uu[k])
    slot<0>(a, CHq1_T_rdx, m);
    SETM(m, (-1./72.*g1_2 + 89./72.*g2_2 - 8./3.*g3_2)*d[k] - 1./2.*dUu[k])
    slotT<1>(a, CHq3_T, m);
    { Mat x;
      SETM(x, 1./6.*CHd_T_rdDx[k] + (14./243.*g1_2 + 74./81.*g3_2)*Cdd_tr121_T[k] + 44./81.*g1_2*Cdd_tr231_T[k] - 2.*Cdd_tr23dDx_T[k] + 22./81.*g1_2*Ced_tr011_T[k] - 1./2.*Ced_tr01eEx_T[k] + 22./81.*g1_2*Cld_tr011_T[k] - 1./2.*Cld_tr01Eex_T[k] - 22./81.*g1_2*Cqd1_tr011_T[k] - 2.*Cqd1_tr01Ddx_T[k] - 11./81.*g3_2*Cqd8_tr011_T[k] - 44./81.*g1_2*Cud1_tr011_T[k] - 11./162.*g3_2*Cud8_tr011_T[k])
      slot<0>(a, x, d); }
    { Mat x;
      SETM(x, -20./81.*g1_2*Clq1_tr011_T[k] - 1./2.*Clq1_tr01Eex_T[k] + 8./9.*g2_2*Clq3_tr011_T[k] - 3./2.*Clq3_tr01Eex_T[k] - 20./81.*g1_2*Cqd1_tr231_T[k] - 2.*Cqd1_tr23dDx_T[k] - 11./162.*g3_2*Cqd8_tr231_T[k] - 20./81.*g1_2*Cqe_tr231_T[k] - 1./2.*Cqe_tr23eEx_T[k] + (-1./243.*g1_2 + 5./9.*g2_2 + 74./81.*g3_2)*Cqq1_tr121_T[k] + 1./2.*Cqq1_tr12Uu_T[k] + 40./81.*g1_2*Cqq1_tr231_T[k] - 2.*Cqq1_tr23Ddx_T[k] + (-1./81.*g1_2 - 5./9.*g2_2 + 74./27.*g3_2)*Cqq3_tr121_T[k] - 3./2.*Cqq3_tr12Uu_T[k] + 16./3.*g2_2*Cqq3_tr231_T[k] - 6.*Cqq3_tr23Ddx_T[k] + 40./81.*g1_2*Cqu1_tr231_T[k] - 11./162.*g3_2*Cqu8_tr231_T[k])
      SETM(m, -1./2.*Uu[k])
      slot<0>(x, CHq3_T, m);
      { Mat y;
        SETM(y, 1./3.*g1*CuB_T[k] + g2*CuW_T[k] - 1./12.*Cqu1_tr12U_T[k] - 1./9.*Cqu8_tr12U_T[k] - 1./6.*Cquqd1_tr03dx[k] - 1./2.*Cquqd1_tr23dx_T[k] - 2./9.*Cquqd8_tr03dx[k])
        slot<0>(x, y, u); }
      slotT<1>(a, x, d); }
    { Mat x;
      SETM(x, 1./4.*Cud1_tr03dUx[k] + 1./3.*Cud8_tr03dUx[k])
      slot<0>(a, x, u); }
    outer(s, D, a);
    SETM(a, 1./2.*CHud_pUx[k] - 4./9.*g1*CdB[k] + 16./9.*g3*CdG[k] + 2.*g2*CdW[k])
    outer(s, a, dUu_T);
    SETM(a, CdH[k])
    addz(a, 1./4.*CHD - 1./2.*CHbox, 0., D);
    outer(s, a, dDd_T);
    SETM(a, (-59./216.*g1_2 - 1./8.*g2_2 + 8./9.*g3_2)*CHud_pUx[k] + 1./6.*CHud_pUuUx[k] + (-31./24.*g1*g2_2 + 56./27.*g1*g3_2 - 4./3.*g1*tr_eE + 1./2.*g1*tr_uU + 763./648.*g1_3)*CdB[k] + 1./18.*g1*CdB_rdD[k] + 1./9.*g1*CdB_pDdx[k] - 13./18.*g1*CdB_pUux[k] + (130./81.*g1_2*g3 + 2./3.*g2_2*g3 - 8.*g3*tr_dD - 8./3.*g3*tr_eE - 8.*g3*tr_uU + 760./27.*g3_3)*CdG[k] - 8./9.*g3*CdG_rdD[k] - 16./9.*g3*CdG_pDdx[k] + 8./9.*g3*CdG_pUux[k] - lambda*CdH[k] + (95./72.*g1_2*g2 - 56./3.*g2*g3_2 - 9./2.*g2*tr_uU + 23./8.*g2_3)*CdW[k] - 1./2.*g2*CdW_rdD[k] + 1./2.*g2*CdW_pUux[k] + 1./3.*g1*CuB_ruD[k] + 2.*g2*CuW_ruD[k] - 1./12.*Clequ1_tr01ex_ruD[k] + (-13./18.*g1_2 - 3./2.*g2_2 - 44./3.*g3_2 + 3./2.*tr_dD)*Cquqd1_tr01ux[k] + 1./4.*Cquqd1_tr01ux_pUux[k] - 3./4.*Cquqd1_tr01uDdx[k] + 9./4.*Cquqd1_tr01uUux[k] + 1./24.*Cquqd1_tr03dx_T_ruD[k] + (-19./144.*g1_2 - 5./16.*g2_2 - 2.*g3_2 + 1./4.*tr_dD)*Cquqd1_tr12u[k] + 1./24.*Cquqd1_tr12u_pUux[k] - 5./24.*Cquqd1_tr12uDd[k] + 3./8.*Cquqd1_tr12uUu[k] + 1./4.*Cquqd1_tr23dx_ruD[k] + 1./18.*Cquqd8_tr03dx_T_ruD[k] + (-19./108.*g1_2 - 5./12.*g2_2 - 17./3.*g3_2 + 1./3.*tr_dD)*Cquqd8_tr12u[k] + 1./18.*Cquqd8_tr12u_pUux[k] - 5./18.*Cquqd8_tr12uDd[k] + 1./2.*Cquqd8_tr12uUu[k])
    SETM(m, 1./6.*U[k])
    slotT<0>(a, CHud_rdD, m);
    addz(a, -80./3.*g3_3*CG + 1./54.*g1_2*CHB + (-1./108.*g1_2 - 1./6.*lambda)*CHD + 32./9.*g3_2*CHG + 1./2.*g2_2*CHW - 1./6.*g1*g2*CHWB + (-1./108.*g1_2 - 1./36.*g2_2 + 2./3.*lambda)*CHbox + 7./4.*g2_3*CW - 1./3.*n_CHd_01dDx.r + 1./27.*g1_2*n_CHd_011.r - 1./9.*n_CHe_01eEx.r + 1./27.*g1_2*n_CHe_011.r + 1./9.*n_CHl1_01Eex.r + 1./27.*g1_2*n_CHl1_011.r + 1./3.*n_CHl3_01Eex.r - 1./9.*g2_2*n_CHl3_011.r + 1./3.*n_CHq1_01Ddx.r - 1./3.*n_CHq1_01Uux.r - 1./27.*g1_2*n_CHq1_011.r + n_CHq3_01Ddx.r + n_CHq3_01Uux.r - 1./3.*g2_2*n_CHq3_011.r + 1./3.*n_CHu_01uUx.r - 2./27.*g1_2*n_CHu_011.r - 2./3.*n_CHud_01dUx.r - 1./3.*g1*n_CdB_01dx.r - 8./3.*g3*n_CdG_01dx.r + 3.*g2*n_CdW_01dx.r + 1./3.*g1*n_CeB_01ex.r + g2*n_CeW_01ex.r + 1./3.*n_Cle_03ex_12E.r + 1./2.*n_Cledq_01ex_23Dx.r + n_Cqu1_03ux_12U.r + 4./3.*n_Cqu8_03ux_12U.r + 1./4.*n_Cquqd1_03dx_12u.r + 3./2.*n_Cquqd1_01ux_23dx.r + 1./3.*n_Cquqd8_03dx_12u.r - 5./6.*g1*n_CuB_01ux.r - 8./3.*g3*n_CuG_01ux.r - 3./2.*g2*n_CuW_01ux.r, -1./3.*n_CHd_01dDx.i + 1./27.*g1_2*n_CHd_011.i - 1./9.*n_CHe_01eEx.i + 1./27.*g1_2*n_CHe_011.i + 1./9.*n_CHl1_01Eex.i + 1./27.*g1_2*n_CHl1_011.i + 1./3.*n_CHl3_01Eex.i - 1./9.*g2_2*n_CHl3_011.i + 1./3.*n_CHq1_01Ddx.i - 1./3.*n_CHq1_01Uux.i - 1./27.*g1_2*n_CHq1_011.i + n_CHq3_01Ddx.i + n_CHq3_01Uux.i - 1./3.*g2_2*n_CHq3_011.i + 1./3.*n_CHu_01uUx.i - 2./27.*g1_2*n_CHu_011.i - 2./3.*n_CHud_01dUx.i - 1./3.*g1*n_CdB_01dx.i - 8./3.*g3*n_CdG_01dx.i + 3.*g2*n_CdW_01dx.i + 1./3.*g1*n_CeB_01ex.i + g2*n_CeW_01ex.i + 1./3.*n_Cle_03ex_12E.i + 1./2.*n_Cledq_01ex_23Dx.i + n_Cqu1_03ux_12U.i + 4./3.*n_Cqu8_03ux_12U.i + 1./4.*n_Cquqd1_03dx_12u.i + 3./2.*n_Cquqd1_01ux_23dx.i + 1./3.*n_Cquqd8_03dx_12u.i - 5./6.*g1*n_CuB_01ux.i - 8./3.*g3*n_CuG_01ux.i - 3./2.*g2*n_CuW_01ux.i, D);
    addz(a, -1./12.*CHD + 1./6.*CHbox, 0., UuD);
    outer(s, a, d_T);
    permute<0, 3, 1, 2>(b, s);
    SETM(m, (-125./216.*g1_2 + 11./8.*g2_2 + 29./9.*g3_2 + 5./2.*tr_dD + 5./6.*tr_eE + 5./2.*tr_uU)*d[k] - 1./6.*dUu[k])
    setslotT<2>(s, Cqq1_rD, m);
    SETM(m, (-125./72.*g1_2 - 103./8.*g2_2 + 29./3.*g3_2 + 15./2.*tr_dD + 5./2.*tr_eE + 15./2.*tr_uU)*d[k] - 1./2.*dUu[k])
    slotT<2>(s, Cqq3_rD, m);
    { Ten x;
      SETT(x, -1./6.*Cdd_pDx_rdD[k] - 5./6.*Cqd1_pDdx_rD[k] - 11./18.*Cqd8_pDdx_rD[k] + 1./4.*Cquqd1_ruD_sdx[k] + 5./24.*Cquqd8_ruD_sdx[k])
      SETM(m, (-41./216.*g1_2 - 17./8.*g2_2 + 29./9.*g3_2 + 5./2.*tr_dD + 5./6.*tr_eE + 5./2.*tr_uU)*D[k] + 5./3.*DdD[k] - UuD[k])
      slotT<0>(x, Cdd, m);
      slot<3>(s, x, d); }
    { Ten x;
      SETT(x, 5./6.*Cqq1_rDdD[k] + 5./2.*Cqq3_rDdD[k] - Cqq3_pUux_rD[k])
      SETM(m, -1./3.*Dd[k] + 1./3.*Uu[k])
      slotT<0>(x, Cqq1_rD, m);
      slotT<2>(s, x, d); }
    permute<0, 3, 2, 1>(b, s);
    SETM(m, (61./216.*g1_2 + 5./8.*g2_2 - 16./9.*g3_2 + 1./2.*tr_dD + 1./6.*tr_eE + 1./2.*tr_uU)*d[k] + 1./12.*dDd[k] - 5./12.*dUu[k])
    setslotT<0>(s, Cqd1_sDx, m);
    SETM(m, (61./162.*g1_2 + 5./6.*g2_2 - 352./27.*g3_2 + 2./3.*tr_dD + 2./9.*tr_eE + 2./3.*tr_uU)*d[k] + 1./9.*dDd[k] - 5./9.*dUu[k])
    slotT<0>(s, Cqd8_sDx, m);
    SETM(m, (1./3.*g1_2 + g2_2 - 20./9.*g3_2 - 4./3.*tr_dD - 4./9.*tr_eE - 4./3.*tr_uU)*d[k] - 2./9.*dDd[k] - 2./9.*dUu[k])
    slotT<0>(s, Cquqd8_ru, m);
    { Ten x;
      SETT(x, 1./6.*Cqd1_sDdDx[k] - 1./2.*Cqd1_sUuDx[k] + 1./6.*Cqd1_rUu_sDx[k] + 2./9.*Cqd8_sDdDx[k] - 2./3.*Cqd8_sUuDx[k] + 2./9.*Cqd8_rUu_sDx[k] - 1./4.*Cqu1_sUx_tuD[k] - 1./12.*Cqu8_sUx_tuD[k] - 1./3.*Cquqd1_ruUu[k] - 4./9.*Cquqd8_ruUu[k])
      { Ten y;
        SETT(y, -5./12.*Cqd1_sDx[k] - 11./36.*Cqd8_sDx[k] - 5./72.*Cquqd8_ru[k])
        slot<3>(x, y, dD); }
      slotT<0>(s, x, d); }
    { Ten x;
      SETM(m, (1./4.*g1_2 + 3./4.*g2_2 + 16./3.*g3_2 - tr_dD - 1./3.*tr_eE - tr_uU)*d[k] - 1./6.*dDd[k] - 1./6.*dUu[k])
      setslotT<0>(x, Cquqd1, m);
      { Ten y;
        SETT(y, 1./24.*Cquqd1_tdD[k] + 5./24.*Cquqd1_sDdx[k] - 1./12.*Cquqd1_sUux[k] + 5./18.*Cquqd8_sDdx[k] - 1./9.*Cquqd8_sUux[k])
        slotT<0>(x, y, d); }
      { Ten y;
        SETT(y, 1./12.*Cud1_sDx[k] + 1./9.*Cud8_sDx[k])
        slotT<0>(x, y, dU); }
      slot<1>(s, x, u); }
    permute<2, 1, 0, 3>(b, s);
    { Ten x;
      SETT(x, -1./6.*Cqd8_rD_sDx_td[k] - 1./24.*Cquqd8_ruD_td[k])
      SETM(m, 1./8.*uD[k])
      slot<1>(x, Cquqd1_td, m);
      { Ten y;
        SETT(y, -3./4.*Cqu1_sUx_tu[k] - 1./12.*Cqu8_sUx_tu[k])
        slot<1>(x, y, D); }
      setslotT<0>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqd1, b);
}
void beta_Cqd8(double *f)
{
    const double CG = c.CG, CHB = c.CHB, CHD = c.CHD, CHG = c.CHG, CHW = c.CHW, CHWB = c.CHWB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, g3_5 = c.g3_5, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 10.*g3_2*Cdd_pDx_rd[k] + (29./6.*g1_2*g3_2 + 27./2.*g2_2*g3_2 - 55.*g3_4)*Cqd1[k] + (-3./4.*g1_2*g2_2 + 187./72.*g1_2*g3_2 - 479./108.*g1_4 + 45./8.*g2_2*g3_2 - 961./12.*g3_4)*Cqd8[k] - 7./4.*Cqd8_pDdx_rDd[k] + 20.*g3_2*Cqq1_sdx_tD[k] - 3./4.*Cqu8_sdUx_tuD[k])
    SETM(m, 6.*g3_2*Dd[k] + 6.*g3_2*Uu[k])
    slotT<0>(b, Cqd1, m);
    SETM(m, (247./144.*g1_2 + 33./16.*g2_2 + 13./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-53./144.*g1_2 + 33./16.*g2_2 + 13./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cqd8, m);
    SETM(m, (157./72.*g1_2 + 51./8.*g2_2 + 26./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Cqd8, m);
    { Ten x;
      SETT(x, 12.*g3_2*Cqd1[k] - 7./4.*Cqd8_tdD[k] - 5./4.*Cqd8_pDdx[k] - Cqd8_pUux[k])
      slotT<2>(b, x, dD); }
    { Ten x;
      SETT(x, 2.*Cqd8_pDdx[k] - 11./4.*Cqd8_pUux[k])
      slot<3>(b, x, dD); }
    { Ten x;
      SETT(x, Cqd8_pDdx[k] - 5./4.*Cqd8_pUux[k])
      slot<1>(b, x, Uu); }
    { Ten x;
      SETT(x, 33./2.*g3_2*Cquqd1_ru[k] - 1./4.*Cquqd8_ruDd[k] - 1./4.*Cquqd8_ruUu[k])
      { Ten y;
        SETT(y, -7./8.*Cquqd8_tdD[k] + 3./4.*Cquqd8_pDdx[k] - 5./4.*Cquqd8_pUux[k])
        slot<1>(x, y, u); }
      slotT<2>(b, x, d); }
    { Ten x;
      SETT(x, 2.*g3_2*Cud1_pUx[k])
      SETM(m, (-37./144.*g1_2 - 15./16.*g2_2 + 43./6.*g3_2 - 3./4.*tr_dD - 1./4.*tr_eE - 3./4.*tr_uU)*d[k] - 1./8.*dDd[k] - 3./8.*dUu[k])
      slotT<2>(x, Cquqd8, m);
      SETM(m, -1./2.*DdU[k] + (-287./144.*g1_2 - 33./16.*g2_2 - g3_2 + 9./4.*tr_dD + 3./4.*tr_eE + 9./4.*tr_uU)*U[k] + 3./2.*UuU[k])
      slotT<0>(x, Cud8, m);
      SETM(m, -5./4.*U[k])
      slotT<0>(x, Cud8_sdDx, m);
      slot<1>(b, x, u); }
    SETM(a, 19./2.*g3_2*CHd[k] + 10.*g3*CdG_pdx[k])
    outer(b, Uu, a);
    SETM(a, -19./2.*g3_2*CHd[k] + 2./3.*g3_2*Cdd_tr121[k] + 1./3.*g3_2*Cqd8_tr011[k] + 1./6.*g3_2*Cud8_tr011[k])
    outer(b, Dd, a);
    SETM(a, 245./162.*g1_2*g3_2*CHd[k] - 14./9.*g3_2*CHd_pdDx[k] - 2./9.*g3_2*CHud_pdUx[k] + (-10./9.*g1_2*g3 - 212./9.*g3_3)*CdG_pdx[k] + (-88./243.*g1_2*g3_2 + 1700./81.*g3_4)*Cdd_tr121[k] - 20./3.*g3_2*Cdd_tr12dD[k] + (-334./81.*g1_2*g3_2 - 14./3.*g3_4)*Cdd_tr231[k] - 167./81.*g1_2*g3_2*Ced_tr011[k] - 167./81.*g1_2*g3_2*Cld_tr011[k] + 8./9.*g3_2*Cledq_tr01ex_rD[k] + (167./81.*g1_2*g3_2 - 22./3.*g3_4)*Cqd1_tr011[k] - 16./9.*g3_2*Cqd1_tr12D_pdx[k] + (7./18.*g1_2*g3_2 + 3./2.*g2_2*g3_2 + 781./81.*g3_4)*Cqd8_tr011[k] - 2./3.*g3_2*Cqd8_tr01Ddx[k] - g3_2*Cqd8_tr01Uux[k] - 10./27.*g3_2*Cqd8_tr12D_pdx[k] + 4./9.*g3_2*Cquqd1_tr12u_pdx[k] + (334./81.*g1_2*g3_2 - 1./3.*g3_4)*Cud1_tr011[k] + (-19./54.*g1_2*g3_2 + 601./162.*g3_4)*Cud8_tr011[k] - g3_2*Cud8_tr01uUx[k])
    { Mat x;
      SETM(x, -28./9.*g1*g3_2*CdB[k] + 2.*g3*CdG_rdD[k] + 16.*g2*g3_2*CdW[k] + 2./3.*g3_2*Cqd8_tr231_rD[k] - 4./3.*g3_2*Cqq1_tr121_rD[k] - 4.*g3_2*Cqq3_tr121_rD[k] + 1./3.*g3_2*Cqu8_tr231_rD[k] + 8./3.*g3_2*Cquqd1_tr01ux[k] + 16./27.*g3_2*Cquqd8_tr12u[k])
      slotT<0>(a, x, d); }
    outer1r(b, a);
    SETM(a, 19.*g3_2*CHq1[k] + 10.*g3*CuG_ru[k] + 1./3.*g3_2*Cqd8_tr231[k] + 4./3.*g3_2*Cqq1_tr121[k] + 4.*g3_2*Cqq3_tr121[k] + 1./3.*g3_2*Cqu8_tr231[k])
    addz1(a, 9.*g3_3*CG - 4.*g3_2*CHG, 0.);
    outer(b, a, dD);
    SETM(a, -176./81.*g1_2*g3_2*CHq1[k] + 7./9.*g3_2*CHq1_pDdx[k] - 7./9.*g3_2*CHq1_pUux[k] - 23./9.*g2_2*g3_2*CHq3[k] + 7./3.*g3_2*CHq3_pDdx[k] + 7./3.*g3_2*CHq3_pUux[k] + 22./9.*g1*g3_2*CdB_rd[k] + 70./9.*g1*g3_2*CuB_ru[k] + (28./9.*g1_2*g3 - 106./9.*g3_3)*CuG_ru[k] + 4./9.*g3_2*Cledq_tr01ex_pDx[k] - 4./9.*g3_2*Clequ1_tr01ex_ru[k] + 232./81.*g1_2*g3_2*Clq1_tr011[k] - 34./9.*g2_2*g3_2*Clq3_tr011[k] - 8./9.*g3_2*Cqd1_tr03dx_T_pDx[k] + (232./81.*g1_2*g3_2 - 11./3.*g3_4)*Cqd1_tr231[k] - 5./27.*g3_2*Cqd8_tr03dx_T_pDx[k] + (7./9.*g1_2*g3_2 + 727./162.*g3_4)*Cqd8_tr231[k] - 2./3.*g3_2*Cqd8_tr23dDx[k] + 232./81.*g1_2*g3_2*Cqe_tr231[k] + (86./243.*g1_2*g3_2 - 58./9.*g2_2*g3_2 + 1592./81.*g3_4)*Cqq1_tr121[k] - 10./3.*g3_2*Cqq1_tr12Dd[k] - 10./3.*g3_2*Cqq1_tr12Uu[k] + (-464./81.*g1_2*g3_2 - 28./3.*g3_4)*Cqq1_tr231[k] + (86./81.*g1_2*g3_2 + 166./9.*g2_2*g3_2 + 1592./27.*g3_4)*Cqq3_tr121[k] - 10.*g3_2*Cqq3_tr12Dd[k] - 10.*g3_2*Cqq3_tr12Uu[k] - 68./3.*g2_2*g3_2*Cqq3_tr231[k] - 8./9.*g3_2*Cqu1_tr03ux_T_pUx[k] + (-464./81.*g1_2*g3_2 - 11./3.*g3_4)*Cqu1_tr231[k] - 5./27.*g3_2*Cqu8_tr03ux_T_pUx[k] + (-3./2.*g1_2*g3_2 + 727./162.*g3_4)*Cqu8_tr231[k] - 2./3.*g3_2*Cqu8_tr23uUx[k] - 1./9.*g3_2*Cquqd1_tr12u_rd[k] + 1./6.*g3_2*Cquqd8_tr01ux_rd[k] + 19./54.*g3_2*Cquqd8_tr12u_rd[k] + 1./6.*g3_2*Cquqd8_tr23dx_ru[k])
    { Mat x;
      SETM(x, (-14./9.*g1_2*g3 - 106./9.*g3_3)*CdG[k] + 2.*g3*CdG_pDdx[k] - g3*CdG_pUux[k] + 2.*g2*g3_2*CdW[k] - 2./3.*g3_2*Cdd_tr121_pDx[k] + 2./3.*g3_2*Cqd8_tr011_pDx[k] + 4./3.*g3_2*Cquqd1_tr01ux[k] + 1./6.*g3_2*Cud8_tr011_pDx[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, -g3*CuG_pDdx[k] + 2.*g3*CuG_pUux[k] + 2.*g2*g3_2*CuW[k] + 1./3.*g3_2*Cqu8_tr011_pUx[k] - 1./9.*g3_2*Cquqd1_tr03dx_T[k] + 4./3.*g3_2*Cquqd1_tr23dx[k] + 19./54.*g3_2*Cquqd8_tr03dx_T[k] - 4./3.*g3_2*Cuu_tr121_pUx[k])
      slot<1>(a, x, u); }
    addz1(a, (-7.*g1_2*g3_3 + 74./3.*g3_5)*CG - 10.*g2_3*g3_2*CW - 8./3.*g3_3*n_CdG_01dx.r + 4./9.*g3_4*n_Cdd_031_121.r - 4./9.*g3_4*n_Cqd8_011_231.r + 8./9.*g3_4*n_Cqq1_031_121.r + 8./3.*g3_4*n_Cqq3_031_121.r - 2./9.*g3_4*n_Cqu8_011_231.r - 8./3.*g3_3*n_CuG_01ux.r - 1./9.*g3_4*n_Cud8_011_231.r + 8./9.*g3_4*n_Cuu_031_121.r, -8./3.*g3_3*n_CdG_01dx.i + 4./9.*g3_4*n_Cdd_031_121.i - 4./9.*g3_4*n_Cqd8_011_231.i + 8./9.*g3_4*n_Cqq1_031_121.i + 8./3.*g3_4*n_Cqq3_031_121.i - 2./9.*g3_4*n_Cqu8_011_231.i - 8./3.*g3_3*n_CuG_01ux.i - 1./9.*g3_4*n_Cud8_011_231.i + 8./9.*g3_4*n_Cuu_031_121.i);
    addz(a, 9./2.*g3_3*CG - 2.*g3_2*CHG, 0., Dd);
    addz(a, 9./2.*g3_3*CG - 2.*g3_2*CHG, 0., Uu);
    outer1(b, a);
    zero(s);
    SETM(a, 1./2.*CHd_T_pd[k] + 5./2.*CHq1_T_rdx[k] - 15./2.*CHq3_T_rdx[k])
    outer(s, UuD, a);
    SETM(a, 9./2.*CHd_T_pd[k] - 3./2.*CHq1_T_rdx[k] - 15./2.*CHq3_T_rdx[k])
    outer(s, DdD, a);
    SETM(a, (-55./12.*g1_2 - 3./4.*g2_2 + 2.*g3_2 + 3.*tr_dD)*Cledq_tr01ex_T[k] + 1./2.*Cledq_tr01ex_T_pUu[k] + 9./2.*Cledq_tr01eEex_T[k] + (2./9.*g1_2 + 6.*g2_2 + 20./3.*g3_2 - 6.*tr_dD)*Cqd1_tr03dx[k] - 12.*Cqd1_tr03dDdx[k] + 7./2.*Cqd1_tr03dUux[k] - 130./27.*g3_2*Cqd8_tr011_T_pd[k] + (8./27.*g1_2 + 8.*g2_2 + 512./9.*g3_2 - 8.*tr_dD)*Cqd8_tr03dx[k] - 16.*Cqd8_tr03dDdx[k] + 14./3.*Cqd8_tr03dUux[k])
    SETM(m, (-91./108.*g1_2 - 3./4.*g2_2 + 16./3.*g3_2)*d[k] + 3.*dDd[k] - 2.*dUu[k])
    slot<0>(a, CHd_T, m);
    SETM(m, (161./108.*g1_2 - 15./4.*g2_2 - 16./3.*g3_2)*d[k] - 6.*dDd[k] + dUu[k])
    slotT<1>(a, CHq1_T, m);
    SETM(m, -2.*Dd[k] + Uu[k])
    slot<0>(a, CHq1_T_rdx, m);
    SETM(m, (-1./12.*g1_2 + 89./12.*g2_2 - 16.*g3_2)*d[k] - 3.*dUu[k])
    slotT<1>(a, CHq3_T, m);
    { Mat x;
      SETM(x, CHd_T_rdDx[k] + (28./81.*g1_2 - 68./27.*g3_2)*Cdd_tr121_T[k] + 88./27.*g1_2*Cdd_tr231_T[k] - 12.*Cdd_tr23dDx_T[k] + 44./27.*g1_2*Ced_tr011_T[k] - 3.*Ced_tr01eEx_T[k] + 44./27.*g1_2*Cld_tr011_T[k] - 3.*Cld_tr01Eex_T[k] - 44./27.*g1_2*Cqd1_tr011_T[k] - 12.*Cqd1_tr01Ddx_T[k] - 88./27.*g1_2*Cud1_tr011_T[k] - 65./27.*g3_2*Cud8_tr011_T[k])
      slot<0>(a, x, d); }
    { Mat x;
      SETM(x, -40./27.*g1_2*Clq1_tr011_T[k] - 3.*Clq1_tr01Eex_T[k] + 16./3.*g2_2*Clq3_tr011_T[k] - 9.*Clq3_tr01Eex_T[k] - 40./27.*g1_2*Cqd1_tr231_T[k] - 12.*Cqd1_tr23dDx_T[k] - 65./27.*g3_2*Cqd8_tr231_T[k] - 40./27.*g1_2*Cqe_tr231_T[k] - 3.*Cqe_tr23eEx_T[k] + (-2./81.*g1_2 + 10./3.*g2_2 - 68./27.*g3_2)*Cqq1_tr121_T[k] + 3.*Cqq1_tr12Uu_T[k] + 80./27.*g1_2*Cqq1_tr231_T[k] - 12.*Cqq1_tr23Ddx_T[k] + (-2./27.*g1_2 - 10./3.*g2_2 - 68./9.*g3_2)*Cqq3_tr121_T[k] - 9.*Cqq3_tr12Uu_T[k] + 32.*g2_2*Cqq3_tr231_T[k] - 36.*Cqq3_tr23Ddx_T[k] + 80./27.*g1_2*Cqu1_tr231_T[k] - 65./27.*g3_2*Cqu8_tr231_T[k])
      SETM(m, -3.*Uu[k])
      slot<0>(x, CHq3_T, m);
      slotT<1>(a, x, d); }
    { Mat x;
      SETM(x, 3./2.*Cud1_tr03dUx[k] + 2.*Cud8_tr03dUx[k])
      { Mat y;
        SETM(y, 2.*g1*CuB_T[k] + 6.*g3*CuG_T[k] + 6.*g2*CuW_T[k] - 1./2.*Cqu1_tr12U_T[k] - 2./3.*Cqu8_tr12U_T[k] - Cquqd1_tr03dx[k] - 3.*Cquqd1_tr23dx_T[k] - 4./3.*Cquqd8_tr03dx[k])
        slotT<1>(x, y, d); }
      slot<0>(a, x, u); }
    outer(s, D, a);
    SETM(a, 3.*CHud_pUx[k] - 8./3.*g1*CdB[k] - 4./3.*g3*CdG[k] + 12.*g2*CdW[k])
    outer(s, a, dUu_T);
    SETM(a, 6.*CdH[k])
    addz(a, 3./2.*CHD - 3.*CHbox, 0., D);
    outer(s, a, dDd_T);
    SETM(a, (-59./36.*g1_2 - 3./4.*g2_2 + 16./3.*g3_2)*CHud_pUx[k] + CHud_pUuUx[k] + (-31./4.*g1*g2_2 + 4./9.*g1*g3_2 - 8.*g1*tr_eE + 3.*g1*tr_uU + 763./108.*g1_3)*CdB[k] + 1./3.*g1*CdB_rdD[k] + 2./3.*g1*CdB_pDdx[k] - 13./3.*g1*CdB_pUux[k] + (-199./27.*g1_2*g3 - 23.*g2_2*g3 + 6.*g3*tr_dD + 2.*g3*tr_eE + 6.*g3*tr_uU - 46./9.*g3_3)*CdG[k] + 11./3.*g3*CdG_rdD[k] + 22./3.*g3*CdG_pDdx[k] - 38./3.*g3*CdG_pUux[k] - 6.*lambda*CdH[k] + (95./12.*g1_2*g2 - 4.*g2*g3_2 - 27.*g2*tr_uU + 69./4.*g2_3)*CdW[k] - 3.*g2*CdW_rdD[k] + 3.*g2*CdW_pUux[k] + 2.*g1*CuB_ruD[k] - 9.*g3*CuG_ruD[k] + 12.*g2*CuW_ruD[k] - 1./2.*Clequ1_tr01ex_ruD[k] + (-13./3.*g1_2 - 9.*g2_2 - 34.*g3_2 + 9.*tr_dD)*Cquqd1_tr01ux[k] + 3./2.*Cquqd1_tr01ux_pUux[k] - 9./2.*Cquqd1_tr01uDdx[k] + 27./2.*Cquqd1_tr01uUux[k] + 1./4.*Cquqd1_tr03dx_T_ruD[k] + (-19./24.*g1_2 - 15./8.*g2_2 - 12.*g3_2 + 3./2.*tr_dD)*Cquqd1_tr12u[k] + 1./4.*Cquqd1_tr12u_pUux[k] - 5./4.*Cquqd1_tr12uDd[k] + 9./4.*Cquqd1_tr12uUu[k] + 3./2.*Cquqd1_tr23dx_ruD[k] + 1./3.*Cquqd8_tr03dx_T_ruD[k] + (-19./18.*g1_2 - 5./2.*g2_2 - 41./2.*g3_2 + 2.*tr_dD)*Cquqd8_tr12u[k] + 1./3.*Cquqd8_tr12u_pUux[k] - 5./3.*Cquqd8_tr12uDd[k] + 3.*Cquqd8_tr12uUu[k])
    slotT<0>(a, CHud_rdD, U);
    addz(a, -79.*g3_3*CG + 1./9.*g1_2*CHB + (-1./18.*g1_2 - lambda)*CHD - 44./3.*g3_2*CHG + 3.*g2_2*CHW - g1*g2*CHWB + (-1./18.*g1_2 - 1./6.*g2_2 + 4.*lambda)*CHbox + 21./2.*g2_3*CW - 2.*n_CHd_01dDx.r + 2./9.*g1_2*n_CHd_011.r - 2./3.*n_CHe_01eEx.r + 2./9.*g1_2*n_CHe_011.r + 2./3.*n_CHl1_01Eex.r + 2./9.*g1_2*n_CHl1_011.r + 2.*n_CHl3_01Eex.r - 2./3.*g2_2*n_CHl3_011.r + 2.*n_CHq1_01Ddx.r - 2.*n_CHq1_01Uux.r - 2./9.*g1_2*n_CHq1_011.r + 6.*n_CHq3_01Ddx.r + 6.*n_CHq3_01Uux.r - 2.*g2_2*n_CHq3_011.r + 2.*n_CHu_01uUx.r - 4./9.*g1_2*n_CHu_011.r - 4.*n_CHud_01dUx.r - 2.*g1*n_CdB_01dx.r - 16.*g3*n_CdG_01dx.r + 18.*g2*n_CdW_01dx.r + 2.*g1*n_CeB_01ex.r + 6.*g2*n_CeW_01ex.r + 2.*n_Cle_03ex_12E.r + 3.*n_Cledq_01ex_23Dx.r + 6.*n_Cqu1_03ux_12U.r + 8.*n_Cqu8_03ux_12U.r + 3./2.*n_Cquqd1_03dx_12u.r + 9.*n_Cquqd1_01ux_23dx.r + 2.*n_Cquqd8_03dx_12u.r - 5.*g1*n_CuB_01ux.r - 16.*g3*n_CuG_01ux.r - 9.*g2*n_CuW_01ux.r, -2.*n_CHd_01dDx.i + 2./9.*g1_2*n_CHd_011.i - 2./3.*n_CHe_01eEx.i + 2./9.*g1_2*n_CHe_011.i + 2./3.*n_CHl1_01Eex.i + 2./9.*g1_2*n_CHl1_011.i + 2.*n_CHl3_01Eex.i - 2./3.*g2_2*n_CHl3_011.i + 2.*n_CHq1_01Ddx.i - 2.*n_CHq1_01Uux.i - 2./9.*g1_2*n_CHq1_011.i + 6.*n_CHq3_01Ddx.i + 6.*n_CHq3_01Uux.i - 2.*g2_2*n_CHq3_011.i + 2.*n_CHu_01uUx.i - 4./9.*g1_2*n_CHu_011.i - 4.*n_CHud_01dUx.i - 2.*g1*n_CdB_01dx.i - 16.*g3*n_CdG_01dx.i + 18.*g2*n_CdW_01dx.i + 2.*g1*n_CeB_01ex.i + 6.*g2*n_CeW_01ex.i + 2.*n_Cle_03ex_12E.i + 3.*n_Cledq_01ex_23Dx.i + 6.*n_Cqu1_03ux_12U.i + 8.*n_Cqu8_03ux_12U.i + 3./2.*n_Cquqd1_03dx_12u.i + 9.*n_Cquqd1_01ux_23dx.i + 2.*n_Cquqd8_03dx_12u.i - 5.*g1*n_CuB_01ux.i - 16.*g3*n_CuG_01ux.i - 9.*g2*n_CuW_01ux.i, D);
    addz(a, -1./2.*CHD + CHbox, 0., UuD);
    outer(s, a, d_T);
    permute<0, 3, 1, 2>(b, s);
    { Ten x;
      SETT(x, -Cdd_pDx_rdD[k] - 5.*Cqd1_pDdx_rD[k] + 5./6.*Cqd8_pDdx_rD[k] + 3./2.*Cquqd1_ruD_sdx[k] - 1./4.*Cquqd8_ruD_sdx[k])
      SETM(m, (-41./36.*g1_2 - 51./4.*g2_2 - 14./3.*g3_2 + 15.*tr_dD + 5.*tr_eE + 15.*tr_uU)*D[k] + 10.*DdD[k] - 6.*UuD[k])
      slotT<0>(x, Cdd, m);
      setslot<3>(s, x, d); }
    { Ten x;
      SETT(x, (-125./36.*g1_2 + 33./4.*g2_2 - 14./3.*g3_2 + 15.*tr_dD + 5.*tr_eE + 15.*tr_uU)*Cqq1_rD[k] + 5.*Cqq1_rDdD[k] + (-125./12.*g1_2 - 309./4.*g2_2 - 14.*g3_2 + 45.*tr_dD + 15.*tr_eE + 45.*tr_uU)*Cqq3_rD[k] + 15.*Cqq3_rDdD[k] - 6.*Cqq3_pUux_rD[k])
      SETM(m, -2.*Dd[k] + 2.*Uu[k])
      slotT<0>(x, Cqq1_rD, m);
      slotT<2>(s, x, d); }
    { Ten x;
      SETT(x, -Cqq1_rD[k] - 3.*Cqq3_rD[k])
      slotT<2>(s, x, dUu); }
    permute<0, 3, 2, 1>(b, s);
    SETM(m, (61./36.*g1_2 + 15./4.*g2_2 + 4./3.*g3_2 + 3.*tr_dD + tr_eE + 3.*tr_uU)*d[k] + 1./2.*dDd[k] - 5./2.*dUu[k])
    setslotT<0>(s, Cqd1_sDx, m);
    SETM(m, (-61./216.*g1_2 - 5./8.*g2_2 + 70./9.*g3_2 - 1./2.*tr_dD - 1./6.*tr_eE - 1./2.*tr_uU)*d[k] - 1./12.*dDd[k] + 5./12.*dUu[k])
    slotT<0>(s, Cqd8_sDx, m);
    { Ten x;
      SETT(x, Cqd1_sDdDx[k] - 3.*Cqd1_sUuDx[k] + Cqd1_rUu_sDx[k] - 1./6.*Cqd8_sDdDx[k] + 1./2.*Cqd8_sUuDx[k] - 1./6.*Cqd8_rUu_sDx[k] - 3./2.*Cqu1_sUx_tuD[k] + 1./4.*Cqu8_sUx_tuD[k] - 2.*Cquqd1_ruUu[k] + 1./3.*Cquqd8_ruUu[k])
      { Ten y;
        SETT(y, -5./2.*Cqd1_tdD[k] + 5./12.*Cqd8_tdD[k])
        slotT<2>(x, y, D); }
      slotT<0>(s, x, d); }
    { Ten x;
      SETM(m, (3./2.*g1_2 + 9./2.*g2_2 + 20.*g3_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*d[k] - dDd[k] - dUu[k])
      setslotT<0>(x, Cquqd1, m);
      SETM(m, (-1./4.*g1_2 - 3./4.*g2_2 + 11./3.*g3_2 + tr_dD + 1./3.*tr_eE + tr_uU)*d[k] + 1./6.*dDd[k] + 1./6.*dUu[k])
      slotT<0>(x, Cquqd8, m);
      { Ten y;
        SETT(y, 1./4.*Cquqd1_tdD[k] + 5./4.*Cquqd1_sDdx[k] - 1./2.*Cquqd1_sUux[k] - 1./24.*Cquqd8_tdD[k] - 5./24.*Cquqd8_sDdx[k] + 1./12.*Cquqd8_sUux[k])
        slotT<0>(x, y, d); }
      { Ten y;
        SETT(y, 1./2.*Cud1_sDx[k] - 1./12.*Cud8_sDx[k])
        slotT<0>(x, y, dU); }
      slot<1>(s, x, u); }
    permute<2, 1, 0, 3>(b, s);
    { Ten x;
      SETT(x, -Cqd8_rD_sDx_td[k] - 1./8.*Cquqd8_ruD_td[k])
      SETM(m, -5./4.*D[k])
      slot<1>(x, Cqu8_sUx_tu, m);
      setslotT<0>(s, x, d); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCqd8, b);
}
void beta_Cledq(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (3.*g1_2*g2_2 + 31./9.*g1_2*g3_2 + 857./54.*g1_4 + 9.*g2_2*g3_2 - 108.*g3_4)*Cledq[k])
    SETM(m, (-61./12.*g1_2 + 51./4.*g2_2 - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*d[k] - 5.*dDd[k] + 3.*dUu[k])
    slot<3>(b, Ced_pEx, m);
    SETM(m, (49./12.*g1_2 - 15./4.*g2_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*d[k] - dDd[k] + 3.*dUu[k])
    slot<3>(b, Cld_rE, m);
    SETM(m, (103./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Cledq, m);
    SETM(m, (13./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slot<1>(b, Cledq, m);
    SETM(m, (157./72.*g1_2 + 51./8.*g2_2 + 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slotT<2>(b, Cledq, m);
    SETM(m, (247./144.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-53./144.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slot<3>(b, Cledq, m);
    SETM(m, 2.*Dd[k] - 2.*Uu[k])
    slot<3>(b, Cledq_sdDx, m);
    SETM(m, -3./4.*Dd[k] - Uu[k])
    slot<3>(b, Cledq_reE, m);
    SETM(m, -9./2.*Dd[k] + Uu[k])
    slot<3>(b, Cledq_pEex, m);
    SETM(m, (73./36.*g1_2 + 15./4.*g2_2 + 64./3.*g3_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*d[k] - dDd[k] - dUu[k])
    slotT<2>(b, Clequ1_tu, m);
    SETM(m, (79./12.*g1_2 - 33./4.*g2_2 - 15.*tr_dD - 5.*tr_eE - 15.*tr_uU)*d[k] - 5./2.*dDd[k] + 1./2.*dUu[k])
    slotT<2>(b, Clq1_rE, m);
    SETM(m, (79./4.*g1_2 + 309./4.*g2_2 - 45.*tr_dD - 15.*tr_eE - 45.*tr_uU)*d[k] - 15./2.*dDd[k] + 3./2.*dUu[k])
    slotT<2>(b, Clq3_rE, m);
    { Ten x;
      SETT(x, 1./2.*Ced_pEx_td[k] - 3./4.*Cledq_pEex[k])
      slotT<2>(b, x, dD); }
    { Ten x;
      SETT(x, 1./2.*Ced_pEx_td[k] - 9./2.*Cledq_sdDx[k] + 2.*Cledq_pEex[k])
      slot<1>(b, x, eE); }
    { Ten x;
      SETT(x, -5.*Ced_pEeEx[k] + 5./2.*Cld_rE_sdDx[k])
      SETM(m, -1./2.*EeE[k])
      slot<1>(x, Cld, m);
      SETM(m, 5.*Ee[k])
      slotT<0>(x, Cld_rE, m);
      slot<3>(b, x, d); }
    { Ten x;
      { Ten y;
        SETT(y, 1./2.*Ceu_pEx[k] + 5./2.*Clu_rE[k])
        setslotT<2>(x, y, dU); }
      { Ten y;
        SETT(y, 1./4.*Clequ1_reE[k] + 5./4.*Clequ1_pEex[k] + (20.*g1_2 + 12.*g2_2)*Clequ3[k] - 14.*Clequ3_reE[k] + 10.*Clequ3_pEex[k])
        slotT<2>(x, y, d); }
      slot<3>(b, x, u); }
    { Ten x;
      SETT(x, -5./2.*Clq1_rEeE[k] - 15./2.*Clq3_rEeE[k])
      SETM(m, -2.*uUu[k])
      slot<3>(x, Clequ1, m);
      slot<1>(x, Clq1_tDd, E);
      slotT<0>(x, Clq1_rE, Ee);
      slotT<2>(b, x, d); }
    SETM(a, 3./2.*CHq1_pdx[k] + 15./2.*CHq3_pdx[k] - 6.*CdH_c_T[k])
    SETM(m, -9./2.*d[k])
    slot<1>(a, CHd, m);
    outer(b, EeE, a);
    SETM(a, (79./4.*g1*g2_2 - 400./9.*g1*g3_2 - 24.*g1*tr_dD - 27.*g1*tr_uU - 6523./108.*g1_3)*CdB_c_T[k] + (244./27.*g1_2*g3 + 20.*g2_2*g3 - 224./9.*g3_3)*CdG_c_T[k] + 6.*lambda*CdH_c_T[k] + (-191./12.*g1_2*g2 + 16.*g2*g3_2 + 27.*g2*tr_uU - 69./4.*g2_3)*CdW_c_T[k] + (-172./81.*g1_2 + 32./27.*g3_2)*Cdd_tr121_rd[k] + (21./4.*g1_2 + 3./4.*g2_2 - 3.*tr_dD)*Cledq_tr01ex[k] - 9./2.*Cledq_tr01eEex[k] + (-14./9.*g1_2 - 6.*g2_2 - 32./3.*g3_2 + 6.*tr_dD)*Cqd1_tr03dx_T[k] + 12.*Cqd1_tr03dDdx_T[k] - 7./2.*Cqd1_tr03dUux_T[k] + (-56./27.*g1_2 - 8.*g2_2 - 560./9.*g3_2 + 8.*tr_dD)*Cqd8_tr03dx_T[k] + 16.*Cqd8_tr03dDdx_T[k] - 14./3.*Cqd8_tr03dUux_T[k] + 9./2.*Cquqd1_c_tr01DdU_T[k] + (19./3.*g1_2 + 9.*g2_2 + 40.*g3_2 - 9.*tr_dD)*Cquqd1_c_tr01U_T[k] - 27./2.*Cquqd1_c_tr01UuU_T[k] + 5./4.*Cquqd1_c_tr12DdUx_T[k] + (67./24.*g1_2 + 15./8.*g2_2 + 12.*g3_2 - 3./2.*tr_dD)*Cquqd1_c_tr12Ux_T[k] - 9./4.*Cquqd1_c_tr12UuUx_T[k] + 5./3.*Cquqd8_c_tr12DdUx_T[k] + (67./18.*g1_2 + 5./2.*g2_2 + 22.*g3_2 - 2.*tr_dD)*Cquqd8_c_tr12Ux_T[k] - 3.*Cquqd8_c_tr12UuUx_T[k])
    SETM(m, (235./108.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*d[k] - 3.*dDd[k] + 2.*dUu[k])
    slot<1>(a, CHd, m);
    SETM(m, (-17./108.*g1_2 + 15./4.*g2_2 + 16./3.*g3_2)*d[k] + 6.*dDd[k] - dUu[k])
    slotT<0>(a, CHq1, m);
    SETM(m, (1./12.*g1_2 - 89./12.*g2_2 + 16.*g3_2)*d[k] + 3.*dUu[k])
    slotT<0>(a, CHq3, m);
    SETM(m, (59./36.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*u[k] - uUu[k])
    slot<1>(a, CHud_c_T, m);
    SETM(m, -26./3.*g1*Dd[k] + 37./3.*g1*Uu[k])
    slot<1>(a, CdB_c_T, m);
    SETM(m, -16./3.*g3*Dd[k] + 32./3.*g3*Uu[k])
    slot<1>(a, CdG_c_T, m);
    { Mat x;
      SETM(x, -CHd_pdDx[k] - 232./27.*g1_2*Cdd_tr231[k] + 12.*Cdd_tr23dDx[k] - 116./27.*g1_2*Ced_tr011[k] + 3.*Ced_tr01eEx[k] - 116./27.*g1_2*Cld_tr011[k] + 3.*Cld_tr01Eex[k] + 116./27.*g1_2*Cqd1_tr011[k] + 12.*Cqd1_tr01Ddx[k] + 112./27.*g3_2*Cqd8_tr011[k] + 232./27.*g1_2*Cud1_tr011[k] + 56./27.*g3_2*Cud8_tr011[k])
      slot<1>(a, x, d); }
    { Mat x;
      SETM(x, 2.*CHq1_rDd[k] - 5./3.*g1*CuB_ru[k] - 16./3.*g3*CuG_ru[k] - 32./27.*g1_2*Clq1_tr011[k] + 3.*Clq1_tr01Eex[k] - 16./3.*g2_2*Clq3_tr011[k] + 9.*Clq3_tr01Eex[k] - 32./27.*g1_2*Cqd1_tr231[k] + 12.*Cqd1_tr23dDx[k] + 56./27.*g3_2*Cqd8_tr231[k] - 32./27.*g1_2*Cqe_tr231[k] + 3.*Cqe_tr23eEx[k] + (74./81.*g1_2 - 10./3.*g2_2 + 32./27.*g3_2)*Cqq1_tr121[k] - 3.*Cqq1_tr12Uu[k] + 64./27.*g1_2*Cqq1_tr231[k] + 12.*Cqq1_tr23Ddx[k] + (74./27.*g1_2 + 10./3.*g2_2 + 32./9.*g3_2)*Cqq3_tr121[k] + 9.*Cqq3_tr12Uu[k] - 32.*g2_2*Cqq3_tr231[k] + 36.*Cqq3_tr23Ddx[k] + 64./27.*g1_2*Cqu1_tr231[k] + 56./27.*g3_2*Cqu8_tr231[k] + Cquqd1_tr03dx_T_ru[k] + 3.*Cquqd1_tr23dx_ru[k])
      slotT<0>(a, x, d); }
    { Mat x;
      SETM(x, -CHq1_pdx[k] + 3.*CHq3_pdx[k] - 3.*g2*CdW_c_T[k] - 1./2.*Cledq_tr01ex[k] - 3./2.*Cquqd1_c_tr01U_T[k] - 1./4.*Cquqd1_c_tr12Ux_T[k] - 1./3.*Cquqd8_c_tr12Ux_T[k])
      slot<1>(a, x, Uu); }
    { Mat x;
      SETM(x, -3./2.*Cud1_tr03dUx_T[k] - 2.*Cud8_tr03dUx_T[k])
      SETM(m, -dD[k])
      slotT<0>(x, CHud_c_T, m);
      { Mat y;
        SETM(y, -3.*g2*CuW[k] + 1./2.*Cqu1_tr12U[k] + 2./3.*Cqu8_tr12U[k] + 4./3.*Cquqd8_tr03dx_T[k])
        slotT<0>(x, y, d); }
      slot<1>(a, x, u); }
    { Mat x;
      SETM(x, -13./3.*g1*CdB_c_T[k] - 8./3.*g3*CdG_c_T[k] + 3.*g2*CdW_c_T[k])
      slotT<0>(a, x, dD); }
    { Mat x;
      SETM(x, 2.*g1*CuB_c_T[k] + 8.*g3*CuG_c_T[k] - 12.*g2*CuW_c_T[k] + 1./2.*Clequ1_c_tr01E_T[k] - 1./4.*Cquqd1_c_tr03D[k] - 3./2.*Cquqd1_c_tr23D_T[k] - 1./3.*Cquqd8_c_tr03D[k])
      slotT<0>(a, x, dU); }
    outer(b, E, a);
    SETM(a, -1./2.*CHe_pEx[k] - 5./2.*CHl1_rE[k] + 15./2.*CHl3_rE[k] + g1*CeB[k] - 9.*g2*CeW[k])
    addz(a, 1./2.*CHD - CHbox, 0., E);
    outer(b, a, dUu);
    SETM(a, -9./2.*CHe_pEx[k] + 3./2.*CHl1_rE[k] + 15./2.*CHl3_rE[k] - 6.*CeH[k])
    addz(a, -3./2.*CHD + 3.*CHbox, 0., E);
    outer(b, a, dDd);
    SETM(a, -3.*CHe_pEeEx[k] + 6.*CHl1_rEeE[k] + (-9./4.*g1*g2_2 + 8.*g1*tr_eE - 3.*g1*tr_uU - 43./12.*g1_3)*CeB[k] + g1*CeB_reE[k] + 2.*g1*CeB_pEex[k] + 6.*lambda*CeH[k] + (-21./4.*g1_2*g2 + 27.*g2*tr_uU - 69./4.*g2_3)*CeW[k] + 3.*g2*CeW_reE[k] + 4./9.*g1_2*Ced_tr231_pEx[k] - 8./9.*g1_2*Ceu_tr231_pEx[k] + 32./9.*g1_2*Cld_tr231_rE[k] + (-6.*g1_2 - 6.*g2_2 + 2.*tr_eE)*Cle_tr12E[k] + 12.*Cle_tr12EeE[k] + 32./9.*g1_2*Cle_tr231_rE[k] + (-11./12.*g1_2 + 9./4.*g2_2 + 40.*g3_2 - 3.*tr_eE)*Cledq_tr23Dx[k] - 27./2.*Cledq_tr23DdDx[k] + 3./2.*Cledq_tr23UuDx[k] + (-19./3.*g1_2 - 9.*g2_2 - 40.*g3_2 + 3.*tr_eE)*Clequ1_tr23ux[k] - 3./2.*Clequ1_tr23uDdx[k] + 27./2.*Clequ1_tr23uUux[k] + (-125.*g1_2 - 99.*g2_2)*Clequ3_tr23ux[k] + (2./9.*g1_2 - 10./3.*g2_2)*Cll_tr121_rE[k] - 16.*g2_2*Clq3_tr231_rE[k])
    { Mat x;
      SETM(x, (-191./36.*g1_2 + 3./4.*g2_2)*CHe[k] - CHe_reE[k] + 9.*Ced_tr23dDx[k] + 4./9.*g1_2*Cee_tr231[k] + 4.*Cee_tr23eEx[k] + 4./9.*g1_2*Cle_tr011[k] + 4.*Cle_tr01Eex[k] - 4./9.*g1_2*Cqe_tr011[k] + 9.*Cqe_tr01Ddx[k])
      slotT<0>(a, x, E); }
    { Mat x;
      SETM(x, (-115./36.*g1_2 + 15./4.*g2_2)*CHl1[k] + 2.*CHl1_pEex[k] + (3./4.*g1_2 - 89./12.*g2_2)*CHl3[k] + 9.*Cld_tr23dDx[k] + 4.*Cle_tr23eEx[k] + 64./9.*g1_2*Cll_tr231[k] + 4.*Cll_tr23Eex[k] - 32./9.*g1_2*Clq1_tr231[k] + 9.*Clq1_tr23Ddx[k] + 27.*Clq3_tr23Ddx[k] - 64./9.*g1_2*Clu_tr231[k])
      slot<1>(a, x, E); }
    addz(a, 88.*g3_3*CG + 14./9.*g1_2*CHB + (1./9.*g1_2 + 2.*lambda)*CHD + 32./3.*g3_2*CHG - 6.*g2_2*CHW + 10.*g1*g2*CHWB + (1./9.*g1_2 + 1./3.*g2_2 - 8.*lambda)*CHbox - 21.*g2_3*CW + 4.*n_CHd_01dDx.r - 4./9.*g1_2*n_CHd_011.r + 4./3.*n_CHe_01eEx.r - 4./9.*g1_2*n_CHe_011.r - 4./3.*n_CHl1_01Eex.r - 4./9.*g1_2*n_CHl1_011.r - 4.*n_CHl3_01Eex.r + 4./3.*g2_2*n_CHl3_011.r - 4.*n_CHq1_01Ddx.r + 4.*n_CHq1_01Uux.r + 4./9.*g1_2*n_CHq1_011.r - 12.*n_CHq3_01Ddx.r - 12.*n_CHq3_01Uux.r + 4.*g2_2*n_CHq3_011.r - 4.*n_CHu_01uUx.r + 8./9.*g1_2*n_CHu_011.r + 4.*n_CHud_01dUx.r + 2.*g1*n_CdB_01dx.r + 16.*g3*n_CdG_01dx.r - 18.*g2*n_CdW_01dx.r - 2.*g1*n_CeB_01ex.r - 6.*g2*n_CeW_01ex.r - 2.*n_Cle_03ex_12E.r - 6.*n_Cqd1_03dx_12D.r - 8.*n_Cqd8_03dx_12D.r - 12.*n_Cqu1_03ux_12U.r - 16.*n_Cqu8_03ux_12U.r - 3./2.*n_Cquqd1_03dx_12u.r - 9.*n_Cquqd1_01ux_23dx.r - 2.*n_Cquqd8_03dx_12u.r + 5.*g1*n_CuB_01ux.r + 16.*g3*n_CuG_01ux.r + 9.*g2*n_CuW_01ux.r + 4.*n_CHud_c_01uD.r + 26.*g1*n_CdB_c_01D.r + 16.*g3*n_CdG_c_01D.r - 18.*g2*n_CdW_c_01D.r + 6.*g1*n_CeB_c_01E.r - 6.*g2*n_CeW_c_01E.r - 6.*n_Cledq_c_01E_23d.r + 3.*n_Clequ1_c_01E_23U.r + 5.*g1*n_CuB_c_01U.r + 16.*g3*n_CuG_c_01U.r + 9.*g2*n_CuW_c_01U.r, 24.*g3_3*CGtilde + 40./9.*g1_2*CHBtilde - 32./3.*g3_2*CHGtilde - 4.*g1*g2*CHWtildeB + 4.*n_CHd_01dDx.i - 4./9.*g1_2*n_CHd_011.i + 4./3.*n_CHe_01eEx.i - 4./9.*g1_2*n_CHe_011.i - 4./3.*n_CHl1_01Eex.i - 4./9.*g1_2*n_CHl1_011.i - 4.*n_CHl3_01Eex.i + 4./3.*g2_2*n_CHl3_011.i - 4.*n_CHq1_01Ddx.i + 4.*n_CHq1_01Uux.i + 4./9.*g1_2*n_CHq1_011.i - 12.*n_CHq3_01Ddx.i - 12.*n_CHq3_01Uux.i + 4.*g2_2*n_CHq3_011.i - 4.*n_CHu_01uUx.i + 8./9.*g1_2*n_CHu_011.i + 4.*n_CHud_01dUx.i + 2.*g1*n_CdB_01dx.i + 16.*g3*n_CdG_01dx.i - 18.*g2*n_CdW_01dx.i - 2.*g1*n_CeB_01ex.i - 6.*g2*n_CeW_01ex.i - 2.*n_Cle_03ex_12E.i - 6.*n_Cqd1_03dx_12D.i - 8.*n_Cqd8_03dx_12D.i - 12.*n_Cqu1_03ux_12U.i - 16.*n_Cqu8_03ux_12U.i - 3./2.*n_Cquqd1_03dx_12u.i - 9.*n_Cquqd1_01ux_23dx.i - 2.*n_Cquqd8_03dx_12u.i + 5.*g1*n_CuB_01ux.i + 16.*g3*n_CuG_01ux.i + 9.*g2*n_CuW_01ux.i + 4.*n_CHud_c_01uD.i + 26.*g1*n_CdB_c_01D.i + 16.*g3*n_CdG_c_01D.i - 18.*g2*n_CdW_c_01D.i + 6.*g1*n_CeB_c_01E.i - 6.*g2*n_CeW_c_01E.i - 6.*n_Cledq_c_01E_23d.i + 3.*n_Clequ1_c_01E_23U.i + 5.*g1*n_CuB_c_01U.i + 16.*g3*n_CuG_c_01U.i + 9.*g2*n_CuW_c_01U.i, E);
    addz(a, -3./2.*CHD + 3.*CHbox, 0., EeE);
    outer(b, a, d);
    { Ten x;
      { Ten y;
        SETM(m, -3.*d[k])
        setslotT<3>(y, Cledq_c_sd, m);
        { Ten z;
          SETT(z, 3./2.*Clequ1_c[k] - 4.*Clequ3_c[k])
          slotT<3>(y, z, dU); }
        setslotT<1>(x, y, E); }
      setslot<0>(s, x, E); }
    permute<1, 0, 3, 2>(b, s);
    SETM(m, (-79./12.*g1_2 - 15./4.*g2_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*E[k] - EeE[k])
    setslotT<2>(s, Cqe_pdx, m);
    { Ten x;
      SETM(m, -1./2.*dDd[k] + 5./2.*dUu[k])
      setslotT<0>(x, Cqe, m);
      SETM(m, 5.*Dd[k])
      slot<1>(x, Cqe_pdx, m);
      SETM(m, 5./2.*eE[k])
      slot<3>(x, Cqe_pdx, m);
      slotT<2>(s, x, E); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iCledq, b);
}
void beta_Cquqd1(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (7./8.*g1_2*g2_2 + 190./27.*g1_2*g3_2 - 515./144.*g1_4 + 26.*g2_2*g3_2 - 29./48.*g2_4 - 680./3.*g3_4)*Cquqd1[k] + (8./81.*g1_2*g3_2 + 8./3.*g2_2*g3_2 + 304./27.*g3_4)*Cquqd8[k] - 16./9.*g3_2*Cquqd8_tdD[k] - 8./9.*g3_2*Cquqd8_sDdx[k] - 8./9.*g3_2*Cquqd8_sUux[k] - 8./9.*g3_2*Cquqd8_pDdx[k] - 8./9.*g3_2*Cquqd8_pUux[k])
    SETM(m, 1./2.*DdU[k] + (-5./18.*g1_2 - 3./2.*g2_2 + 32./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*U[k] - 1./2.*UuU[k])
    slot<1>(b, Cqd1_sDx, m);
    SETM(m, -3.*Dd[k] + Uu[k])
    slotT<0>(b, Cqd1_rU_sDx, m);
    SETM(m, 5.*DdU[k] + (-19./9.*g1_2 - 57.*g2_2 + 58./3.*g3_2 + 18.*tr_dD + 6.*tr_eE + 18.*tr_uU)*U[k] + 3.*UuU[k])
    slot<1>(b, Cqq1_tD, m);
    SETM(m, 3.*DdD[k] + 5.*UuD[k])
    slot<3>(b, Cqq1_rU, m);
    SETM(m, -15.*DdU[k] - 9.*UuU[k])
    slot<1>(b, Cqq3_tD, m);
    SETM(m, (-19./48.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (185./48.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cquqd1, m);
    SETM(m, -1./4.*uDdU[k] + (9./8.*g1_2 + 51./8.*g2_2 + 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slot<1>(b, Cquqd1, m);
    SETM(m, (109./48.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-71./48.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<2>(b, Cquqd1, m);
    SETM(m, (13./8.*g1_2 + 51./8.*g2_2 + 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slot<3>(b, Cquqd1, m);
    SETM(m, -3.*Dd[k])
    slotT<0>(b, Cquqd1_sUux, m);
    SETM(m, (-68./9.*g1_2 - 9.*g2_2 + 32./3.*g3_2 + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*D[k] + 3.*DdD[k] + UuD[k])
    slotT<2>(b, Cud1_pUx, m);
    { Ten x;
      SETT(x, 4.*g3_2*Cqd8_rU[k] + Cud1_pDdUx[k] + 3.*Cud1_pUuUx[k] + 124./9.*g3_2*Cud8_pUx[k])
      SETM(m, -5.*D[k])
      slotT<0>(x, Cdd_rdU, m);
      slotT<2>(b, x, D); }
    { Ten x;
      SETT(x, 1./2.*Cqd1_rU_sDx[k] + 1./12.*Cqd8_rU_sDx[k] + 2.*Cquqd1_sDdx[k] - Cquqd1_sUux[k] - 7./2.*Cquqd1_ruU[k] - 2.*Cquqd1_pDdx[k] - 5./4.*Cquqd1_pUux[k] + 5./2.*Cud1_pUx_sDx[k])
      slot<3>(b, x, dD); }
    { Ten x;
      SETT(x, -Cqd1_sDdDx[k] + Cqd1_sUuDx[k] - 5./2.*Cqu1_sUx_tuD[k] + 1./12.*Cqu8_sUx_tuD[k])
      SETM(m, (19./3.*g1_2 + 171.*g2_2 - 58.*g3_2 - 54.*tr_dD - 18.*tr_eE - 54.*tr_uU)*D[k] - 9.*DdD[k] - 15.*UuD[k])
      slot<3>(x, Cqq3, m);
      { Ten y;
        SETT(y, 10.*Cqq1_sDdx[k] - 10.*Cqq1_sUux[k] - 10.*Cqq1_pDdx[k] + 10.*Cqq1_pUux[k] - 30.*Cqq3_sUux[k] - 30.*Cqq3_pDdx[k])
        slot<3>(x, y, D); }
      slot<1>(b, x, U); }
    { Ten x;
      SETT(x, -Cquqd1_pDdx[k] - 16./9.*g3_2*Cquqd8[k] + 1./12.*Cquqd8_tdD[k] + 5./2.*Cud1_pUx_sDx[k])
      SETM(m, -5./4.*Dd[k] - 2.*Uu[k])
      slotT<2>(x, Cquqd1, m);
      slot<1>(b, x, uU); }
    { Ten x;
      SETT(x, -7./2.*Cquqd1_sDdx[k] + 2.*Cquqd1_ruU[k])
      slotT<0>(b, x, Uu); }
    { Ten x;
      { Ten y;
        SETM(m, -5.*uD[k])
        setslot<3>(y, Cuu, m);
        setslotT<2>(x, y, U); }
      slotT<0>(b, x, U); }
    SETM(a, -7./2.*CHd_pDx[k] + 5./2.*CHq1_rD[k] + 9./2.*CHq3_rD[k] - 2.*CHud_pUx[k] - 4.*g1*CdB[k] - 6.*CdH[k])
    outer(b, UuU, a);
    SETM(a, -3.*CHd_pDdDx[k] + 2.*CHd_pUuDx[k] + (-49./108.*g1_2 + 3./4.*g2_2 + 16./3.*g3_2)*CHq1_rD[k] + 6.*CHq1_rDdD[k] - CHq1_rUuD[k] + (7./4.*g1_2 - 49./12.*g2_2 + 16.*g3_2)*CHq3_rD[k] + 3.*CHq3_rUuD[k] + (-7./12.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*CHud_pUx[k] - CHud_pUuUx[k] + (19./2.*g1*g2_2 + 112./9.*g1*g3_2 - 2.*g1*tr_dD + 22./3.*g1*tr_eE - 5.*g1*tr_uU - 53./9.*g1_3)*CdB[k] - 2./3.*g1*CdB_rdD[k] - 4./3.*g1*CdB_pDdx[k] + (52./9.*g1_2*g3 + 12.*g2_2*g3 - 416./9.*g3_3)*CdG[k] - 8./3.*g3*CdG_rdD[k] - 16./3.*g3*CdG_pDdx[k] + 32./3.*g3*CdG_pUux[k] + 6.*lambda*CdH[k] + (-11./6.*g1_2*g2 - 48.*g2*g3_2 - 18.*g2*tr_dD - 6.*g2*tr_eE + 9.*g2*tr_uU - 59./3.*g2_3)*CdW[k] - 3.*g2*CuW_ruD[k] + (40./81.*g1_2 + 32./27.*g3_2)*Cdd_tr121_pDx[k] - 80./27.*g1_2*Cdd_tr231_pDx[k] - 40./27.*g1_2*Cld_tr011_pDx[k] + (167./36.*g1_2 - 3./4.*g2_2 - 3.*tr_dD)*Cledq_c_tr01E_T[k] - 9./2.*Cledq_c_tr01EeE_T[k] + 1./2.*Clequ1_tr01ex_ruD[k] + (-1./3.*g1_2 - 3.*g2_2 - 32./3.*g3_2 + 6.*tr_dD)*Cqd1_tr12D[k] + 12.*Cqd1_tr12DdD[k] - 7./2.*Cqd1_tr12UuD[k] + 44./27.*g1_2*Cqd1_tr231_rD[k] + 112./27.*g3_2*Cqd8_tr011_pDx[k] + (-4./9.*g1_2 - 4.*g2_2 - 560./9.*g3_2 + 8.*tr_dD)*Cqd8_tr12D[k] + 16.*Cqd8_tr12DdD[k] - 14./3.*Cqd8_tr12UuD[k] + 44./27.*g1_2*Cqe_tr231_rD[k] - 3.*Cqq1_tr12Uu_rD[k] - 88./27.*g1_2*Cqq1_tr231_rD[k] + (-32./27.*g1_2 - 4./3.*g2_2 + 26./9.*g3_2)*Cqq3_tr121_rD[k] + 36.*Cqq3_tr23Ddx_rD[k] + 109./54.*g3_2*Cqu8_tr231_rD[k] + (9./2.*g1_2 + 9./2.*g2_2 + 40.*g3_2 - 9.*tr_dD)*Cquqd1_tr01ux[k] - 3./2.*Cquqd1_tr01ux_pUux[k] + 9./2.*Cquqd1_tr01uDdx[k] - 27./2.*Cquqd1_tr01uUux[k] + (-31./72.*g1_2 - 9./8.*g2_2 + 12.*g3_2 - 3./2.*tr_dD)*Cquqd1_tr12u[k] + 5./4.*Cquqd1_tr12uDd[k] - 9./4.*Cquqd1_tr12uUu[k] - 1./3.*Cquqd8_tr03dx_T_ruD[k] + (-31./54.*g1_2 - 3./2.*g2_2 + 22.*g3_2 - 2.*tr_dD)*Cquqd8_tr12u[k] + 5./3.*Cquqd8_tr12uDd[k] - 3.*Cquqd8_tr12uUu[k] - 3./2.*Cud1_tr12uD_pUx[k] + 56./27.*g3_2*Cud8_tr011_pDx[k])
    { Mat x;
      SETM(x, (263./108.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*CHd[k] - CHd_rdD[k] + 12.*Cdd_tr23dDx[k] - 40./27.*g1_2*Ced_tr011[k] + 3.*Ced_tr01eEx[k] + 3.*Cld_tr01Eex[k] + 40./27.*g1_2*Cqd1_tr011[k] + 12.*Cqd1_tr01Ddx[k] + 80./27.*g1_2*Cud1_tr011[k])
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 2.*CHq1_pDdx[k] - CHq1_pUux[k] + 5./3.*g1*CuB_c_T_pUx[k] - 16./3.*g3*CuG_c_T_pUx[k] + 3.*g2*CuW_c_T_pUx[k] + Clequ1_c_tr01E_T_pUx[k] + 44./27.*g1_2*Clq1_tr011[k] + 3.*Clq1_tr01Eex[k] - 8./3.*g2_2*Clq3_tr011[k] + 9.*Clq3_tr01Eex[k] + 12.*Cqd1_tr23dDx[k] + 109./54.*g3_2*Cqd8_tr231[k] + 3.*Cqe_tr23eEx[k] + (-32./81.*g1_2 + 4./3.*g2_2 + 26./27.*g3_2)*Cqq1_tr121[k] + 12.*Cqq1_tr23Ddx[k] + 9.*Cqq3_tr12Uu[k] - 16.*g2_2*Cqq3_tr231[k] - 88./27.*g1_2*Cqu1_tr231[k] + 10./3.*Cqu8_tr03ux_T_pUx[k] + 2./3.*Cquqd8_c_tr03D_pUx[k])
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, 3.*CHq3_rD[k] + 5./3.*g1*CdB[k] - 15.*g2*CdW[k] - 1./2.*Cledq_c_tr01E_T[k] - 1./4.*Cquqd1_tr12u[k] - 1./3.*Cquqd8_tr12u[k])
      slotT<0>(a, x, Uu); }
    { Mat x;
      SETM(x, -CHud_rdD[k] + 5./2.*Cqu1_tr03ux_T_rD[k] + 1./2.*Cquqd1_c_tr03D_rD[k] - 2.*Cud8_tr12uD[k])
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, -5.*g1*CuB[k] + 8.*g3*CuG[k] - 1./4.*Cquqd1_tr03dx_T[k] - 3./2.*Cquqd1_tr23dx[k])
      slot<1>(a, x, uD); }
    outer(b, U, a);
    SETM(a, -3./2.*CHd_pDx[k] - 7./2.*CHq1_rD[k] + 21./2.*CHq3_rD[k] - 2.*CHud_pUx[k] + 1./3.*g1*CdB[k] + 9.*g2*CdW[k] - Cledq_c_tr01E_T[k] + 2.*Cqd1_tr12D[k] + 8./3.*Cqd8_tr12D[k] - 3.*Cquqd1_tr01ux[k] - 1./2.*Cquqd1_tr12u[k] - 2./3.*Cquqd8_tr12u[k])
    outer(b, DdU, a);
    SETM(a, 7./2.*CHq1_rU[k] + 21./2.*CHq3_rU[k] + 3./2.*CHu_pUx[k] - 2.*CHud_c_T_pDx[k] + 7./3.*g1*CuB[k] + 9.*g2*CuW[k] + Clequ1_tr01ex[k] + 2.*Cqu1_tr12U[k] + 8./3.*Cqu8_tr12U[k] - 1./2.*Cquqd1_tr03dx_T[k] - 3.*Cquqd1_tr23dx[k] - 2./3.*Cquqd8_tr03dx_T[k])
    addz(a, 1./2.*CHD - CHbox, 0., U);
    outer(b, a, UuD);
    SETM(a, -5./2.*CHq1_rU[k] + 9./2.*CHq3_rU[k] + 7./2.*CHu_pUx[k] - 2.*CHud_c_T_pDx[k] - 6.*CuH[k])
    addz(a, -3./2.*CHD + 3.*CHbox, 0., U);
    outer(b, a, DdD);
    SETM(a, CHq1_rDdU[k] + (317./108.*g1_2 - 3./4.*g2_2 - 16./3.*g3_2)*CHq1_rU[k] - 6.*CHq1_rUuU[k] + 3.*CHq3_rDdU[k] - 2.*CHu_pDdUx[k] + (149./108.*g1_2 - 3./4.*g2_2 + 16./3.*g3_2)*CHu_pUx[k] + CHu_pUx_ruU[k] + 3.*CHu_pUuUx[k] - CHud_c_T_pDdDx[k] + 5.*g1*CdB_rdU[k] - 3.*g2*CdW_rdU[k] + (1./2.*g1*g2_2 - 176./9.*g1*g3_2 + g1*tr_dD + 1./3.*g1*tr_eE - 14.*g1*tr_uU - 7./9.*g1_3)*CuB[k] - 2./3.*g1*CuB_ruU[k] - 1./3.*g1*CuB_pDdx[k] - 4./3.*g1*CuB_pUux[k] + (-4./3.*g1_2*g3 + 12.*g2_2*g3 - 416./9.*g3_3)*CuG[k] - 8./3.*g3*CuG_ruU[k] + 32./3.*g3*CuG_pDdx[k] - 16./3.*g3*CuG_pUux[k] + 6.*lambda*CuH[k] + (-35./6.*g1_2*g2 - 48.*g2*g3_2 + 9.*g2*tr_dD + 3.*g2*tr_eE - 18.*g2*tr_uU - 59./3.*g2_3)*CuW[k] - 15.*g2*CuW_pDdx[k] + (-97./18.*g1_2 - 3./2.*g2_2 + 3.*tr_uU)*Clequ1_tr01ex[k] + 1./2.*Clequ1_tr01ex_pDdx[k] + 9./2.*Clequ1_tr01eEex[k] + (-37.*g1_2 - 15.*g2_2)*Clequ3_tr01ex[k] - 76./27.*g1_2*Cqd1_tr231_rU[k] + (16./27.*g1_2 - 4./3.*g2_2 + 26./9.*g3_2)*Cqq3_tr121_rU[k] + 9.*Cqq3_tr12Dd_rU[k] - 7./2.*Cqu1_tr12DdU[k] + (-5./3.*g1_2 - 3.*g2_2 - 32./3.*g3_2 + 6.*tr_uU)*Cqu1_tr12U[k] + 12.*Cqu1_tr12UuU[k] + 112./27.*g3_2*Cqu8_tr011_pUx[k] - 14./3.*Cqu8_tr12DdU[k] + (-20./9.*g1_2 - 4.*g2_2 - 560./9.*g3_2 + 8.*tr_uU)*Cqu8_tr12U[k] + 16.*Cqu8_tr12UuU[k] + (-19./72.*g1_2 - 9./8.*g2_2 + 12.*g3_2 - 3./2.*tr_uU)*Cquqd1_tr03dx_T[k] - 1./4.*Cquqd1_tr03dx_T_pDdx[k] - 9./4.*Cquqd1_tr03dDdx_T[k] + 5./4.*Cquqd1_tr03dUux_T[k] - 1./4.*Cquqd1_tr12u_rdU[k] + (-1./2.*g1_2 + 9./2.*g2_2 + 40.*g3_2 - 9.*tr_uU)*Cquqd1_tr23dx[k] - 3./2.*Cquqd1_tr23dx_pDdx[k] - 27./2.*Cquqd1_tr23dDdx[k] + 9./2.*Cquqd1_tr23dUux[k] + (-19./54.*g1_2 - 3./2.*g2_2 + 22.*g3_2 - 2.*tr_uU)*Cquqd8_tr03dx_T[k] - 1./3.*Cquqd8_tr03dx_T_pDdx[k] - 3.*Cquqd8_tr03dDdx_T[k] + 5./3.*Cquqd8_tr03dUux_T[k] - 1./3.*Cquqd8_tr12u_rdU[k] + 8./27.*g1_2*Cud1_tr231_pUx[k] + 56./27.*g3_2*Cud8_tr231_pUx[k] + (16./81.*g1_2 + 32./27.*g3_2)*Cuu_tr121_pUx[k])
    { Mat x;
      SETM(x, CHq1_pDdx[k] - 2.*CHq1_pUux[k] + (-5./4.*g1_2 - 49./12.*g2_2 + 16.*g3_2)*CHq3[k] + 3.*CHq3_pDdx[k] - 16./3.*g3*CdG_c_T_pDx[k] - Cledq_tr01ex_pDx[k] - 76./27.*g1_2*Clq1_tr011[k] - 8./3.*g2_2*Clq3_tr011[k] + 5./2.*Cqd1_tr03dx_T_pDx[k] + 109./54.*g3_2*Cqd8_tr231[k] - 76./27.*g1_2*Cqe_tr231[k] + (16./81.*g1_2 + 4./3.*g2_2 + 26./27.*g3_2)*Cqq1_tr121[k] - 3.*Cqq1_tr12Dd[k] + 152./27.*g1_2*Cqq1_tr231[k] + 12.*Cqq1_tr23Uux[k] - 16.*g2_2*Cqq3_tr231[k] + 36.*Cqq3_tr23Uux[k] + 152./27.*g1_2*Cqu1_tr231[k] + 12.*Cqu1_tr23uUx[k] + 109./54.*g3_2*Cqu8_tr231[k] + 1./2.*Cquqd1_c_tr12Ux_T_pDx[k])
      { Mat y;
        SETM(y, -1./3.*g1*CdB_c_T[k] + 3.*g2*CdW_c_T[k] + 10./3.*Cqd8_tr03dx_T[k] + 2./3.*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, (5./12.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*CHud_c_T[k] - CHud_c_T_ruU[k] - 3./2.*Cud1_tr03dUx_T[k] - 2.*Cud8_tr03dUx_T[k])
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, 8.*g3*CdG[k] - 1./2.*Cledq_c_tr01E_T[k] - 3./2.*Cquqd1_tr01ux[k])
      slot<1>(a, x, dU); }
    { Mat x;
      SETM(x, 8./27.*g1_2*Ceu_tr011[k] + 8./27.*g1_2*Clu_tr011[k] - 8./27.*g1_2*Cqu1_tr011[k] + 12.*Cqu1_tr01Uux[k] - 32./27.*g1_2*Cuu_tr231[k] + 12.*Cuu_tr23uUx[k])
      slotT<0>(a, x, U); }
    addz(a, 1./2.*CHD - CHbox, 0., DdU);
    addz(a, 176.*g3_3*CG + 13./9.*g1_2*CHB + (1./9.*g1_2 + 2.*lambda)*CHD + 64./3.*g3_2*CHG + 3.*g2_2*CHW - 3.*g1*g2*CHWB + (1./9.*g1_2 + 1./3.*g2_2 - 8.*lambda)*CHbox - 57./2.*g2_3*CW + 4.*n_CHd_01dDx.r - 4./9.*g1_2*n_CHd_011.r + 4./3.*n_CHe_01eEx.r - 4./9.*g1_2*n_CHe_011.r - 4./3.*n_CHl1_01Eex.r - 4./9.*g1_2*n_CHl1_011.r - 4.*n_CHl3_01Eex.r + 4./3.*g2_2*n_CHl3_011.r - 4.*n_CHq1_01Ddx.r + 4.*n_CHq1_01Uux.r + 4./9.*g1_2*n_CHq1_011.r - 12.*n_CHq3_01Ddx.r - 12.*n_CHq3_01Uux.r + 4.*g2_2*n_CHq3_011.r - 4.*n_CHu_01uUx.r + 8./9.*g1_2*n_CHu_011.r + 4.*n_CHud_01dUx.r - g1*n_CdB_01dx.r + 16.*g3*n_CdG_01dx.r + 9.*g2*n_CdW_01dx.r - 3.*g1*n_CeB_01ex.r + 3.*g2*n_CeW_01ex.r - 4.*n_Cle_03ex_12E.r - 3.*n_Cledq_01ex_23Dx.r - 6.*n_Cqd1_03dx_12D.r - 8.*n_Cqd8_03dx_12D.r - 6.*n_Cqu1_03ux_12U.r - 8.*n_Cqu8_03ux_12U.r + 5.*g1*n_CuB_01ux.r + 16.*g3*n_CuG_01ux.r + 9.*g2*n_CuW_01ux.r + 4.*n_CHud_c_01uD.r + 2.*g1*n_CdB_c_01D.r + 16.*g3*n_CdG_c_01D.r - 18.*g2*n_CdW_c_01D.r - 2.*g1*n_CeB_c_01E.r - 6.*g2*n_CeW_c_01E.r + 3.*n_Clequ1_c_01E_23U.r - 3.*n_Cquqd1_c_03D_12Ux.r - 18.*n_Cquqd1_c_01U_23D.r - 4.*n_Cquqd8_c_03D_12Ux.r - 10.*g1*n_CuB_c_01U.r + 16.*g3*n_CuG_c_01U.r - 18.*g2*n_CuW_c_01U.r, -48.*g3_3*CGtilde + 13./9.*g1_2*CHBtilde + 64./3.*g3_2*CHGtilde + 3.*g2_2*CHWtilde - 3.*g1*g2*CHWtildeB + 19./2.*g2_3*CWtilde + 4.*n_CHd_01dDx.i - 4./9.*g1_2*n_CHd_011.i + 4./3.*n_CHe_01eEx.i - 4./9.*g1_2*n_CHe_011.i - 4./3.*n_CHl1_01Eex.i - 4./9.*g1_2*n_CHl1_011.i - 4.*n_CHl3_01Eex.i + 4./3.*g2_2*n_CHl3_011.i - 4.*n_CHq1_01Ddx.i + 4.*n_CHq1_01Uux.i + 4./9.*g1_2*n_CHq1_011.i - 12.*n_CHq3_01Ddx.i - 12.*n_CHq3_01Uux.i + 4.*g2_2*n_CHq3_011.i - 4.*n_CHu_01uUx.i + 8./9.*g1_2*n_CHu_011.i + 4.*n_CHud_01dUx.i - g1*n_CdB_01dx.i + 16.*g3*n_CdG_01dx.i + 9.*g2*n_CdW_01dx.i - 3.*g1*n_CeB_01ex.i + 3.*g2*n_CeW_01ex.i - 4.*n_Cle_03ex_12E.i - 3.*n_Cledq_01ex_23Dx.i - 6.*n_Cqd1_03dx_12D.i - 8.*n_Cqd8_03dx_12D.i - 6.*n_Cqu1_03ux_12U.i - 8.*n_Cqu8_03ux_12U.i + 5.*g1*n_CuB_01ux.i + 16.*g3*n_CuG_01ux.i + 9.*g2*n_CuW_01ux.i + 4.*n_CHud_c_01uD.i + 2.*g1*n_CdB_c_01D.i + 16.*g3*n_CdG_c_01D.i - 18.*g2*n_CdW_c_01D.i - 2.*g1*n_CeB_c_01E.i - 6.*g2*n_CeW_c_01E.i + 3.*n_Clequ1_c_01E_23U.i - 3.*n_Cquqd1_c_03D_12Ux.i - 18.*n_Cquqd1_c_01U_23D.i - 4.*n_Cquqd8_c_03D_12Ux.i - 10.*g1*n_CuB_c_01U.i + 16.*g3*n_CuG_c_01U.i - 18.*g2*n_CuW_c_01U.i, U);
    addz(a, -3./2.*CHD + 3.*CHbox, 0., UuU);
    outer(b, a, D);
    zero(s);
    SETM(a, -5./3.*CHq1_T_pU[k] - 5.*CHq3_T_pU[k] - 5./3.*CHu_T_rUx[k] + CHud_c_rDx[k] + 16./9.*g1*CuB_T[k] + 32./9.*g3*CuG_T[k] - 1./6.*Clequ1_tr01ex_T[k] - 1./3.*Cqu1_tr12U_T[k] - 4./9.*Cqu8_tr12U_T[k] + 1./12.*Cquqd1_tr03dx[k] + 1./2.*Cquqd1_tr23dx_T[k] + 1./9.*Cquqd8_tr03dx[k])
    outer(s, UuD, a);
    SETM(a, -1./3.*CHq1_T_pU[k] - CHq3_T_pU[k] - 1./3.*CHu_T_rUx[k] + 4./3.*CHud_c_rDx[k] + 32./3.*g3*CuG_T[k])
    outer(s, DdD, a);
    SETM(a, (1./81.*g1_2 - 2.*g2_2 + 64./9.*g3_2)*CHq1_T_pU[k] + (2./9.*g1_2 - 11./9.*g2_2 - 64./3.*g3_2)*CHq3_T_pU[k] + (31./81.*g1_2 - 64./9.*g3_2)*CHu_T_rUx[k] + (4./27.*g1_2 + 64./9.*g3_2)*CHud_c_rDx[k] + (4./3.*g1*g2_2 + 64./9.*g1*g3_2 - 2./3.*g1*tr_dD - 2./9.*g1*tr_eE - 2./3.*g1*tr_uU - 53./81.*g1_3)*CuB_T[k] - 2./9.*g1*CuB_T_rUux[k] + (-16./3.*g1_2*g3 - 16./3.*g2_2*g3 + 32./3.*g3*tr_dD + 32./9.*g3*tr_eE + 32./3.*g3*tr_uU - 2144./27.*g3_3)*CuG_T[k] + 32./9.*g3*CuG_T_rUux[k] + (28./9.*g1_2*g2 + 64./3.*g2*g3_2 - 6.*g2*tr_dD - 2.*g2*tr_eE - 6.*g2*tr_uU + 199./9.*g2_3)*CuW_T[k] + (5./54.*g1_2 + 1./2.*g2_2 - 32./9.*g3_2)*Clequ1_tr01ex_T[k] + (-2.*g1_2 - 6.*g2_2)*Clequ3_tr01ex_T[k] + (5./27.*g1_2 + g2_2 - 64./9.*g3_2)*Cqu1_tr12U_T[k] - 32./81.*g3_2*Cqu8_tr011_T_rUx[k] + (20./81.*g1_2 + 4./3.*g2_2 + 32./27.*g3_2)*Cqu8_tr12U_T[k] + (-1./54.*g1_2 + 1./2.*g2_2 + 64./9.*g3_2)*Cquqd1_tr03dx[k] + (-5./18.*g1_2 - 3./2.*g2_2 + 32./3.*g3_2)*Cquqd1_tr23dx_T[k] + (-2./81.*g1_2 + 2./3.*g2_2 + 40./27.*g3_2)*Cquqd8_tr03dx[k])
    { Mat x;
      SETM(x, -1./3.*g1*CdB_T[k] + 16./3.*g3*CdG_T[k] - 3.*g2*CdW_T[k])
      slot<0>(a, x, dU); }
    { Mat x;
      SETM(x, -2./81.*g1_2*Clq1_tr011_T[k] + 2./9.*g2_2*Clq3_tr011_T[k] - 2./81.*g1_2*Cqd1_tr231_T[k] - 59./162.*g3_2*Cqd8_tr231_T[k] - 2./81.*g1_2*Cqe_tr231_T[k] + (-10./243.*g1_2 - 10./9.*g2_2 + 266./81.*g3_2)*Cqq1_tr121_T[k] + 4./81.*g1_2*Cqq1_tr231_T[k] + (-10./81.*g1_2 + 10./9.*g2_2 + 266./27.*g3_2)*Cqq3_tr121_T[k] + 4./3.*g2_2*Cqq3_tr231_T[k] + 4./81.*g1_2*Cqu1_tr231_T[k] - 59./162.*g3_2*Cqu8_tr231_T[k])
      { Mat y;
        SETM(y, -2./9.*g1*CdB_c[k] + 32./9.*g3*CdG_c[k] + 2.*g2*CdW_c[k] + 1./6.*Cledq_tr01ex_T[k] - 1./3.*Cqd1_tr03dx[k] - 4./9.*Cqd8_tr03dx[k] + 1./2.*Cquqd1_c_tr01U[k] + 1./12.*Cquqd1_c_tr12Ux[k] + 1./9.*Cquqd8_c_tr12Ux[k])
        slotT<1>(x, y, D); }
      slot<0>(a, x, U); }
    { Mat x;
      SETM(x, -2./9.*g1*CuB_T[k] + 32./9.*g3*CuG_T[k] + 2.*g2*CuW_T[k])
      slotT<1>(a, x, Dd); }
    { Mat x;
      SETM(x, -1./9.*g1*CuB_T[k] + 16./9.*g3*CuG_T[k] - g2*CuW_T[k])
      slot<0>(a, x, uU); }
    { Mat x;
      SETM(x, -2./81.*g1_2*Ceu_tr011_T[k] - 2./81.*g1_2*Clu_tr011_T[k] + 2./81.*g1_2*Cqu1_tr011_T[k] - 2./81.*g1_2*Cud1_tr231_T[k] - 16./81.*g3_2*Cud8_tr231_T[k] + (-40./243.*g1_2 + 320./81.*g3_2)*Cuu_tr121_T[k] + 8./81.*g1_2*Cuu_tr231_T[k])
      slotT<1>(a, x, U); }
    outer(s, D, a);
    SETM(a, 1./3.*CHd_pDx[k] + 1./3.*CHq1_rD[k] - CHq3_rD[k] + 4./3.*CHud_pUx[k] + 8./3.*g1*CdB[k] + 32./3.*g3*CdG[k])
    outer(s, a, UuU_T);
    SETM(a, (-10./9.*g1_2 - 11./9.*g2_2 - 64./3.*g3_2)*CHq3_rD[k] + (-8./3.*g1*g2_2 - 64./9.*g1*g3_2 + 10./3.*g1*tr_dD + 10./9.*g1*tr_eE + 10./3.*g1*tr_uU + 385./81.*g1_3)*CdB[k] + 5./9.*g1*CdB_rdD[k] + 10./9.*g1*CdB_pDdx[k] + 10./9.*g1*CdB_pUux[k] + (16./9.*g1_2*g3 - 16./3.*g2_2*g3 + 32./3.*g3*tr_dD + 32./9.*g3*tr_eE + 32./3.*g3*tr_uU - 2144./27.*g3_3)*CdG[k] + 16./9.*g3*CdG_rdD[k] + 32./9.*g3*CdG_pDdx[k] + 32./9.*g3*CdG_pUux[k] + (16./9.*g1_2*g2 + 64./3.*g2*g3_2 - 6.*g2*tr_dD - 2.*g2*tr_eE - 6.*g2*tr_uU + 199./9.*g2_3)*CdW[k] - g2*CdW_rdD[k] + 2.*g2*CdW_pUux[k] + 5./3.*g1*CuB_ruD[k] + 16./3.*g3*CuG_ruD[k] - 3.*g2*CuW_ruD[k] + (-100./243.*g1_2 + 320./81.*g3_2)*Cdd_tr121_pDx[k] + 20./81.*g1_2*Cdd_tr231_pDx[k] + (-5./54.*g1_2 - 1./2.*g2_2 + 32./9.*g3_2)*Cledq_c_tr01E_T[k] - 10./81.*g1_2*Cqd1_tr011_pDx[k] + (5./27.*g1_2 + g2_2 - 64./9.*g3_2)*Cqd1_tr12D[k] + 10./81.*g1_2*Cqd1_tr231_rD[k] - 32./81.*g3_2*Cqd8_tr011_pDx[k] + (20./81.*g1_2 + 4./3.*g2_2 + 32./27.*g3_2)*Cqd8_tr12D[k] - 59./162.*g3_2*Cqd8_tr231_rD[k] + 10./81.*g1_2*Cqe_tr231_rD[k] + (50./243.*g1_2 - 10./9.*g2_2 + 266./81.*g3_2)*Cqq1_tr121_rD[k] + (50./81.*g1_2 + 10./9.*g2_2 + 266./27.*g3_2)*Cqq3_tr121_rD[k] - 59./162.*g3_2*Cqu8_tr231_rD[k] + (-5./18.*g1_2 - 3./2.*g2_2 + 32./3.*g3_2)*Cquqd1_tr01ux[k] + (35./54.*g1_2 + 1./2.*g2_2 + 64./9.*g3_2)*Cquqd1_tr12u[k] + (70./81.*g1_2 + 2./3.*g2_2 + 40./27.*g3_2)*Cquqd8_tr12u[k])
    { Mat x;
      SETM(x, (-95./81.*g1_2 + 64./9.*g3_2)*CHd[k] + 10./81.*g1_2*Ced_tr011[k] + 10./81.*g1_2*Cld_tr011[k] - 20./81.*g1_2*Cud1_tr011[k] - 16./81.*g3_2*Cud8_tr011[k])
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, (-65./81.*g1_2 + 2.*g2_2 - 64./9.*g3_2)*CHq1[k] + 10./9.*g1*CuB_c_T_pUx[k] + 32./9.*g3*CuG_c_T_pUx[k] + 2.*g2*CuW_c_T_pUx[k] - 1./6.*Clequ1_c_tr01E_T_pUx[k] + 10./81.*g1_2*Clq1_tr011[k] + 2./9.*g2_2*Clq3_tr011[k] - 20./81.*g1_2*Cqq1_tr231[k] + 4./3.*g2_2*Cqq3_tr231[k] - 20./81.*g1_2*Cqu1_tr231[k] - 4./9.*Cqu8_tr03ux_T_pUx[k] + 1./9.*Cquqd8_c_tr03D_pUx[k])
      slot<1>(a, x, D); }
    { Mat x;
      SETM(x, (40./27.*g1_2 + 64./9.*g3_2)*CHud[k] - 1./3.*Cqu1_tr03ux_T_rD[k] + 1./12.*Cquqd1_c_tr03D_rD[k] + 1./2.*Cquqd1_c_tr23D_T_rD[k])
      slotT<0>(a, x, U); }
    addz(a, -160./3.*g3_3*CG + 5.*g2_3*CW, 992./9.*g3_3*CGtilde - 19./3.*g2_3*CWtilde, D);
    outer(s, a, U_T);
    SETM(a, 5./3.*CHd_pDx[k] + 5./3.*CHq1_rD[k] - 5.*CHq3_rD[k] + CHud_pUx[k] - 8./9.*g1*CdB[k] + 32./9.*g3*CdG[k] + 1./6.*Cledq_c_tr01E_T[k] - 1./3.*Cqd1_tr12D[k] - 4./9.*Cqd8_tr12D[k] + 1./2.*Cquqd1_tr01ux[k] + 1./12.*Cquqd1_tr12u[k] + 1./9.*Cquqd8_tr12u[k])
    outer(s, a, DdU_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -1./3.*Cdd_pDx_sDx_tdU[k] + 5./3.*Cquqd1_ruD_tdU[k] + 89./36.*Cquqd8_ruD_tdU[k] - 1./3.*Cuu_pUx_ruD_sUx[k])
    SETM(m, (-35./27.*g1_2 - g2_2 - 80./9.*g3_2 - 2.*tr_dD - 2./3.*tr_eE - 2.*tr_uU)*D[k] - 1./3.*DdD[k] - UuD[k])
    slot<1>(s, Cqu1_sUx, m);
    { Ten x;
      SETT(x, -1./2.*Cqd1_sDx_tdU[k] - 5./12.*Cqd8_sDx_tdU[k] - 2./3.*Cqu1_sDdUx[k] - Cqu1_sUx_tuU[k] - 2./3.*Cqu1_sUuUx[k] - 8./9.*Cqu8_sDdUx[k] - 13./12.*Cqu8_sUx_tuU[k] - 8./9.*Cqu8_sUuUx[k] - 8./3.*Cqu8_pDdx_sUx[k] + 2./3.*Cqu8_pUux_sUx[k])
      SETM(m, -2.*DdU[k] + (2./9.*g1_2 + 14.*g2_2 - 178./3.*g3_2 - 4.*tr_dD - 4./3.*tr_eE - 4.*tr_uU)*U[k] - 2./3.*UuU[k])
      slot<3>(x, Cqq1, m);
      SETM(m, 6.*DdU[k] + (-2./3.*g1_2 - 42.*g2_2 + 178.*g3_2 + 12.*tr_dD + 4.*tr_eE + 12.*tr_uU)*U[k] + 2.*UuU[k])
      slot<3>(x, Cqq3, m);
      SETM(m, -2.*Dd[k] + 1./2.*Uu[k])
      slotT<0>(x, Cqu1_sUx, m);
      slot<1>(s, x, D); }
    { Ten x;
      SETT(x, 5.*Cqq3_pUux_rD[k])
      SETM(m, -2./3.*DdD[k] - 2.*UuD[k])
      slot<1>(x, Cqq1, m);
      SETM(m, 2.*DdD[k] + 6.*UuD[k])
      slot<1>(x, Cqq3, m);
      { Ten y;
        SETT(y, 5./3.*Cqq1_sDdx[k] - 4.*Cqq1_sUux[k] - 4.*Cqq1_pDdx[k] + 5./3.*Cqq1_pUux[k] + 5.*Cqq3_sDdx[k])
        slot<1>(x, y, D); }
      slot<3>(s, x, U); }
    { Ten x;
      SETM(m, (-140./81.*g1_2 - 4./3.*g2_2 + 328./27.*g3_2 - 8./3.*tr_dD - 8./9.*tr_eE - 8./3.*tr_uU)*D[k] - 4./9.*DdD[k] - 4./3.*UuD[k])
      setslot<1>(x, Cqu8, m);
      slotT<2>(s, x, U); }
    permute<0, 3, 2, 1>(b, s);
    SETT(s, 1./12.*Cquqd8_c_pU_rUx_sD_tDx[k])
    { Ten x;
      { Ten y;
        SETM(m, -3./2.*U[k])
        setslotT<1>(y, Cquqd1_c_pU, m);
        setslot<2>(x, y, D); }
      slotT<3>(s, x, D); }
    permute<1, 0, 3, 2>(b, s);
    SETT(s, 1./4.*Cquqd8_c_pU_rUx_sD_tDx[k])
    permute<1, 2, 3, 0>(b, s);
    SETT(s, (128./81.*g1_2*g3_2 - 115./324.*g1_4 + 199./36.*g2_4 - 3136./27.*g3_4)*Cquqd1[k] + (-10./27.*g1_2 + 32./9.*g3_2)*Cquqd1_sDdx[k] + (20./27.*g1_2 + 32./9.*g3_2)*Cquqd1_sUux[k] + (2./27.*g1_2 + 32./9.*g3_2)*Cquqd1_pDdx[k] + (-4./27.*g1_2 + 32./9.*g3_2)*Cquqd1_pUux[k] + (854./243.*g1_2*g3_2 - 115./243.*g1_4 + 14.*g2_2*g3_2 + 199./27.*g2_4 - 5488./81.*g3_4)*Cquqd8[k] + (40./81.*g1_2 + 112./27.*g3_2)*Cquqd8_tdD[k] + (80./81.*g1_2 + 56./27.*g3_2)*Cquqd8_sUux[k] + (-8./81.*g1_2 + 112./27.*g3_2)*Cquqd8_ruU[k] + (-16./81.*g1_2 + 56./27.*g3_2)*Cquqd8_pUux[k])
    SETM(m, -DdU[k] + (7./27.*g1_2 - g2_2 - 80./9.*g3_2 - 2.*tr_dD - 2./3.*tr_eE - 2.*tr_uU)*U[k] - 1./3.*UuU[k])
    slot<1>(s, Cqd1_sDx, m);
    SETM(m, -4./3.*DdU[k] + (28./81.*g1_2 - 4./3.*g2_2 + 328./27.*g3_2 - 8./3.*tr_dD - 8./9.*tr_eE - 8./3.*tr_uU)*U[k] - 4./9.*UuU[k])
    slot<1>(s, Cqd8_sDx, m);
    SETM(m, (16./9.*g1_2 + 2.*g2_2 - 80./3.*g3_2 - 2.*tr_dD - 2./3.*tr_eE - 2.*tr_uU)*D[k] - 2./3.*DdD[k] - 2./3.*UuD[k])
    slotT<2>(s, Cud1_pUx, m);
    SETM(m, -8./9.*DdU[k] + (64./27.*g1_2 + 8./3.*g2_2 + 16./9.*g3_2 - 8./3.*tr_dD - 8./9.*tr_eE - 8./3.*tr_uU)*U[k] - 8./9.*UuU[k])
    slotT<0>(s, Cud8_sDx, m);
    SETM(m, -8./9.*DdD[k] - 8./9.*UuD[k])
    slotT<2>(s, Cud8_pUx, m);
    { Ten x;
      SETT(x, -Cqd1_rU_sDx[k] - 13./12.*Cqd8_rU_sDx[k] + (10./27.*g1_2 + 64./9.*g3_2)*Cquqd1[k] - 1./6.*Cquqd1_sUux[k] + 1./3.*Cquqd1_ruU[k] - 2./9.*Cquqd8_sUux[k] + 8./9.*Cquqd8_pDdx[k] - Cud1_pUx_sDx[k] - 4./3.*Cud8_pUx_sDx[k])
      slot<3>(s, x, dD); }
    { Ten x;
      SETT(x, -2./3.*Cqd1_sDdDx[k] - 2./3.*Cqd1_sUuDx[k] - 8./9.*Cqd8_sDdDx[k] - 8./9.*Cqd8_sUuDx[k] - 8./3.*Cqd8_pUux_sDx[k] - 1./2.*Cqu1_sUx_tuD[k] - 5./12.*Cqu8_sUx_tuD[k])
      slot<1>(s, x, U); }
    { Ten x;
      SETT(x, 1./2.*Cqd1_rU_sDx[k] + 2./3.*Cqd8_rU_sDx[k] + 2./3.*Cquqd1_tdD[k] + 1./2.*Cquqd1_sUux[k] + (8./81.*g1_2 + 56./27.*g3_2)*Cquqd8[k] + 8./9.*Cquqd8_sDdx[k] + 2./3.*Cquqd8_sUux[k] - 2./9.*Cquqd8_ruU[k])
      slotT<0>(s, x, Dd); }
    { Ten x;
      SETT(x, -2.*Cqd1_rU_sDx[k] - 1./6.*Cquqd1_tdD[k] + 1./3.*Cquqd1_sDdx[k] + 2./3.*Cquqd1_sUux[k] - 2./9.*Cquqd8_tdD[k] + 8./9.*Cquqd8_sUux[k])
      slotT<0>(s, x, Uu); }
    { Ten x;
      SETT(x, (-2./27.*g1_2 + 64./9.*g3_2)*Cquqd1[k] + 2./3.*Cquqd1_sUux[k] - 1./6.*Cquqd1_pDdx[k] + 25./36.*Cquqd8_tdD[k] - 2./9.*Cquqd8_sDdx[k] + 8./9.*Cquqd8_sUux[k] - Cud1_pUx_sDx[k] - 4./3.*Cud8_pUx_sDx[k])
      slot<1>(s, x, uU); }
    { Ten x;
      SETT(x, -1./6.*Cquqd1_ruU[k] + 2./3.*Cquqd1_pDdx[k] + (-40./81.*g1_2 + 56./27.*g3_2)*Cquqd8[k] + 4./9.*Cquqd8_pUux[k])
      slotT<2>(s, x, Dd); }
    { Ten x;
      SETT(x, -2./3.*Cud1_pDdUx[k] - 2./3.*Cud1_pUuUx[k])
      slotT<2>(s, x, D); }
    permute<2, 1, 0, 3>(b, s);
    SETT(s, -7./2.*Cquqd1_ruD_tdU[k] + 1./12.*Cquqd8_ruD_tdU[k])
    SETM(m, (13./18.*g1_2 - 3./2.*g2_2 + 32./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*D[k] - 1./2.*DdD[k] + 1./2.*UuD[k])
    slot<1>(s, Cqu1_sUx, m);
    { Ten x;
      SETT(x, -5./2.*Cqd1_sDx_tdU[k] + 1./12.*Cqd8_sDx_tdU[k] + Cqu1_sDdUx[k] + 1./2.*Cqu1_sUx_tuU[k] - Cqu1_sUuUx[k] + 4.*g3_2*Cqu8_sUx[k] + 1./12.*Cqu8_sUx_tuU[k])
      SETM(m, Dd[k] - 3.*Uu[k])
      slotT<0>(x, Cqu1_sUx, m);
      slot<1>(s, x, D); }
    permute<2, 3, 0, 1>(b, s);
    SETT(s, -1./6.*Cquqd1_c_pD_rUx_sU_tDx[k] + 1./36.*Cquqd8_c_pD_rUx_sU_tDx[k])
    permute<3, 0, 1, 2>(b, s);
    SETT(s, 3./2.*Cquqd1_c_pD_rUx_sU_tDx[k] + 1./12.*Cquqd8_c_pD_rUx_sU_tDx[k])
    permute<3, 2, 1, 0>(b, s);
    store(f, iCquqd1, b);
}
void beta_Cquqd8(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (4./9.*g1_2*g3_2 + 12.*g2_2*g3_2 + 80./3.*g3_4)*Cquqd1[k] - 4.*g3_2*Cquqd1_sDdx[k] - 4.*g3_2*Cquqd1_sUux[k] - 8.*g3_2*Cquqd1_ruU[k] - 4.*g3_2*Cquqd1_pDdx[k] - 4.*g3_2*Cquqd1_pUux[k] + (7./8.*g1_2*g2_2 - 46./9.*g1_2*g3_2 - 515./144.*g1_4 - 14.*g2_2*g3_2 - 29./48.*g2_4 + 931./9.*g3_4)*Cquqd8[k] + 62.*g3_2*Cud1_pUx_sDx[k])
    SETM(m, (-19./48.*g1_2 + 33./16.*g2_2 - 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (185./48.*g1_2 + 33./16.*g2_2 - 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<0>(b, Cquqd8, m);
    SETM(m, -1./4.*uDdU[k] + (9./8.*g1_2 + 51./8.*g2_2 - 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slot<1>(b, Cquqd8, m);
    SETM(m, (109./48.*g1_2 + 33./16.*g2_2 - 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-71./48.*g1_2 + 33./16.*g2_2 - 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<2>(b, Cquqd8, m);
    SETM(m, (13./8.*g1_2 + 51./8.*g2_2 - 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*dD[k] - 1./4.*dDdD[k] - 1./4.*dUuD[k])
    slot<3>(b, Cquqd8, m);
    SETM(m, -3.*Uu[k])
    slotT<2>(b, Cquqd8_pDdx, m);
    SETM(m, -7./2.*Dd[k])
    slotT<2>(b, Cquqd8_pUux, m);
    SETM(m, (-68./9.*g1_2 - 9.*g2_2 + 32.*g3_2 + 9.*tr_dD + 3.*tr_eE + 9.*tr_uU)*D[k] + 3.*DdD[k] + UuD[k])
    slotT<2>(b, Cud8_pUx, m);
    { Ten x;
      SETT(x, 18.*g3_2*Cqd1_rU[k])
      SETM(m, 1./2.*DdU[k] + (-5./18.*g1_2 - 3./2.*g2_2 + 41./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*U[k] - 1./2.*UuU[k])
      slot<1>(x, Cqd8, m);
      SETM(m, DdU[k] + 3.*UuU[k])
      slotT<0>(x, Cud8, m);
      slotT<2>(b, x, D); }
    { Ten x;
      SETT(x, Cqd8_rU_sDx[k] - 8.*g3_2*Cquqd1[k] + 2.*Cquqd8_sDdx[k] - Cquqd8_sUux[k] - 2.*Cquqd8_pDdx[k] - 5./4.*Cquqd8_pUux[k] + 5./2.*Cud8_pUx_sDx[k])
      slot<3>(b, x, dD); }
    { Ten x;
      SETT(x, -Cqd8_sDdDx[k] + Cqd8_sUuDx[k] - 3.*Cqd8_pDdx_sDx[k] + Cqd8_pUux_sDx[k] + 112.*g3_2*Cqq1_tD[k] - 336.*g3_2*Cqq3_tD[k] - 2.*Cqu8_sUx_tuD[k])
      slot<1>(b, x, U); }
    { Ten x;
      SETT(x, -3.*Cquqd8_tdD[k] - 5./4.*Cquqd8_sDdx[k] - 2.*Cquqd8_sUux[k] - Cquqd8_pDdx[k] + 2.*Cquqd8_pUux[k] + 5./2.*Cud8_pUx_sDx[k])
      slot<1>(b, x, uU); }
    SETM(a, -12.*g3*CdG[k])
    outer(b, UuU, a);
    SETM(a, -8.*g3_2*CHd_pDx[k] + 8.*g3_2*CHq1_rD[k] + 24.*g3_2*CHq3_rD[k] - 8.*g3_2*CHud_pUx[k] - 116./3.*g1*g3_2*CdB[k] + (7./9.*g1_2*g3 + 21.*g2_2*g3 - 12.*g3*tr_dD - 4.*g3*tr_eE - 12.*g3*tr_uU - 104./3.*g3_3)*CdG[k] - 2.*g3*CdG_rdD[k] - 4.*g3*CdG_pDdx[k] - 4.*g3*CdG_pUux[k] + 60.*g2*g3_2*CdW[k] - 6.*g3*CuG_ruD[k] - 40./9.*g3_2*Cdd_tr121_pDx[k] - 4.*g3_2*Cledq_c_tr01E_T[k] + 8.*g3_2*Cqd1_tr12D[k] + 4./9.*g3_2*Cqd8_tr011_pDx[k] - 4./3.*g3_2*Cqd8_tr12D[k] - 1./9.*g3_2*Cqd8_tr231_rD[k] - 52./9.*g3_2*Cqq1_tr121_rD[k] - 52./3.*g3_2*Cqq3_tr121_rD[k] - 1./9.*g3_2*Cqu8_tr231_rD[k] - 12.*g3_2*Cquqd1_tr01ux[k] - 8.*g3_2*Cquqd1_tr12u[k] - 5./3.*g3_2*Cquqd8_tr12u[k] + 2./9.*g3_2*Cud8_tr011_pDx[k])
    SETM(m, 8.*g3*D[k])
    slot<1>(a, CuG_c_T_pUx, m);
    outer(b, U, a);
    SETM(a, 8.*g3*CdG[k])
    outer(b, DdU, a);
    SETM(a, 8.*g3*CuG[k])
    outer(b, a, UuD);
    SETM(a, -12.*g3*CuG[k])
    outer(b, a, DdD);
    SETM(a, -8.*g3_2*CHq1_rU[k] + 24.*g3_2*CHq3_rU[k] + 8.*g3_2*CHu_pUx[k] - 8.*g3_2*CHud_c_T_pDx[k] - 6.*g3*CdG_rdU[k] + 4./3.*g1*g3_2*CuB[k] + (79./9.*g1_2*g3 + 21.*g2_2*g3 - 12.*g3*tr_dD - 4.*g3*tr_eE - 12.*g3*tr_uU - 104./3.*g3_3)*CuG[k] - 2.*g3*CuG_ruU[k] - 4.*g3*CuG_pDdx[k] - 4.*g3*CuG_pUux[k] + 60.*g2*g3_2*CuW[k] + 4.*g3_2*Clequ1_tr01ex[k] - 52./3.*g3_2*Cqq3_tr121_rU[k] + 8.*g3_2*Cqu1_tr12U[k] + 4./9.*g3_2*Cqu8_tr011_pUx[k] - 4./3.*g3_2*Cqu8_tr12U[k] - 8.*g3_2*Cquqd1_tr03dx_T[k] - 12.*g3_2*Cquqd1_tr23dx[k] - 5./3.*g3_2*Cquqd8_tr03dx_T[k] + 2./9.*g3_2*Cud8_tr231_pUx[k] - 40./9.*g3_2*Cuu_tr121_pUx[k])
    { Mat x;
      SETM(x, 8.*g3*CdG_c_T_pDx[k] - 1./9.*g3_2*Cqd8_tr231[k] - 52./9.*g3_2*Cqq1_tr121[k] - 1./9.*g3_2*Cqu8_tr231[k])
      slot<1>(a, x, U); }
    addz(a, 60.*g3_3*CG, -124.*g3_3*CGtilde, U);
    outer(b, a, D);
    zero(s);
    SETM(a, -10.*CHq1_T_pU[k] - 30.*CHq3_T_pU[k] - 10.*CHu_T_rUx[k] + 6.*CHud_c_rDx[k] + 32./3.*g1*CuB_T[k] - 8./3.*g3*CuG_T[k] - Clequ1_tr01ex_T[k] - 2.*Cqu1_tr12U_T[k] - 8./3.*Cqu8_tr12U_T[k] + 1./2.*Cquqd1_tr03dx[k] + 3.*Cquqd1_tr23dx_T[k] + 2./3.*Cquqd8_tr03dx[k])
    outer(s, UuD, a);
    SETM(a, -2.*CHq1_T_pU[k] - 6.*CHq3_T_pU[k] - 2.*CHu_T_rUx[k] + 8.*CHud_c_rDx[k] - 8.*g3*CuG_T[k])
    outer(s, DdD, a);
    SETM(a, (4./3.*g1_2 - 22./3.*g2_2 + 16.*g3_2)*CHq3_T_pU[k] + (62./27.*g1_2 + 16./3.*g3_2)*CHu_T_rUx[k] + (8./9.*g1_2 - 16./3.*g3_2)*CHud_c_rDx[k] + (8.*g1*g2_2 - 76./3.*g1*g3_2 - 4.*g1*tr_dD - 4./3.*g1*tr_eE - 4.*g1*tr_uU - 106./27.*g1_3)*CuB_T[k] - 4./3.*g1*CuB_T_rUux[k] + (2./3.*g1_2*g3 - 14.*g2_2*g3 - 8.*g3*tr_dD - 8./3.*g3*tr_eE - 8.*g3*tr_uU + 32./9.*g3_3)*CuG_T[k] - 8./3.*g3*CuG_T_rUux[k] + (56./3.*g1_2*g2 - 196.*g2*g3_2 - 36.*g2*tr_dD - 12.*g2*tr_eE - 36.*g2*tr_uU + 398./3.*g2_3)*CuW_T[k] + (5./9.*g1_2 + 3.*g2_2 + 8./3.*g3_2)*Clequ1_tr01ex_T[k] + (-12.*g1_2 - 36.*g2_2)*Clequ3_tr01ex_T[k] + (10./9.*g1_2 + 6.*g2_2 + 16./3.*g3_2)*Cqu1_tr12U_T[k] + 8./27.*g3_2*Cqu8_tr011_T_rUx[k] + (40./27.*g1_2 + 8.*g2_2 - 8./9.*g3_2)*Cqu8_tr12U_T[k] + (-1./9.*g1_2 + 3.*g2_2 - 16./3.*g3_2)*Cquqd1_tr03dx[k] + (-5./3.*g1_2 - 9.*g2_2 - 8.*g3_2)*Cquqd1_tr23dx_T[k] + (-4./27.*g1_2 + 4.*g2_2 - 10./9.*g3_2)*Cquqd8_tr03dx[k])
    { Mat x;
      SETM(x, (2./27.*g1_2 - 12.*g2_2 - 16./3.*g3_2)*CHq1_T[k] - 4./27.*g1_2*Clq1_tr011_T[k] + 4./3.*g2_2*Clq3_tr011_T[k] - 4./27.*g1_2*Cqd1_tr231_T[k] + 4./27.*g3_2*Cqd8_tr231_T[k] - 4./27.*g1_2*Cqe_tr231_T[k] + (-20./81.*g1_2 - 20./3.*g2_2 - 80./27.*g3_2)*Cqq1_tr121_T[k] + 8./27.*g1_2*Cqq1_tr231_T[k] + (-20./27.*g1_2 + 20./3.*g2_2 - 80./9.*g3_2)*Cqq3_tr121_T[k] + 8.*g2_2*Cqq3_tr231_T[k] + 8./27.*g1_2*Cqu1_tr231_T[k] + 4./27.*g3_2*Cqu8_tr231_T[k])
      { Mat y;
        SETM(y, -4./3.*g1*CdB_c[k] - 8./3.*g3*CdG_c[k] + 12.*g2*CdW_c[k] + Cledq_tr01ex_T[k] - 2.*Cqd1_tr03dx[k] - 8./3.*Cqd8_tr03dx[k] + 3.*Cquqd1_c_tr01U[k] + 1./2.*Cquqd1_c_tr12Ux[k] + 2./3.*Cquqd8_c_tr12Ux[k])
        slotT<1>(x, y, D); }
      slot<0>(a, x, U); }
    { Mat x;
      SETM(x, -2.*g1*CdB_T[k] - 4.*g3*CdG_T[k] - 18.*g2*CdW_T[k])
      slot<0>(a, x, dU); }
    { Mat x;
      SETM(x, -4./3.*g1*CuB_T[k] - 8./3.*g3*CuG_T[k] + 12.*g2*CuW_T[k])
      slotT<1>(a, x, Dd); }
    { Mat x;
      SETM(x, -2./3.*g1*CuB_T[k] - 4./3.*g3*CuG_T[k] - 6.*g2*CuW_T[k])
      slot<0>(a, x, uU); }
    { Mat x;
      SETM(x, -4./27.*g1_2*Ceu_tr011_T[k] - 4./27.*g1_2*Clu_tr011_T[k] + 4./27.*g1_2*Cqu1_tr011_T[k] - 4./27.*g1_2*Cud1_tr231_T[k] + 4./27.*g3_2*Cud8_tr231_T[k] + (-80./81.*g1_2 - 80./27.*g3_2)*Cuu_tr121_T[k] + 16./27.*g1_2*Cuu_tr231_T[k])
      slotT<1>(a, x, U); }
    outer(s, D, a);
    SETM(a, 2.*CHd_pDx[k] + 2.*CHq1_rD[k] - 6.*CHq3_rD[k] + 8.*CHud_pUx[k] + 16.*g1*CdB[k] - 8.*g3*CdG[k])
    outer(s, a, UuU_T);
    SETM(a, (-130./27.*g1_2 + 12.*g2_2 + 16./3.*g3_2)*CHq1_rD[k] + (-20./3.*g1_2 - 22./3.*g2_2 + 16.*g3_2)*CHq3_rD[k] + (-16.*g1*g2_2 + 316./3.*g1*g3_2 + 20.*g1*tr_dD + 20./3.*g1*tr_eE + 20.*g1*tr_uU + 770./27.*g1_3)*CdB[k] + 10./3.*g1*CdB_rdD[k] + 20./3.*g1*CdB_pDdx[k] + 20./3.*g1*CdB_pUux[k] + (-14./3.*g1_2*g3 - 14.*g2_2*g3 - 8.*g3*tr_dD - 8./3.*g3*tr_eE - 8.*g3*tr_uU + 32./9.*g3_3)*CdG[k] - 4./3.*g3*CdG_rdD[k] - 8./3.*g3*CdG_pDdx[k] - 8./3.*g3*CdG_pUux[k] + (32./3.*g1_2*g2 - 196.*g2*g3_2 - 36.*g2*tr_dD - 12.*g2*tr_eE - 36.*g2*tr_uU + 398./3.*g2_3)*CdW[k] - 6.*g2*CdW_rdD[k] + 12.*g2*CdW_pUux[k] + 10.*g1*CuB_ruD[k] - 4.*g3*CuG_ruD[k] - 18.*g2*CuW_ruD[k] + 40./27.*g1_2*Cdd_tr231_pDx[k] + (-5./9.*g1_2 - 3.*g2_2 - 8./3.*g3_2)*Cledq_c_tr01E_T[k] + (10./9.*g1_2 + 6.*g2_2 + 16./3.*g3_2)*Cqd1_tr12D[k] + 20./27.*g1_2*Cqd1_tr231_rD[k] + 8./27.*g3_2*Cqd8_tr011_pDx[k] + (40./27.*g1_2 + 8.*g2_2 - 8./9.*g3_2)*Cqd8_tr12D[k] + (100./27.*g1_2 + 20./3.*g2_2 - 80./9.*g3_2)*Cqq3_tr121_rD[k] + (-5./3.*g1_2 - 9.*g2_2 - 8.*g3_2)*Cquqd1_tr01ux[k] + (35./9.*g1_2 + 3.*g2_2 - 16./3.*g3_2)*Cquqd1_tr12u[k] + (140./27.*g1_2 + 4.*g2_2 - 10./9.*g3_2)*Cquqd8_tr12u[k] - 40./27.*g1_2*Cud1_tr011_pDx[k])
    { Mat x;
      SETM(x, (-190./27.*g1_2 - 16./3.*g3_2)*CHd[k] + (-200./81.*g1_2 - 80./27.*g3_2)*Cdd_tr121[k] + 20./27.*g1_2*Ced_tr011[k] + 20./27.*g1_2*Cld_tr011[k] - 20./27.*g1_2*Cqd1_tr011[k] + 4./27.*g3_2*Cud8_tr011[k])
      slotT<0>(a, x, D); }
    { Mat x;
      SETM(x, (80./9.*g1_2 - 16./3.*g3_2)*CHud[k] + 20./3.*g1*CuB_c_T_rD[k] - 8./3.*g3*CuG_c_T_rD[k] + 3.*Cquqd1_c_tr23D_T_rD[k])
      slotT<0>(a, x, U); }
    { Mat x;
      SETM(x, 12.*g2*CuW_c_T_pUx[k] - Clequ1_c_tr01E_T_pUx[k] + 20./27.*g1_2*Clq1_tr011[k] + 4./3.*g2_2*Clq3_tr011[k] + 4./27.*g3_2*Cqd8_tr231[k] + 20./27.*g1_2*Cqe_tr231[k] + (100./81.*g1_2 - 20./3.*g2_2 - 80./27.*g3_2)*Cqq1_tr121[k] - 40./27.*g1_2*Cqq1_tr231[k] + 8.*g2_2*Cqq3_tr231[k] - 2.*Cqu1_tr03ux_T_pUx[k] - 40./27.*g1_2*Cqu1_tr231[k] - 8./3.*Cqu8_tr03ux_T_pUx[k] + 4./27.*g3_2*Cqu8_tr231[k] + 1./2.*Cquqd1_c_tr03D_pUx[k] + 2./3.*Cquqd8_c_tr03D_pUx[k])
      slot<1>(a, x, D); }
    addz(a, 40.*g3_3*CG + 30.*g2_3*CW, -248./3.*g3_3*CGtilde - 38.*g2_3*CWtilde, D);
    outer(s, a, U_T);
    SETM(a, 10.*CHd_pDx[k] + 10.*CHq1_rD[k] - 30.*CHq3_rD[k] + 6.*CHud_pUx[k] - 16./3.*g1*CdB[k] - 8./3.*g3*CdG[k] + Cledq_c_tr01E_T[k] - 2.*Cqd1_tr12D[k] - 8./3.*Cqd8_tr12D[k] + 3.*Cquqd1_tr01ux[k] + 1./2.*Cquqd1_tr12u[k] + 2./3.*Cquqd8_tr12u[k])
    outer(s, a, DdU_T);
    permute<0, 3, 1, 2>(b, s);
    SETT(s, -2.*Cdd_pDx_sDx_tdU[k] + 10.*Cquqd1_ruD_tdU[k] - 5./3.*Cquqd8_ruD_tdU[k] - 2.*Cuu_pUx_ruD_sUx[k])
    SETM(m, -12.*DdU[k] - 4.*UuU[k])
    slot<3>(s, Cqq1_rD, m);
    SETM(m, 36.*DdU[k] + 12.*UuU[k])
    slot<3>(s, Cqq3_rD, m);
    SETM(m, (-70./9.*g1_2 - 6.*g2_2 - 376./3.*g3_2 - 12.*tr_dD - 4.*tr_eE - 12.*tr_uU)*D[k] - 2.*DdD[k] - 6.*UuD[k])
    slot<1>(s, Cqu1_sUx, m);
    SETM(m, (35./27.*g1_2 + g2_2 + 26./9.*g3_2 + 2.*tr_dD + 2./3.*tr_eE + 2.*tr_uU)*D[k] + 1./3.*DdD[k] + UuD[k])
    slot<1>(s, Cqu8_sUx, m);
    { Ten x;
      SETT(x, -3.*Cqd1_sDx_tdU[k] + 1./2.*Cqd8_sDx_tdU[k] - 4.*Cqu1_sDdUx[k] - 6.*Cqu1_sUx_tuU[k] - 4.*Cqu1_sUuUx[k] + 2./3.*Cqu8_sDdUx[k] + Cqu8_sUx_tuU[k] + 2./3.*Cqu8_sUuUx[k] + 2.*Cqu8_pDdx_sUx[k] - 1./2.*Cqu8_pUux_sUx[k])
      SETM(m, -12.*Dd[k] + 3.*Uu[k])
      slotT<0>(x, Cqu1_sUx, m);
      slot<1>(s, x, D); }
    { Ten x;
      SETT(x, 30.*Cqq3_pUux_rD[k])
      SETM(m, (4./3.*g1_2 + 84.*g2_2 - 224.*g3_2 - 24.*tr_dD - 8.*tr_eE - 24.*tr_uU)*D[k] - 4.*DdD[k] - 12.*UuD[k])
      slot<1>(x, Cqq1, m);
      SETM(m, (-4.*g1_2 - 252.*g2_2 + 672.*g3_2 + 72.*tr_dD + 24.*tr_eE + 72.*tr_uU)*D[k] + 12.*DdD[k] + 36.*UuD[k])
      slot<1>(x, Cqq3, m);
      { Ten y;
        SETT(y, 10.*Cqq1_sDdx[k] - 24.*Cqq1_sUux[k] - 24.*Cqq1_pDdx[k] + 10.*Cqq1_pUux[k] + 30.*Cqq3_sDdx[k])
        slot<1>(x, y, D); }
      slot<3>(s, x, U); }
    permute<0, 3, 2, 1>(b, s);
    SETT(s, -Cquqd8_c_pU_rUx_sD_tDx[k])
    permute<1, 0, 3, 2>(b, s);
    SETT(s, (-527./27.*g1_2*g3_2 - 115./54.*g1_4 - 99.*g2_2*g3_2 + 199./6.*g2_4 + 280./9.*g3_4)*Cquqd1[k] + (20./9.*g1_2 - 16./3.*g3_2)*Cquqd1_tdD[k] + (-20./9.*g1_2 - 8./3.*g3_2)*Cquqd1_sDdx[k] + (40./9.*g1_2 - 8./3.*g3_2)*Cquqd1_sUux[k] + (4./9.*g1_2 - 8./3.*g3_2)*Cquqd1_pDdx[k] + (-8./9.*g1_2 - 8./3.*g3_2)*Cquqd1_pUux[k] + (178./81.*g1_2*g3_2 + 115./324.*g1_4 + 6.*g2_2*g3_2 - 199./36.*g2_4 + 850./27.*g3_4)*Cquqd8[k] + (-10./27.*g1_2 + 44./9.*g3_2)*Cquqd8_tdD[k] + (10./27.*g1_2 + 22./9.*g3_2)*Cquqd8_sDdx[k] + (2./27.*g1_2 + 44./9.*g3_2)*Cquqd8_ruU[k] + (4./27.*g1_2 + 22./9.*g3_2)*Cquqd8_pUux[k])
    SETM(m, -6.*DdU[k] + (14./9.*g1_2 - 6.*g2_2 - 376./3.*g3_2 - 12.*tr_dD - 4.*tr_eE - 12.*tr_uU)*U[k] - 2.*UuU[k])
    slot<1>(s, Cqd1_sDx, m);
    SETM(m, (32./3.*g1_2 + 12.*g2_2 - 112.*g3_2 - 12.*tr_dD - 4.*tr_eE - 12.*tr_uU)*D[k] - 4.*DdD[k] - 4.*UuD[k])
    slotT<2>(s, Cud1_pUx, m);
    SETM(m, (-16./9.*g1_2 - 2.*g2_2 - 28./3.*g3_2 + 2.*tr_dD + 2./3.*tr_eE + 2.*tr_uU)*D[k] + 2./3.*DdD[k] + 2./3.*UuD[k])
    slotT<2>(s, Cud8_pUx, m);
    { Ten x;
      SETT(x, -6.*Cqd1_rU_sDx[k] + Cqd8_rU_sDx[k] + 4.*Cquqd1_pDdx[k] - Cquqd1_pUux[k] + 1./6.*Cquqd8_sUux[k] - 2./3.*Cquqd8_pDdx[k] - 6.*Cud1_pUx_sDx[k] + Cud8_pUx_sDx[k])
      slot<3>(s, x, dD); }
    { Ten x;
      SETT(x, -4.*Cqd1_sDdDx[k] - 4.*Cqd1_sUuDx[k] + 2./3.*Cqd8_sDdDx[k] + 2./3.*Cqd8_sUuDx[k] - 3.*Cqu1_sUx_tuD[k] + 1./2.*Cqu8_sUx_tuD[k])
      slot<1>(s, x, U); }
    { Ten x;
      SETT(x, 3.*Cqd1_rU_sDx[k] - 1./2.*Cqd8_rU_sDx[k] + 4.*Cquqd1_sDdx[k] + (-2./27.*g1_2 + 22./9.*g3_2)*Cquqd8[k] - 2./3.*Cquqd8_sDdx[k] - 1./2.*Cquqd8_sUux[k])
      slotT<0>(s, x, Dd); }
    { Ten x;
      SETT(x, -12.*Cqd1_rU_sDx[k] + 2.*Cqd8_rU_sDx[k] + 2.*Cquqd1_sDdx[k] + 4.*Cquqd1_sUux[k] + 1./6.*Cquqd8_tdD[k] - 1./3.*Cquqd8_sDdx[k] - 2./3.*Cquqd8_sUux[k])
      slotT<0>(s, x, Uu); }
    { Ten x;
      SETT(x, -4.*Cud1_pDdUx[k] - 4.*Cud1_pUuUx[k])
      SETM(m, DdU[k] + (-7./27.*g1_2 + g2_2 + 26./9.*g3_2 + 2.*tr_dD + 2./3.*tr_eE + 2.*tr_uU)*U[k] + 1./3.*UuU[k])
      slot<1>(x, Cqd8, m);
      SETM(m, 2./3.*DdU[k] + 2./3.*UuU[k])
      slotT<0>(x, Cud8, m);
      slotT<2>(s, x, D); }
    { Ten x;
      SETT(x, -Cquqd1_tdD[k] + 4.*Cquqd1_ruU[k] + 3.*Cquqd1_pDdx[k] + (-20./27.*g1_2 + 22./9.*g3_2)*Cquqd8[k])
      slotT<2>(s, x, Uu); }
    { Ten x;
      SETT(x, (-4./9.*g1_2 - 16./3.*g3_2)*Cquqd1[k] + 2.*Cquqd1_tdD[k] - Cquqd1_sDdx[k] - Cquqd1_pDdx[k] - 1./3.*Cquqd8_tdD[k] + 1./6.*Cquqd8_sDdx[k] - 2./3.*Cquqd8_sUux[k] + 1./6.*Cquqd8_pDdx[k] - 6.*Cud1_pUx_sDx[k] + Cud8_pUx_sDx[k])
      slot<1>(s, x, uU); }
    permute<2, 1, 0, 3>(b, s);
    SETT(s, -3.*Cquqd8_ruD_tdU[k])
    SETM(m, (13./18.*g1_2 - 3./2.*g2_2 + 41./3.*g3_2 - 3.*tr_dD - tr_eE - 3.*tr_uU)*D[k] - 1./2.*DdD[k] + 1./2.*UuD[k])
    slot<1>(s, Cqu8_sUx, m);
    { Ten x;
      SETT(x, -2.*Cqd8_sDx_tdU[k] + 18.*g3_2*Cqu1_sUx[k] + Cqu8_sDdUx[k] + Cqu8_sUx_tuU[k] - Cqu8_sUuUx[k] + Cqu8_pDdx_sUx[k] - 3.*Cqu8_pUux_sUx[k])
      slot<1>(s, x, D); }
    permute<2, 3, 0, 1>(b, s);
    SETT(s, -Cquqd1_c_pD_rUx_sU_tDx[k] + 1./6.*Cquqd8_c_pD_rUx_sU_tDx[k])
    permute<3, 0, 1, 2>(b, s);
    SETT(s, 2.*Cquqd8_c_pD_rUx_sU_tDx[k])
    permute<3, 2, 1, 0>(b, s);
    store(f, iCquqd8, b);
}
void beta_Clequ1(double *f)
{
    const double CG = c.CG, CGtilde = c.CGtilde, CHB = c.CHB, CHBtilde = c.CHBtilde, CHD = c.CHD, CHG = c.CHG, CHGtilde = c.CHGtilde, CHW = c.CHW, CHWB = c.CHWB, CHWtilde = c.CHWtilde, CHWtildeB = c.CHWtildeB, CHbox = c.CHbox, CW = c.CW, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_3 = c.g3_3, g3_4 = c.g3_4, lambda = c.lambda, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, (187./6.*g1_2 + 27./2.*g2_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*Ceu_pEx_sUx[k] - 2.*Ceu_pEeEx_sUx[k] + (-123./8.*g1_2*g2_2 + 19./9.*g1_2*g3_2 - 2765./432.*g1_4 + 9.*g2_2*g3_2 + 33./16.*g2_4 - 108.*g3_4)*Clequ1[k] + (71./3.*g1_2*g2_2 - 560./3.*g1_2*g3_2 - 3905./9.*g1_4 - 112.*g2_2*g3_2 + 226.*g2_4)*Clequ3[k] + (101./6.*g1_2 + 21./2.*g2_2 + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*Clu_rE_sUx[k] + Clu_rEeE_sUx[k])
    SETM(m, (103./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Clequ1, m);
    SETM(m, (13./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slot<1>(b, Clequ1, m);
    SETM(m, (-41./144.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (523./144.*g1_2 + 33./16.*g2_2 + 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<2>(b, Clequ1, m);
    SETM(m, -1./4.*uDdU[k] + (73./72.*g1_2 + 51./8.*g2_2 + 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slot<3>(b, Clequ1, m);
    SETM(m, -DdU[k] + (131./6.*g1_2 + 51./2.*g2_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*U[k] - UuU[k])
    slot<3>(b, Clq1_rE, m);
    SETM(m, 3.*DdU[k] + (-131./2.*g1_2 - 153./2.*g2_2 + 18.*tr_dD + 6.*tr_eE + 18.*tr_uU)*U[k] + 3.*UuU[k])
    slot<3>(b, Clq3_rE, m);
    { Ten x;
      SETM(m, -DdU[k] - UuU[k])
      setslot<3>(x, Cledq, m);
      { Ten y;
        SETT(y, 2.*Ced_pEx[k] + 4.*Cld_rE[k])
        slot<3>(x, y, dU); }
      slotT<2>(b, x, D); }
    { Ten x;
      SETT(x, -Ceu_pEx_sUx[k] - 12.*g1_2*Clequ3[k] + 10.*Clequ3_reE[k] + Clequ3_pEex[k] + Clu_rE_sUx[k])
      slot<3>(b, x, uU); }
    { Ten x;
      SETT(x, -2.*Ceu_pEx[k] + 2.*Clu_rE[k])
      slotT<2>(b, x, UuU); }
    { Ten x;
      SETT(x, -Ceu_pEx_sUx[k] - 1./2.*Cledq_sDx_tU[k] - 3.*Clequ1_tuU[k] + 2.*Clequ1_pEex[k] - 20.*g1_2*Clequ3[k])
      slot<1>(b, x, eE); }
    { Ten x;
      SETT(x, -Clq1_rEeE[k] + 9.*Clq3_rE_sDdx[k] + 3.*Clq3_rEeE[k])
      SETM(m, (-5./36.*g1_2 - 3./4.*g2_2 + 64./3.*g3_2 - 6.*tr_dD - 2.*tr_eE - 6.*tr_uU)*D[k] - 2.*DdD[k])
      slotT<2>(x, Cledq, m);
      slot<3>(b, x, U); }
    { Ten x;
      SETT(x, 1./2.*Cledq_sDx_tU[k] - 3./2.*Clequ1_tuU[k] - 20.*g1_2*Clequ3[k] - 2.*Clq1_rE_tU[k] + 2.*Clu_rE_sUx[k])
      slotT<0>(b, x, Ee); }
    { Ten x;
      SETT(x, -2.*Clequ1_tuU[k] - Clequ1_reE[k] + Clequ1_pEex[k] + 12.*g1_2*Clequ3[k] + 12.*Clequ3_reE[k] + 12.*Clequ3_pEex[k] + 3.*Clq1_rE_tU[k])
      slotT<2>(b, x, Dd); }
    { Ten x;
      SETT(x, 2.*Clequ1_tuU[k] - 3./2.*Clequ1_reE[k] - 3.*Clequ1_pEex[k] - 24.*g1_2*Clequ3[k] + Clequ3_reE[k] + 10.*Clequ3_pEex[k] - 2.*Clq1_rE_tU[k])
      slotT<2>(b, x, Uu); }
    SETM(a, 3.*CHq1_rU[k] - 3.*CHq3_rU[k] - 3.*CHu_pUx[k] + 6.*CuH[k])
    outer(b, EeE, a);
    SETM(a, -CHq1_rDdU[k] + 6.*CHq1_rUuU[k] - 3.*CHq3_rDdU[k] + 2.*CHu_pDdUx[k] + (-211./108.*g1_2 + 3./4.*g2_2 - 16./3.*g3_2)*CHu_pUx[k] - CHu_pUx_ruU[k] - 3.*CHu_pUuUx[k] + (-23./36.*g1_2 - 3./4.*g2_2 + 16./3.*g3_2)*CHud_c_T_pDx[k] + CHud_c_T_pDdDx[k] - 9./2.*g1*CdB_rdU[k] - 8.*g3*CdG_rdU[k] + 15./2.*g2*CdW_rdU[k] + (32.*g1*g2_2 + 160./9.*g1*g3_2 + 15.*g1*tr_uU + 1660./27.*g1_3)*CuB[k] + 5./6.*g1*CuB_ruU[k] + 5./3.*g1*CuB_pUux[k] + (56./27.*g1_2*g3 - 8.*g2_2*g3 + 224./9.*g3_3)*CuG[k] + 8./3.*g3*CuG_ruU[k] - 32./3.*g3*CuG_pDdx[k] + 16./3.*g3*CuG_pUux[k] - 6.*lambda*CuH[k] + (176./3.*g1_2*g2 + 32.*g2*g3_2 + 27.*g2*tr_uU + 9.*g2_3)*CuW[k] + 3./2.*g2*CuW_ruU[k] + (21./4.*g1_2 + 3./4.*g2_2 - 3.*tr_uU)*Clequ1_tr01ex[k] - 1./2.*Clequ1_tr01ex_pDdx[k] - 9./2.*Clequ1_tr01eEex[k] + (40.*g1_2 + 24.*g2_2)*Clequ3_tr01ex[k] + 7./3.*g2_2*Clq3_tr011_rU[k] + 77./27.*g1_2*Cqd1_tr231_rU[k] - 56./27.*g3_2*Cqd8_tr231_rU[k] + (-11./81.*g1_2 + 1./3.*g2_2 - 32./27.*g3_2)*Cqq1_tr121_rU[k] - 154./27.*g1_2*Cqq1_tr231_rU[k] - 9.*Cqq3_tr12Dd_rU[k] + 7./27.*g1_2*Cqu1_tr011_pUx[k] + 7./2.*Cqu1_tr12DdU[k] + (25./18.*g1_2 + 3./2.*g2_2 + 32./3.*g3_2 - 6.*tr_uU)*Cqu1_tr12U[k] - 12.*Cqu1_tr12UuU[k] - 112./27.*g3_2*Cqu8_tr011_pUx[k] + 14./3.*Cqu8_tr12DdU[k] + (50./27.*g1_2 + 2.*g2_2 + 560./9.*g3_2 - 8.*tr_uU)*Cqu8_tr12U[k] - 16.*Cqu8_tr12UuU[k] + 3./2.*Cquqd1_tr01ux_rdU[k] + (7./24.*g1_2 + 3./8.*g2_2 - 12.*g3_2 + 3./2.*tr_uU)*Cquqd1_tr03dx_T[k] + 1./4.*Cquqd1_tr03dx_T_pDdx[k] + 9./4.*Cquqd1_tr03dDdx_T[k] - 5./4.*Cquqd1_tr03dUux_T[k] + 1./4.*Cquqd1_tr12u_rdU[k] + (11./12.*g1_2 - 9./4.*g2_2 - 40.*g3_2 + 9.*tr_uU)*Cquqd1_tr23dx[k] + 27./2.*Cquqd1_tr23dDdx[k] - 9./2.*Cquqd1_tr23dUux[k] + (7./18.*g1_2 + 1./2.*g2_2 - 22.*g3_2 + 2.*tr_uU)*Cquqd8_tr03dx_T[k] + 3.*Cquqd8_tr03dDdx_T[k] - 5./3.*Cquqd8_tr03dUux_T[k] + 1./3.*Cquqd8_tr12u_rdU[k] + 3./2.*Cud1_tr03dUx_T_pDx[k] - 7./27.*g1_2*Cud1_tr231_pUx[k] + 2.*Cud8_tr03dUx_T_pDx[k] + (4./81.*g1_2 - 32./27.*g3_2)*Cuu_tr121_pUx[k])
    slot<1>(a, CHud_c_T_pDx, uU);
    SETM(m, 1./2.*dU[k])
    slot<1>(a, Cledq_c_tr01E_T, m);
    { Mat x;
      SETM(x, (-319./108.*g1_2 + 15./4.*g2_2 + 16./3.*g3_2)*CHq1[k] + 2.*CHq1_pUux[k] + (11./12.*g1_2 + 71./12.*g2_2 - 16.*g3_2)*CHq3[k] + 16./3.*g3*CdG_c_T_pDx[k] + 77./27.*g1_2*Clq1_tr011[k] - 1./2.*Cqd1_tr03dx_T_pDx[k] - 2./3.*Cqd8_tr03dx_T_pDx[k] + 77./27.*g1_2*Cqe_tr231[k] + 3.*Cqq1_tr12Dd[k] - 12.*Cqq1_tr23Uux[k] + (-11./27.*g1_2 - 1./3.*g2_2 - 32./9.*g3_2)*Cqq3_tr121[k] + 14.*g2_2*Cqq3_tr231[k] - 36.*Cqq3_tr23Uux[k] - 154./27.*g1_2*Cqu1_tr231[k] - 12.*Cqu1_tr23uUx[k] - 56./27.*g3_2*Cqu8_tr231[k] - Cquqd1_c_tr12Ux_T_pDx[k])
      { Mat y;
        SETM(y, 26./3.*g1*CdB_c_T[k] - 6.*g2*CdW_c_T[k] - 3.*Cquqd1_c_tr01U_T[k] - 4./3.*Cquqd8_c_tr12Ux_T[k])
        slotT<0>(x, y, D); }
      slot<1>(a, x, U); }
    { Mat x;
      SETM(x, -CHq1_rU[k] - 3.*CHq3_rU[k] + 2./3.*g1*CuB[k] + 12.*g2*CuW[k] + 3./2.*Cquqd1_tr23dx[k] + 1./3.*Cquqd8_tr03dx_T[k])
      slotT<0>(a, x, Dd); }
    { Mat x;
      SETM(x, -7./27.*g1_2*Ceu_tr011[k] - 7./27.*g1_2*Clu_tr011[k] - 12.*Cqu1_tr01Uux[k] - 56./27.*g3_2*Cud8_tr231[k] + 28./27.*g1_2*Cuu_tr231[k] - 12.*Cuu_tr23uUx[k])
      slotT<0>(a, x, U); }
    outer(b, E, a);
    SETM(a, 3.*CHe_pEx[k] - 3.*CHl1_rE[k] - 3.*CHl3_rE[k] + 6.*CeH[k])
    addz(a, 3./2.*CHD - 3.*CHbox, 0., E);
    outer(b, a, UuU);
    SETM(a, 3.*CHe_pEeEx[k] + (121./36.*g1_2 - 15./4.*g2_2)*CHl1_rE[k] - 6.*CHl1_rEeE[k] + (-3./4.*g1_2 + 71./12.*g2_2)*CHl3_rE[k] + (-14.*g1*g2_2 - 3.*g1*tr_dD - 9.*g1*tr_eE - 136./3.*g1_3)*CeB[k] - 3./2.*g1*CeB_reE[k] - 3.*g1*CeB_pEex[k] - 6.*lambda*CeH[k] + (66.*g1_2*g2 + 27.*g2*tr_dD + 9.*g2*tr_eE + 9.*g2_3)*CeW[k] + 3./2.*g2*CeW_reE[k] + 14./9.*g1_2*Ceu_tr231_pEx[k] - 35./9.*g1_2*Cld_tr231_rE[k] - 7./9.*g1_2*Cle_tr011_pEx[k] + (9./2.*g1_2 + 3./2.*g2_2 - 2.*tr_eE)*Cle_tr12E[k] - 12.*Cle_tr12EeE[k] + (19./6.*g1_2 + 9./2.*g2_2 - 40.*g3_2 + 3.*tr_eE)*Cledq_tr23Dx[k] + 27./2.*Cledq_tr23DdDx[k] - 3./2.*Cledq_tr23UuDx[k] + (49./12.*g1_2 + 9./4.*g2_2 + 40.*g3_2 - 3.*tr_eE)*Clequ1_tr23ux[k] + 3./2.*Clequ1_tr23uDdx[k] - 27./2.*Clequ1_tr23uUux[k] + (120.*g1_2 + 72.*g2_2)*Clequ3_tr23ux[k] + 7.*g2_2*Clq3_tr231_rE[k])
    { Mat x;
      SETM(x, (197./36.*g1_2 - 3./4.*g2_2)*CHe[k] + CHe_reE[k] - 7./9.*g1_2*Ced_tr231[k] - 9.*Ced_tr23dDx[k] - 16./9.*g1_2*Cee_tr231[k] - 4.*Cee_tr23eEx[k] - 4.*Cle_tr01Eex[k] + 7./9.*g1_2*Cqe_tr011[k] - 9.*Cqe_tr01Ddx[k])
      slotT<0>(a, x, E); }
    { Mat x;
      SETM(x, -2.*CHl1_pEex[k] - 9.*Cld_tr23dDx[k] - 35./9.*g1_2*Cle_tr231[k] - 4.*Cle_tr23eEx[k] + (-5./9.*g1_2 + 1./3.*g2_2)*Cll_tr121[k] - 70./9.*g1_2*Cll_tr231[k] - 4.*Cll_tr23Eex[k] + 35./9.*g1_2*Clq1_tr231[k] - 9.*Clq1_tr23Ddx[k] - 27.*Clq3_tr23Ddx[k] + 70./9.*g1_2*Clu_tr231[k])
      slot<1>(a, x, E); }
    addz(a, -88.*g3_3*CG - 53./9.*g1_2*CHB + (-1./9.*g1_2 - 2.*lambda)*CHD - 32./3.*g3_2*CHG - 3.*g2_2*CHW + 7.*g1*g2*CHWB + (-1./9.*g1_2 - 1./3.*g2_2 + 8.*lambda)*CHbox + 21.*g2_3*CW - 4.*n_CHd_01dDx.r + 4./9.*g1_2*n_CHd_011.r - 4./3.*n_CHe_01eEx.r + 4./9.*g1_2*n_CHe_011.r + 4./3.*n_CHl1_01Eex.r + 4./9.*g1_2*n_CHl1_011.r + 4.*n_CHl3_01Eex.r - 4./3.*g2_2*n_CHl3_011.r + 4.*n_CHq1_01Ddx.r - 4.*n_CHq1_01Uux.r - 4./9.*g1_2*n_CHq1_011.r + 12.*n_CHq3_01Ddx.r + 12.*n_CHq3_01Uux.r - 4.*g2_2*n_CHq3_011.r + 4.*n_CHu_01uUx.r - 8./9.*g1_2*n_CHu_011.r - 4.*n_CHud_01dUx.r + g1*n_CdB_01dx.r - 16.*g3*n_CdG_01dx.r - 9.*g2*n_CdW_01dx.r + 3.*g1*n_CeB_01ex.r - 3.*g2*n_CeW_01ex.r + 2.*n_Cle_03ex_12E.r + 12.*n_Cqd1_03dx_12D.r + 16.*n_Cqd8_03dx_12D.r + 6.*n_Cqu1_03ux_12U.r + 8.*n_Cqu8_03ux_12U.r - 5.*g1*n_CuB_01ux.r - 16.*g3*n_CuG_01ux.r - 9.*g2*n_CuW_01ux.r - 4.*n_CHud_c_01uD.r - 26.*g1*n_CdB_c_01D.r - 16.*g3*n_CdG_c_01D.r + 18.*g2*n_CdW_c_01D.r - 6.*g1*n_CeB_c_01E.r + 6.*g2*n_CeW_c_01E.r + 3.*n_Cledq_c_01E_23d.r - 6.*n_Clequ1_c_01E_23U.r + 3./2.*n_Cquqd1_c_03D_12Ux.r + 9.*n_Cquqd1_c_01U_23D.r + 2.*n_Cquqd8_c_03D_12Ux.r + 10.*g1*n_CuB_c_01U.r - 16.*g3*n_CuG_c_01U.r + 18.*g2*n_CuW_c_01U.r, 24.*g3_3*CGtilde - 53./9.*g1_2*CHBtilde - 32./3.*g3_2*CHGtilde - 3.*g2_2*CHWtilde + 7.*g1*g2*CHWtildeB - 4.*n_CHd_01dDx.i + 4./9.*g1_2*n_CHd_011.i - 4./3.*n_CHe_01eEx.i + 4./9.*g1_2*n_CHe_011.i + 4./3.*n_CHl1_01Eex.i + 4./9.*g1_2*n_CHl1_011.i + 4.*n_CHl3_01Eex.i - 4./3.*g2_2*n_CHl3_011.i + 4.*n_CHq1_01Ddx.i - 4.*n_CHq1_01Uux.i - 4./9.*g1_2*n_CHq1_011.i + 12.*n_CHq3_01Ddx.i + 12.*n_CHq3_01Uux.i - 4.*g2_2*n_CHq3_011.i + 4.*n_CHu_01uUx.i - 8./9.*g1_2*n_CHu_011.i - 4.*n_CHud_01dUx.i + g1*n_CdB_01dx.i - 16.*g3*n_CdG_01dx.i - 9.*g2*n_CdW_01dx.i + 3.*g1*n_CeB_01ex.i - 3.*g2*n_CeW_01ex.i + 2.*n_Cle_03ex_12E.i + 12.*n_Cqd1_03dx_12D.i + 16.*n_Cqd8_03dx_12D.i + 6.*n_Cqu1_03ux_12U.i + 8.*n_Cqu8_03ux_12U.i - 5.*g1*n_CuB_01ux.i - 16.*g3*n_CuG_01ux.i - 9.*g2*n_CuW_01ux.i - 4.*n_CHud_c_01uD.i - 26.*g1*n_CdB_c_01D.i - 16.*g3*n_CdG_c_01D.i + 18.*g2*n_CdW_c_01D.i - 6.*g1*n_CeB_c_01E.i + 6.*g2*n_CeW_c_01E.i + 3.*n_Cledq_c_01E_23d.i - 6.*n_Clequ1_c_01E_23U.i + 3./2.*n_Cquqd1_c_03D_12Ux.i + 9.*n_Cquqd1_c_01U_23D.i + 2.*n_Cquqd8_c_03D_12Ux.i + 10.*g1*n_CuB_c_01U.i - 16.*g3*n_CuG_c_01U.i + 18.*g2*n_CuW_c_01U.i, E);
    addz(a, 3./2.*CHD - 3.*CHbox, 0., EeE);
    outer(b, a, U);
    SETM(a, -CHe_pEx[k] + CHl1_rE[k] - 3.*CHl3_rE[k] + g1*CeB[k] - 9.*g2*CeW[k])
    addz(a, -1./2.*CHD + CHbox, 0., E);
    outer(b, a, DdU);
    { Ten x;
      { Ten y;
        { Ten z;
          { Ten w;
            SETT(w, -3./2.*Clequ1_c[k] + 16.*Clequ3_c[k])
            setslot<0>(z, w, E); }
          setslot<2>(y, z, U); }
        setslotT<1>(x, y, E); }
      setslotT<3>(s, x, U); }
    permute<1, 0, 3, 2>(b, s);
    SETT(s, 2.*Cqe_rU_sEeEx[k])
    { Ten x;
      SETM(m, DdU[k] + (109./6.*g1_2 + 21./2.*g2_2 + 6.*tr_dD + 2.*tr_eE + 6.*tr_uU)*U[k] + UuU[k])
      setslot<1>(x, Cqe, m);
      { Ten y;
        SETT(y, Cqe_teE[k] + 3.*Cqe_pDdx[k] + 2.*Cqe_pUux[k])
        slot<1>(x, y, U); }
      slotT<2>(s, x, E); }
    permute<2, 3, 0, 1>(b, s);
    store(f, iClequ1, b);
}
void beta_Clequ3(double *f)
{
    const double CW = c.CW, CWtilde = c.CWtilde, g1 = c.g1, g1_2 = c.g1_2, g1_3 = c.g1_3, g1_4 = c.g1_4, g2 = c.g2, g2_2 = c.g2_2, g2_3 = c.g2_3, g2_4 = c.g2_4, g3 = c.g3, g3_2 = c.g3_2, g3_4 = c.g3_4, tr_dD = c.tr_dD, tr_eE = c.tr_eE, tr_uU = c.tr_uU, xdip = c.xdip;
    Mat a; Mat m;
    Ten b;
    Ten s;
    SETT(b, 1./4.*Ceu_pEeEx_sUx[k] + (-21./16.*g1_2*g2_2 - 5.*g1_2*g3_2 - 35./9.*g1_4 - 3.*g2_2*g3_2 + 113./48.*g2_4)*Clequ1[k] - 1./4.*g1_2*Clequ1_tuU[k] - 5./12.*g1_2*Clequ1_reE[k] - 5./12.*g1_2*Clequ1_pEex[k] + (323./24.*g1_2*g2_2 - 143./27.*g1_2*g3_2 - 39635./1296.*g1_4 + g2_2*g3_2 - 385./48.*g2_4 + 172./3.*g3_4)*Clequ3[k] + 1./8.*Clu_rEeE_sUx[k])
    SETM(m, 1./4.*DdU[k] + (-11./24.*g1_2 - 9./8.*g2_2 + 4.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*U[k] + 1./4.*UuU[k])
    slotT<2>(b, Ceu_pEx, m);
    SETM(m, (-57./16.*g1_2 + 33./16.*g2_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Ee[k] - 1./4.*EeEe[k])
    slotT<0>(b, Clequ3, m);
    SETM(m, (-3./8.*g1_2 + 51./8.*g2_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*eE[k] - 1./4.*eEeE[k])
    slot<1>(b, Clequ3, m);
    SETM(m, (311./144.*g1_2 + 33./16.*g2_2 - 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Dd[k] - 1./4.*DdDd[k] + (-181./144.*g1_2 + 33./16.*g2_2 - 16./3.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*Uu[k] - 1./4.*UuUu[k])
    slotT<2>(b, Clequ3, m);
    SETM(m, -1./4.*uDdU[k] + (89./72.*g1_2 + 51./8.*g2_2 - 32./3.*g3_2 - 9./2.*tr_dD - 3./2.*tr_eE - 9./2.*tr_uU)*uU[k] - 1./4.*uUuU[k])
    slot<3>(b, Clequ3, m);
    SETM(m, -9./8.*DdU[k] + (-3.*g1_2 + 9.*g2_2 - 12.*g3_2 - 9./4.*tr_dD - 3./4.*tr_eE - 9./4.*tr_uU)*U[k] - 3./8.*UuU[k])
    slot<3>(b, Clq3_rE, m);
    { Ten x;
      { Ten y;
        SETT(y, 1./8.*Ced_pEx[k] + 1./8.*Cld_rE[k])
        setslot<3>(x, y, dU); }
      slotT<2>(b, x, D); }
    { Ten x;
      SETT(x, 3./8.*Ceu_pEx_sUx[k] + 1./8.*Clequ1_reE[k] - 1./16.*Clequ1_pEex[k] - 3.*Clequ3_reE[k] + 3./8.*Clu_rE_sUx[k])
      slot<3>(b, x, uU); }
    { Ten x;
      SETT(x, 3./8.*Ceu_pEx_sUx[k] - 1./16.*Cledq_sDx_tU[k])
      slot<1>(b, x, eE); }
    { Ten x;
      SETT(x, -1./16.*Cledq_sDx_tU[k] - 2.*Clequ3_reE[k] + 3./4.*Clq1_rE_tU[k] + 3./4.*Clu_rE_sUx[k])
      slotT<0>(b, x, Ee); }
    { Ten x;
      SETT(x, 1./4.*g1_2*Clequ1[k] + 1./4.*Clequ1_reE[k] + 1./4.*Clequ1_pEex[k] - Clequ3_tuU[k] + Clequ3_reE[k] - Clequ3_pEex[k] - 1./4.*Clq1_rE_tU[k])
      slotT<2>(b, x, Dd); }
    { Ten x;
      SETT(x, -1./2.*g1_2*Clequ1[k] - 1./16.*Clequ1_reE[k] + 1./8.*Clequ1_pEex[k] - 2.*Clequ3_tuU[k] - 3.*Clequ3_pEex[k] + 3./4.*Clq1_rE_tU[k])
      slotT<2>(b, x, Uu); }
    { Ten x;
      SETM(m, 3./8.*DdU[k] + (g1_2 - 3.*g2_2 + 4.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*U[k] + 1./8.*UuU[k])
      setslot<3>(x, Clq1, m);
      SETM(m, 1./4.*DdU[k] + (23./12.*g1_2 + 4.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*U[k] + 1./4.*UuU[k])
      slotT<2>(x, Clu, m);
      slot<1>(b, x, E); }
    { Ten x;
      SETT(x, 1./8.*Clq1_rEeE[k] - 3./4.*Clq3_rE_sDdx[k] - 3./8.*Clq3_rEeE[k])
      slot<3>(b, x, U); }
    SETM(a, 1./8.*CHq1_rU[k] + 3./8.*CHq3_rU[k] + 1./8.*CHu_pUx[k] - 1./2.*CHud_c_T_pDx[k] + 2.*g1*CuB[k])
    outer(b, EeE, a);
    SETM(a, (-1./24.*g1_2 + 3./4.*g2_2)*CHq1_rU[k] + (-3./4.*g1_2 + 11./24.*g2_2)*CHq3_rU[k] - 31./24.*g1_2*CHu_pUx[k] - 1./2.*g1_2*CHud_c_T_pDx[k] + 9./8.*g1*CdB_rdU[k] + 9./8.*g2*CdW_rdU[k] + (-17./8.*g1*g2_2 + 9./4.*g1*tr_dD + 3./4.*g1*tr_eE + 9./4.*g1*tr_uU + 26./3.*g1_3)*CuB[k] + 3./8.*g1*CuB_ruU[k] + 3./4.*g1*CuB_pDdx[k] + 3./4.*g1*CuB_pUux[k] + (5./3.*g1_2*g3 + g2_2*g3)*CuG[k] + (33./8.*g1_2*g2 + 9./4.*g2*tr_dD + 3./4.*g2*tr_eE + 9./4.*g2*tr_uU - 113./12.*g2_3)*CuW[k] + 3./8.*g2*CuW_ruU[k] - 3./4.*g2*CuW_pDdx[k] + 1./12.*g1_2*Ceu_tr011_pUx[k] + (-5./16.*g1_2 - 3./16.*g2_2)*Clequ1_tr01ex[k] + (27./4.*g1_2 + 9./4.*g2_2)*Clequ3_tr01ex[k] - 1./12.*g2_2*Clq3_tr011_rU[k] + 1./12.*g1_2*Clu_tr011_pUx[k] - 1./6.*g1_2*Cqq1_tr231_rU[k] + (5./12.*g1_2 - 5./12.*g2_2)*Cqq3_tr121_rU[k] - 1./12.*g1_2*Cqu1_tr011_pUx[k] + (-5./8.*g1_2 - 3./8.*g2_2)*Cqu1_tr12U[k] + (-5./6.*g1_2 - 1./2.*g2_2)*Cqu8_tr12U[k] + (1./16.*g1_2 - 3./16.*g2_2)*Cquqd1_tr03dx_T[k] + (15./16.*g1_2 + 9./16.*g2_2)*Cquqd1_tr23dx[k] + (1./12.*g1_2 - 1./4.*g2_2)*Cquqd8_tr03dx_T[k] + 1./12.*g1_2*Cud1_tr231_pUx[k] + 5./9.*g1_2*Cuu_tr121_pUx[k] - 1./3.*g1_2*Cuu_tr231_pUx[k])
    { Mat x;
      SETM(x, 3./4.*g1*CdB_c_T_pDx[k] - 3./4.*g2*CdW_c_T_pDx[k] + 1./12.*g1_2*Clq1_tr011[k] + 1./12.*g1_2*Cqd1_tr231[k] + 1./12.*g1_2*Cqe_tr231[k] + (5./36.*g1_2 + 5./12.*g2_2)*Cqq1_tr121[k] - 1./2.*g2_2*Cqq3_tr231[k] - 1./6.*g1_2*Cqu1_tr231[k])
      slot<1>(a, x, U); }
    outer(b, E, a);
    SETM(a, -1./8.*CHe_pEx[k] - 1./8.*CHl1_rE[k] + 3./8.*CHl3_rE[k] - g1*CeB[k])
    outer(b, a, UuU);
    SETM(a, 215./216.*g1_2*CHe_pEx[k] + (-5./4.*g1_2 + 11./24.*g2_2)*CHl3_rE[k] + (9./8.*g1*g2_2 - 20./3.*g1*g3_2 - 5./4.*g1*tr_dD - 5./12.*g1*tr_eE - 5./4.*g1*tr_uU - 95./27.*g1_3)*CeB[k] - 5./24.*g1*CeB_reE[k] - 5./12.*g1*CeB_pEex[k] + (13./8.*g1_2*g2 + 12.*g2*g3_2 + 9./4.*g2*tr_dD + 3./4.*g2*tr_eE + 9./4.*g2*tr_uU - 113./12.*g2_3)*CeW[k] + 3./8.*g2*CeW_reE[k] - 5./108.*g1_2*Ced_tr231_pEx[k] + 5./54.*g1_2*Ceu_tr231_pEx[k] + (-5./8.*g1_2 - 3./8.*g2_2)*Cle_tr12E[k] + (15./16.*g1_2 + 9./16.*g2_2)*Cledq_tr23Dx[k] + (-15./16.*g1_2 - 9./16.*g2_2)*Clequ1_tr23ux[k] + (25./6.*g1_2*xdip + 25./4.*g1_2 + 9./2.*g2_2*xdip + 27./4.*g2_2)*Clequ3_tr23ux[k] + (25./108.*g1_2 + 5./12.*g2_2)*Cll_tr121_rE[k] - 1./4.*g2_2*Clq3_tr231_rE[k])
    { Mat x;
      SETM(x, (-55./216.*g1_2 - 3./4.*g2_2)*CHl1[k] - 5./108.*g1_2*Cld_tr231[k] - 5./108.*g1_2*Cle_tr231[k] - 5./54.*g1_2*Cll_tr231[k] + 5./108.*g1_2*Clq1_tr231[k] + 5./54.*g1_2*Clu_tr231[k])
      slot<1>(a, x, E); }
    { Mat x;
      SETM(x, 10./27.*g1_2*Cee_tr231[k] - 5./108.*g1_2*Cle_tr011[k] + 5./108.*g1_2*Cqe_tr011[k])
      slotT<0>(a, x, E); }
    addz(a, -15./8.*g2_3*CW, 19./8.*g2_3*CWtilde, E);
    outer(b, a, U);
    SETM(a, -5./8.*CHe_pEx[k] - 5./8.*CHl1_rE[k] + 15./8.*CHl3_rE[k] + 1./3.*g1*CeB[k])
    outer(b, a, DdU);
    { Ten x;
      { Ten y;
        SETM(m, -1./8.*dU[k])
        setslot<2>(y, Cledq_c, m);
        SETM(m, 9./2.*U[k])
        slotT<3>(y, Clequ3_c_sU, m);
        setslot<0>(x, y, E); }
      setslotT<1>(s, x, E); }
    permute<1, 0, 3, 2>(b, s);
    SETT(s, 1./4.*Cqe_rU_sEeEx[k])
    { Ten x;
      SETM(m, 3./8.*DdU[k] + (5./2.*g1_2 + 4.*g3_2 + 3./4.*tr_dD + 1./4.*tr_eE + 3./4.*tr_uU)*U[k] + 1./8.*UuU[k])
      setslot<1>(x, Cqe, m);
      { Ten y;
        SETT(y, 3./8.*Cqe_teE[k] - 1./4.*Cqe_pDdx[k] + 3./4.*Cqe_pUux[k])
        slot<1>(x, y, U); }
      slotT<2>(s, x, E); }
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
// y, f: arrays with the layout of RGESolver::func; f = two-loop beta functions without the factor 1/(16 pi^2)^2
// smeftInSM: dimension-6 terms in the beta functions of the SM parameters. Other options: see RGESolver::SetNDRParameters
void beta2(const double *y, double *f, double xi_rp, double s_dip, double pdfY, bool smeftInSM)
{
    Work &w = work(); w.setSM(y, s_dip * (xi_rp - 1.), pdfY); w.setC(y); w.betaSM(f); if (smeftInSM) w.betaSM_dim6(f); w.betaC(f);
}
// only the SM parameters (first 59 numbers), without dimension-6 terms
void beta2SM(const double *y, double *f, double pdfY) { Work &w = work(); w.setSM(y, 0., pdfY); w.betaSM(f); }

}
