#include "polynomial.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

void stop(const char* message)
{
    std::fprintf(stderr, "stop: %s\n", message);
    std::exit(2);
}

// ---- fractions
Fraction Fraction::reduced(__int128 n, __int128 d)
{
    if (d < 0) {
        n = -n;
        d = -d;
    }
    __int128 a = n < 0 ? -n : n, b = d;
    while (b) {
        const __int128 rest = a % b;
        a = b;
        b = rest;
    }
    if (a > 1) {
        n /= a;
        d /= a;
    }
    if (n > INT64_MAX || n < -INT64_MAX || d > INT64_MAX) stop("a fraction does not fit in 64 bits");
    return Fraction{static_cast<int64_t>(n), static_cast<int64_t>(d)};
}

Fraction Fraction::from(double x)
{
    // Continued fraction of x, until the difference is below the rounding.
    long double rest = x - std::floor(x);
    int64_t n0 = 1, d0 = 0, n = static_cast<int64_t>(std::floor(x)), d = 1;
    while (std::fabs(x - static_cast<double>(n) / static_cast<double>(d)) > 1.e-14 * std::max(1., std::fabs(x))) {
        rest = 1 / rest;
        const int64_t a = static_cast<int64_t>(rest);
        rest -= a;
        const int64_t n1 = a * n + n0, d1 = a * d + d0;
        n0 = n;
        d0 = d;
        n = n1;
        d = d1;
        if (d > 100000000) stop("a constant of the formulas is not a fraction");
    }
    return reduced(n, d);
}

Fraction Fraction::operator+(Fraction b) const
{
    return reduced(static_cast<__int128>(numerator) * b.denominator + static_cast<__int128>(b.numerator) * denominator,
                   static_cast<__int128>(denominator) * b.denominator);
}

Fraction Fraction::operator*(Fraction b) const
{
    return reduced(static_cast<__int128>(numerator) * b.numerator, static_cast<__int128>(denominator) * b.denominator);
}

// ---- monomials
static Monomial product(Monomial a, Monomial b)
{
    if (!a) return b;
    if (!b) return a;
    int parameters[24], n = 0;
    for (; a; a >>= 12) parameters[n++] = static_cast<int>(a & 4095);
    for (; b; b >>= 12) parameters[n++] = static_cast<int>(b & 4095);
    if (n > 10) stop("a product has more than 10 parameters");
    std::sort(parameters, parameters + n);
    Monomial m = 0;
    while (n) m = m << 12 | static_cast<unsigned>(parameters[--n]);
    return m;
}

// ---- polynomials
Polynomial::Polynomial() {}
Polynomial::Polynomial(const Polynomial&) = default;
Polynomial::Polynomial(Polynomial&&) = default;
Polynomial::~Polynomial() {}
Polynomial& Polynomial::operator=(const Polynomial&) = default;
Polynomial& Polynomial::operator=(Polynomial&&) = default;

Polynomial::Polynomial(double x)
{
    if (x != 0.) terms.push_back(Term{0, Fraction::from(x)});
}

Polynomial Polynomial::parameter(int i)
{
    Polynomial p;
    p.terms.push_back(Term{static_cast<Monomial>(i + 1), Fraction{1, 1}});
    return p;
}

Polynomial& Polynomial::operator+=(const Polynomial& b)
{
    if (b.terms.empty()) return *this;
    std::vector<Term> sum;
    sum.reserve(terms.size() + b.terms.size());
    auto p = terms.begin();
    auto q = b.terms.begin();
    while (p != terms.end() && q != b.terms.end()) {
        if (p->monomial < q->monomial) sum.push_back(*p++);
        else if (q->monomial < p->monomial) sum.push_back(*q++);
        else {
            const Fraction c = p->coefficient + q->coefficient;
            if (c.numerator) sum.push_back(Term{p->monomial, c});
            ++p;
            ++q;
        }
    }
    sum.insert(sum.end(), p, terms.end());
    sum.insert(sum.end(), q, b.terms.end());
    terms.swap(sum);
    return *this;
}

Polynomial operator*(const Polynomial& a, const Polynomial& b)
{
    std::vector<Term> all;
    all.reserve(a.terms.size() * b.terms.size());
    for (const Term& p : a.terms)
        for (const Term& q : b.terms) all.push_back(Term{product(p.monomial, q.monomial), p.coefficient * q.coefficient});
    std::sort(all.begin(), all.end(), [](const Term& p, const Term& q) { return p.monomial < q.monomial; });
    Polynomial result;
    for (size_t i = 0; i < all.size();) {
        Term sum = all[i++];
        for (; i < all.size() && all[i].monomial == sum.monomial; ++i) sum.coefficient = sum.coefficient + all[i].coefficient;
        if (sum.coefficient.numerator) result.terms.push_back(sum);
    }
    return result;
}

Polynomial operator/(const Polynomial& a, const Polynomial& b)
{
    if (b.terms.size() != 1 || b.terms[0].monomial) stop("division by something that is not a number");
    const Fraction c = b.terms[0].coefficient;
    Polynomial inverse;
    inverse.terms.push_back(Term{0, Fraction::reduced(c.denominator, c.numerator)});
    return a * inverse;
}

Polynomial Polynomial::operator-() const
{
    Polynomial p = *this;
    for (Term& t : p.terms) t.coefficient.numerator = -t.coefficient.numerator;
    return p;
}

Polynomial Polynomial::operator+() const { return *this; }
Polynomial& Polynomial::operator-=(const Polynomial& b) { return *this += -b; }
Polynomial& Polynomial::operator*=(const Polynomial& b) { return *this = *this * b; }
Polynomial operator+(const Polynomial& a, const Polynomial& b) { return Polynomial(a) += b; }
Polynomial operator-(const Polynomial& a, const Polynomial& b) { return Polynomial(a) -= b; }
