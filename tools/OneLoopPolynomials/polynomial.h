// Polynomials with exact fractions as coefficients, in the 2558 parameters of RGESolver::func.
#ifndef POLYNOMIAL_H
#define POLYNOMIAL_H
#include <cstdint>
#include <vector>

[[noreturn]] void stop(const char* message);

// Exact fraction, always reduced and with a positive denominator. Stops if it does not fit.
struct Fraction {
    int64_t numerator, denominator;
    static Fraction reduced(__int128 n, __int128 d);
    // The constants of the code (4. / 3.) are rounded: this is the simplest fraction equal to x up to the rounding.
    static Fraction from(double x);
    Fraction operator+(Fraction b) const;
    Fraction operator*(Fraction b) const;
    bool operator==(Fraction b) const { return numerator == b.numerator && denominator == b.denominator; }
};

// Product of up to 10 parameters: their numbers plus one, in decreasing order, with 12 bits each. 0 = no parameters.
typedef unsigned __int128 Monomial;

struct Term {
    Monomial monomial;
    Fraction coefficient;
    bool operator==(const Term& b) const { return monomial == b.monomial && coefficient == b.coefficient; }
};

// It has the operations of double that func uses.
struct Polynomial {
    std::vector<Term> terms; // in increasing order of the monomials, without zeros: equal polynomials have equal terms

    Polynomial();
    Polynomial(double x);
    Polynomial(const Polynomial&);
    Polynomial(Polynomial&&);
    ~Polynomial();
    Polynomial& operator=(const Polynomial&);
    Polynomial& operator=(Polynomial&&);
    static Polynomial parameter(int i);

    Polynomial& operator+=(const Polynomial& b);
    Polynomial& operator-=(const Polynomial& b);
    Polynomial& operator*=(const Polynomial& b);
    Polynomial operator-() const;
    Polynomial operator+() const;
};
Polynomial operator+(const Polynomial& a, const Polynomial& b);
Polynomial operator-(const Polynomial& a, const Polynomial& b);
Polynomial operator*(const Polynomial& a, const Polynomial& b);
Polynomial operator/(const Polynomial& a, const Polynomial& b); // b must be a number

const int NX = 2558;
// The two versions of RGESolver::func (func.cpp), without the factor 1/(16 pi^2).
void generated(const Polynomial* y, Polynomial* f, bool SMEFTinSMbeta);
void reference(const Polynomial* y, Polynomial* f, bool SMEFTinSMbeta);
#endif
