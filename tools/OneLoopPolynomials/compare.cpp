// Compares the two versions of RGESolver::func as polynomials. Compiled and run by compare.sh, which explains it.
#include "polynomial.h"
#include <algorithm>
#include <cstdio>
#include <pthread.h>
#include <string>

namespace {
#include "class.h"
#include "members.cpp"

// Names of the parameters and of their beta functions, in the order of RGESolver::x.
std::vector<std::string> parameterNames()
{
    std::vector<std::string> names;
    // Calls add(name) for each word of the list.
    auto each = [](const std::string& list, auto add) {
        for (size_t i = 0, j; i < list.size(); i = j + 1) {
            j = std::min(list.find(' ', i), list.size());
            add(list.substr(i, j - i));
        }
    };
    auto numbers = [&](const char* list) { each(list, [&](const std::string& name) { names.push_back(name); }); };
    // All the components: n = 2 or 4 flavour indices.
    auto general = [&](const char* list, int n) {
        each(list, [&](const std::string& name) {
            for (const char* part : {"Re ", "Im "})
                for (int k = 0; k < (n == 2 ? 9 : 81); ++k) {
                    std::string indices;
                    for (int i = 0, rest = k; i < n; ++i, rest /= 3) indices.insert(0, std::to_string(rest % 3 + 1));
                    names.push_back(part + name + "_" + indices);
                }
        });
    };
    // Independent components of the coefficients with symmetries, from the tables of RGESolver.
    auto independent = [&](const char* list, const int* real, int nReal, const int* imaginary, int nImaginary, int n) {
        each(list, [&](const std::string& name) {
            for (int part = 0; part < 2; ++part)
                for (int k = 0; k < (part ? nImaginary : nReal); ++k) {
                    std::string indices;
                    for (int i = 0; i < n; ++i) indices += std::to_string((part ? imaginary : real)[n * k + i] + 1);
                    names.push_back((part ? "Im " : "Re ") + name + "_" + indices);
                }
        });
    };
    typedef RGESolver R;
    auto class2 = [&](const char* list) { independent(list, R::WC2R_indices[0], R::DWC2R, R::WC2I_indices[0], R::DWC2I, 2); };
    auto class6 = [&](const char* list) { independent(list, R::WC6R_indices[0], R::DWC6R, R::WC6I_indices[0], R::DWC6I, 4); };
    auto class7 = [&](const char* list) { independent(list, R::WC7R_indices[0], R::DWC7R, R::WC7I_indices[0], R::DWC7I, 4); };
    auto class8 = [&](const char* list) { independent(list, R::WC8R_indices[0], R::DWC8R, R::WC8I_indices[0], R::DWC8I, 4); };

    numbers("g2 g1 g3 lambda mh2");
    general("Yu Yd Ye", 2);
    numbers("CG CGtilde CW CWtilde CH CHbox CHD CHG CHB CHW CHWB CHGtilde CHBtilde CHWtilde CHWtildeB");
    general("CuH CdH CeH CeW CeB CuG CuW CuB CdG CdW CdB", 2);
    class2("CHl1 CHl3 CHe CHq1 CHq3 CHu CHd");
    general("CHud", 2);
    class6("Cll Cqq1 Cqq3");
    class7("Clq1 Clq3");
    class8("Cee");
    class6("Cuu Cdd");
    class7("Ceu Ced Cud1 Cud8 Cle Clu Cld Cqe Cqu1 Cqu8 Cqd1 Cqd8");
    general("Cledq Cquqd1 Cquqd8 Clequ1 Clequ3", 4);
    if (names.size() != NX) stop("the number of names is not the number of parameters");
    return names;
}

void print(const Polynomial& p, size_t most, const std::vector<std::string>& names)
{
    for (size_t k = 0; k < p.terms.size() && k < most; ++k) {
        const Fraction c = p.terms[k].coefficient;
        std::printf("    %+lld", static_cast<long long>(c.numerator));
        if (c.denominator != 1) std::printf("/%lld", static_cast<long long>(c.denominator));
        for (Monomial m = p.terms[k].monomial; m; m >>= 12) std::printf(" * %s", names[static_cast<int>(m & 4095) - 1].c_str());
        std::printf("\n");
    }
    if (p.terms.size() > most) std::printf("    ... (%zu terms)\n", p.terms.size());
    if (p.terms.empty()) std::printf("    0\n");
}

// The four calculations: each version with SMEFTinSMbeta = false and true.
Polynomial y[NX], f[2][2][NX];
void* calculate(void* which)
{
    const int k = *static_cast<int*>(which);
    (k / 2 ? reference : generated)(y, f[k / 2][k % 2], k % 2);
    return nullptr;
}
}

int main(int argc, char** argv)
{
    const std::vector<std::string> names = parameterNames();
    int selected = -1;
    if (argc > 1) {
        for (int i = 0; i < NX; ++i)
            if (names[i] == argv[1]) selected = i;
        if (selected < 0) stop("there is no beta function with that name (examples: g3, Im Yu_12, Re Cqq1_1123)");
    }

    for (int i = 0; i < NX; ++i) y[i] = Polynomial::parameter(i);
    pthread_t threads[4];
    int which[4] = {0, 1, 2, 3};
    pthread_attr_t attributes;
    pthread_attr_init(&attributes);
    pthread_attr_setstacksize(&attributes, 64 << 20); // func has large local arrays, and threads have 0.5 MB in macOS
    for (int k = 0; k < 4; ++k)
        if (pthread_create(&threads[k], &attributes, calculate, &which[k])) stop("a thread cannot be created");
    for (pthread_t& thread : threads) pthread_join(thread, nullptr);

    bool equal = true;
    for (int option = 0; option < 2; ++option) {
        const Polynomial *a = f[0][option], *b = f[1][option];
        const char* setting = option ? "true" : "false";
        int different = 0;
        size_t terms = 0;
        for (int i = 0; i < NX; ++i) {
            terms += b[i].terms.size();
            if (a[i].terms == b[i].terms) continue;
            if (++different > 10) continue;
            std::printf("SMEFTinSMbeta = %s, %s: different. Generated - reference:\n", setting, names[i].c_str());
            print(a[i] - b[i], 5, names);
        }
        std::printf("SMEFTinSMbeta = %s: %d of %d beta functions are equal (%zu terms)\n", setting, NX - different, NX, terms);
        equal = equal && !different;
    }
    if (selected >= 0)
        for (int version = 0; version < 2; ++version) {
            std::printf("%s, %s, SMEFTinSMbeta = true:\n", version ? "Reference" : "Generated", names[selected].c_str());
            print(f[version][1][selected], 1000, names);
        }
    return equal ? 0 : 1;
}
