"""usage: extract.py <root of the repository> <output folder>
Writes what is needed to compile the two versions of RGESolver::func alone, with any type of number in the place of double:
  class.h        constants and declarations of the class RGESolver
  members.cpp    the values of these constants, and the functions that read and write the coefficients
  generated.cpp  Solver/src/BetaFunction.cpp
  reference.cpp  tests/BetaFunctionReference.cpp
  includes.h     the system headers of both
The formulas are not changed. Only the operations of BetaFunction.cpp with vectors of two doubles are written for each component."""
import os
import re
import sys

ROOT, OUT = sys.argv[1:]


def read(name):
    with open(os.path.join(ROOT, name)) as f:
        return f.read()


def write(name, text):
    with open(os.path.join(OUT, name), 'w') as f:
        f.write(text)


# ---- the class
header = re.sub(r'/\*.*?\*/', '', read('Solver/src/RGESolver.h'), flags=re.S)
constants = re.findall(r'^\s*(static const (?:int|double) [^;]*;)', header, re.M)
accessors = re.findall(r'^\s*(static inline (?:void|double) WC\w+\([^;]*;)', header, re.M)
func = 'static int func(double logmu, const double y[], double f[], void* params);'
write('class.h', 'class RGESolver { public:\n' + '\n'.join(constants + accessors + [func]) + '\n};\n')

source = read('Solver/src/SettersAndGetters.cpp')
bodies = []
for match in re.finditer(r'inline (?:void|double) RGESolver::WC\w+\(', source):
    end = source.index('{', match.start()) + 1
    depth = 1
    while depth:
        depth += {'{': 1, '}': -1}.get(source[end], 0)
        end += 1
    bodies.append(source[match.start():end])
if len(bodies) != len(accessors):
    sys.exit('extract.py: %d functions WC... declared in RGESolver.h and %d found in SettersAndGetters.cpp' % (len(accessors), len(bodies)))
write('members.cpp', read('Solver/src/StaticMembers.cpp') + '\n' + '\n'.join(bodies) + '\n')

# ---- the two versions of func
COMPONENTS = '''struct Cx { double v[2]; };
inline Cx get(const double *p) { return Cx{{p[0], p[1]}}; }
inline void put(double *p, const Cx &a) { p[0] = a.v[0]; p[1] = a.v[1]; }
inline Cx both(double a) { return Cx{{a, a}}; }
inline Cx alt(double a) { return Cx{{-a, a}}; }
inline Cx swap(const Cx &a) { return Cx{{a.v[1], a.v[0]}}; }
inline Cx operator+(const Cx &a, const Cx &b) { return Cx{{a.v[0] + b.v[0], a.v[1] + b.v[1]}}; }
inline Cx operator*(const Cx &a, const Cx &b) { return Cx{{a.v[0] * b.v[0], a.v[1] * b.v[1]}}; }
inline void operator+=(Cx &a, const Cx &b) { a.v[0] += b.v[0]; a.v[1] += b.v[1]; }
'''
generated = read('Solver/src/BetaFunction.cpp')
start = generated.find('typedef double Cx __attribute__((vector_size(16)));')
end = generated.find('#endif\n', start)
if start < 0 or end < 0:
    sys.exit('extract.py: the vectors of two doubles (Cx) are not where expected in BetaFunction.cpp')
generated = generated[:start] + COMPONENTS + generated[end + len('#endif\n'):]
reference = read('tests/BetaFunctionReference.cpp')

INCLUDE = re.compile(r'^#include <.*>$', re.M)
write('includes.h', '\n'.join(INCLUDE.findall(generated + reference)) + '\n')
write('generated.cpp', INCLUDE.sub('', generated))
write('reference.cpp', INCLUDE.sub('', reference))
