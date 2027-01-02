
# `RGESolver`

A `C++` library to perform renormalization group evolution of SMEFT coefficients numerically. A faster, approximate solution that neglects the scale dependence of the anomalous dimension matrix is also available.
  The general flavour case at dimension-six level is considered. Operators that violate lepton and/or baryon number conservation are not considered.  
   The documentation for this library can be found [here](https://silvest.github.io/RGESolver/annotated.html).   
`RGESolver` is a free software under the copyright of the GNU General Public License.   
If you use `RGESolver` please cite [https://arxiv.org/abs/2210.06838](https://arxiv.org/abs/2210.06838).

## Dependencies

* `GSL` : The GNU Scientific Library (GSL) is a `C` library for numerical computations. More details can be found
in the [`GSL` website](https://www.gnu.org/software/gsl/).
* [Boost](https://www.boost.org/) headers and the Boost.Serialization library for reading and writing evolution matrices.
* `C++11` : A compiler that supports at least `C++11` standard is required.
## Installation
The installation of `RGESolver` requires the availability of `CMake` in the system (version `3.1` or greater). A description of `CMake` and the instructions for its installation can be found in the [`CMake`website](https://cmake.org/).
Clone the repository with 
```
git clone https://github.com/silvest/RGESolver --recursive
```
The installation can be performed writhing the following lines in a terminal session (in the `RGESolver` directory):
```
mkdir build && cd build
cmake .. <options>
cmake --build .
cmake --install .
```
Note that depending on the setting of installation prefix (see below) the user might need root privileges to be able to install `RGESolver` (thus `cmake --install . `should be replaced with `sudo cmake --install . `)

### Command line options for the installation

* `-DLOCAL_INSTALL:BOOL=<ON or OFF>` : to install `RGESolver` in the directory `build/install` (default: `OFF`).
* `-DCMAKE_INSTALL_PREFIX:PATH=<RGESolver installation directory>` : the directory in which `RGESolver`	will be installed (default: `/usr/local`). This variable cannot be modified when `-DLOCAL INSTALL ALL=ON` is set.
* `-DDEBUG_MODE:BOOL=<ON or OFF>` : to enable the debug mode (default: `OFF`).
* `-DBOOST_INCLUDE_DIR:PATH=<include path>/boost/` : `CMake`checks for `BOOST` headers availability in the system and fails if they are not installed. Thus, if  `BOOST` is not installed 	in the predefined search path, the user can specify where it is with this option. The path must end with the `boost/`directory which contains the headers.
* `-DGSL_CONFIG_DIR:PATH=<gsl-config directory>` :  `RGESolver` uses `gsl-config` to get the `GSL` parameters. If this is not in the predefined search path, the user can specify it with this option.

## Usage

The `rgesolver-config` script is available in the `<CMAKE_INSTALL_PREFIX>/bin` directory (default: `/usr/local`), which can be invoked with the following options:
* `--cflags`: to obtain the include path needed for compilation against `RGESolver`.
* `--libs`:  to obtain the flags needed for linking against `RGESolver`.

If the path `<CMAKE_INSTALL_PREFIX>/bin` is not in the predefined search path, the compilation will (most likely) fail. if the user wants to use the compilation command above, it is suggested to add `<CMAKE_INSTALL_PREFIX>/bin` to the `$PATH` variable. 
Alternatively, the script can be invoked from a terminal session in `<CMAKE_INSTALL_PREFIX>/bin` to visualize the paths to the library and to the headers.

After the installation, the example program `ExampleEvolution.cpp` (available in the `Examples` directory) can be compiled with the command 
 ```
 g++ -o app ExampleEvolution.cpp `rgesolver-config --cflags` `rgesolver-config --libs`
 ```

### CKM defaults

The default inputs are `s12 = 0.225`, `s13 = 0.003675`, `s23 = 0.042` and
`delta = 1.167625` radians. The first three inputs are sines of mixing angles.
Earlier versions interchanged `s13` and `s23`. The overload of
`GenerateSMInitialConditions` that accepts explicit CKM inputs still takes them
in the order `s12, s13, s23, delta`.

### Two-loop running
By default the running is done with the one-loop beta functions. `SetLoopOrder(2)`, called before `GenerateSMInitialConditions` and before the evolution, adds the two-loop beta functions of [arXiv:2601.19974](https://arxiv.org/abs/2601.19974), translated to the Warsaw basis and to the conventions of `RGESolver`. All the evolution methods can be used, and `Reset` keeps the option. The two-loop terms depend on the renormalization scheme, chosen with `SetTwoLoopScheme`: for now only `"NDR"` (default), naive dimensional regularization with the prescription of that reference for the evanescent operators; any other name throws `std::invalid_argument`. `SetNDRParameters` sets its reading point parameter `xi_rp` (1 by default).

The class `RGESolverOrders` (header `RGESolverOrders.h`) returns the orders separately, with resummed logarithms: `GetCoefficient(n, name, ...)` with `n = 0` (tree level), `1` (one-loop running), `2` (two-loop running), `3` (one-loop matching, optional input given with `SetCoefficientOneLoop`) and `-1` (their sum). See `Examples/ExampleTwoLoop.cpp`. `SetCoefficient` keeps the one-loop matching and `SetCoefficientOneLoop` keeps the other orders, so that they can be called in any order, also between two evolutions. `SetCoefficientOneLoop` is only for dimension-6 coefficients: with any other parameter it throws `std::invalid_argument`.

The order 2 has two definitions, chosen when the object is created. Both are complete at next-to-leading logarithm, also with the one-loop matching.
- `RGESolverOrders O;` (simplified, default): the evolution with two loops minus the one with one loop. The orders 0 + 1 + 2 are the evolution of `RGESolver` with `SetLoopOrder(2)`, and `EvolveSMEFTOnly` uses the same stored matrices as `RGESolver`. The order 2 also contains terms beyond next-to-leading logarithm, those with more than one insertion of the two-loop beta functions.
- `RGESolverOrders O(false);` (strict): only the terms linear in the two-loop beta functions, obtained numerically. It takes one evolution, or one stored matrix, more. Use it for a strict expansion by orders: products truncated by orders, or checks of the scheme independence, which in the simplified one has a remainder of higher order.

The two-loop running gives a complete next-to-leading-logarithm result only together with the one-loop matching at the high scale and the one-loop corrections to the observables, in the same scheme.

#### Limitations of the two-loop terms

These points are open questions for the authors of the reference. The coefficients are the published ones.

* **CP-odd operators.** The running of the dipoles into `CHGtilde`, `CHWtilde`, `CHBtilde` and `CHWtildeB` contains traces with gamma5 whose reading point could not be verified (Section 3.2.5 of the reference). With `g1 = Ye = 0` the beta functions should not change under the exchange of up and down quarks (H -> H~, uR -> -dR, dR -> uR). All those of the quark sector satisfy this, at one and two loops, except `CHGtilde` and `CHWtilde` at two loops. The differences are in the terms g2 g3^2 Tr(CqW Yq) of `CHGtilde` and g2^3 Tr(CqW Yq), g2^2 g3 Tr(CqG Yq) of `CHWtilde` (q = u, d). This test does not cover the terms with `g1`. Use these terms with care.
* **CP-odd terms in the Yukawa couplings.** The ancillary files of the reference differ. The `.m` file is used; `SetNDRParameters(1., 1., 1.)` selects the terms of the PDF.
* **Reading point.** `s_dip = +1` (default) in `SetNDRParameters` selects the sign of the dipole terms of Eq. (A.10) opposite to the printed one, because of the covariant derivative D = d + i g A; `-1` selects the printed one. Without effect if `xi_rp = 1` (default).
* **Matching.** It has not been verified that the one-loop matching of public tools such as Matchete is in the same scheme (evanescent operators and reading point).

`tools/TwoLoop_NDR` has the scripts that write the one- and two-loop beta functions from the ancillary file of the reference, and describes the translation to the Warsaw basis.

### SMEFT evolution matrices

`EvolveSMEFTOnly` stores its matrices in the working directory. The first run for
each scale pair and basis (UP, DOWN or MFP) builds
`evolution_matrix_<muI>_<muF>_<basis>_v4.dat`. Earlier matrices can contain
the old one-loop terms or the interchanged CKM defaults, including files
with the `_v3` tag. The solver ignores these files and leaves them in place.
Use separate working directories and solver instances for different fixed SM
inputs because the cache key only includes the scales, basis and version.
With two loops the names end in `_v4_2L.dat`, also with the scheme and its
parameters if they are not the default ones.

### Regression tests

After installation, run these checks from the repository root with
`rgesolver-config` on your `PATH` and a C++17 compiler.

```sh
testdir=$(mktemp -d)
c++ -std=c++17 tests/OneLoopTerms.cpp $(rgesolver-config --cflags --libs) -o "$testdir/check-terms"
c++ -std=c++17 -O2 tests/OneLoopReference.cpp $(rgesolver-config --cflags --libs) -o "$testdir/check-reference"
c++ -std=c++17 tests/EvolutionCache.cpp $(rgesolver-config --cflags --libs) -o "$testdir/check-cache"
c++ -std=c++17 tests/TwoLoop.cpp $(rgesolver-config --cflags --libs) -o "$testdir/check-two-loops"
"$testdir/check-terms"
"$testdir/check-reference"
"$testdir/check-two-loops"
mkdir "$testdir/cache"
(cd "$testdir/cache" && ../check-cache)
```

`OneLoopTerms` checks the default CKM matrix at construction and after `Reset()`,
then isolates six one-loop contributions with complex inputs. `OneLoopReference` compares
the generated one-loop beta functions (`Solver/src/BetaFunction.cpp`) with the ones written by hand from
arXiv:1308.2627, 1310.4838 and 1312.2014, with symbols for the hypercharges and the number of colours
(`tests/BetaFunctionReference.cpp`, which is not part of the library). `EvolutionCache`
uses an empty directory to check versioning and basis changes with synthetic matrices.
`TwoLoop` compares two-loop terms with known results (gauge couplings, and the QCD
running of scalar and tensor currents, the terms of the reading point), and the evolution with
reference numbers; the one-loop ones are those of the version before the two-loop option.
It also checks `RGESolverOrders`: the two definitions of the two-loop order against the analytic
solution of the QCD running of a scalar current, and the one-loop matching with changes before and after an evolution.

`tools/TwoLoop_NDR/regenerate.sh` checks that the one- and two-loop beta functions are reproduced from the
ancillary file of the reference (Python 3, about half a minute).

`tools/OneLoopPolynomials/compare.sh` is an optional and stronger version of `OneLoopReference`, useful after a change in the
flavour contractions. It compares the generated and the handwritten one-loop beta functions as polynomials with exact
fractions in the 2558 parameters, coefficient by coefficient, with `SMEFTinSMbeta` = false and true. It needs Python 3 and a
C++17 compiler, not an installed `RGESolver`, and takes about 15 seconds:

```sh
tools/OneLoopPolynomials/compare.sh                 # all the beta functions
tools/OneLoopPolynomials/compare.sh "Re CuH_33"     # also prints the two versions of this one
```

## Uninstall

The user can uninstall the library typing in a terminal session in the `build` directory:
 ```
cmake --build . --target uninstall
 ```
Also in this case, depending on the setting of installation prefix, the user might need root privileges to be able to uninstall `RGESolver`.


