# Beta functions: from the ancillary file to C++

These scripts write `Solver/src/BetaFunction.cpp` (one loop) and `Solver/src/BetaFunction2Loop_NDR.cpp` (two loops). From the root
of the repository:

```sh
tools/TwoLoop_NDR/regenerate.sh                               # downloads the ancillary file (9 MB) and compares
tools/TwoLoop_NDR/regenerate.sh SMEFT_Beta_Functions.m        # the same with a file already downloaded
tools/TwoLoop_NDR/regenerate.sh -w [SMEFT_Beta_Functions.m]   # writes the C++ files; "git diff" must show nothing
```

They need only Python 3 (standard library), and take about half a minute. `KEEP=<folder>` also keeps the
beta functions in the Warsaw basis: `warsaw.json.gz` for programs and `warsaw.txt.gz` for reading (`zless`).

`make_beta2loop.py` stops, with the names, if the beta function of an SM parameter or of a coefficient is missing in
`warsaw.json.gz` or in the formulas. One without terms in `warsaw.json.gz` is written as an explicit zero, and its name is printed (now there are none).

## Source

| | |
|---|---|
| Paper | L. Born, J. Fuentes-Martin, A. E. Thomsen, [arXiv:2601.19974v2](https://arxiv.org/abs/2601.19974v2) |
| File | <https://arxiv.org/src/2601.19974v2/anc/SMEFT_Beta_Functions.m>, 8751817 bytes |
| SHA-256 | `638d0aea8aff3d8e11bd15e67f41cc896ba647652e41da56f86fe1b8391581a5` (verified by `read_ancillary.py`, which stops with any other file) |

The file is not included here. The `.m` file is used, not the ancillary PDF, because they differ:

* CP-odd terms i mu^2 g^n C Y of the two-loop beta functions of the Yukawa matrices, PDF Eqs. (2.6), (2.8), (2.10).
  The `.cdf` file agrees with the `.m` one. The values of the PDF are in `CPODD` in `read_ancillary.py` and enter with
  the symbol `pdfY`, the third argument of `SetNDRParameters`: 0 (default) = `.m`, 1 = PDF.
* In 63 equations of the PDF some products of Yukawa matrices are not flavour covariant as printed (dagger on the wrong factor).
* Ten entries of the `.m` file (`CONJ` in `read_ancillary.py`) contain the beta function of the complex conjugate coupling.

Left out: the Weinberg operator and the theta terms, which `RGESolver` does not have.

## Steps

| Script | |
|---|---|
| `read_ancillary.py` | reads the `.m` file |
| `step1_mainz.py` | basis of the paper (Mainz), with the conventions of `RGESolver` |
| `step2_warsaw.py` | Warsaw basis, Appendix A of the paper |
| `store.py` | writes and reads `warsaw.json.gz`, `warsaw.txt.gz` |
| `make_beta2loop.py` | C++ formulas, two loops or, with `--loop 1`, one loop; `terms.py`, `reduction.py`, `shared_products.py` find the products used more than once, `tools.h.in` is the beginning of the C++ files |
| `algebra.py`, `names.py` | exact algebra with fractions; names and flavour symmetries |

d x / d ln(mu) = beta1/(16 pi^2) + beta2/(16 pi^2)^2, linear in the dimension-6 coefficients.

**One loop.** beta1 is read from the same file and translated in the same way. It is equal, up to rounding, to the formulas of
arXiv:1308.2627, 1310.4838 and 1312.2014 written by hand, with symbols for NC and the hypercharges, in `tests/BetaFunctionReference.cpp`
(the previous `BetaFunction.cpp`); `tests/OneLoopReference.cpp` compares the two versions with numbers, and `tools/OneLoopPolynomials` coefficient by coefficient. The choices of scheme and the open questions below are only about beta2. To change a formula, change the scripts and not the C++ files.

## Conventions

`RGESolver` uses those of arXiv:1308.2627, 1310.4838 and 1312.2014: D = d + i g A, eps_{0123} = +1,
-L contains H^+ d Y_d q + H~^+ u Y_u q + H^+ e Y_e l + h.c. and lambda (H^+H - v^2/2)^2, and mh2 = 2 lambda v^2.

**Step 1.** From the paper to `RGESolver`: A -> -A, eps -> -eps, Y -> Y^+, lambda -> 2 lambda, mu_H^2 -> mh2/2.
In the names of the `.m` file, these coefficients change sign (`SIGN`): cG, cW, cHBt, cHWt, cHGt, cHWtB and the eight dipoles.

**Step 2.** The relations of Appendix A, written with these conventions (`maps`):

* (A.5), gauge couplings in the operators: all the signs are plus. CG = g3^3 cG, CW = g2^3 cW, CHG = g3^2 cHG, CHW = g2^2 cHW,
  CHB = g1^2 cHB, CHWB = g1 g2/2 cHWB, the same for the duals, CqG = g3 cqG, CfW = g2/2 cfW, CfB = g1 cfB.
* (A.9): CHbox = cHD1/2, CH = cH + 2 lambda cHD1, CfH = cfH + Y_f^+ cHD1/2, lambda(Warsaw) = lambda(Mainz) + mh2 CHbox.
* SU(2) and SU(3) Fierz identities for the four-fermion operators, and Clequ1, Clequ3 from clequ, cluqe.
* (A.10), one-loop shift of the coefficients produced by the evanescent operators of the tensor operator (`delta`). It changes the
  two-loop beta functions as in Eq. (B.20): beta2 + (d delta/d g) beta1 - (d beta1/d c) delta. The beta functions of the couplings
  in the relations above are included in the same way.

**Sign choice in (A.10).** The dipole terms are proportional to xdip = s_dip (xi_rp - 1):

    CeW: + 3 g2 xdip Yu_ts Clequ3_prst        CeB: - 5 g1 xdip Yu_ts Clequ3_prst

`s_dip = +1` (default) is the sign opposite to the printed one, and `s_dip = -1` the printed one. Reason for the default: these terms are
linear in the gauge couplings, and they are printed with the signs of arXiv:2211.09144, where D = d - i g A. But (A.5) uses the
Warsaw operators with D = d + i g A (footnote 26). Both choices are the same for xi_rp = 1.

## Open questions for the authors

1. The sign of the dipole terms in (A.10).
2. Which CP-odd terms of the Yukawa beta functions are right, those of the `.m` file or those of the PDF.
3. The g1^2, g2^2 and Yukawa terms of (A.10), used for any value of xi_rp, come from arXiv:2211.09144. Only the g3^2 terms were
   checked here, with the known QCD anomalous dimensions.
4. Whether the matching of public tools such as Matchete is in this scheme.
5. The running of the dipoles into the CP-odd X^2 H^2 operators. For g1 = Ye = 0 the relabelling H -> H~, uR -> -dR, dR -> uR is a
   symmetry, and all the beta functions of the quark sector satisfy it except those of CHGtilde and CHWtilde at two loops, in three terms:

   | Beta function in the `.m` file | Term | q = u | q = d |
   |---|---|---|---|
   | `cHGt` | i gL^2 Tr(Yq cqW^+) + h.c. | 21/4 | 3 |
   | `cHWt` | i gL^2 Tr(Yq cqW^+) + h.c. | -87/16 | -21/2 |
   | `cHWt` | i gs^2 Tr(Yq cqG^+) + h.c. | 41/3 | 5/3 |

   Section 3.2.5 of the paper says that the reading point of these diagrams could not be verified. The published values are kept.
