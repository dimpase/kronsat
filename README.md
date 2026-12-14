# A counterexample to Newton polytope saturation for Kronecker products

Nicholas Coleman and Dima Pasechnik

[Read the paper](Kronecker_Saturation.pdf) · [LaTeX source](Kronecker_Saturation.tex) · [Bibliography](Kronecker_Saturation.bib)

The proof in Sections 2 and 3 uses two three-by-three permanents. It requires no computer calculation. The optional check in Appendix B uses symmetric-group characters to verify the missing midpoint and the entire exposed face independently of the array argument.

## Rebuild the paper

The PDF, source and bibliography are together at the top level. The figure is drawn in the source with TikZ. The document uses pdfLaTeX, biblatex with Biber, csquotes, Latin Modern, the AMS packages, mathtools, microtype, booktabs, geometry, fancyhdr and hyperref.

Run `make paper` from this directory, or use these commands.

```sh
pdflatex -halt-on-error Kronecker_Saturation.tex
biber Kronecker_Saturation
pdflatex -halt-on-error Kronecker_Saturation.tex
pdflatex -halt-on-error Kronecker_Saturation.tex
```

## Reproduce Appendix B

Run `make check` from the top level on a machine with GAP and HAP. Alternatively, run the following commands in a terminal from this directory.

```sh
cd verification
gap -q -A -T -x 2048 run-hap.g < /dev/null > result.txt
diff -u expected.txt result.txt
```

The parallel version uses HAP's `ParallelList` with six GAP child processes. Each child reads `check_S72.g`. The executable `gap` must be on the search path. Adjust the last line of `run-hap.g` to change the worker count. The same arithmetic runs in one process with `make serial` and requires only GAP.

A successful comparison prints no differences. The [expected output](verification/expected.txt) records 5,392,783 cycle types. Both the monomial coefficient and the Kronecker coefficient are 1 at the four vertices and 0 at (33,27,9,3). The midpoint monomial sum has 2,882,247 nonzero contributions that cancel exactly. The first nonzero term after specializing the four variables to 1, t, t³ and t⁴ is 4t⁶⁶.

## Other files

| Purpose | Files |
|---|---|
| Character calculation, caching, tests and timing notes | [Verification guide](verification/README.md) |
| Short checks of the exposed face using the paper's weights | [GAP](verification/face72.g) and [Julia with OSCAR](verification/check_face72_schur.jl) |
| Find the weights and verify the fractional array at the midpoint | [LP explanation](verification/S72_weights.md) and [Python script](verification/weights72.py) |
| Compute individual Kronecker coefficients on or near the face | [Python examples](verification/kronecker_near_face.py) |
| Earlier implementation for comparison | [C++ source](reference/check_S72.cpp) |

For the quick GAP calculation run `make face`. For the linear program run `make weights` with NumPy, SciPy and SymPy installed. The character calculation in Appendix B requires neither of these steps.

## Optional comparison with the earlier program

The GAP and HAP scripts do not call the C++ program. The following commands use GCC, OpenMP and GMP with its C++ interface. Run them from the top level.

```sh
g++ -O3 -std=c++17 -fopenmp reference/check_S72.cpp -lgmpxx -lgmp -o check_S72
OMP_NUM_THREADS=6 ./check_S72 > reference-result.txt
diff -u verification/expected.txt reference-result.txt
```
