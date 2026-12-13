# Exact checks of the degree-72 Kronecker example

For the independent check in Appendix B, run **check_S72.g**. It enumerates the conjugacy classes of the symmetric group in degree 72. For a quick check of the exposed face, run **face72.g** or **check_face72_schur.jl**. These shorter scripts use the paper's weights and a Schur polynomial identity. All three scripts use exact arithmetic. Each can run on its own and requires no custom C++ code. The file `expected.txt` is the original C++ output, included only for comparison.

The input shapes are $\lambda=(17,15,13,11,9,7)$ and $\mu=(6^5,5^4,4^2,3^2,2^2,1^4)$. The conjugate partition is $\mu'=(19,15,13,11,9,5)$. Write $f(Y)$ for the specialization of $s_\lambda * s_\mu$ to four variables.

## Full character calculation in GAP

Use GAP 4.14.0 or a compatible release. The commands below run in the directory containing the scripts. Six separate GAP processes are used in the first command. Reduce the number on machines with limited memory.

```sh
sh run-gap.sh 6 > result.txt
diff -u expected.txt result.txt
```

The launcher finds `gap` on the path. For another executable, set the environment variable `GAP` to its path. The launcher writes worker outputs into a temporary subdirectory and removes it on exit. A successful comparison prints no differences. To use one process, including on systems without the shell launcher, run the following command or read the file in GAP.

```sh
gap -q -A -T -x 2048 check_S72.g < /dev/null
```

### What is computed

For a partition rho of 72, let z(rho) be the product of j^m times m! over the cycle lengths j with multiplicities m. Each class has size 72!/z(rho). The program computes two different sums, both weighted by the class size times the two irreducible characters indexed by lambda and mu. After summation it divides by 72!.

* Multiplying by the irreducible character indexed by gamma gives the Kronecker coefficient.
* Multiplying by the number of fixed ordered block decompositions of sizes gamma gives the monomial coefficient. Assign each cycle to a block in its entirety. Blocks of the same size still have distinct labels.

| Target | Monomial coefficient | Kronecker coefficient | Nonzero monomial summands |
|---|---:|---:|---:|
| (32,29,7,4) | 1 | 1 | 2,987,067 |
| (34,25,11,2) | 1 | 1 | 2,958,813 |
| **(33,27,9,3)** | **0** | **0** | **2,882,247** |
| (34,26,8,4) | 1 | 1 | 3,007,548 |
| (32,28,10,2) | 1 | 1 | 2,968,466 |

The third target is the midpoint of the first two. The positive and negative masses in the log are the integer sums before division by 72!. The two masses agree exactly at the midpoint.

The script visits all 5,392,783 cycle types and checks the total class size, both dimensions by the hook-length formula, the two row norms and their inner product. If the largest cycle exceeds 24, both character values vanish by the maximum hook lengths, and only the class count and size need to be recorded. The script enumerates partitions without retaining the full list. A full square table would contain 29,082,108,485,089 entries.

### GAP routines and caching

GAP can evaluate a single entry directly. The following calls work in GAP 4.14.0 without loading the Character Table Library package. The first uses GAP's generic symmetric-group table. The second is the underlying call in [GAP's source](https://github.com/gap-system/gap/blob/v4.14.0/lib/ctblsymm.gi#L305-L423). Write the cycle type in decreasing order.

```gap
lambda := [17,15,13,11,9,7];;
rho := [22,18,14,10,6,2];;
CharTableSymmetric.irreducibles[1][1](72, lambda, rho);   # -1
CharValueSymmetric(72, BetaSet(lambda), rho);             # -1
```

With CTblLib loaded, the [manual, Section 4.2](https://docs.gap-system.org/pkg/ctbllib/doc/chap4.html) also describes this operation using `CharacterTable("Symmetric")`. Generating the entire table for a fixed degree is a different operation.

A single entry may entail many repetitions. For example, this optional experiment in a fresh GAP 4.14.0 session counts 258,889 calls to `CharValueSymmetric` for the single cycle type $2^7 1^{58}$. The count includes the original call.

```gap
beta := BetaSet([17,15,13,11,9,7]);;
rho := Concatenation(ListWithIdenticalEntries(7,2), ListWithIdenticalEntries(58,1));;
ProfileFunctions([CharValueSymmetric]);
val := CharValueSymmetric(72, beta, rho);;
UnprofileFunctions([CharValueSymmetric]);
DisplayProfile();
```

There is a stronger reason to avoid a separate uncached call for every class. Consider just the class $2^{36}$. In GAP 4.14.0 the recursive entry routine removes one 2-cycle at a time and each terminal call contributes at most one in absolute value. An independent six-by-six determinant gives
$$
\chi^\lambda(2^{36})=36!\det\left(d(\lambda_i-i+j)\right)_{1\le i,j\le6}
=-3\,582\,765\,648\,482\,790\,369\,600,
$$
where $d(2k)=1/k!$ for $k\ge0$ and $d(m)=0$ otherwise. Indeed, take the coefficient of $X^{\lambda+\delta}$ in $\det(x_i^{6-j})(\sum_i x_i^2)^{36}$, with $\delta=(5,4,3,2,1,0)$. Expanding the determinant and applying the multinomial theorem gives the displayed expression. The magnitude alone forces at least this many terminal calls in the uncached recursion. Here is a quick way to verify the value in GAP.

```gap
lambda := [17,15,13,11,9,7];;
entry := function(k)
    if k < 0 or k mod 2 = 1 then return 0; fi;
    return 1/Factorial(k/2);
end;;
mat := List([1..6], i -> List([1..6], j -> entry(lambda[i]-i+j)));;
Print(Factorial(36) * DeterminantMat(mat),"\n");
```

The full script uses GAP's `BetaSet` and `CharValueSymmetric` for identity and transposition subproblems. For the remaining subproblems it implements and caches the signed transitions in the Murnaghan–Nakayama rule. Lower one beta number by the length of the cycle, reject negative entries or repetitions, and take the sign of the permutation that sorts the result. Each node remembers its value for the active suffix of the cycle type. This avoids recomputing a large number of identical smaller problems. No GAP globals are replaced.

For every retained class with at most two nontrivial cycles, the script cross-checks all seven irreducible character values directly against `CharValueSymmetric`. There are 300 such classes, giving 2,100 comparisons. In particular it evaluates the 19-row partition mu itself to check the sign used for its conjugate. Both coefficient columns are computed independently of the proof's weights, arrays and matchings.

### Checking the whole face

This additional test uses the linear functional of the paper, with no assumption on the answer. On each class, the power sums for f(1,t,t^3,t^4) contribute a factor (1+t^j)(1+t^(3j)) per cycle of length j. GAP evaluates at the single integer T = 2^145. This encodes every coefficient exactly. Indeed, a class product has nonnegative coefficients summing to at most 4^72, and character orthogonality with Cauchy–Schwarz bounds the sum of the absolute character products divided by z(rho) by 1. Hence each coefficient of f is nonnegative and at most 4^72 < T. There are no carries. The base-T digits of the final quotient give the coefficients in increasing degree.

The first nonzero digit is 4 in degree 66. This means the maximum weight is −144 − 2·66 = −276. The four known monomials already account for all four units. The digit list, padded to degree 288, must also be invariant under reversal by symmetry of f.

## Short check in GAP

```sh
gap -q -A -T -x 2048 face72.g < /dev/null
```

This method uses the exposing weights from the paper. It avoids the binary-array construction. The script calls `CharacterTable(SymmetricGroup(k))` and `Irr` only for k at most 12.

The coefficient of the Schur polynomial indexed by lambda in the X variables of s_mu(XY) is f(Y), where XY is the list of the 24 products x_i y_j. This is the standard identity for Schur polynomials on a product alphabet. One can obtain it by substituting p_j(XY) = p_j(X)p_j(Y) in the Frobenius character formula and extracting the Schur coefficient in X.

Assign weights A = (5,4,3,2,1,0) to X and w = (−2,−4,−8,−10) to Y. Sort these products by the sum of their two weights. Write $z_1,\ldots,z_{24}$ for the ordered products. In the quotient of alternants
$$
s_\mu(z) = \frac{\det(z_i^{\mu_j+24-j})}{\det(z_i^{24-j})},
$$
the rearrangement inequality shows that a permutation can attain largest weight in either determinant only if it permutes within sets of indices of equal weight. The leading denominator is nonzero since the products are distinct monomials. For a block of equal weights indexed by $a,\ldots,b$, the powers $z_i^{24-b}$ cancel from the two block determinants. Their quotient is the Schur polynomial indexed by the slice $(\mu_a,\ldots,\mu_b)$ in variables $z_a,\ldots,z_b$. The product over these blocks thus gives the entire leading part. The GAP script evaluates each small Schur polynomial from its ordinary character table by the Frobenius formula.

Since the X weights are strictly decreasing, the nonconstant terms of the normalized Vandermonde all lower the weight. It therefore suffices to extract the monomial X^lambda of the leading product. Normalized repeated derivatives at zero perform this extraction in GAP. The result is nonzero, so the upper bound is attained. The script checks the full four-term polynomial and the missing midpoint. For strictly decreasing Y weights, the highest-weight monomial of each Schur polynomial is unique and has coefficient one. Since the Schur expansion has nonnegative coefficients, the same five values hold in the Schur basis on this face, as in Remark 3.1.

## Short check in Julia with OSCAR

Run these commands in a fresh project directory containing the Julia script. Skip the first command if the project already includes Oscar.

```sh
julia --project=. -e 'using Pkg; Pkg.add("Oscar")'
julia --project=. check_face72_schur.jl
```

This variant extracts the coefficient of $s_\beta(V)$ in $s_{\lambda'}(VY)$ with $\beta=\mu'$. It gives the same f(Y) since conjugating two input partitions introduces two copies of the sign character, which cancel. Here the weights on V are B = (7,5,4,3,2,0). The script uses OSCAR's `schur_polynomial` for the factors and extracts a coefficient in a polynomial ring over the integers. It prints the largest weight and the four monomials, and asserts that the midpoint has coefficient zero.

## Timings and scope

On the same Linux host the C++ program took 41.884 seconds with six OpenMP threads. The full GAP 4.14.0 check in this archive took 182.545 seconds with six processes, including startup, the 2,100 direct comparisons, the independent hook-length check, and merging. This was 4.36 times the C++ wall time. The output matched the C++ log byte for byte.

The short GAP check took about two seconds including startup. The OSCAR check took 0.64 seconds after loading Oscar 1.9.0 in Julia 1.10.10. With compiled modules disabled and minimal compilation, loading Oscar itself took 379 seconds in this test. Timings depend on the machine, precompilation and cache state. The short checks establish the exposed face and the midpoint. They do not reproduce the individual class sums.
