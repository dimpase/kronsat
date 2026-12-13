# Unrestricted Kronecker positivity and the original signed return

## Theorems

For every triple of partitions $(\lambda,\mu,\nu)\vdash n$, there is a specified positive set of original degree-zero tables of cardinality $g(\lambda,\mu,\nu)$. The Gram, Schur and infinite-age constructions below return their signed lifts on the same original source. All original negative-parity cochain marks and all negative signed return coordinates remain addressable. The construction includes $g=0$.

There is a uniform polynomial-bit-time **public-coin interactive verifier** for whether one original table belongs to this set. It checks the actual Schur coefficients on the two masks. It can verify either outcome with error at most $2^{-k}$ at security parameter $k$. Its prover can use expanded-bank work. The deterministic single-label predicate required for an unrestricted `#P` rule remains open.

There is also an exact **deterministic** verifier for a compressed canonical signed history when supplied. It accepts at most one history per table, verifies polynomially in the written history size, and works for dense factored histories. The source Gram has a polynomial-width representation for every input. A fixed bit order can force large histories. Determinant factors supply a second compact format on the trivial-rail family, while unrestricted compact compilation remains open.

## 1. Original tables and all actual cochains

Use $s=\ell(\lambda)\ell(\mu)\ell(\nu)$ labeled variables $x_{ijk}$ and the original degree-$n$ space $V=\operatorname{Sym}^n(A\otimes B\otimes C)$. For $n=0$ use the one empty monomial. For a rail and $i<j$, $E_{ij}$ moves one unit from cell level $j$ to level $i$ on that rail, retaining the other two coordinates. The coefficient is the original source cell count. Write $F_{ij}=E_{ji}$. In the positive Fischer form the monomials are orthogonal with squared norms $\prod_{ijk}T_{ijk}!$ and $E_{ij}^*=F_{ij}$.

Let $\Lambda=(\lambda,\mu,\nu)$. A cochain coordinate $(T,I)$ has an original table and an ordered subset $I$ of original positive roots across the three rails. Its table has margin $\Lambda+W_I$, with $W_I=\sum_{\alpha\in I}\alpha$, so its total weight with the exterior dual labels is $\Lambda$. The degree is $|I|$. Write $\varepsilon_\alpha$ and $\iota_\alpha$ for wedge and contraction at the named root. The differential is
$$
d=\sum_\alpha E_\alpha\varepsilon_\alpha
   -\sum_{\text{rails}}\sum_{i<j<k}\varepsilon_{ij}\varepsilon_{jk}\iota_{ik}.
$$
Each term remembers the root, the occurrence moved or bracket split, and the wedge sign. The commutator of actual raises and the Jacobi identity give $d^2=0$. Take the wedge basis orthonormal and set $\Delta=dd^*+d^*d$.

On the table bank with marked subset $I$, the Laplacian is
$$
\Delta_I
=\sum_\alpha F_\alpha E_\alpha
+\sum_{(a,i,j)\in I}(\Lambda_{a,i}-\Lambda_{a,j}+j-i)
+\tfrac12\|W_I\|^2.
\tag{1}
$$
Here the first term acts on the table of weight $\Lambda+W_I$. For completeness, expand the anticommutator of the representation part of $d$ with its adjoint. It is $\sum F_\alpha E_\alpha+\sum_{\alpha,\beta}[E_\alpha,F_\beta]\varepsilon_\alpha\iota_\beta$. The bracket/representation cross terms cancel all off-diagonal commutators. On one triple $i<j<k$ they are the negative of the terms $[E_{jk},F_{ik}]=F_{ij}$ and $[E_{ij},F_{ik}]=-F_{jk}$ plus their adjoints. The diagonal commutators give $\langle\Lambda+W_I,W_I\rangle$.

The bracket-part anticommutator is diagonal. To check the cross terms, disjoint triples supercommute. For four ordered indices $i<j<k<l$ write (A,B,C,D) for the terms $\varepsilon_{ij}\varepsilon_{jk}\iota_{ik}$, $\varepsilon_{ij}\varepsilon_{jl}\iota_{il}$, $\varepsilon_{ik}\varepsilon_{kl}\iota_{il}$, $\varepsilon_{jk}\varepsilon_{kl}\iota_{jl}$. The two cancellations from $\{\iota,\varepsilon\}=\delta$ are $\{A,B^*\}+\{D,C^*\}=0$ and $\{A,D^*\}+\{B,C^*\}=0$, with their adjoints. The other pairs share a contraction or a wedge of the same kind and give zero. The diagonal contribution from a triple, for the three indicator bits $x=1_{ij\in I},y=1_{jk\in I},z=1_{ik\in I}$, is $z(1-x)(1-y)+(1-z)xy=z-zx-zy+xy$. Summing and using the root inner products gives $\langle\rho,W_I\rangle-\|W_I\|^2/2$, where $\rho_i-\rho_j=j-i$ on each rail. This yields (1).

Every root contribution to the scalar in (1) is at least one. The final square is nonnegative. Therefore $\Delta_I\succeq |I|I$ at positive degree. In degree zero the joint kernel is annihilated by all raising maps. Schur–Weyl duality on the three tensor powers and diagonal symmetric-group invariants identify its dimension as $g(\lambda,\mu,\nu)$. This proves exactness in every positive degree and identifies the entire degree-zero positive carrier.

For a size bound, the ordinary quadratic Casimir gives
$$
\sum F_\alpha E_\alpha
=\tfrac12\sum_a\left(\|\eta^{(a)}+\rho^{(a)}\|^2-
 \|\Lambda_a+W_{I,a}+\rho^{(a)}\|^2\right)
$$
on the constituent of highest weights $\eta^{(a)}$. This follows by writing the Casimir as the diagonal-square part plus the sum of $E_{ij}F_{ij}+F_{ij}E_{ij}$, and evaluating it on a highest vector. In (1) the $W_I$ terms cancel. Thus every eigenvalue is integral and between $0$ and $3n(n-1)$, since the content sum of a partition of $n$ lies between $\pm n(n-1)/2$. The exact unmasked leap is the polynomial
$$
P=\prod_{j=1}^{3n(n-1)} (I-\Delta/j),\qquad
h=d^*q(\Delta),\qquad
q(z)=\frac{1-\prod_{j=1}^{3n(n-1)}(1-z/j)}{z}.
$$
Use the polynomial interpretation of $q$, and an empty product at $n=0,1$. Then $dh+hd=I-P$. This prescription is an interval product in a signed operator, with a short description even when the degree is binary.

## 2. One canonical set of original survivors

Order the original degree-zero tables lexicographically in the stated rail order. In each cochain degree choose the lexicographically first independent columns $A_j$ of $d_j$ by ordered elimination. Let $B_j$ be the coordinate complement. In positive degree,
$$
C^j=\operatorname{im}d_{j-1}\oplus\operatorname{span}A_j.
$$
The equality follows from exactness and independence of the selected columns. Consequently
$$
M_j=\pi_{B_j}d_{j-1}\iota_{A_{j-1}}
$$
is a square invertible actual adjacent-degree minor. Choose its supported perfect matching by deterministic ordered augmenting paths. Existence follows from its nonzero determinant. These disjoint actual pairs cover every original label except $B_0$. Each edge carries its real differential coefficient. The positive diagonal label projection is the identity on $B_0$ and zero elsewhere.

The original lift of a free vector is
$$
H_0=\iota_{B_0}-\iota_{A_0}M_1^{-1}\pi_{B_1}d_0\iota_{B_0}.
$$
Every column is highest, has its stated free coordinate, and has zero on all other free coordinates. The signed inverse in positive degree is $h_j=\iota_{A_{j-1}}M_j^{-1}\pi_{B_j}$. Its image gives the actual complementary work and $dh+hd=I-H_0\pi_{B_0}$ with $H_0\pi_{B_0}$ only at degree zero. This gives exactly $g$ original table labels and their signed triangular basis. The separate odd inverse $F^+=(F^*F)^{-1}F^*$, $F=(d+d^*)|_{\rm odd}$, is defined because $F^*F=\Delta|_{\rm odd}\succ0$. It returns every original odd coordinate. Negative-parity marks remain present in this inverse and in the matching.

Equivalently, with $a_T=d_0e_T$, a table $T$ survives if $a_T$ lies in the span of the earlier columns. It suffices to use the stacked actual simple raises $A$. The kernels on every coordinate restriction agree, because every positive root is generated by simple raises. This equivalence uses the original joint map, including the mixing of distinct column histories at the same marked endpoint.

## 3. A genuine infinite return and both Schur masks

On each original cochain block put $B=(d,d^*)$. For a degree-zero mask append the literal coordinate projection $Q$, and use $B_Q=(d,d^*,Q)$ with absent channels omitted. Put $D=B_Q^*B_Q$, take $c=2(1+3n(n-1))$, and define
$$
R=(I+D/c)^{-1},\qquad X=2R-I=(I-D/c)(I+D/c)^{-1}.
$$
The solve for $Rx$ is the Schur solve with the actual incidence $B_Q$. For instance eliminating the receiver in
$q+B_Q^*y=x,\ B_Qq-cy=0$
gives $q=Rx$. The solve uses the original signed incidence.

For age $a\ge0$ the signed receiver in the original root, table and mask channels is $r_a=B_Q R X^a x$. Its contribution has Gram weight $4/c$. The two finite identities are
$$
\|X^a x\|^2-\|X^{a+1}x\|^2=\tfrac4c\|r_a\|^2,
\qquad
X^a x-X^{a+1}x=\tfrac2c B_Q^*r_a .
$$
The first follows from $I-X^2=4D R^2/c$. The second follows from $I-X=2D R/c$. The original signed channels of $B_Q^*$ enter the second identity. In the frame synthesis the adjoint on an age-$a$ channel is $X^a R B_Q^*$ with its same weight. Let $J=P_{\ker D}$. The spectrum of $X$ lies in $[1/3,1]$, and its eigenspace at one is $\ker D$. Hence $X^a\to J$ strongly. The map
$$
x\longmapsto\bigl(Jx,(r_a)_{a\ge0}\bigr),\qquad
\|x\|^2=\|Jx\|^2+\sum_{a\ge0}\tfrac4c\|r_a\|^2
$$
is an isometry. Its **actual inverse on its range** is its adjoint. The inverse uses the age and channel addresses, and holds in the original Hilbert norm. The simpler telescoping synthesis also returns $x-Jx$ in age order. The direct sum of these isometries and adjoints, over all partition triples and declared cuts with their positive metrics, gives a single strong infinite return. Strong convergence follows first on finite support and then by the uniform contraction bound.

For a candidate $T$, use $Q_{>T}$ and $Q_{\ge T}$ on exactly the same coordinates. Then $J_{\le T}$ and $J_{<T}$ project onto highest vectors supported at or before the cut and strictly before it. Their difference is a positive orthogonal projection of rank zero or one. It is rank one precisely when $J_{\le T}e_T\ne0$. In that case
$$
\Phi_T=J_{\le T}e_T/[e_T](J_{\le T}e_T)
$$
is the Fischer-normalized original signed lift with leading coordinate one. The $\Phi_T$ yield the same label set as §2. The precise lifted vectors can differ by earlier highest vectors because the two sections have different normalizations. The zero or positive decision is the relative rank jump on the original masks. The channel and terminal formulas reconstruct the retained component at each age and the signed complement on the original marks.

### An original negative terminal at every age

Take $((1,1),(1,1),(2))$. Its two original tables $a<b$ have the same two marked raising images and squared norms one. The unmasked Laplacian is $2\begin{pmatrix}1&1\\1&1\end{pmatrix}$. At the inclusive cut of $a$, the added actual mask is $Q=e_be_b^*$ and $D=\begin{pmatrix}2&2\\2&3\end{pmatrix}$. Start at $e_a$ and take $c=14$. The settled term is zero because $D$ is positive definite. The receiver's actual mask coordinate at $b$ is negative at **every** age.

Indeed $R X^a=f_a(D)$ with $f_a(t)=(1+t/14)^{-1}((1-t/14)/(1+t/14))^a$. On the two distinct eigenvalues $0<\lambda_-<\lambda_+<14$, this function strictly decreases. By interpolation on those two points the mask coordinate equals $2(f_a(\lambda_+)-f_a(\lambda_-))/(\lambda_+-\lambda_-)$, which is strictly negative. At age zero the coordinate is $-7/67$. Flipping its sign changes the actual first return by $(2/67)e_b$ while preserving its squared magnitude. The infinite collection of these negative exits is required by the signed synthesis even though the settled residual is zero.

## 4. A finite signed Schur read for the deciding scalar

Use ordinary integer entries of the simple-root incidence $A$. For either prefix let $G=A_{\rm prefix}^{\mathsf T}A_{\rm prefix}$, with zeros at invalid encoded tables. This unweighted positive Gram gives the same rank and survivors as the Fischer construction. Every entry is an actual same-root, same-output overlap with at most $3s$ nonzero raises per column and bound $\Gamma=\max(1,3sn^2)$.

Write $E_k(G)=[z^k]\det(I+zG)$. It is nonnegative and positive exactly when $0\le k\le\operatorname{rank}G$ (with $E_0=1$). Its integer size is bounded by $(m\Gamma)^k$ for $m$ encoded coordinates by the principal-minor expansion and the Leibniz bound. Thus adjacent coefficients $E_r\ne0$ and $E_{r+1}=0$ certify an asserted rank $r$.

Index rows from (0). Let $G_i$ be the submatrix on indices strictly after $i$. The exact signed factor at pivot $i$ is
$$
u_i(z)=1+z G_{ii}-z^2 G_{i,>i}(I+zG_i)^{-1}G_{>i,i}.
$$
This is valid in the formal power series ring, even at a singular original pivot, because the trailing block has constant identity. The determinant is exactly $\prod_i u_i(z)$. The consecutive trailing determinants telescope. At degree $r\ge2$ the factor is the sum of the **literal** paths $i,j_1,\ldots,j_{r-1},i$ with all $j_k>i$, each weighted by the product of its actual Gram edges and sign $(-1)^{r-1}$. Each Gram edge has its real root and target marks. In particular the $r=2$ mixed history is negative. A zero net coefficient still carries its signed terms in this factorization.

Compute one coefficient by dyadically splitting both path powers and the product of factors. The split for $G_i^e$ uses $\lfloor e/2\rfloor$ and $\lceil e/2\rceil$ and sums the actual middle address. The product tree sums both degrees adding up to the requested degree. There are $O(\log m)$ dependency levels with polynomial-bit gate addresses. This gives a deterministic exact polynomial-space algorithm. An entry-by-entry execution may cost $m^{O(\log m)}$ field operations. A deterministic integer zero test uses residues at enough primes whose product exceeds the coefficient height. The primes in $(b,b^2]$ suffice when $b\ge32$ and $b$ is at least twice the height in bits plus two. Indeed $\operatorname{lcm}(1,\ldots,b^2)$ is divisible by the central binomial coefficient with upper index $2\lfloor b^2/2\rfloor$. Its logarithm exceeds $b^2-1-\log_2(b^2+1)$. Prime powers over primes at most $b$ contribute at most $b\log_2 b^2$. Primes above $b$ occur to the first power, so the sum of their floored logarithms exceeds $b^2/4$. This proof charges all residue work.

## 5. Polynomial-time interactive verification of a table

Encode each cell counter using $b=\max(1,\operatorname{bitlength}(n))$ bits. The padded candidate bank has $M=2^{bs}$ addresses. Its binary length $bs$ is polynomial in the binary input. Pad with zero columns at every missing original label and beyond the chosen lex cut. The verifier builds the following addressed circuit. It never enumerates its wires at full dimension.

1. A local layer gives the actual Gram entry and the powers of order zero and one on each trailing mask.
2. In $bs$ dyadic layers, extend the powers by the two half-exponents and sum over their common middle index. The actual Gram entry also passes unchanged to the factor layer.
3. Retain $u_i[r]$ using the signed triple product of the two actual Gram edges and the same trailing power. For $r=0,1$ use the original constant and diagonal.
4. In $bs$ balanced layers, multiply the factors by coefficient convolution. Read the requested coefficient at the root.

Each local transition is a sum over Boolean join addresses. It involves at most three preceding gates in one product. Comparisons and arithmetic on the wire addresses have polynomial-size Boolean circuits. The base Gram is equally local. For a root, choose a possible source cell on either column, check the literal resulting table equality, match the root, and multiply the two source occupancies. The equality can be tested by adding the known bit offset for a changed cell address. The original validity test compares all margins and the lex cut. All loops in this construction range over polynomially many physical cells, rows and roots.

Let $V_j$ be the vector of gate values at layer $j$, and let $\widetilde V_j$ be its multilinear extension in the binary gate address. For an asserted value at $r$, express $\widetilde V_j(r)$ as the Boolean sum over the current gate address $a$, join indices and variables for **all local Boolean wiring gates**. Include the equality interpolator
$\operatorname{eq}(r,a)=\prod_i(r_i a_i+(1-r_i)(1-a_i))$.
For an internal Boolean output $t=f(u,v)$, include the factor $t f(u,v)+(1-t)(1-f(u,v))$, with AND and XOR arithmetized as $uv$ and $u+v-2uv$. On Boolean inputs the internal assignments are unique. At an arbitrary field point the verifier evaluates the product of these local factors directly. Multiply by the signed local rule with child values $\widetilde V_{j-1}$ at the child addresses. The degree in each variable is bounded by a polynomial in the original input.

Verify the Boolean sum by successively requesting its univariate partial sums. Check the values at 0 and 1 add to the inherited claim, and only then choose a fresh uniform challenge. At the end the prover supplies at most three child evaluations. The verifier checks the local mixed product with its original signs. To carry only one further claim, interpolate a curve through the child points, request the restriction of the child's multilinear extension to this curve, check it at those points, and evaluate at a fresh uniform field point. The restriction degree is at most twice the bit width of a gate address. The base transition uses the same Boolean-gate constraints with an explicitly computable payload, so after its sum-check no child claim remains. A false value can turn into a true one only at a root of a nonzero difference polynomial. A union bound gives error at most the sum of the round degree bounds divided by the field prime. Depth, communication and verifier computation are polynomial in $bs$, the bit lengths of the labels and requested error. The prover may require superpolynomial work.

Commit to the two claimed ranks, and therefore the four rank-coefficient tests, **before** sampling a field prime. Let $H=M(\operatorname{bitlength}M+\operatorname{bitlength}\Gamma)+1$ bound the coefficient heights in bits. A nonzero tested coefficient has at most $H$ distinct prime divisors. Choose a power of two $X$ larger than $64\,2^k\max(32,H,D)$, where $D$ bounds the total round degrees for the four checks. Uniformly sample integers through $X^2$, accepting a prime in $(X,X^2]$ by an exact polynomial-time primality test. The lcm estimate from §4 gives at least $X^2/(4\log_2 X)$ eligible primes. Capping the draws at $8\operatorname{bitlength}(X)(k+4)$ gives an exponentially small failure probability. Conditional on a prime, it is uniform. The probability of hitting a prime divisor of any of the nonzero tested coefficients is at most $16H\log_2 X/X^2$. Together with the algebraic error this gives at most $2^{-k}$ error. The select or reject decision is the difference zero or one of the two certified ranks.

This is a polynomial-time verifier with interaction and fresh challenges. A deterministic counting witness would require a different soundness proof. This one uses commitment order and fresh field challenges. No complexity assumption enters the theorem.

## 6. A deterministic certificate for a factored signed history

There is a separate exact route when an actual marked return has a compact bit-transfer description. It requires no stochastic challenges and can carry exponentially many terms.

Pad to all binary tables with $b$ bits per cell. Extend the simple raises to this cube, dropping unit moves that overflow or underflow a cell. A raise on an original table never overflows, because the source occupancy is positive and the total occupation is $n$. Instead of inserting a large finite-state predicate for matching all margins, put the signed deviations $D_{a,i}(T)=\mathrm{margin}_{a,i}(T)-\Lambda_{a,i}$ on the diagonal. Exactly the original positive kernel at the inclusive cut is the kernel of
$$
L_T=\sum_\alpha A_\alpha^{\mathsf T}A_\alpha+
       \sum_{a,i}D_{a,i}^2+Q_{>T}.
$$
Indeed each summand is positive under the ordinary real table metric, each margin charge must vanish, and the last term is the actual support restriction.

Read output and input bits together in a fixed cell order. The operator has polynomial-width rational tensor-train transfers for every input. A one-cell $+1$ or $-1$ uses carry or borrow with rejection of overflow. The moved source count is accumulated by a two-state linear transfer, with weights $2^j$ on its $j$th bit. A margin deviation uses an ordinary weighted sum of its bits and an initial offset. The lex comparator tracks three states. Sum over the genuine cells and compose the adjoint by contracting the same intermediate bits. The width bounds follow by direct sums and tensor products of polynomially many constant-width primitive transfers. The dimension of the original tensor space is immaterial to this construction.

For a proposed signed history $v_0=e_T,v_1,\ldots,v_r$, verify $v_{j+1}=L_Tv_j$ by contracting the transfer for $L_T$ with that for $v_j$. Equality of two weighted bit functions is deterministic in the written size. In the difference train, propagate the span of suffix states backwards by rational elimination. The initial row vanishes as a function exactly when it annihilates that final list of independent suffix states. Inner products are computed by pairing corresponding bit values in two trains. Thus a small exact Gram of $v_0,\ldots,v_{r-1}$ certifies independence and then checks the zero norm of the residual of $v_r$ after projection. It yields the monic minimal polynomial $p(z)=z^r-\sum_{j<r}c_jz^j$ of this marked cyclic source. Since $L_T$ is self-adjoint, $T$ survives exactly when $p(0)=0$. In that case $q(z)=p(z)/z$ obeys
$$
P_{\ker L_T}e_T=q(L_T)e_T/q(0).
$$
This is the actual signed lift in the declared raw Gram, computed by the polynomial in one step.

The representation is canonicalized by choosing the first lexicographically independent prefix rows of the actual bit function at every split and using their exact coordinate transitions. It suffices at the next split to try the one-bit extensions of the previous independent prefixes. A row omitted at the previous split is a combination of earlier rows, so its extension by a fixed bit is a combination of their earlier extensions. Independence is tested by the suffix spans. This fixes the entire transition list uniquely. Use a fixed reduced rational and sorted-entry serialization. Checking the canonical forms and the first dependence gives one accepted history for any table that has a certificate within the chosen resource bounds. This verifier proves polynomial cost in the written history, with no uniform promise that the history has polynomial size.

On $((1^n),(1^n),(n))$, the original highest polynomial is the determinant. After the first $j$ rows in a row-by-row bit order, different $j$-sets of occupied columns have suffix vectors with disjoint supports. Each fixed $j$-set gives proportional nonzero suffix vectors, from the determinant signs. The coefficient function has cut rank $\binom{n}{j}$. The last original table is \(T\), and $P_{\ker L_T}e_T$ is proportional to this determinant. Since the polynomial lift is a linear combination of the history vectors, the sum of their widths at that cut is at least $\binom{n}{j}$. This entire fixed-order receipt format can therefore require superpolynomial size, even though a determinant circuit is compact. For any trivial third rail and two equal other shapes, the original lift is the product of principal minors with exponents $\lambda_i-\lambda_{i+1}$. Its leading table is diagonal and has coefficient one. Unequal other shapes give zero. This supplies an alternative compact deterministic return for the entire trivial-rail family.

## 7. What is charged and what is still needed

| Claim | Status |
|---|---|
| All original partition triples have exactly $g$ positive labels and a signed original inverse | Proved in §§1–2 |
| Infinite exact Gram–Schur return and a lift into the original space with retained signed terminal histories | Proved in §3 |
| Uniform deterministic exact predicate | Proved with polynomial workspace in §4 |
| Uniform polynomial-time verifier for the marked predicate | Proved with public-coin interaction in §5 |
| Deterministic polynomial verification of a supplied factored signed return | Proved in §6 with one canonical history per table, in its written size |
| Uniform deterministic polynomial-time witness rule with exactly $g$ labels | Requires a general charged compression or another deterministic selection argument |

The literal arithmetic $A_\mathrm{prefix}$ may have exponentially many columns even when the tables and original incidence moves have polynomial-bit descriptions. The Schur identity, the full signed infinite inverse and the polynomial verifier for interaction all survive this size. The remaining deterministic claim needs a compact certificate available for **every** original survivor or an equivalent uniformly local rule.

## Private source crosswalk

The original cochain construction and the signed minors are in *Global Combinatorics Positivity*, §3.6, pp. 39–40, with the exact work cutoff and retained histories in §§3.5–3.7. The attached December 9 notes on the original row/column Casimir, actual two-cut mixed Gram, and original top-odd projector supply the marked signs, joint covariance, and the distinction between a short operator and a selected coefficient. The V8 note `V8_PROJECTED_RESOLVENT.md` supplies the physical Cayley and Hankel return that is extended here to the full cochain and both literal masks. The December 8 Young/Kronecker handoff supplies separate fixed-Durfee and fixed-tail deterministic witness domains. The proof above uses none of those rank or tail restrictions for its unrestricted count, infinite return or interactive verifier.
