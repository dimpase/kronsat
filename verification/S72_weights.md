# What does the weight LP minimize?

Fix the three margins. For the missing midpoint they are

$$
\alpha=\lambda=(17,15,13,11,9,7),\qquad
\beta=\mu'=(19,15,13,11,9,5),\qquad
\nu=(33,27,9,3).
$$

The variables are the **weights** on rows, columns and layers. We vary six numbers $A_i$, six numbers $B_j$ and four numbers $\omega_k$. Each cell $(i,j,k)$ then has score $s_{ijk}=A_i+B_j+\omega_k$.

## Two ways to compute a weight

Suppose each of the 144 cells can be selected at most once. If there are no margin requirements, we can maximize the total score by taking every positive cell and omitting every negative cell. This gives
$$
L=\sum_{i,j,k}\max(0,s_{ijk}).
$$
If we instead prescribe the three margins, every array realizing them would have the same score
$$
R=A\cdot\alpha+B\cdot\beta+\omega\cdot\nu.
$$
For example, row $i$ would contribute $A_i$ exactly $\alpha_i$ times. The column and layer contributions work the same way.

The objective $D=L-R$ measures the gap between that upper bound and the target. The LP seeks weights making this gap as small as possible. For example, fix $A=(5,4,3,2,1,0)$ and $B=(7,5,4,3,2,0)$ for a moment.

| Layer weights | Unrestricted score $L$ | Target $R$ | Gap $D$ |
|---|---:|---:|---:|
| $(-2,-4,-8,-11)$ | 248 | 247 | 1 |
| $(-2,-4,-8,-10)$ | 250 | 250 | 0 |

The optimization varies all three lists together. For the second line, the three contributions to $R$ are $215$, $311$ and $-276$.

## The actual linear program

Introduce one auxiliary real variable $u_{ijk}$ per cell. Minimize
$$
\sum_{i,j,k}u_{ijk}-A\cdot\alpha-B\cdot\beta-\omega\cdot\nu
$$
subject to
$$
\begin{aligned}
u_{ijk}&\ge0,\quad u_{ijk}\ge A_i+B_j+\omega_k,\\
A_i-A_{i+1}&\ge1,\quad B_j-B_{j+1}\ge1,\quad
\omega_k-\omega_{k+1}\ge1,\\
A_6&=B_6=0 .
\end{aligned}
$$
Each successive difference is imposed wherever the next index exists. There are 16 weight coordinates and 144 auxiliary coordinates. Two weight coordinates are fixed. The $u_{ijk}$ are upper bounds on cell scores, distinct from the array entries. Each has objective coefficient $+1$, so its smallest feasible value is optimal.

Adding constants $c$ to every row weight, $e$ to every column weight and $-c-e$ to every layer weight changes neither $L$ nor $R$. This explains the two fixed coordinates. The unit gaps enforce strict decrease, exclude the all-zero weights and keep the search from shrinking the weights arbitrarily. They also ensure that nonconstant terms in the normalized Vandermonde factors lower the weight. For the two-margin monomial calculation, only $A$ and $B$ need this last property. The three-list version is used for the irreducible coefficient.

## Why zero is informative

For any array $0\le x_{ijk}\le1$ with the fixed margins, rearranging the three sums gives
$$
D=\sum_{s_{ijk}>0}s_{ijk}(1-x_{ijk})
   +\sum_{s_{ijk}<0}(-s_{ijk})x_{ijk}\ge0.
$$
Thus, if $D=0$, every positive cell must be one and every negative cell zero. Only the zero-score cells can still vary. A negative value would rule out even a fractional array. The LP objective by itself does not decide binary feasibility.

For the second line of the table, put 1 on the 66 positive cells, 0 on the 66 negative cells and $1/2$ on the 12 zero cells. This array has the required margins, which proves the lower bound $D\ge0$ for every choice of weights. Consequently the displayed $D=0$ is the exact minimum.

There is a short way to see the obstruction. The 66 ones contribute $(32,25,7,2)$ to the layer sums. The remaining cells must therefore supply $(1,2,2,1)$. Only the two tied positions $(4,6,1)$ and $(6,5,1)$ can increase the first layer count. They lie on the same alternating matching of the even six-cycle in Section 3, so a binary matching takes both or neither. It can never supply exactly one.

## Optional way to select a unique weight vector

The first minimization need not have a unique answer. For example, doubling any zero-gap solution preserves its objective. The original weight search stops after finding a minimizer. The accompanying Python example also demonstrates an optional second LP for this midpoint. With $D=0$ imposed, minimize $\omega_1-\omega_4$.

Here is an exact check on that second step. Write $M$ for the matrix taking arrays to their three margins and $T$ for the 12 columns indexed by the half-filled cells above. Any solution with $D=0$ must have score zero at each such cell, by the nonnegative sum formula. Thus $T^\top(A,B,\omega)^\top=0$. Appending the equations for $A_6,B_6$ and the first two row weight differences gives a square system of determinant of absolute value 2. Its solution satisfies
$$
\omega_1-\omega_4=4\big((A_1-A_2)+(A_2-A_3)\big)\ge8.
$$
Equality forces both differences to be 1 and uniquely recovers the weights in the second line. The same rank computation shows that the 12 free array entries are uniquely determined by the remaining margins. Each must be $1/2$.

Run **python3 weights72.py** with NumPy, SciPy and SymPy installed. The LP solver suggests weights. Integer arithmetic and exact matrix calculations verify the displayed certificate, independently of the solver's optimality tolerance.
