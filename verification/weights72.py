"""Find and certify weights for the midpoint. Run with Python, SciPy and SymPy.

The LP has 16 weight variables w=(A,B,omega) followed by 144 upper
bounds u[i,j,k]. No binary array is passed to the optimizer.
"""
from itertools import product

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix

alpha = (17, 15, 13, 11, 9, 7)
beta = (19, 15, 13, 11, 9, 5)
nu = (33, 27, 9, 3)
m = np.array(alpha + beta + nu)

# M sends the 144 entries of an array to its 16 margin coordinates.
# Its transpose sends the weights to the 144 cell scores.
cells = list(product(range(6), range(6), range(4)))
M = np.zeros((16, 144), dtype=int)
for t, (i, j, k) in enumerate(cells):
    M[[i, 6+j, 12+k], t] = 1

# Minimize sum(u) - m.w subject to M^T w <= u and u >= 0.
# Within each list consecutive weights must differ by at least 1.
I = np.eye(16, dtype=int)
gaps = np.array([I[i] - I[i+1] for i in range(15) if i not in (5, 11)])
C = np.block([[M.T, -np.eye(144)], [-gaps, np.zeros((13, 144))]])
rhs = np.r_[np.zeros(144), -np.ones(13)]
bounds = [(None, None)] * 16 + [(0, None)] * 144
bounds[5] = bounds[11] = (0, 0)  # A6 = B6 = 0
D = np.r_[-m, np.ones(144)]


def solve(cost, extra=None):
    result = linprog(cost, A_ub=C, b_ub=rhs, bounds=bounds, method="highs",
                     A_eq=None if extra is None else extra[None, :],
                     b_eq=None if extra is None else [0])
    if not result.success:
        raise ArithmeticError(result.message)
    return result.x[:16]


print("One minimizer of D from HiGHS:", solve(D))

# Optional tie-break specific to the example. We will certify D_min = 0
# below. Among such minimizers choose the least span omega_1 - omega_4.
span = np.r_[I[12] - I[15], np.zeros(144)]
candidate = solve(span, extra=D)
w = np.rint(candidate).astype(int)
if not np.allclose(w, candidate, rtol=0, atol=1e-7):
    raise ArithmeticError("Expected integral weights for the tie-break")

# Exact checks on the resulting integers. The fractional array with
# entries 1, 1/2, 0 has the desired margins. Its existence proves D >= 0
# for every w. Use twice the array to work with integers throughout.
s = M.T @ w
twice_array = 1 + np.sign(s)
assert w[5] == w[11] == 0 and min(gaps @ w) >= 1
assert np.array_equal(M @ twice_array, 2*m)
assert np.maximum(0, s).sum() == m @ w == 250
assert list(np.bincount(twice_array)) == [66, 12, 66]
print("A =", w[:6], " B =", w[6:12], " omega =", w[12:])
print("D = 250 - 250 = 0. There are 66 forced ones, 66 forced zeros and 12 ties.")

# All arrays with the target margins agree on cells outside the ties.
# Full column rank on the ties proves there is only one fractional array.
T = M[:, s == 0]
assert Matrix(T).rank() == 12
print("The 12 remaining entries are uniquely determined and all equal 1/2.")

# Conversely every D=0 weight must have zero score on these half-cells.
# Adjoin the two fixed coordinates and the first two A-gaps as coordinates.
Q = Matrix(np.vstack([T.T, I[[5, 11]], gaps[:2]]))
assert abs(Q.det()) == 2
U = Q.inv()[:, -2:]
assert U[12, :] - U[15, :] == Matrix([[4, 4]])
assert U * Matrix([1, 1]) == Matrix(w)
print("The least span among minimizers is 8, attained uniquely at these weights.")
