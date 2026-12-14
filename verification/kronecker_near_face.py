"""Exact Kronecker coefficients near a weight bound.

Run  python3 kronecker_near_face.py  for the degree-72 examples.
Add  --find-weights  to recover weights for the midpoint via SciPy/HiGHS.
The integer coefficient calculation uses only the Python standard library.

Call kronecker(lam, mu, nu) for automatic weight selection (requires SciPy).
For near_face and find_weights use alpha = lambda, beta = conjugate(mu), gamma = nu.
The function near_face returns g(lambda, mu, nu), not a Kostka-weighted sum.
"""

from collections import Counter, namedtuple
from itertools import combinations, product
from math import comb
from operator import index
from time import perf_counter
import sys

Result = namedtuple("Result", "coefficient deficit free positive negative")


class WorkLimit(RuntimeError):
    """No value was returned within the requested work budget."""


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def axes(a, b, d):
    return range(a), range(a, a+b), range(a+b, a+b+d)


def near_face(alpha, beta, gamma, weights, *, max_terms=2_000_000):
    """Use the three normalized Vandermonde factors and the binary array product.

    Weights must be strictly decreasing integers on each axis. A deficit of
    zero leaves only free cells. For positive deficit we also sum all signed
    changes whose costs add to the deficit. max_terms is a work guard, not a
    mathematical restriction. Exceeding it raises an exception, never a zero.
    """
    margins = tuple(tuple(map(index, p)) for p in (alpha, beta, gamma))
    weights = tuple(tuple(map(index, p)) for p in weights)
    shape = tuple(map(len, margins))
    if min(shape) < 1 or tuple(map(len, weights)) != shape:
        raise ValueError("Expected three nonempty lists matching the margins")
    for m, w in zip(margins, weights):
        if (any(type(x) is not int or x < 0 for x in m)
                or any(x < y for x, y in zip(m, m[1:]))):
            raise ValueError("Each margin must be a partition, possibly padded")
        if (any(type(x) is not int for x in w)
                or any(x <= y for x, y in zip(w, w[1:]))):
            raise ValueError("Each weight list must decrease strictly")
    if len(set(map(sum, margins))) != 1:
        raise ValueError("All three margins must have the same sum")

    target = sum(margins, ())
    w = sum(weights, ())
    groups = axes(*shape)
    # Encode a vector x by sum x_i * radix**i. The absolute difference
    # between each final exponent and target is strictly below radix:
    # at most n + (size of a slice) + (number of variables on its axis - 1).
    # Hence equality of the integer keys is equivalent to vector equality,
    # including with the negative exponents from the Vandermonde factors.
    a, b, d = shape
    radix = sum(margins[0]) + max(b*d+a, a*d+b, a*b+d) + 1
    if max_terms is not None and (a*b*d + sum(comb(k, 2) for k in shape)) > max_terms:
        raise WorkLimit("Too many factors to expand within the work limit")
    unit = [radix**i for i in range(len(target))]
    need = dot(target, unit)
    deficit = -dot(target, w)
    free, changes = [], []
    for i, j, k in product(*groups):
        s = w[i] + w[j] + w[k]
        m = unit[i] + unit[j] + unit[k]
        if s > 0:
            # Initially selected. Removing this cell loses s units of weight.
            deficit += s
            need -= m
            changes.append((s, -m, 1))
        elif s < 0:
            changes.append((-s, m, 1))
        else:
            free.append(m)
    z = len(free)
    if deficit < 0:
        return Result(0, deficit, z, 0, 0)

    # Choosing -x_j/x_i in Delta costs w_i-w_j and changes the sign.
    for axis in groups:
        for i, j in combinations(axis, 2):
            changes.append((w[i]-w[j], unit[j]-unit[i], -1))
    changes = sorted(t for t in changes if t[0] <= deficit)
    costs = Counter(c for c, _, _ in changes)
    # Bound the number of recursive calls by counting subsets at each cost.
    if max_terms is not None:
        if 2**z > max_terms:
            raise WorkLimit(f"{z} free cells exceed the work limit")
        ways = {0: 1}
        for c, multiplicity in costs.items():
            new = Counter()
            for loss, count in ways.items():
                for j in range(min(multiplicity, (deficit-loss)//c)+1):
                    new[loss+j*c] += count*comb(multiplicity, j)
                    if new[loss+j*c] > max_terms:
                        raise WorkLimit(f"Deficit {deficit} exceeds the work limit")
            ways = new
        if sum(ways.values()) + 2**z > max_terms:
            raise WorkLimit(f"Deficit {deficit} exceeds the work limit")

    # Store the margins of free subsets once, including multiplicities.
    subsets = Counter({0: 1})
    for m in free:
        subsets.update({x+m: count for x, count in subsets.items()})

    counts = [0, 0]
    def visit(first, remaining, key, minus):
        if remaining == 0:
            counts[minus] += subsets[key]
            return
        for i in range(first, len(changes)):
            cost, step, sign = changes[i]
            if cost > remaining:
                break
            visit(i+1, remaining-cost, key-step, minus ^ (sign < 0))

    visit(0, deficit, need, False)
    return Result(counts[0]-counts[1], deficit, z, *counts)


def find_weights(alpha, beta, gamma):
    """Optional LP heuristic for small lists. Only returns candidate weights.

    Minimize sum(max(s_ijk,0)) - (A.alpha+B.beta+omega.gamma),
    with successive gaps at least 1. Two translation freedoms are fixed.
    Rounded candidates are checked afresh in exact arithmetic by near_face.
    No floating-point objective or infeasibility result is used as a proof.
    """
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix, vstack
    margins = tuple(map(tuple, (alpha, beta, gamma)))
    a, b, d = shape = tuple(map(len, margins))
    h, n = sum(shape), a*b*d
    groups = axes(*shape)
    M = lil_matrix((n+h-3, h+n))
    rhs = np.zeros(n+h-3)
    for t, cell in enumerate(product(*groups)):
        for index in cell:
            M[t, index] = 1
        M[t, h+t] = -1
    t = n
    for axis in groups:
        for i in list(axis)[:-1]:
            M[t, i], M[t, i+1] = -1, 1
            rhs[t] = -1
            t += 1
    M = M.tocsr()
    bounds = [(None, None)]*h + [(0, None)]*n
    bounds[a-1] = bounds[a+b-1] = (0, 0)
    obj = np.r_[-np.array(sum(margins, ()), dtype=float), np.ones(n)]
    sol = linprog(obj, A_ub=M, b_ub=rhs, bounds=bounds, method="highs")
    if sol.status == 3:  # Look for a strict separating weight instead.
        sol = linprog(np.zeros_like(obj), A_ub=vstack((M, obj.reshape(1, -1))),
                      b_ub=np.r_[rhs, -1], bounds=bounds, method="highs")
    if not sol.success:
        raise RuntimeError(sol.message)
    return tuple(tuple(round(float(sol.x[i])) for i in axis) for axis in groups)


def kronecker(lam, mu, nu, *, max_cells=10_000, max_terms=2_000_000):
    """Try all four orientations, returning an exact integer or raising WorkLimit.

    Requires SciPy. The limits per orientation are intended for small examples.
    Failure of the numerical LP to propose usable weights is inconclusive.
    """
    from math import prod
    shapes = tuple(tuple(map(index, p)) for p in (lam, mu, nu))
    if any(any(type(x) is not int or x <= 0 for x in p)
           or any(x < y for x, y in zip(p, p[1:])) for p in shapes):
        raise ValueError("Use partitions without trailing zeros")
    if len(set(map(sum, shapes))) > 1:
        raise ValueError("All sizes must agree")
    if not shapes[0]:
        return 1

    def conjugate(p):
        h = len(p)
        for j in range(1, p[0]+1):
            while p[h-1] < j:
                h -= 1
            yield h

    # The binary array product conjugates one Schur index. Conjugating any
    # two indices of g leaves it unchanged, so any odd number suffices here.
    choices = [(1,), (0,), (2,), (0, 1, 2)]
    def volume(choice):
        return prod(p[0] if i in choice else len(p) for i, p in enumerate(shapes))

    seen = set()
    for choice in sorted(choices, key=volume):
        if volume(choice) > max_cells:
            break
        margins = tuple(tuple(conjugate(p)) if i in choice else p
                        for i, p in enumerate(shapes))
        if margins in seen:
            continue
        seen.add(margins)
        try:
            w = find_weights(*margins)
        except RuntimeError:
            continue
        if any(x <= y for v in w for x, y in zip(v, v[1:])):
            continue
        try:
            return near_face(*margins, w, max_terms=max_terms).coefficient
        except WorkLimit:
            continue
    raise WorkLimit("No usable orientation within the limits. The value is unknown.")


if __name__ == "__main__":
    alpha = (17, 15, 13, 11, 9, 7)
    beta = (19, 15, 13, 11, 9, 5)
    midpoint = (33, 27, 9, 3)
    weights = ((5, 4, 3, 2, 1, 0), (7, 5, 4, 3, 2, 0), (-2, -4, -8, -10))
    if "--find-weights" in sys.argv:
        candidate = find_weights(alpha, beta, midpoint)
        print("LP candidate", candidate)
        print("Exact test", near_face(alpha, beta, midpoint, candidate))
    print("Using the paper's weights", weights)
    for nu, expected in [
        ((32, 29, 7, 4), 1), ((34, 25, 11, 2), 1),
        ((34, 26, 8, 4), 1), ((32, 28, 10, 2), 1),
        (midpoint, 0), ((32, 28, 9, 3), 28),
        ((33, 27, 8, 4), 28), ((33, 26, 10, 3), 377),
    ]:
        start = perf_counter()
        result = near_face(alpha, beta, nu, weights)
        print(nu, result, f"{(perf_counter()-start)*1000:.2f} ms")
        if result.coefficient != expected:
            raise ArithmeticError("Disagreement with the character calculation")
