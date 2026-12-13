"""Signed Schur product for an original masked Gram.

The streamed evaluator uses polynomial workspace. Its arithmetic time is
quasipolynomial in the number of implicit addresses and can be exponential
in the partition bit length.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt

from original_return import Source


@dataclass(frozen=True)
class MarkedGram:
    source: Source
    size: int

    @property
    def bound(self):
        n = self.source.degree
        return max(1, 3 * self.source.cell_count * n * n)

    def entry(self, i, j):
        if not (0 <= i < self.size and 0 <= j < self.size):
            return 0
        a = self.source.simple_column(self.source.table(i))
        b = self.source.simple_column(self.source.table(j))
        return sum(value * b.get(mark, 0) for mark, value in a.items())

    def partners(self, i, j):
        """Return the actual common marked root-and-endpoint contractions."""
        if not (0 <= i < self.size and 0 <= j < self.size):
            return ()
        a = self.source.simple_column(self.source.table(i))
        b = self.source.simple_column(self.source.table(j))
        return tuple((mark, a[mark], b[mark]) for mark in sorted(a.keys() & b.keys()))


def gram_power_after(gram, pivot, exponent, row, col, prime):
    if exponent == 0:
        return int(row == col)
    if exponent == 1:
        return gram.entry(row, col) % prime
    half = exponent // 2
    answer = 0
    for middle in range(pivot + 1, gram.size):
        left = gram_power_after(gram, pivot, half, row, middle, prime)
        if left:
            right = gram_power_after(gram, pivot, exponent - half, middle, col, prime)
            answer = (answer + left * right) % prime
    return answer


def factor_coefficient(gram, index, degree, prime):
    if degree == 0:
        return 1
    if degree == 1:
        return gram.entry(index, index) % prime
    answer = 0
    for first in range(index + 1, gram.size):
        enter = gram.entry(index, first) % prime
        if not enter:
            continue
        for last in range(index + 1, gram.size):
            leave = gram.entry(last, index) % prime
            if leave:
                value = gram_power_after(gram, index, degree - 2, first, last, prime)
                answer = (answer + enter * value * leave) % prime
    return ((-1) ** (degree - 1) * answer) % prime


def return_path(gram, pivot, intermediate):
    """One term of the same original Schur factor with all mixed marks."""
    if not intermediate or any(not pivot < j < gram.size for j in intermediate):
        raise ValueError("The word must stay inside the pivot's literal trailing bank")
    path = (pivot, *intermediate, pivot)
    result = (-1) ** len(intermediate)
    marks = []
    for i, j in zip(path, path[1:]):
        matches = gram.partners(i, j)
        result *= sum(a * b for _, a, b in matches)
        marks.append((i, j, matches))
    return result, tuple(marks)


def schur_coefficient(gram, degree, prime):
    """Exact coefficient of det(I + z G) in the supplied prime field."""
    if degree == 0:
        return 1
    if degree > gram.size or degree < 0:
        return 0

    def interval(lo, hi, k):
        if k == 0:
            return 1
        if hi - lo == 1:
            return factor_coefficient(gram, lo, k, prime)
        mid = (lo + hi) // 2
        answer = 0
        for j in range(k + 1):
            left = interval(lo, mid, j)
            if left:
                answer = (answer + left * interval(mid, hi, k - j)) % prime
        return answer

    return interval(0, gram.size, degree)


def coefficient_height(gram, degree):
    return degree * (max(1, gram.size).bit_length() + gram.bound.bit_length()) + 1


def trial_prime(value):
    return value >= 2 and all(value % d for d in range(2, isqrt(value) + 1))


def positive_coefficient(gram, degree):
    if degree == 0:
        return True
    if degree < 0 or degree > gram.size:
        return False
    height = coefficient_height(gram, degree)
    b = max(32, 2 * (height + 1))
    paid = 0
    for p in range(b + 1, b * b + 1):
        if trial_prime(p):
            if schur_coefficient(gram, degree, p):
                return True
            paid += p.bit_length() - 1
            if paid > height:
                return False
    raise ArithmeticError("Prime-height coverage failed")


def exact_rank(gram):
    left, right = 0, gram.size
    while left < right:
        k = (left + right + 1) // 2
        if positive_coefficient(gram, k):
            left = k
        else:
            right = k - 1
    return left


def marked_prefixes(source, table):
    if not source.valid(table):
        raise ValueError("Input is not an original degree-zero table")
    address = source.address(table)
    return MarkedGram(source, address), MarkedGram(source, address + 1)


def exact_survivor(source, table):
    if not source.valid(table):
        return False
    if 1 in source.dimensions:
        return determinant_rail(source, table) is not None
    earlier, inclusive = marked_prefixes(source, table)
    return exact_rank(earlier) == exact_rank(inclusive)


def determinant_rail(source, table):
    """Principal-minor powers for the unique trivial-rail marked lift."""
    rail = source.dimensions.index(1)
    i, j = (axis for axis in range(3) if axis != rail)
    shape = source.weights[i]
    if (not source.valid(table) or shape != source.weights[j]
            or any(x != (shape[pos[i]] if pos[i] == pos[j] else 0)
                   for pos, x in zip(source.positions, table))):
        return None
    return tuple((k+1, a-b) for k, (a, b) in enumerate(zip(shape, (*shape[1:], 0))) if a != b)


def accepts_residues(earlier_size, ranks, residues, survivors):
    """Check rank bounds and the four rank assertions after verified residues."""
    a, b = ranks
    if not (0 <= a <= earlier_size and 0 <= b <= earlier_size + 1):
        return False
    if b - a != (0 if survivors else 1):
        return False
    low_nonzero, low_zero, high_nonzero, high_zero = residues
    return bool(low_nonzero and not low_zero and high_nonzero and not high_zero)


def sample_prime(lower, security_bits, random_below, is_prime):
    """A bounded sampler. Supply a deterministic exact primality test."""
    trials = 8 * lower.bit_length() * (security_bits + 4)
    for _ in range(trials):
        candidate = 1 + random_below(lower * lower)
        if candidate > lower and is_prime(candidate):
            return candidate
    return None
