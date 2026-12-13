"""Public-coin checks for the signed Schur receipt over a prime field.

The verifier asks for fresh challenge-dependent messages. A self-selected
challenge transcript does not certify a table.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product


class Rejected(ValueError):
    """An exact field check failed."""


@dataclass(frozen=True)
class Grid:
    p: int
    degree: int

    def __post_init__(self):
        if not 0 <= self.degree < self.p:
            raise ValueError("Grid degree must be smaller than the field characteristic")

    @property
    @lru_cache(maxsize=512)
    def reciprocal_denominators(self):
        p, n = self.p, self.degree
        factorial = [1]
        for i in range(1, n + 1):
            factorial.append(factorial[-1] * i % p)
        return tuple(((-1) ** (n - i) * pow(factorial[i] * factorial[n - i], -1, p)) % p
                     for i in range(n + 1))

    def evaluate(self, values, x):
        if len(values) != self.degree + 1 or any(not 0 <= v < self.p for v in values):
            raise Rejected("Bad encoding of the univariate field polynomial")
        if 0 <= x <= self.degree:
            return values[x]
        p = self.p
        numerator = 1
        for i in range(self.degree + 1):
            numerator = numerator * (x - i) % p
        return sum(value * d * pow(x - i, -1, p) * numerator
                   for i, (value, d) in enumerate(zip(values, self.reciprocal_denominators))) % p


def equals_bit(a, b, p):
    return (a*b + (1-a)*(1-b)) % p


def equals_word(point, address, p):
    result = 1
    for a, b in zip(point, address):
        result = result * equals_bit(a, b, p) % p
    return result


def multilinear(table, point, p):
    return sum(value * equals_word(point, address, p) for address, value in table.items()) % p


def sumcheck(claim, degrees, p, get_message, challenge):
    """Reduce a Boolean cube sum to one fresh random field evaluation."""
    point = []
    for degree in degrees:
        grid = Grid(p, degree)
        message = tuple(get_message(tuple(point), degree))
        if (grid.evaluate(message, 0) + grid.evaluate(message, 1)) % p != claim:
            raise Rejected("Signed binary split does not pay the preceding claim")
        point.append(challenge(p))
        claim = grid.evaluate(message, point[-1])
    return tuple(point), claim


def line_point(children, scalar, p):
    if len(children) == 1:
        return children[0]
    grid = Grid(p, len(children) - 1)
    return tuple(grid.evaluate(tuple(coordinates), scalar) for coordinates in zip(*children))


def compress_child_checks(children, claims, p, get_message, challenge):
    """Cut several multilinear evaluation checks to one fresh point."""
    if not children or len(children) != len(claims):
        raise Rejected("The proposed branch list differs from the required list")
    if len(children) == 1:
        return children[0], claims[0]
    degree = (len(children) - 1) * len(children[0])
    grid = Grid(p, degree)
    message = tuple(get_message(children, degree))
    for i, claim in enumerate(claims):
        if grid.evaluate(message, i) != claim:
            raise Rejected("The return curve dropped or changed a retained child")
    x = challenge(p)
    return line_point(children, x, p), grid.evaluate(message, x)


def reduce_layer(point, claim, p, challenge, layer, prover):
    """One layer with computable local wiring and at most three retained reads."""
    degrees = (layer.degree_bound,) * layer.assignment_width
    q, remainder = sumcheck(claim, degrees, p,
                            lambda partial, degree: prover.split(point, partial, degree),
                            challenge)
    children, evaluate = layer.at(point, q, p)
    if not children:
        if remainder != evaluate(()):
            raise Rejected("Base incidence evaluation did not pay its signed sum")
        return None
    values = tuple(prover.children(point, q, children))
    if len(values) != len(children) or any(not 0 <= x < p for x in values):
        raise Rejected("Bad encoding of the retained child values")
    if remainder != evaluate(values):
        raise Rejected("Mixed original return does not match")
    return compress_child_checks(children, values, p, prover.curve, challenge)


def brute_split(polynomial, width, point, degree, p):
    """Reference honest prover for tiny expanded controls."""
    remaining = width - len(point) - 1
    return [sum(polynomial((*point, x, *tail)) for tail in product((0, 1), repeat=remaining)) % p
            for x in range(degree + 1)]
