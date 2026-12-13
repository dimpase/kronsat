"""Polynomial-size wiring for the native signed Schur sum-check.

No layer enumerates its addressed gates. A locally generated Boolean circuit
checks the wiring of a single sum term and is arithmetized for the verifier.
"""

from dataclasses import dataclass
from secrets import randbelow

from primality import aks_prime
from public_coin import Rejected, equals_word, reduce_layer
from schur_receipt import accepts_residues, sample_prime


ZERO, ONE = -1, -2


def bits(value, width):
    return tuple((value >> i) & 1 for i in range(width))


def value_of(word):
    return sum((1 << i) * x for i, x in enumerate(word))


class Boolean:
    def __init__(self, input_width):
        self.input_width = input_width
        self.gates = []

    def constant(self, value, width):
        return tuple(ONE if x else ZERO for x in bits(value, width))

    def gate(self, op, a, b=ZERO):
        if op == "not":
            if a in (ZERO, ONE):
                return ONE if a == ZERO else ZERO
        elif op == "and":
            if a == ZERO or b == ZERO:
                return ZERO
            if a == ONE:
                return b
            if b == ONE or a == b:
                return a
        elif op == "xor":
            if a == ZERO:
                return b
            if b == ZERO:
                return a
            if a == b:
                return ZERO
            if a == ONE:
                return self.gate("not", b)
            if b == ONE:
                return self.gate("not", a)
        out = self.input_width + len(self.gates)
        self.gates.append((op, a, b))
        return out

    def and_(self, *args):
        result = ONE
        for t in args:
            result = self.gate("and", result, t)
        return result

    def not_(self, a):
        return self.gate("not", a)

    def xor(self, a, b):
        return self.gate("xor", a, b)

    def or_(self, a, b):
        return self.not_(self.and_(self.not_(a), self.not_(b)))

    def eq(self, a, b):
        return self.and_(*(self.not_(self.xor(x, y)) for x, y in zip(a, b, strict=True)))

    def lt(self, a, b):
        less = ZERO
        for x, y in zip(a, b, strict=True):
            less = self.or_(self.and_(self.not_(x), y),
                            self.and_(self.not_(self.xor(x, y)), less))
        return less

    def plus(self, a, b, carry=ZERO):
        result = []
        for x, y in zip(a, b, strict=True):
            partial = self.xor(x, y)
            result.append(self.xor(partial, carry))
            carry = self.or_(self.and_(x, y), self.and_(partial, carry))
        return tuple(result)

    def minus(self, a, b):
        return self.plus(a, tuple(self.not_(x) for x in b), carry=ONE)

    def select(self, cond, a, b):
        other = self.not_(cond)
        return tuple(self.or_(self.and_(cond, x), self.and_(other, y))
                     for x, y in zip(a, b, strict=True))

    @staticmethod
    def wire(wires, index):
        if index == ZERO:
            return 0
        if index == ONE:
            return 1
        return wires[index]

    @staticmethod
    def operate(op, x, y):
        if op == "and":
            return x * y
        if op == "xor":
            return x + y - 2*x*y
        return 1-x

    def assignment(self, primary):
        wires = list(primary)
        for op, a, b in self.gates:
            wires.append(self.operate(op, self.wire(wires, a), self.wire(wires, b)))
        return tuple(wires)

    def indicator(self, wires, p):
        result = 1
        for j, (op, a, b) in enumerate(self.gates, self.input_width):
            expectation = self.operate(op, self.wire(wires, a), self.wire(wires, b))
            bit = wires[j]
            result = result * (bit*expectation + (1-bit)*(1-expectation)) % p
        return result


@dataclass
class Layer:
    name: str
    bools: Boolean
    word_width: int
    child_wires: tuple
    payload: object

    @property
    def assignment_width(self):
        return self.bools.input_width + len(self.bools.gates)

    @property
    def degree_bound(self):
        return 3 * len(self.bools.gates) + 16

    def at(self, parent, assignment, p):
        get = lambda index: self.bools.wire(assignment, index)
        factor = self.bools.indicator(assignment, p)
        factor = factor * equals_word(parent, assignment[:self.word_width], p) % p
        children = tuple(tuple(map(get, address)) for address in self.child_wires)
        return children, lambda values: factor * self.payload(get, values) % p


class Compiler:
    """Build the addressed Schur layers from a partition triple and a mask."""

    def __init__(self, source, table, inclusive):
        if not source.valid(table):
            raise ValueError("Mask mark must be an original table")
        self.source = source
        self.cell_width = max(1, source.degree.bit_length())
        self.board_width = self.cell_width * source.cell_count
        self.size = 1 << self.board_width
        self.width = self.board_width + 1
        self.word_width = 1 + 4 * self.width
        self.limit = 0
        for x in table:
            self.limit = (self.limit << self.cell_width) + x
        self.limit += bool(inclusive)

    def address(self, tag, i, e, u=0, v=0):
        w = self.width
        return (tag, *bits(i, w), *bits(e, w), *bits(u, w), *bits(v, w))

    def descriptor(self, joins):
        w = self.width
        primary = self.word_width + joins*w
        circuit = Boolean(primary)
        words = tuple(tuple(range(1 + i*w, 1 + (i+1)*w)) for i in range(4 + joins))
        return circuit, words

    def gram_payload(self, c, left, right):
        """Arithmetize one actual simple-root Gram entry on binary addresses."""
        source = self.source
        b, s = self.cell_width, self.source.cell_count
        stocks = [tuple(word[(s-1-cell)*b:(s-cell)*b] for cell in range(s))
                  for word in (left, right)]
        padded = b + s.bit_length() + 1
        valid = []
        for word, stock in zip((left, right), stocks):
            checks = [c.lt(word, c.constant(self.limit, self.width))]
            for rail, shape in enumerate(source.weights):
                for row, requested in enumerate(shape):
                    count = c.constant(0, padded)
                    for cell, coords in enumerate(source.positions):
                        if coords[rail] == row:
                            count = c.plus(count, (*stock[cell], *((ZERO,)*(padded-b))))
                    checks.append(c.eq(count, c.constant(requested, padded)))
            valid.append(c.and_(*checks))

        terms = []
        for rail, i, j in source.roots:
            if j != i + 1:
                continue
            edges = [(cell, (1 << ((s-1-cell+source.strides[rail])*b))
                            - (1 << ((s-1-cell)*b)))
                     for cell, coords in enumerate(source.positions) if coords[rail] == j]
            adjusted = [tuple(c.plus((*word, ZERO), c.constant(delta, self.width + 1))
                              for _, delta in edges) for word in (left, right)]
            for (cell_a, _), a in zip(edges, adjusted[0]):
                for (cell_b, _), b_word in zip(edges, adjusted[1]):
                    flag = c.and_(*valid, c.eq(a, b_word))
                    terms.append((flag, stocks[0][cell_a], stocks[1][cell_b]))
        return lambda get: sum(get(flag) * value_of(tuple(map(get, a))) * value_of(tuple(map(get, b_word)))
                               for flag, a, b_word in terms)

    def base(self):
        c, (i, e, u, v) = self.descriptor(0)
        bounds = c.and_(c.not_(u[-1]), c.not_(v[-1]))
        e0 = c.eq(e, c.constant(0, self.width))
        e1 = c.eq(e, c.constant(1, self.width))
        id_case = c.and_(0, e0, bounds, c.eq(u, v))
        gram_case = c.or_(c.not_(0), c.and_(0, e1, bounds, c.lt(i, u), c.lt(i, v)))
        entry = self.gram_payload(c, u, v)
        return Layer("literal input", c, self.word_width, (),
                     lambda get, values: get(id_case) + get(gram_case) * entry(get))

    def power(self):
        c, (i, e, u, v, z) = self.descriptor(1)
        h = (*e[1:], ZERO)
        k = c.plus(h, (e[0], *((ZERO,)*(self.width-1))))
        left = (ONE, *i, *h, *u, *z)
        raw = (ZERO, *i, *e, *u, *v)
        a = c.select(0, left, raw)
        b = (ONE, *i, *k, *z, *v)
        copy = c.and_(c.not_(0), c.eq(z, c.constant(0, self.width)))
        multiply = c.and_(0, c.not_(z[-1]))
        return Layer("dyadic power", c, self.word_width, (a, b),
                     lambda get, values: get(copy)*values[0] + get(multiply)*values[0]*values[1])

    def factor(self):
        c, (i, e, u, v, z, w) = self.descriptor(2)
        n = self.width
        r0 = c.eq(e, c.constant(0, n))
        r1 = c.eq(e, c.constant(1, n))
        split0 = c.eq(z, c.constant(0, n))
        split1 = c.eq(w, c.constant(0, n))
        valid = c.not_(i[-1])
        high = c.and_(valid, c.not_(r0), c.not_(r1),
                      c.not_(c.lt(c.constant(self.size, n), e)),
                      c.not_(z[-1]), c.not_(w[-1]), c.lt(i, z), c.lt(i, w))
        unit = c.and_(valid, r0, split0, split1)
        diagonal = c.and_(valid, r1, split0, split1)
        one_or_z = c.select(r1, i, z)
        a = (ZERO, *i, *e, *i, *one_or_z)
        b = (ONE, *i, *c.minus(e, c.constant(2, n)), *z, *w)
        children = (a, b, (ZERO, *i, *e, *w, *i))
        return Layer("signed Schur factor", c, self.word_width, children,
                     lambda get, values: get(unit) + get(diagonal)*values[0]
                     + get(high)*(2*get(e[0])-1)*values[0]*values[1]*values[2])

    def convolution(self, level):
        c, (i, e, u, v, z) = self.descriptor(1)
        n = self.width
        right_size = self.size >> level
        admissible = c.and_(c.lt(i, c.constant(right_size, n)),
                            c.not_(c.lt(c.constant(self.size, n), e)), c.not_(c.lt(e, z)))
        left = (ONE, ZERO, *i[:-1], *z, *u, *v)
        right = (ONE, ONE, *i[:-1], *c.minus(e, z), *u, *v)
        return Layer("balanced Schur product", c, self.word_width, (left, right),
                     lambda get, values: get(admissible) * values[0] * values[1])

    def layers(self):
        """Build all polynomially many locally checkable transition diagrams."""
        base, power, factor = self.base(), self.power(), self.factor()
        stages = (base, *((power,) * self.board_width), factor)
        return (*stages, *(self.convolution(i) for i in range(1, self.board_width + 1)))

    def budget(self, stages):
        return sum(layer.degree_bound * layer.assignment_width + 2*self.word_width
                   for layer in stages)

    def verify_coefficient(self, degree, claim, prime, stages, prover_for_layer, challenge):
        """Verify one actual coefficient using an untrusted interactive prover."""
        if degree == 0:
            return claim == 1
        if degree < 0 or degree > self.size:
            return claim == 0
        if prime <= self.budget(stages):
            raise ValueError("The challenge field is too small for the compiled degree budget")
        if not 0 <= claim < prime:
            return False
        point = self.address(1, 0, degree)
        try:
            for j in range(len(stages)-1, -1, -1):
                returned = reduce_layer(point, claim, prime, challenge, stages[j], prover_for_layer(j))
                if returned is None:
                    return j == 0
                point, claim = returned
        except Rejected:
            return False
        return False


def verify_survival(source, table, ranks, survives, prover, is_prime=aks_prime,
                    security_bits=32, challenge=randbelow):
    """Verify committed ranks with one uniformly sampled accepted prime.

    The primality callback must be an exact test. The prover is an interactive
    object. Each received field polynomial is checked against a fresh verifier
    challenge. Ranks and the survival claim are committed before prime sampling.
    """
    if (security_bits < 1 or not isinstance(survives, bool) or len(ranks) != 2
            or not source.valid(table)):
        return False
    if any(type(rank) is not int for rank in ranks):
        return False
    compilers = tuple(Compiler(source, table, included) for included in (False, True))
    earlier_limit = compilers[0].limit
    if not (0 <= ranks[0] <= earlier_limit and 0 <= ranks[1] <= earlier_limit + 1):
        return False
    if ranks[1] - ranks[0] != (0 if survives else 1):
        return False
    stages = tuple(compiler.layers() for compiler in compilers)
    budget = 2 * sum(compiler.budget(layering) for compiler, layering in zip(compilers, stages))
    size = compilers[0].size
    gamma = max(1, 3 * source.cell_count * source.degree**2)
    height = size * (size.bit_length() + gamma.bit_length()) + 1
    lower = 1 << (max(32, budget, height).bit_length() + security_bits + 6)
    prime = sample_prime(lower, security_bits, challenge, is_prime)
    if prime is None:
        return False
    residues = tuple(prover.residues(prime))
    if len(residues) != 4 or any(type(x) is not int or not 0 <= x < prime for x in residues):
        return False
    if not accepts_residues(earlier_limit, ranks, residues, survives):
        return False
    for i, (compiler, layering, rank) in enumerate(zip(compilers, stages, ranks)):
        for j in (0, 1):
            if not compiler.verify_coefficient(rank+j, residues[2*i+j], prime, layering,
                                               lambda layer: prover.layer(i, j, layer), challenge):
                return False
    return True
