"""Original marked Kronecker cochains, exact survivor bases, and Cayley returns.

Table addresses and incidence queries use polynomial bit time. The explicit
cochain constructor is an exact reference producer and can be exponential.
"""

from dataclasses import dataclass, field
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod


def add_scaled(target, source, scale=1):
    for key, item in source.items():
        value = target.get(key, 0) + scale * item
        if value:
            target[key] = value
        else:
            target.pop(key, None)
    return target


def apply_columns(columns, vector):
    result = {}
    for label, weight in vector.items():
        add_scaled(result, columns[label], weight)
    return result


def alternating_union(left, right):
    if set(left).intersection(right):
        return 0, ()
    sign = (-1) ** sum(a > b for a in left for b in right)
    return sign, tuple(sorted((*left, *right)))


class Source:
    """Actual polynomial variables with the three original torus weights."""

    def __init__(self, shapes):
        shapes = tuple(tuple(shape) for shape in shapes)
        if len(shapes) != 3:
            raise ValueError("Supply three partitions")
        self.degree = sum(shapes[0])
        for shape in shapes:
            if (sum(shape) != self.degree or any(type(x) is not int or x <= 0 for x in shape)
                    or tuple(sorted(shape, reverse=True)) != shape):
                raise ValueError("Supply three partitions of the same degree")
        self.shapes = shapes
        self.weights = tuple(shape or (0,) for shape in shapes)
        self.dimensions = tuple(map(len, self.weights))
        self.positions = tuple(product(*(range(r) for r in self.dimensions)))
        self.strides = (self.dimensions[1] * self.dimensions[2], self.dimensions[2], 1)
        self.cell_count = len(self.positions)
        self.address_count = comb(self.degree + self.cell_count - 1, self.cell_count - 1)
        self.roots = tuple((axis, i, j) for axis, r in enumerate(self.dimensions)
                           for i in range(r) for j in range(i + 1, r))
        self.root_index = {root: i for i, root in enumerate(self.roots)}

    def margins(self, table):
        weight = [[0] * r for r in self.dimensions]
        for label, count in zip(self.positions, table):
            for axis, i in enumerate(label):
                weight[axis][i] += count
        return tuple(map(tuple, weight))

    def valid(self, table):
        return (len(table) == self.cell_count and all(type(x) is int and x >= 0 for x in table)
                and self.margins(table) == self.weights)

    def address(self, table):
        if len(table) != self.cell_count or any(x < 0 for x in table) or sum(table) != self.degree:
            raise ValueError("The table does not have an original composition address")
        rank, remaining = 0, self.degree
        for i, value in enumerate(table[:-1]):
            slots = self.cell_count - i - 1
            rank += comb(remaining + slots, slots) - comb(remaining - value + slots, slots)
            remaining -= value
        return rank

    def table(self, address):
        if not 0 <= address < self.address_count:
            raise IndexError(address)
        remaining = self.degree
        result = []
        for slots in range(self.cell_count - 1, 0, -1):
            base = comb(remaining + slots, slots)
            left, right = 0, remaining
            while left < right:
                t = (left + right + 1) // 2
                if base - comb(remaining - t + slots, slots) <= address:
                    left = t
                else:
                    right = t - 1
            address -= base - comb(remaining - left + slots, slots)
            remaining -= left
            result.append(left)
        return tuple((*result, remaining))

    def tables(self, weight=None):
        weight = self.weights if weight is None else weight
        if any(x < 0 for axis in weight for x in axis):
            return
        remain = [list(axis) for axis in weight]
        current = [0] * self.cell_count
        last_cell = [[max(p for p, label in enumerate(self.positions) if label[axis] == i)
                      for i in range(r)] for axis, r in enumerate(self.dimensions)]

        def visit(p):
            if p == self.cell_count:
                yield tuple(current)
                return
            label = self.positions[p]
            bounds = [remain[axis][coordinate] for axis, coordinate in enumerate(label)]
            low = max((bounds[axis] for axis, coordinate in enumerate(label)
                       if last_cell[axis][coordinate] == p), default=0)
            for value in range(low, min(bounds) + 1):
                current[p] = value
                for axis, coordinate in enumerate(label):
                    remain[axis][coordinate] -= value
                yield from visit(p + 1)
                for axis, coordinate in enumerate(label):
                    remain[axis][coordinate] += value

        yield from visit(0)

    def raised(self, table, root):
        axis, i, j = root
        stride = self.strides[axis] * (j - i)
        for index, label in enumerate(self.positions):
            count = table[index]
            if count and label[axis] == j:
                changed = list(table)
                changed[index] -= 1
                changed[index - stride] += 1
                yield tuple(changed), count

    def simple_column(self, table):
        """Polynomial-time actual incidence entry provider for the verifier."""
        if not self.valid(table):
            return {}
        return {(root, raised): count for root in self.roots if root[2] == root[1] + 1
                for raised, count in self.raised(table, root)}

    def root_weight(self, marks):
        weight = [list(axis) for axis in self.weights]
        for q in marks:
            axis, i, j = self.roots[q]
            weight[axis][i] += 1
            weight[axis][j] -= 1
        return tuple(map(tuple, weight))

    def differential(self, label):
        table, marks = label
        result = {}
        for q, root in enumerate(self.roots):
            sign, target_marks = alternating_union((q,), marks)
            if sign:
                for target, count in self.raised(table, root):
                    add_scaled(result, {(target, target_marks): count}, sign)
        for pos, q in enumerate(marks):
            axis, i, j = self.roots[q]
            rest = marks[:pos] + marks[pos + 1:]
            for k in range(i + 1, j):
                pair = (self.root_index[axis, i, k], self.root_index[axis, k, j])
                sign, target_marks = alternating_union(pair, rest)
                if sign:
                    add_scaled(result, {(table, target_marks): sign}, (-1) ** (pos + 1))
        return result

    def cochains(self):
        for k in range(len(self.roots) + 1):
            yield tuple(sorted((table, marks)
                               for marks in combinations(range(len(self.roots)), k)
                               for table in self.tables(self.root_weight(marks))))


@lru_cache(maxsize=4096)
def metric(label):
    table, _ = label
    return prod(factorial(a) for a in table)


def inner(a, b):
    return sum(x * b.get(t, 0) * metric(t) for t, x in a.items())


def adjoint(columns, target_labels):
    result = {label: {} for label in target_labels}
    for source, col in columns.items():
        for target, value in col.items():
            result[target][source] = Fraction(value * metric(target), metric(source))
    return result


def factor_columns(columns):
    """Retain a triangular factorization in the original column addresses."""
    pivots, chosen, lifts = {}, [], {}
    for label, raw in columns.items():
        col = {row: Fraction(x) for row, x in raw.items()}
        lifted = {label: Fraction(1)}
        for row, (image, relation) in pivots.items():
            if row in col:
                value = col[row]
                add_scaled(col, image, -value)
                add_scaled(lifted, relation, -value)
        if col:
            pivot = min(col)
            scale = col[pivot]
            pivots[pivot] = ({row: x / scale for row, x in col.items()},
                             {source: x / scale for source, x in lifted.items()})
            chosen.append(label)
        else:
            lifts[label] = lifted
    return pivots, tuple(chosen), lifts


def echelon(columns):
    """Choose original independent columns and give signed triangular lifts."""
    _, chosen, lifts = factor_columns(columns)
    return chosen, lifts


def solve(matrix, rhs):
    """Exact solve of a nonsingular square matrix with one right-hand side."""
    n = len(matrix)
    rows = [[Fraction(a) for a in row] + [Fraction(value)] for row, value in zip(matrix, rhs)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if rows[i][k])
        rows[pivot], rows[k] = rows[k], rows[pivot]
        pivot_row = rows[k]
        value = pivot_row[k]
        rows[k] = [a / value for a in pivot_row]
        for i, row in enumerate(rows):
            if i != k and row[k]:
                value = row[k]
                rows[i] = [a - value * b for a, b in zip(row, rows[k])]
    return [row[-1] for row in rows]


def support_matching(columns, targets):
    """One deterministic supported match of an invertible marked minor."""
    admitted = set(targets)
    match = {}
    for start in columns:
        earlier = {start: None}
        reached = set()
        todo = [start]
        for label in todo:
            for row in sorted(columns[label]):
                if row not in admitted or row in reached:
                    continue
                reached.add(row)
                if row not in match:
                    while earlier[label] is not None:
                        prior, displaced = earlier[label]
                        match[row] = label
                        label, row = prior, displaced
                    match[row] = label
                    break
                occupant = match[row]
                if occupant not in earlier:
                    earlier[occupant] = (label, row)
                    todo.append(occupant)
            else:
                continue
            break
        else:
            raise ArithmeticError("No supported augmenting path in the minor")
    return tuple((col, row, columns[col][row]) for row, col in sorted(match.items()))


@dataclass
class ComplexCertificate:
    basis: tuple
    forward: tuple
    reverse: tuple
    active: tuple
    free: tuple
    pairing: tuple
    positive_lifts: dict
    _minor_factors: dict = field(default_factory=dict, repr=False)

    @classmethod
    def build(cls, source):
        basis = tuple(source.cochains())
        forward = tuple({label: source.differential(label) for label in bank} for bank in basis)
        reverse = ({},) + tuple(adjoint(a, b) for a, b in zip(forward, basis[1:]))
        active = []
        free = []
        grade_zero = {}
        for k, columns in enumerate(forward):
            chosen, lifts = echelon(columns)
            active.append(chosen)
            free.append(tuple(lifts))
            if k == 0:
                grade_zero = lifts
        pairing = []
        for k, (A, B) in enumerate(zip(active, free[1:])):
            minor = {x: forward[k][x] for x in A}
            if len(A) != len(B):
                raise ArithmeticError("Unexpected positive-degree cohomology")
            pairing.extend(support_matching(minor, B))
        return cls(basis, forward, reverse, tuple(active), tuple(free),
                   tuple(pairing), grade_zero)

    def homotopy(self, degree, vector):
        if degree == 0:
            return {}
        free = self.free[degree]
        if degree not in self._minor_factors:
            admitted = set(free)
            columns = {x: {y: value for y, value in self.forward[degree - 1][x].items() if y in admitted}
                       for x in self.active[degree - 1]}
            pivots, _, dependent = factor_columns(columns)
            if dependent:
                raise ArithmeticError("An expected exact cochain minor is singular")
            self._minor_factors[degree] = pivots
        remaining = {y: vector[y] for y in free if y in vector}
        result = {}
        for y, (column, signed_source) in self._minor_factors[degree].items():
            if y in remaining:
                value = remaining[y]
                add_scaled(remaining, column, -value)
                add_scaled(result, signed_source, value)
        if remaining:
            raise ArithmeticError("A restricted original cochain was not returned")
        return result

    def laplace(self, degree, vector):
        values = {}
        if degree + 1 < len(self.basis):
            up = apply_columns(self.forward[degree], vector)
            add_scaled(values, apply_columns(self.reverse[degree + 1], up))
        if degree > 0:
            down = apply_columns(self.reverse[degree], vector)
            add_scaled(values, apply_columns(self.forward[degree - 1], down))
        return values


class CayleyCut:
    """Exact finite reference for one masked Gram–Schur return."""

    def __init__(self, cert, degree, scale, masked=()):
        self.cert, self.degree = cert, degree
        self.scale = scale
        self.labels = cert.basis[degree]
        self.masked = frozenset(masked)
        mask = self.masked
        columns = []
        for y in self.labels:
            column = cert.laplace(degree, {y: 1})
            if y in mask:
                add_scaled(column, {y: 1})
            columns.append(column)
        self.laplace = tuple(columns)
        self.system = [[Fraction(column.get(x, 0), scale) + (x == y)
                        for y, column in zip(self.labels, columns)] for x in self.labels]

    def step(self, original):
        x = [original.get(t, 0) for t in self.labels]
        solved = solve(self.system, x)
        q = {t: value for t, value in zip(self.labels, solved) if value}
        next_vector = add_scaled({}, q, 2)
        add_scaled(next_vector, original, -1)
        up = apply_columns(self.cert.forward[self.degree], q)
        down = apply_columns(self.cert.reverse[self.degree], q) if self.degree else {}
        mask = {t: value for t, value in q.items() if t in self.masked}
        return next_vector, (up, down, mask)

    def energy(self, receipt):
        return Fraction(4, self.scale) * sum(inner(vector, vector) for vector in receipt)

    def synthesize(self, receipt):
        up, down, mask = receipt
        result = dict(mask)
        if self.degree + 1 < len(self.cert.basis):
            add_scaled(result, apply_columns(self.cert.reverse[self.degree + 1], up))
        if self.degree > 0:
            add_scaled(result, apply_columns(self.cert.forward[self.degree - 1], down))
        return result

    def terminal(self, original):
        """Apply a Fischer orthogonal projector through an exact kernel basis."""
        columns = dict(zip(self.labels, self.laplace))
        _, lifts = echelon(columns)
        vectors = list(lifts.values())
        gram = [[inner(a, b) for b in vectors] for a in vectors]
        coeff = solve(gram, [inner(a, original) for a in vectors])
        return apply_columns(dict(enumerate(vectors)), {i: a for i, a in enumerate(coeff) if a})
