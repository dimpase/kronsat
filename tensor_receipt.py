"""Deterministic exact verification of compressed, signed Krylov histories.

The input Gram has polynomial-width bit transfers for every triple. The code
checks a supplied compressed return. Its width and length vary with the cut.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from json import dumps

from original_return import add_scaled, factor_columns, solve


def row_image(row, matrix):
    result = {}
    for i, entries in matrix.items():
        if i in row:
            add_scaled(result, entries, row[i])
    return result


def col_image(matrix, column):
    return {i: v for i, entries in matrix.items()
            if (v := sum(a * column.get(j, 0) for j, a in entries.items()))}


def outer(left, right, width):
    return {i*width+j: a*b for i, a in left.items() for j, b in right.items()}


def tensor_matrix(left, right, in_width, out_width):
    return {i*in_width+j: outer(a, b, out_width)
            for i, a in left.items() for j, b in right.items()}


def transpose_matrix(matrix):
    result = {}
    for i, row in matrix.items():
        for j, value in row.items():
            result.setdefault(j, {})[i] = value
    return result


@dataclass(frozen=True)
class Train:
    letters: int
    widths: tuple
    start: dict
    layers: tuple
    end: dict

    def evaluate(self, word):
        row = self.start
        for layer, letter in zip(self.layers, word, strict=True):
            row = row_image(row, layer[letter])
        return sum(value * self.end.get(i, 0) for i, value in row.items())

    def scale(self, scalar):
        return Train(self.letters, self.widths, add_scaled({}, self.start, scalar), self.layers, self.end)

    def transpose(self):
        return Train(4, self.widths, self.start,
                     tuple(tuple(layer[i] for i in (0,2,1,3)) for layer in self.layers), self.end)


def add_trains(a, b):
    def stack(left, right, in_width, out_width):
        cross = {i+in_width: {j+out_width: value for j, value in row.items()}
                 for i, row in right.items()}
        return {**left, **cross}

    layers = tuple(tuple(stack(x, y, a.widths[k], a.widths[k+1])
                         for x, y in zip(first, second, strict=True))
                   for k, (first, second) in enumerate(zip(a.layers, b.layers, strict=True)))
    return Train(a.letters, tuple(i+j for i, j in zip(a.widths, b.widths, strict=True)),
                 {**a.start, **{i+a.widths[0]: x for i, x in b.start.items()}},
                 layers, {**a.end, **{i+a.widths[-1]: x for i, x in b.end.items()}})


def contract(a, b):
    """Matrix composition or matrix times vector."""
    b_is_matrix = b.letters == 4
    if a.letters != 4 or b.letters not in (2, 4):
        raise ValueError("Expected a bit operator followed by a vector or operator")
    layers = []
    for k, (left, right) in enumerate(zip(a.layers, b.layers, strict=True)):
        t = []
        for symbol in range(b.letters):
            row, col = divmod(symbol, 2) if b_is_matrix else (symbol, 0)
            value = {}
            for mid in (0, 1):
                idx = 2*mid+col if b_is_matrix else mid
                for i, values in tensor_matrix(left[2*row+mid], right[idx],
                                               b.widths[k], b.widths[k+1]).items():
                    record = value.setdefault(i, {})
                    add_scaled(record, values)
            t.append(value)
        layers.append(tuple(t))
    return Train(b.letters, tuple(i*j for i, j in zip(a.widths, b.widths, strict=True)),
                 outer(a.start, b.start, b.widths[0]), tuple(layers), outer(a.end, b.end, b.widths[-1]))


def independent(vectors):
    """A fixed rational elimination in the supplied order."""
    pivots = {}
    accepted = []
    for v in vectors:
        work = {i: Fraction(x) for i, x in v.items() if x}
        for i, old in pivots.items():
            if i in work:
                add_scaled(work, old, -work[i])
        if work:
            i = min(work)
            p = work[i]
            pivots[i] = {j: x/p for j, x in work.items()}
            accepted.append(v)
    return accepted


def suffix_bases(a):
    bank = [[a.end] if a.end else []]
    for layer in reversed(a.layers):
        bank.append(independent(col_image(matrix, tail) for matrix in layer for tail in bank[-1]))
    return tuple(reversed(bank))


def same(a, b):
    diff = add_trains(a, b.scale(-1))
    return not any(sum(x * v.get(i, 0) for i, x in diff.start.items())
                   for v in suffix_bases(diff)[0])


def gram_entry(a, b):
    row = outer(a.start, b.start, b.widths[0])
    for k, (left, right) in enumerate(zip(a.layers, b.layers, strict=True)):
        combined = {}
        for x, y in zip(left, right, strict=True):
            add_scaled(combined, row_image(row, tensor_matrix(x, y, b.widths[k], b.widths[k+1])))
        row = combined
    return sum(x * row.get(i, 0) for i, x in outer(a.end, b.end, b.widths[-1]).items())


def canonical(a):
    """Unique lex-first prefix basis of the function, with exact transitions."""
    bank = suffix_bases(a)

    def realize(actual, k):
        values = {}
        for i, v in enumerate(bank[k]):
            entry = sum(x * v.get(j, 0) for j, x in actual.items())
            if entry:
                values[i] = entry
        return values

    if not realize(a.start, 0):
        layers = tuple(tuple({} for _ in range(a.letters)) for _ in a.layers)
        return Train(a.letters, (1,) * len(a.widths), {}, layers, {})
    previous = [a.start]
    widths = [1]
    matrices = []
    for k, layer in enumerate(a.layers, 1):
        candidates = [row_image(v, m) for v in previous for m in layer]
        fingerprints = [realize(v, k) for v in candidates]
        index = {id(row): i for i, row in enumerate(fingerprints)}
        chosen = independent(fingerprints)
        pivots, _, _ = factor_columns(dict(enumerate(chosen)))
        output = [{} for _ in range(a.letters)]
        for j, fingerprint in enumerate(fingerprints):
            remaining = dict(fingerprint)
            coordinates = {}
            for i, (image, relation) in pivots.items():
                if i in remaining:
                    scale = remaining[i]
                    add_scaled(remaining, image, -scale)
                    add_scaled(coordinates, relation, scale)
            if remaining:
                raise ArithmeticError("The exact prefix span failed to return a row")
            row, symbol = divmod(j, a.letters)
            output[symbol][row] = coordinates
        matrices.append(tuple(output))
        previous = [candidates[index[id(row)]] for row in chosen]
        widths.append(len(previous))
    return Train(a.letters, tuple(widths), {0: Fraction(1)}, tuple(matrices),
                 {i: sum(x * a.end.get(j, 0) for j, x in v.items()) for i, v in enumerate(previous)})


def point_vector(word):
    return Train(2, (1,) * (len(word)+1), {0: 1},
                 tuple(({0:{0:1}}, {}) if x == 0 else ({}, {0:{0:1}}) for x in word), {0: 1})


def word_for(source, table):
    width = max(1, source.degree.bit_length())
    return tuple((x >> i) & 1 for x in reversed(table) for i in range(width))


def diagonal_transfers(source, cells, target):
    b = max(1, source.degree.bit_length())
    layers = []
    for cell in reversed(range(source.cell_count)):
        for i in range(b):
            z = 1 << i if cell in cells else 0
            layers.append(({0:{0:1}, 1:{1:1}}, {}, {}, {0:{0:1, 1:z}, 1:{1:1}}))
    return Train(4, (2,) * (len(layers)+1), {0: 1, 1: -target}, tuple(layers), {1:1})


def literal_mask(word, inclusive):
    layers = []
    for cut_bit in word:
        step = []
        for symbol in range(4):
            a, b = divmod(symbol, 2)
            step.append({old: {old if cut_bit == b else (0 if b < cut_bit else 2): 1}
                         for old in range(3)} if a == b else {})
        layers.append(tuple(step))
    return Train(4, (3,) * (len(word)+1), {1:1}, tuple(layers), {2:1} if inclusive else {1:1, 2:1})


def one_transfer(source, start, stop):
    b = max(1, source.degree.bit_length())
    layers = []
    for cell in reversed(range(source.cell_count)):
        for i in range(b):
            step = []
            for symbol in range(4):
                a, x = divmod(symbol, 2)
                matrix = {}
                for carry in (-1, 0, 1):
                    if i == 0:
                        if carry:
                            continue
                        addend = int(cell == stop) - int(cell == start)
                    else:
                        addend = carry
                    c, written = divmod(x + addend, 2)
                    if a == written and (i+1 != b or c == 0):
                        before, after = 2*(carry+1), 2*(c+1)
                        contribution = (x << i) if cell == start else 0
                        matrix[before] = {after:1, after+1:contribution} if contribution else {after:1}
                        matrix[before+1] = {after+1:1}
                step.append(matrix)
            layers.append(tuple(step))
    return Train(4, (6,) * (len(layers)+1), {2:1}, tuple(layers), {3:1})


@lru_cache(maxsize=4)
def unmasked_gram(source):
    gram = None
    for axis, weights in enumerate(source.weights):
        for i, weight in enumerate(weights):
            cells = {j for j, position in enumerate(source.positions) if position[axis] == i}
            d = diagonal_transfers(source, cells, weight)
            squared = contract(d, d)
            gram = squared if gram is None else add_trains(gram, squared)
    for axis, i, j in source.roots:
        if j != i+1:
            continue
        columns = [one_transfer(source, k, k-source.strides[axis])
                   for k, position in enumerate(source.positions) if position[axis] == j]
        a = columns[0]
        for additional in columns[1:]:
            a = add_trains(a, additional)
        a = canonical(a)
        gram = add_trains(gram, contract(a.transpose(), a))
    return canonical(gram)


@lru_cache(maxsize=16)
def masked_gram(source, table, inclusive):
    return canonical(add_trains(unmasked_gram(source), literal_mask(word_for(source, table), inclusive)))


def original_gram(source, table, inclusive=True):
    if not source.valid(table):
        raise ValueError("Mask mark must be a valid original table")
    return masked_gram(source, tuple(table), inclusive)


def checked_recurrence(source, table, history):
    """Return the unique first dependence when the supplied history is correct."""
    if len(history) < 2 or not source.valid(table):
        return None
    size = len(word_for(source, table))
    if any(vector.letters != 2 or len(vector.layers) != size for vector in history):
        return None
    gram = original_gram(source, table)
    if not same(history[0], point_vector(word_for(source, table))):
        return None
    for j, vector in enumerate(history):
        if canonical(vector) != vector:
            return None
        if j and not same(vector, contract(gram, history[j-1])):
            return None
    basis, last = history[:-1], history[-1]
    normal = [[gram_entry(a, b) for b in basis] for a in basis]
    rhs = [gram_entry(a, last) for a in basis]
    try:
        coefficients = solve(normal, rhs)
    except StopIteration:
        return None
    if gram_entry(last, last) != sum(a*b for a, b in zip(coefficients, rhs)):
        return None
    return coefficients


def verify_krylov(source, table, history, survives):
    coefficients = checked_recurrence(source, table, history)
    return coefficients is not None and (coefficients[0] == 0) == survives


def signed_lift(source, table, history, coefficients):
    """Read the settled highest vector from a previously checked recurrence."""
    if not coefficients or coefficients[0] != 0:
        raise ValueError("The checked return has no survivor")
    result = history[len(coefficients)-1]
    for j, value in enumerate(coefficients[1:]):
        if value:
            result = add_trains(result, history[j].scale(-value))
    anchor = result.evaluate(word_for(source, table))
    return canonical(result.scale(1 / Fraction(anchor)))


def encode_history(history):
    """Fixed byte encoding for canonical signed histories."""
    def rational(value):
        x = Fraction(value)
        return x.numerator, x.denominator

    def row(values):
        return [(i, rational(x)) for i, x in sorted(values.items()) if x]

    records = []
    for a in history:
        layers = [[[(i, row(entries)) for i, entries in sorted(m.items()) if entries]
                   for m in layer] for layer in a.layers]
        records.append((a.letters, a.widths, row(a.start), layers, row(a.end)))
    return dumps(records, separators=(",", ":")).encode("ascii")
