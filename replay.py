"""Exact arithmetic checks of the original cochain and same-cut returns."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod

from original_return import CayleyCut, ComplexCertificate, Source, add_scaled, apply_columns
from original_return import echelon, inner, metric
from primality import aks_prime, linear_power
from schur_receipt import determinant_rail, exact_rank, exact_survivor, factor_coefficient, marked_prefixes
from schur_receipt import return_path, schur_coefficient


def partitions(total, bound=None):
    if total == 0:
        yield ()
        return
    for first in range(min(total, total if bound is None else bound), 0, -1):
        yield from ((first, *tail) for tail in partitions(total - first, first))


def sign(permutation):
    return (-1) ** sum(a > b for i, a in enumerate(permutation) for b in permutation[i + 1:])


@lru_cache(maxsize=None)
def character(shape, cycles):
    length = len(shape)
    delta = tuple(range(length - 1, -1, -1))
    target = tuple(x + y for x, y in zip(shape, delta))
    value = 0
    for permutation in permutations(range(length)):
        terms = {tuple(delta[i] for i in permutation): sign(permutation)}
        for cycle in cycles:
            next_terms = {}
            for exponent, coefficient in terms.items():
                for i in range(length):
                    if exponent[i] + cycle <= target[i]:
                        changed = exponent[:i] + (exponent[i] + cycle,) + exponent[i + 1:]
                        add_scaled(next_terms, {changed: coefficient})
            terms = next_terms
        value += terms.get(target, 0)
    return value


def kronecker(shapes, n):
    order = factorial(n)
    count = 0
    for cycle in partitions(n):
        z = prod(k ** cycle.count(k) * factorial(cycle.count(k)) for k in set(cycle))
        count += (order // z) * prod(character(shape, cycle) for shape in shapes)
    result, remainder = divmod(count, order)
    assert not remainder
    return result


def direct_laplace(source, label):
    table, marks = label
    result = {}
    for root in source.roots:
        axis, i, j = root
        for raised, a in source.raised(table, root):
            offset = source.strides[axis] * (j - i)
            for cell, coord in enumerate(source.positions):
                if coord[axis] == i and raised[cell]:
                    moved = list(raised)
                    moved[cell] -= 1
                    moved[cell + offset] += 1
                    add_scaled(result, {(tuple(moved), marks): a * raised[cell]})
    weight = source.root_weight(marks)
    beta = sum(source.weights[axis][i] - source.weights[axis][j] + j - i
               for axis, i, j in (source.roots[q] for q in marks))
    beta += Fraction(sum((a-b)**2 for r, t in zip(weight, source.weights)
                         for a, b in zip(r, t)), 2)
    add_scaled(result, {label: beta})
    return result


def full_complex_replay():
    counts = {"triples": 0, "cochains": 0, "paired": 0, "negative_paired_edges": 0,
              "negative_lift_terms": 0, "survivors": 0}
    for n in range(4):
        for shapes in product(partitions(n), repeat=3):
            source = Source(shapes)
            cert = ComplexCertificate.build(source)
            counts["triples"] += 1
            counts["cochains"] += sum(map(len, cert.basis))
            counts["paired"] += len(cert.pairing)
            counts["negative_paired_edges"] += sum(weight < 0 for _, _, weight in cert.pairing)
            counts["survivors"] += len(cert.positive_lifts)
            assert len(cert.positive_lifts) == kronecker(shapes, n), shapes
            terminal = list(cert.positive_lifts)
            for a, b, coefficient in cert.pairing:
                assert b in cert.forward[len(a[1])][a]
                assert cert.forward[len(a[1])][a][b] == coefficient
                terminal += [a, b]
            assert len(terminal) == len(set(terminal)) == sum(map(len, cert.basis))
            for k, bank in enumerate(cert.basis):
                for label in bank:
                    raw = {label: 1}
                    d = cert.forward[k][label]
                    if k + 1 < len(cert.basis):
                        assert not apply_columns(cert.forward[k + 1], d)
                    assert cert.laplace(k, raw) == direct_laplace(source, label)
                    h = cert.homotopy(k, raw)
                    left = apply_columns(cert.forward[k - 1], h) if k else {}
                    right = cert.homotopy(k + 1, d) if k + 1 < len(cert.basis) else {}
                    received = add_scaled(left, right)
                    expected = add_scaled(dict(raw), cert.positive_lifts.get(label, {}), -1) if k == 0 else raw
                    assert received == expected
            for vector in cert.positive_lifts.values():
                counts["negative_lift_terms"] += sum(x < 0 for x in vector.values())
                assert not apply_columns(cert.forward[0], vector)
    return counts


def cayley_replay():
    calls = 0
    visible_negative = None
    for shapes in [((2, 1),) * 3, ((1, 1), (1, 1), (2,)), ((3, 1), (3, 1), (3, 1))]:
        source = Source(shapes)
        cert = ComplexCertificate.build(source)
        scale = 2 * (3 * source.degree * max(0, source.degree - 1) + 1)
        labels = cert.basis[0]
        for i, label in enumerate(labels):
            original = {label: Fraction(1)}
            inc = CayleyCut(cert, 0, scale, labels[i + 1:])
            strict = CayleyCut(cert, 0, scale, labels[i:])
            live = inc.terminal(original)
            assert not strict.terminal(original)
            assert bool(live) == (label in cert.positive_lifts)
            if live:
                assert live[label] > 0 and inner(live, live) == inner(live, original)
                assert not apply_columns(cert.forward[0], live)
            state = original
            aggregate = {}
            paid = 0
            for age in range(3):
                next_state, receipt = inc.step(state)
                paid += inc.energy(receipt)
                add_scaled(aggregate, inc.synthesize(receipt), Fraction(2, scale))
                assert add_scaled(dict(state), next_state, -1) == add_scaled({}, inc.synthesize(receipt), Fraction(2, scale))
                assert paid == inner(original, original) - inner(next_state, next_state)
                assert add_scaled(dict(original), next_state, -1) == aggregate
                assert inc.terminal(next_state) == live
                for q, branch in enumerate(receipt):
                    for mark, value in branch.items():
                        if value < 0 and visible_negative is None:
                            visible_negative = dict(shapes=shapes, from_table=label[0],
                                                    age=age, branch=q, destination=mark, value=str(value))
                state = next_state
                calls += 1
    assert visible_negative is not None
    return calls, visible_negative


def four_index_replay():
    # All 64 marked root subsets of GL(4) occur on the actual one-rail source.
    source = Source(((4, 4, 4, 4), (16,), (16,)))
    cert = ComplexCertificate.build(source)
    count = 0
    assert not cert.positive_lifts
    for k, bank in enumerate(cert.basis):
        for label in bank:
            image = cert.laplace(k, {label: 1})
            assert image == direct_laplace(source, label) == {label: 120}
            if k+1 < len(cert.basis):
                assert not apply_columns(cert.forward[k+1], cert.forward[k][label])
            count += 1
    assert count == 64
    return count


def infinite_negative_replay():
    source = Source(((1, 1), (1, 1), (2,)))
    cert = ComplexCertificate.build(source)
    a, b = cert.basis[0]
    cut = CayleyCut(cert, 0, 14, (b,))
    state = {a: Fraction(1)}
    assert not cut.terminal(state)
    for age in range(7):
        state, receipt = cut.step(state)
        up, down, masked = receipt
        assert masked[b] < 0
        if age == 0:
            assert masked[b] == Fraction(-7, 67)
            altered = cut.synthesize((up, down, {b: -masked[b]}))
            correction = add_scaled(altered, cut.synthesize(receipt), -1)
            assert add_scaled({}, correction, Fraction(1, 7)) == {b: Fraction(2, 67)}
    return 7


def determinant_and_prime_replay():
    n = 64
    src = Source(((1,)*n, (1,)*n, (n,)))
    mark = tuple(int(i == j) for i in range(n) for j in range(n))
    assert determinant_rail(src, mark) == ((n, 1),)
    assert aks_prime(1009) and not aks_prime(1009**3)
    result = linear_power(7, 1009, 13)
    expected = [0]*13
    expected[0] = 7
    expected[1009 % 13] += 1
    assert result == expected
    return n


@dataclass
class CompactGram:
    data: list

    @property
    def size(self):
        return len(self.data)

    def entry(self, i, j):
        return self.data[i][j]


def principal_coefficients(matrix):
    n = len(matrix)
    answer = [1]
    for k in range(1, n + 1):
        count = 0
        for indices in combinations(range(n), k):
            for perm in permutations(range(k)):
                count += sign(perm) * prod(matrix[indices[i]][indices[perm[i]]] for i in range(k))
        answer.append(count)
    return answer


def schur_replay():
    count = 0
    negative_path = None
    p = 1009
    for n in range(1, 5):
        for shapes in product(partitions(n), repeat=3):
            src = Source(shapes)
            t = tuple(src.tables())
            originals = [src.simple_column(table) for table in t]
            all_columns = dict(zip(t, originals))
            _, lifts = echelon(all_columns)
            assert len(lifts) == kronecker(shapes, n)
            for table in t:
                assert src.table(src.address(table)) == table
            for size in (min(5, len(t)),):
                data = [[sum(a * originals[j].get(q, 0) for q, a in originals[i].items())
                         for j in range(size)] for i in range(size)]
                for k, expected in enumerate(principal_coefficients(data)):
                    result = schur_coefficient(CompactGram(data), k, p)
                    assert result == expected % p
                    count += 1
    src = Source(((1, 1), (1, 1), (2,)))
    t = tuple(src.tables())
    earlier, inc = marked_prefixes(src, t[-1])
    assert not exact_survivor(src, t[0])
    assert exact_survivor(src, t[-1])
    assert exact_rank(earlier) == exact_rank(inc) == 1
    pivot, later = map(src.address, t)
    negative_path, marks = return_path(inc, pivot, (later,))
    assert negative_path < 0 and marks[0][2] and marks[1][2]
    assert factor_coefficient(inc, pivot, 2, p) == negative_path % p
    return count, negative_path


if __name__ == "__main__":
    print("full cochain", full_complex_replay(), flush=True)
    print("four-index original bracket controls", four_index_replay(), flush=True)
    print("negative mask exits replayed", infinite_negative_replay(), "and first sign-flip effect 2/67", flush=True)
    ages, signed = cayley_replay()
    print("Cayley ages", ages, "negative original exit", signed, flush=True)
    coefficients, path = schur_replay()
    print("Schur coefficients", coefficients, "negative original Schur path weight", path, flush=True)
    print("determinant rail rank", determinant_and_prime_replay(), "and exact prime arithmetic controls", flush=True)
