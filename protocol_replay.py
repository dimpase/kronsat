"""Replay native wired Schur layers and a complete small public-coin return."""

from bisect import bisect_left
from functools import lru_cache
from random import Random

from compiler import Boolean, Compiler, Layer, ONE, ZERO, value_of
from original_return import Source
from public_coin import Rejected, brute_split, equals_word, line_point, multilinear, reduce_layer
from replay import principal_coefficients


def use_layer(layer, address, joins, p, read):
    wires = layer.bools.assignment((*address, *joins))
    get = lambda i: layer.bools.wire(wires, i)
    children = tuple(tuple(map(get, child)) for child in layer.child_wires)
    return layer.payload(get, tuple(read(a) for a in children)) % p


def native_boolean_replay():
    p = 1009
    checks = 0
    for shapes in [((1,),)*3, ((2,),)*3, ((1,1), (1,1), (2,)),
                   ((2,1),)*3, ((3,1), (3,1), (3,1))]:
        source = Source(shapes)
        t = tuple(source.tables())
        cols = [source.simple_column(table) for table in t]
        for cutoff in t:
            for inclusive in (False, True):
                c = Compiler(source, cutoff, inclusive)
                stages = c.layers()
                h, w = c.board_width, c.width
                active = t[:t.index(cutoff) + inclusive]
                cut = len(active)
                codes = [Compiler(source, v, False).limit for v in active]
                small = [[sum(x*cols[j].get(root, 0) for root, x in cols[i].items())
                          for j in range(cut)] for i in range(cut)]

                @lru_cache(maxsize=None)
                def eval_layer(level, address):
                    stage = stages[level]
                    tag = address[0]
                    i, e, u, v = (value_of(address[1+d*w:1+(d+1)*w]) for d in range(4))
                    if level == 0:
                        return use_layer(stage, address, (), p, None)
                    if level <= h:
                        terms = [(0,)] if tag == 0 else ([(u,)] if e <= 1 else [(z,) for z in codes])
                    elif level == h+1:
                        terms = [(0, 0)] if e <= 1 else [(z, q) for z in codes for q in codes]
                    else:
                        size = 1 << (level-h-1)
                        first = i*size
                        end = first+size
                        where = bisect_left(codes, first)
                        if where == len(codes) or codes[where] >= end:
                            return int(e == 0)
                        terms = [(z,) for z in range(e+1)]
                    return sum(use_layer(stage, address,
                                         tuple((number >> k) & 1 for number in joins for k in range(w)),
                                         p, lambda a: eval_layer(level-1, a))
                               for joins in terms) % p

                for degree, expected in enumerate(principal_coefficients(small)):
                    assert eval_layer(len(stages)-1, c.address(1, 0, degree)) == expected % p
                    checks += 1
                assert eval_layer(len(stages)-1, c.address(1, 0, cut+1)) == 0
                checks += 1
                eval_layer.cache_clear()
    return checks


class HonestDemo:
    def __init__(self, layer, prior, p):
        self.layer, self.prior, self.p = layer, prior, p

    def split(self, parent, partial, degree):
        def polynomial(q):
            children, pay = self.layer.at(parent, q, self.p)
            return pay(tuple(self.prior(point) for point in children))
        return brute_split(polynomial, self.layer.assignment_width, partial, degree, self.p)

    def children(self, parent, assignment, children):
        return tuple(self.prior(point) for point in children)

    def curve(self, children, degree):
        return [self.prior(line_point(children, x, self.p)) for x in range(degree + 1)]


def interactive_original_demo():
    source = Source(((1, 1), (1, 1), (2,)))
    a, b = tuple(source.tables())
    a, b = tuple(source.simple_column(t) for t in (a, b))
    p = 1009
    matrix = {(i, j): sum(x*right.get(root, 0) for root, x in left.items())
              for i, left in enumerate((a, b)) for j, right in enumerate((a, b))}
    assert matrix == {(0,0): 2, (0,1): 2, (1,0): 2, (1,1): 2}
    base_gates = Boolean(2)
    base = Layer("literal kept original Gram", base_gates, 2, (),
                 lambda get, values: multilinear(matrix, (get(0), get(1)), p))
    c = Boolean(2)
    oppose = c.not_(1)
    factor = Layer("positive diagonal and negative mixed return", c, 1,
                   ((ZERO, 1), (ONE, oppose)),
                   lambda get, values: (1-get(0))*(1-2*get(1))*values[0]*values[1])

    def check(claim, prover_type=HonestDemo):
        rng = Random(314159)
        challenge = lambda q: rng.randrange(q)
        prover = prover_type(factor, lambda q: multilinear(matrix, q, p), p)
        result = reduce_layer((0,), claim, p, challenge, factor, prover)
        return reduce_layer(*result, p, challenge, base, HonestDemo(base, None, p)) is None

    assert check(0)
    try:
        check(4)
    except Rejected:
        pass
    else:
        raise AssertionError("A discarded negative branch was accepted")

    class AlteredCurve(HonestDemo):
        def curve(self, children, degree):
            result = super().curve(children, degree)
            result[1] = (result[1] + 1) % self.p
            return result

    try:
        check(0, AlteredCurve)
    except Rejected:
        pass
    else:
        raise AssertionError("A changed signed child was accepted")
    return (4, -4), "terminal zero accepted, two altered receipts refused"


if __name__ == "__main__":
    print("compiled Schur coefficients", native_boolean_replay(), flush=True)
    print("public-coin original Gram", interactive_original_demo(), flush=True)
