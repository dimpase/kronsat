"""Exact output-sensitive controls for signed dense-history certification."""

from original_return import Source, echelon, solve
from tensor_receipt import canonical, contract, gram_entry, original_gram
from tensor_receipt import encode_history, point_vector, signed_lift, verify_krylov, word_for


def history_for(source, table, gram, bound):
    history = [canonical(point_vector(word_for(source, table)))]
    for _ in range(bound):
        new = canonical(contract(gram, history[-1]))
        roots = [[gram_entry(a, b) for b in history] for a in history]
        rhs = [gram_entry(a, new) for a in history]
        c = solve(roots, rhs)
        history.append(new)
        if gram_entry(new, new) == sum(x*y for x, y in zip(c, rhs)):
            return history, c
    raise AssertionError("Incomplete cyclic subspace")


if __name__ == "__main__":
    count = 0
    for shapes in [((1,1),(1,1),(2,)), ((2,1),)*3, ((3,1),)*3]:
        src = Source(shapes)
        tables = tuple(src.tables())
        columns = {table: src.simple_column(table) for table in tables}
        _, survivors = echelon(columns)
        for table in tables:
            operator = original_gram(src, table)
            for r in tables:
                for s in tables:
                    code = tuple(2*a+b for a,b in zip(word_for(src,r),word_for(src,s)))
                    weight = sum(v*columns[s].get(q,0) for q,v in columns[r].items())
                    assert operator.evaluate(code) == weight + (r == s and r > table)
            history, c = history_for(src, table, operator, len(tables)+1)
            result = table in survivors
            assert verify_krylov(src, table, history, result)
            assert not verify_krylov(src, table, history, not result)
            assert not verify_krylov(src, table, history[:-1], result)
            assert encode_history(history) == encode_history([canonical(v) for v in history])
            if result:
                lift = signed_lift(src, table, history, c)
                coefficients = {t: lift.evaluate(word_for(src, t)) for t in tables}
                assert coefficients[table] == 1
                assert not any(x for t, x in coefficients.items() if t > table)
                rows = {root for column in columns.values() for root in column}
                assert all(sum(coefficients[t]*columns[t].get(root, 0) for t in tables) == 0
                           for root in rows)
                assert any(x < 0 for x in coefficients.values())
            print(shapes, "rank", len(c), "Gram width", max(operator.widths),
                  "history width", max(max(v.widths) for v in history), "survives", result,
                  flush=True)
            count += 1
    print("exact signed-history certificates", count, flush=True)
