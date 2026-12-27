"""Complete rational-affine matching of mixed/one-line E6 representatives.

Use the trusted local pickle from the toral script with E6_MARK=mixed or one-line.
The solver works over real Y: matching charges imposes rational affine
equalities; linear substitution and exact signed-multiset cancellation
exhaust all possibilities, without a norm or denominator bound.
"""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import partial

import sympy as sp
from opus_e6_repetition_embeddings import one
from opus_e6_repetition_hypercharge import TARGET, multiplets, signed_index

VALUES = {
    (1, 0, 1): {F(1, 6): 3},
    (1, 0, 0): {F(2, 3): -3, F(-1, 3): -3},
    (0, 0, 1): {F(-1, 2): 3, F(1, 2): -3},
    (0, 0, 0): {F(1): 3, F(-1): -3},
}


def frac(x):
    return F(int(x.p), int(x.q)) if hasattr(x, "q") else F(x)


def affine_forms(index, width, return_map=False):
    """First moments and the three uncancelled Q charges."""
    mom = {
        k: sp.Matrix([sum(z[i] * n for z, n in rs.items()) for i in range(width)])
        for k, rs in index.items()
    }
    keys = sorted(set(mom) | set(TARGET))
    a = sp.Matrix.vstack(*(mom.get(k, sp.zeros(width, 1)).T for k in keys))
    b = sp.Matrix([TARGET.get(k, 0) for k in keys])
    if a.rank() != a.row_join(b).rank():
        return None
    q = index[(1, 0, 1)]
    assert sum(q.values()) == 3
    if min(q.values()) > 0:
        a = a.col_join(sp.Matrix(list(q)))
        b = b.col_join(sp.Matrix([sp.Rational(1, 6)] * len(q)))
    if a.rank() != a.row_join(b).rank():
        return None
    v, p = a.gauss_jordan_solve(b)
    v0 = v.subs({t: 0 for t in p})
    d = v.jacobian(p)
    assert a * v0 == b and not any(a * d)
    # A residual form is the signed count of that affine Y function.
    # Subtract the SM signed distribution before searching.
    result = {}
    for k in set(index) | set(VALUES):
        r = Counter()
        for z, n in index.get(k, {}).items():
            z0 = sp.Matrix([z])
            form = tuple(map(frac, ((z0 * v0)[0], *tuple(z0 * d))))
            r[form] += n
        for x, n in VALUES.get(k, {}).items():
            r[(x,) + (F(0),) * d.cols] -= n
        r = {f: n for f, n in r.items() if n}
        assert sum(r.values()) == 0
        if r:
            result[k] = r
    return (result, v0, d) if return_map else result


def substitute(form, eq, j):
    # Solve eq[0] + sum(eq[i]*t_i) = 0 for variable j,
    # and remove it from every affine form.
    a = form[j] / eq[j]
    return tuple(x - a * y for i, (x, y) in enumerate(zip(form, eq, strict=True)) if i != j)


def reduce_case(cs, eq, j):
    new = {}
    for k, rs in cs.items():
        count = Counter()
        for form, n in rs.items():
            count[substitute(form, eq, j)] += n
        count = {f: n for f, n in count.items() if n}
        if count:
            new[k] = count
    return new


def choose(rs):
    # Each nonzero signed class must match at least one form of the
    # opposite sign. Distinct constant forms can never match.
    best = None
    for f, n in sorted(rs.items()):
        opts = set()
        for g, m in sorted(rs.items()):
            if n * m >= 0:
                continue
            e = tuple(x - y for x, y in zip(f, g, strict=True))
            if any(e[1:]):
                opts.add(e)
        key = (len(opts), bool(any(f[1:])), sum(x != 0 for x in f[1:]))
        if best is None or key < best[0]:
            best = (key, sorted(opts))
        if key[0] == 0:
            break
    assert best is not None
    return best[1]


def possible(cs):
    """Decision procedure. Every branch eliminates a variable exactly."""
    visited = set()
    nodes = 0

    def rec(state):
        nonlocal nodes
        nodes += 1
        if not state:
            return True
        key = tuple((k, tuple(sorted(rs.items()))) for k, rs in sorted(state.items()))
        if key in visited:
            return False
        # The strictly decreasing number of variables precludes a cycle.
        # Memoization is safe for an existence decision, not an enumeration
        # of all original parameterizations.
        k = min(state, key=lambda k: (len(state[k]), k))
        for eq in choose(state[k]):
            j = next(i for i, t in enumerate(eq[1:], 1) if t)
            if rec(reduce_case(state, eq, j)):
                return True
        visited.add(key)
        return False

    return rec(cs), nodes


def audit(job, variant="mixed"):
    roots, gross, nemb, passing, moment = {
        "mixed": (28, 320, 2096, 65, 50),
        "one-line": (36, 336, 14168, 225, 150),
    }[variant]
    a, groups, tested, _, best, good = one(job, expected_roots=roots)
    assert tested == nemb and best == 0 and len(good) == passing
    count = Counter()
    nodes = 0
    for color, weak, _ in good:
        width, out = multiplets(job, groups, color, weak, expected_gross=gross)
        cs = affine_forms(signed_index(out), width)
        if cs is None:
            count["first moments"] += 1
            continue
        found, n = possible(cs)
        nodes += n
        assert not found, (a, color, weak)
        count["all charges"] += 1
    assert count == {"first moments": passing - moment, "all charges": moment}
    print(a, count, "recursive nodes", nodes, flush=True)
    return count, nodes


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted local pickle generated with E6_MARK=mixed")
    parser.add_argument("--variant", choices=("mixed", "one-line"), default="mixed")
    args = parser.parse_args()
    with open(args.input, "rb") as f:
        data = pickle.load(f)
    assert len(data) == 8
    with ProcessPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(partial(audit, variant=args.variant), data))
    count = sum((x[0] for x in results), Counter())
    assert count == (
        {"first moments": 120, "all charges": 400}
        if args.variant == "mixed"
        else {"first moments": 600, "all charges": 1200}
    )
    print("All embeddings excluded:", count, "nodes", sum(x[1] for x in results), flush=True)
