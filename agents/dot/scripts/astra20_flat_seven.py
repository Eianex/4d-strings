"""Degree-seven source contractions and a determinant bound on the R474 F6 support."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement

from astra20_flat_six import SUPPORT, A, F, T, charge_key, full_singlets, np, rank_bound, sp
from scipy.optimize import linear_sum_assignment

from strings4d.z6ii_flat import r_rule_allows

CANDIDATES = ((9, 0, 24, 44, 46, 51, 72), (42, 0, 27, 44, 46, 51, 66))


def source_candidates(v):
    index = defaultdict(list)
    for i, (q, t, _) in enumerate(v):
        index[q, t].append(i)
    for batch in combinations_with_replacement(SUPPORT, 6):
        q = tuple(-sum(row) for row in zip(*(v[i][0] for i in batch), strict=True))
        assert any(q)
        t = -sum(v[i][1] for i in batch) % 6
        for j in index[q, t]:
            fields = (j, *batch)
            if r_rule_allows([(1, *v[k][1:]) for k in fields]):
                yield fields


def check_contractions(v, singlets):
    _, fs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    hidden = [fs[i] for i in (0, 1, 3, 5, 6)]
    assert [f.rank for f in hidden] == [1, 1, 2, 5, 6]
    roots = sp.Matrix([list(map(int, a)) for f in hidden for a in f.simple]).T
    piv = list(roots.T.rref()[1])
    inverse = roots[piv, :].inv()

    def same_coset(z, w):
        d = sp.Matrix([a - b for a, b in zip(z, w, strict=True)])
        x = inverse * d[piv, :]
        return all(q.is_integer for q in x) and roots * x == d

    def orbit(w):
        seen, todo = {w}, [w]
        for x in todo:
            for f in hidden:
                for label, root in zip(f.labels(x), f.simple, strict=True):
                    z = tuple(int(a - label * b) for a, b in zip(x, root, strict=True))
                    if z not in seen:
                        seen.add(z)
                        todo.append(z)
        return Counter(seen)

    def subset(f, w):
        cartan = [f.labels(a) for a in f.simple]
        order = [next(i for i, row in enumerate(cartan) if row.count(-1) <= 1)]
        while len(order) < f.rank:
            order.append(
                next(i for i, q in enumerate(cartan[order[-1]]) if q == -1 and i not in order)
            )
        labels = f.labels(w)
        bits = np.cumsum([0] + [-labels[i] for i in order])
        bits -= min(bits)
        assert max(bits) <= 1
        return set(np.flatnonzero(bits) + 1)

    for k in sorted(set().union(*CANDIDATES)):
        w, t, r = v[k]
        char = Counter(
            {z: n for (z, t0, r0), n in singlets.items() if (t0, r0) == (t, r) and same_coset(z, w)}
        )
        assert orbit(w) == char  # a single minuscule product multiplet, no larger irrep
        assert not any(hidden[-1].labels(w))
    for terms in CANDIDATES:
        for f, n in zip(hidden[:3], (2, 2, 3), strict=True):
            sets = [subset(f, v[i][0]) for i in terms]
            assert all(len(s) <= 1 for s in sets)
            assert Counter(j for s in sets for j in s) == Counter(range(1, n + 1))
        f = hidden[3]
        subsets = [subset(f, v[i][0]) for i in (terms[0], 44, 46, 51)]
        assert list(map(len, subsets)) == [5, 5, 5, 3]
        assert {next(iter(set(range(1, 7)) - s)) for s in subsets[:3]} == subsets[3]
        assert all(not subset(f, v[i][0]) for i in terms if i not in (terms[0], 44, 46, 51))


def mass_graph(pos, neg, v, cap=12):
    a = [v[i] for i in SUPPORT]
    B = 18 * max(abs(x) for w, t, r in pos + neg + v for x in w) + 1

    def pack(w):
        return sum(u * B**i for i, u in enumerate(w))

    V = [pack(x[0]) for x in a]
    attempted = defaultdict(list)
    for i, x in enumerate(pos):
        for j, y in enumerate(neg):
            q, t = charge_key(x, y)
            attempted[-pack(q)].append((i, j, -t % 6))
    idx = range(len(a))

    def lists(n):
        d = defaultdict(list)
        for batch in combinations_with_replacement(idx, n):
            d[sum(V[i] for i in batch)].append(batch)
        return d

    lstore = {}
    edges = {}
    sizes = []
    for n in range(cap + 1):
        left = lstore.setdefault(n // 2, lists(n // 2)) if n // 2 not in lstore else lstore[n // 2]
        right = (
            lstore.setdefault(n - n // 2, lists(n - n // 2))
            if n - n // 2 not in lstore
            else lstore[n - n // 2]
        )
        for q, targets in attempted.items():
            if all((i, j) in edges for i, j, t in targets):
                continue
            for s, bs in left.items():
                rs = right.get(q - s)
                if not rs:
                    continue
                for L in bs:
                    for R in rs:
                        if L and R and L[-1] > R[0]:
                            continue
                        batch = L + R
                        t0 = sum(a[k][1] for k in batch) % 6
                        for i, j, t in targets:
                            if (
                                t == t0
                                and (i, j) not in edges
                                and r_rule_allows(
                                    [(1, *f[1:]) for f in (pos[i], neg[j], *(a[k] for k in batch))]
                                )
                            ):
                                edges[i, j] = batch
        g = np.array([[(i, j) in edges for j in range(len(neg))] for i in range(len(pos))])
        score = rank_bound(g)
        sizes.append(score)
    return sizes, edges


def certified_assignment(c):
    row, col = linear_sum_assignment(c)
    assert list(row) == list(range(len(c)))
    # Difference constraints on the row potentials. Matched equality
    # sets v[col[k]]=c[k,col[k]]-u[k].
    u = [0] * len(c)
    for _ in row:
        for i, k in ((i, k) for i in row for k in row):
            u[i] = min(u[i], u[k] + int(c[i, col[k]] - c[k, col[k]]))
    v = [0] * len(c)
    for k, j in zip(row, col, strict=True):
        v[j] = int(c[k, j]) - u[k]
    assert all(u[i] + v[j] <= c[i, j] for i in row for j in row)
    cost = sum(u) + sum(v)
    assert cost == int(c[row, col].sum())
    return cost, list(zip(row, col, strict=True))


def check():
    y, singlets = full_singlets()
    p, m, v = [
        sorted(k for k, n in singlets.items() for _ in range(n) if T.charge(k[0], y) == c)
        for c in (F(1, 2), -F(1, 2), 0)
    ]
    assert tuple(source_candidates(v)) == CANDIDATES
    check_contractions(v, singlets)
    print("both degree-seven candidates have gauge contractions", flush=True)
    sizes, edges = mass_graph(p, m, v)
    assert sizes[-5:] == [(304, 37), (338, 38), (363, 40), (369, 40), (399, 40)]
    c = np.array(
        [
            [len(edges[i, j]) if (i, j) in edges else 13 for j in range(len(m))]
            for i in range(len(p))
        ]
    )
    assert certified_assignment(c)[0] == 208
    print("degrees 10–14:", sizes[-5:], "determinant exponent lower bound:", 208, flush=True)


if __name__ == "__main__":
    check()
