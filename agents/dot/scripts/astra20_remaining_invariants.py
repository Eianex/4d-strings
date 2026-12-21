"""Gauge-invariant sextic restriction and exact D-flat family for R474 (8,19)."""

from itertools import permutations

from astra20_support_a import ALT, A, T, full_singlets, scan, sp

SUPPORT = (4, 8, 13, 19, 23, 24, 25, 26, 31, 32, 34, 37, 39, 42, 44, 51, 53, 54, 57, 65, 68, 70, 72)
# Squared magnitudes in quarters, at n34=0 and n34=1.
BASE = (2, 6, 42, 6, 2, 68, 31, 2, 8, 4, 0, 39, 2, 42, 59, 59, 4, 2, 11, 17, 2, 2, 2)
END = (2, 6, 50, 6, 2, 80, 37, 2, 8, 4, 4, 45, 2, 50, 69, 73, 4, 2, 13, 19, 2, 2, 2)
COLS = (
    ((1, 4, 5), (1, 4, 6), (2, 3, 6)),
    ((1, 3, 6), (1, 4, 6), (2, 4, 5)),
    ((2, 3, 5), (1, 4, 6), (1, 4, 6)),
)


def subset(f, w):
    cartan = [list(f.labels(r)) for r in f.simple]
    chain = [next(i for i, row in enumerate(cartan) if row.count(-1) <= 1)]
    while len(chain) < f.rank:
        chain.append(next(i for i, x in enumerate(cartan[chain[-1]]) if x == -1 and i not in chain))
    labels = f.labels(w)
    b = [0]
    for i in chain:
        b.append(b[-1] - labels[i])
    assert max(b) - min(b) <= 1
    return tuple(i + 1 for i, x in enumerate(b) if x > min(b))


def epsilon(indices):
    if len(set(indices)) != len(indices):
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(indices) for y in indices[i + 1 :])


def coefficient(tensors, slots, covectors):
    out = 0
    for u in permutations(tensors[0]):
        for a in permutations(tensors[1]):
            for b in permutations(tensors[2]):
                w = (*u, *a, *b)
                if tuple(w[i] for i in slots) == covectors:
                    out += (
                        epsilon(u)
                        * epsilon(a)
                        * epsilon(b)
                        * epsilon([w[i] for i in range(9) if i not in slots])
                    )
    return out


def column_space():
    compared = (
        (((1, 5, 6), (1, 4, 6), (2, 3, 6)), (1, 6, 6)),  # 33
        (((1, 4, 5), (1, 2, 3), (1, 4, 6)), (4, 1, 1)),  # 49
        (((1, 3, 6), (2, 5, 6), (1, 4, 6)), (1, 6, 6)),  # 55
    )
    rows = set()
    for slots in permutations(range(9), 3):
        values = []
        for (u, a, b), cov in (*((col, (4, 6, 1)) for col in COLS), *compared):
            copies = ((u, a, b),) if a == b else ((u, a, b), (u, b, a))
            values.append(
                sum(
                    coefficient(t, slots, cov) - coefficient(t, slots, (cov[1], cov[0], cov[2]))
                    for t in copies
                )
            )
        rows.add(tuple(values))
    first = {row[:3] for row in rows}
    assert all(a == b for a, b, _ in first)
    assert (12, 12, 0) in first and (0, 0, 24) in first
    assert all(x == z and x == -w for _, _, _, x, z, w in rows)
    # The previously nonzero terms fix a third tensor functional,
    # independent of the two here, not either of these coefficients.
    assert sp.Matrix(sorted(rows)).rank() == 3
    return len(first)


def check_spectrum(y, spec):
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    _, fs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    f3, f6 = fs[3], fs[5]
    rs = sp.Matrix([list(map(int, r)) for f in (f3, f6) for r in f.simple]).T
    piv = list(rs.T.rref()[1])
    inv = rs[piv, :].inv()

    def same_coset(w, z):
        d = sp.Matrix([a - b for a, b in zip(w, z, strict=True)])
        x = inv * d[piv, :]
        return all(q.is_integer for q in x) and rs * x == d

    cases = ((8, 10, 12, 13), (57, 62, 65), (31, 32, 33, 34), (49, 51, 53, 54, 55))
    for group, n in zip(cases, (18, 18, 20, 20), strict=True):
        w, k, h = v[group[0]]
        candidate = {
            z: m for (z, k0, h0), m in spec.items() if (k0, h0) == (k, h) and same_coset(z, w)
        }
        seen, pending = {w}, [w]
        for z in pending:
            for f in (f3, f6):
                for weight, root in zip(f.labels(z), f.simple, strict=True):
                    x = tuple(int(a - weight * b) for a, b in zip(z, root, strict=True))
                    if x not in seen:
                        seen.add(x)
                        pending.append(x)
        assert candidate == dict.fromkeys(seen, 1) and len(seen) == n
        assert all(v[i][0] in seen and v[i][1:] == (k, h) for i in group)
        assert all(not any(fs[i].labels(z)) for i in (0, 1, 2, 4, 6) for z in seen)
    for i, p, q in (
        (8, (1,), (1, 2, 3, 5, 6)),
        (10, (2,), (1, 2, 3, 4, 5)),
        (13, (3,), (1, 2, 3, 4, 5)),
        (62, (2,), (2, 3, 4, 5, 6)),
        (65, (3,), (2, 3, 4, 5, 6)),
    ):
        assert (subset(f3, v[i][0]), subset(f6, v[i][0])) == (p, q)
    assert (
        tuple(
            tuple(subset(f6, v[i][0]) for i in js)
            for js in ((31, 51, 54), (32, 51, 53), (34, 51, 51))
        )
        == COLS
    )
    print("Distinct contraction restrictions:", column_space(), "; rank two.", flush=True)
    assert SUPPORT == tuple(sorted((*ALT[0][0], 8, 19)))
    q = sp.Matrix([v[i][0] for i in SUPPORT]).T
    assert q * sp.Matrix(BASE) == q * sp.Matrix(END) == sp.zeros(24, 1)
    assert all(u > 0 or i == 34 for i, u in zip(SUPPORT, BASE, strict=True))
    assert min(END) > 0 and BASE[SUPPORT.index(34)] == 0
    d = {i: (a, b) for i, a, b in zip(SUPPORT, BASE, END, strict=True)}
    assert d[31] == (8, 8) and d[54] == (2, 2) and d[32] == d[53] == (4, 4)
    assert d[34] == (0, 4) and d[51] == (59, 73)
    roots = {tuple(map(int, r)) for f in fs for a in f.pos for r in (a, -a)}
    for j in SUPPORT:
        for i in SUPPORT:
            if i < j and v[i][1:] == v[j][1:]:
                assert tuple(a - b for a, b in zip(v[i][0], v[j][0], strict=True)) not in roots
    _, zero = scan(v, SUPPORT)
    assert not any(zero(d) for d in range(3, 7))
    print("zero-left-momentum batches, degrees 3–6:", [zero(k) for k in range(3, 7)], flush=True)


if __name__ == "__main__":
    check_spectrum(*full_singlets())
