"""Exterior-form invariant screen for first possible 10-pair mass at W7."""

from collections import Counter
from itertools import permutations, product

import sympy as sp
from opus_b46_su9_w5_effective import EX, EXT, SUP, TRI, model


def contract(form, v):
    out = Counter()
    for ix, c in form.items():
        for j, k in enumerate(ix):
            if v[k]:
                out[ix[:j] + ix[j + 1 :]] += (-1) ** j * c * v[k]
    return {i: x for i, x in out.items() if x}


def wed(a, b):
    out = Counter()
    for i, x in a.items():
        for j, y in b.items():
            if set(i) & set(j):
                continue
            s = (-1) ** sum(p > q for p in i for q in j)
            out[tuple(sorted(i + j))] += s * x * y
    return {k: x for k, x in out.items() if x}


def invariant(forms, vs, assign):
    fs = list(forms)
    for i, j in enumerate(assign):
        fs[j] = contract(fs[j], vs[i])
    z = {(): 1}
    for v in fs:
        z = wed(z, v)
    return z.get(tuple(range(9)), 0)


def screen():
    A, B, C, M, vevs, terms, column = model()

    def row(x):
        return {EXT[i]: v for i, v in enumerate(x) if v}

    identity = sp.eye(84)
    bg = {"t": row(C), "s": row(C * M)}
    # All SU9 invariants at W7 with 3 F and 4 anti84:
    # 3 delta contractions and the epsilon on the other 9 indices.
    for vv in [(0, 1), (0, 3), (3, 4)]:
        plus = EX[tuple(i for i in range(5) if i not in vv)]
        rows = []
        for k in range(5, 9):
            minus = EX[tuple(sorted(vv + (k,)))]
            varp = {"t": row(identity.row(plus)), "s": row(identity.row(plus) * M)}
            varm = {"t": row(identity.row(minus)), "s": row(identity.row(minus) * M)}
            cnt = Counter()
            witness = None
            for tri in TRI:
                if not all(i in SUP for i in tri):
                    continue
                vs = [vevs[i] for i in tri]
                for species in [("s", "t", "t", "t"), ("s", "s", "s", "t")]:
                    for assign in product(range(4), repeat=3):
                        val = 0
                        for i, j in permutations(range(4), 2):
                            fs = [bg[g] for g in species]
                            fs[i] = varp[species[i]]
                            fs[j] = varm[species[j]]
                            val += invariant(fs, vs, assign)
                        if val:
                            cnt[species] += 1
                            witness = (tri, species, assign, val)
            rows.append(sum(cnt.values()))
            print(
                "W7 effective anti84 mass",
                vv,
                k,
                "polynomial witnesses",
                dict(cnt),
                "example",
                witness,
                flush=True,
            )
        assert any(rows)
    print("W7 gauge polynomial nonzero exists; amplitude and F not computed", flush=True)


if __name__ == "__main__":
    screen()
