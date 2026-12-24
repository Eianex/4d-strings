"""Matter content of S5c from the charges, matter parities, and the pairs that the maximal subsets
without W can make heavy at any order (second code, rules of s5c_check_rules.py).

With "strict" every zero needs an exact proof; a zero without one is counted as a mass, so the
numbers of heavy pairs are upper bounds. Run: python FILE [--save]
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
import sympy as sp
from s5c_check_certify import in_lattice, proof
from s5c_check_exact import OUT, subset
from s5c_check_rules import B1, B2, B3, DATA, E24, FIELDS, SING, TRACE, D, K, P, Q, R, Rules
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

GI = np.array(D["gi"])
COL, WEAK, HID = (np.array(D[k]).reshape(-1, 14) for k in ("colour roots", "weak root",
                                                           "hidden roots"))
E = [SING[i] for i in E24]


def dynkin(roots):
    a, b = next((x, y) for x, y in itertools.permutations(roots, 2)
                if (x + y).any() and x @ GI @ y < -1e-6)
    return np.array([np.round(2 * Q @ GI @ r / (r @ GI @ r)).astype(int) for r in (a, b)]).T


C, HI = dynkin(COL), dynkin(HID)
T3 = np.round(2 * Q @ GI @ WEAK[0] / (WEAK[0] @ GI @ WEAK[0])).astype(int)
NULL = sp.Matrix(np.r_[Q[E], COL, WEAK, HID].tolist()).nullspace()
assert len(NULL) == 1                                       # hypercharge is the only U(1) left
Y = Q @ np.array(NULL[0].T.tolist()[0], float)
ONE = next(tuple(c) for c, t in zip(C, T3, strict=True) if t == 1 and any(c))


def orient():
    """(triplet weights, 6Y) with Q = (3, 2)_1/6 net."""
    x = Counter((tuple(c), round(float(y), 6)) for c, t, y in zip(C, T3, Y, strict=True)
                if t == 1 and any(c))
    for w3 in (((1, 0), (-1, 1), (0, -1)), ((0, 1), (1, -1), (-1, 0))):
        for y in {y for _, y in x}:
            if x[w3[0], y] - x[tuple(-t for t in w3[0]), -y] == 3:
                yield w3, Y / y


def fields_of(y6, w3):
    """One colour and weak component of every multiplet: {name: indices}, copies repeated."""
    y = np.round(y6).astype(int)
    bar = tuple(-t for t in w3[0])

    def pick(q, c, t):
        return [i for i in range(len(Q)) if (y[i], tuple(C[i]), T3[i]) == (q, c, t)
                and not HI[i].any() for _ in range(FIELDS[i][2])]
    o = (0, 0)
    return {"Q": pick(1, w3[0], 1), "u": pick(-4, bar, 0), "e": pick(6, o, 0),
            "D": pick(-2, w3[0], 0), "d": pick(2, bar, 0), "H": pick(3, o, 1),
            "L": pick(-3, o, -1), "Hm": pick(3, o, -1)}


def vectors():
    """Labels of the fields, of W and of what is free (picture changes, moduli, roots)."""
    f = np.c_[Q, K, R[:, 0], R[:, 1], P]
    z = np.zeros(23, int)

    def row(**kw):
        x = z.copy()
        for k, v in kw.items():
            x[slice(*{"q": (0, 14), "k": (14, 15), "r1": (15, 16), "r2": (16, 17), "pa": (17, 19),
                      "pd": (19, 23)}[k])] = v
        return x
    rel = [row(k=6), *(row(q=r) for r in (*COL, *WEAK, *HID)), *(row(r2=6, pa=6 * b) for b in B2),
           *(row(r1=6, pd=6 * b) for b in B1), *(row(pd=6 * b) for b in B3)]
    return f, row(r1=-6, r2=-6), np.array(rel)


def hermite(rows):
    rows, out = [list(map(int, r)) for r in rows], []
    for c in range(len(rows[0])):
        piv = [r for r in rows if r[c]]
        rows = [r for r in rows if not r[c]]
        while len(piv) > 1:
            piv.sort(key=lambda r: abs(r[c]))
            p, new = piv[0], [piv[0]]
            for r in piv[1:]:
                k = r[c] // p[c]
                r = [x - k * y for x, y in zip(r, p, strict=True)]
                (new if r[c] else rows).append(r)
            piv = new
        out += piv
    return out


def coords(h, v):
    v, out = [int(x) for x in v], []
    for r in h:
        c = next(i for i, x in enumerate(r) if x)
        k, m = divmod(v[c], r[c])
        assert not m
        out.append(k)
        v = [x - k * y for x, y in zip(v, r, strict=True)]
    assert not any(v)
    return out


def characters():
    """All the Z2 characters of the rules: rows (values on the fields, value on W)."""
    f, w, rel = vectors()
    h = hermite([*f, w, *rel])
    m = np.array([coords(h, x) for x in rel]) % 2
    x = np.array([coords(h, x) for x in [*f, w]]) % 2
    n, piv = m.shape[1], []
    m = m.copy()
    for c in range(n):
        i = next((i for i in range(len(piv), len(m)) if m[i, c]), None)
        if i is None:
            continue
        j = len(piv)
        m[[i, j]] = m[[j, i]]
        for t in range(len(m)):
            if t != j and m[t, c]:
                m[t] ^= m[j]
        piv.append(c)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for c in free:
        y = np.zeros(n, int)
        y[c] = 1
        for j, p in enumerate(piv):
            y[p] = m[j, c]
        basis.append(y)
    for z in itertools.product((0, 1), repeat=len(basis)):
        yield x @ (np.array(z) @ np.array(basis) % 2) % 2


def flat(on):
    """(largest set that a D-flat direction turns on, rank of its charges)."""
    n = len(on)
    if not n:
        return [], 0
    q = Q[[SING[i] for i in on]]
    s = linprog(np.r_[np.zeros(n), -np.ones(n), 0], A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)],
                b_ub=np.zeros(n), A_eq=np.c_[q.T, np.zeros((14, n)), TRACE], b_eq=np.zeros(14),
                bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)])
    if s.status:
        return [], 0
    on = [i for i, x in zip(on, s.x[n:2 * n], strict=True) if x > .5]
    return on, int(np.linalg.matrix_rank(Q[[SING[i] for i in on]]))


def parities(role):
    out = {}
    visible = [i for i in range(52) if not HI[SING[i]].any()]
    hid3 = [i for i in range(len(Q)) if HI[i].any() and not C[i].any() and not T3[i]
            and abs(Y[i]) < 1e-6]
    for x in characters():
        if not (x[role["Q"] + role["u"] + role["e"]] == 1).all():
            continue
        n = {k: Counter(x[role[k]].tolist()) for k in "DdHL"}
        if any(n[b][0] != n[a][0] or n[b][1] != n[a][1] + 3 for a, b in ("Dd", "HL")):
            continue
        even = tuple(i for i in visible if x[SING[i]] == 0)
        out.setdefault((int(x[-1]), even), (flat(even)[1], sorted(Counter(
            x[hid3].tolist()).items())))
    return out


def heavy(on, blocks, strict, n2, exact=False):
    out, how = [], Counter()
    for a, b in blocks:
        m = np.zeros((len(a), len(b)), int)
        for (i, x), (j, y) in itertools.product(enumerate(a), enumerate(b)):
            r = Rules([SING[t] for t in on], strict, n2)
            m[i, j] = r.solve((x, y)) is not None
            if exact and not m[i, j]:
                how[why := str(proof(r, (x, y)))] += 1
                m[i, j] = why == "None"                 # undecided: counted as heavy (upper bound)
        out.append(int((maximum_bipartite_matching(csr_matrix(m)) >= 0).sum()))
    return tuple(out), how


def main(save):
    for w3, y6 in orient():
        role = fields_of(y6, w3)
        if [len(role[k]) for k in "Que"] == [3, 3, 3]:
            break
    print({k: len(v) for k, v in role.items()})
    par, rows = parities(role), []
    for (w, even), v in sorted(par.items(), key=lambda t: (t[0][0], -t[1][0], -len(t[0][1]))):
        rows.append([w, len(even), *v])
        print("W odd" if w else "W even", len(even), "even singlets, D-flat rank", v[0],
              "parity of the hidden triplets", v[1], "= E24" if list(even) == E24 else "")
    # parity of the visible pairs under the character of E24
    x = next(x for x in characters() if not x[-1] and tuple(
        i for i in range(52) if not HI[SING[i]].any() and x[SING[i]] == 0) == tuple(E24)
        and (x[role["Q"]] == 1).all())
    blocks = [([i for i in dict.fromkeys(role[a]) if x[i] == s],
               [i for i in dict.fromkeys(role[b]) if x[i] == s]) for a, b in ("Dd", "HL")
              for s in (0, 1)]
    print("blocks (D even, D odd, H even, H odd):", [[len(a), len(b)] for a, b in blocks], blocks)
    out = {"parities": rows, "blocks": blocks}
    data = json.loads(OUT.read_text())
    for name, strict, n2 in (("strict, N=2 rule", True, True), ("classes, no N=2 rule", False,
                                                                False)):
        res, memo, how = Counter(), {}, Counter()
        for b in data[name]["maximal"]:
            on, rk = flat([E24[j] for j in subset(b)])
            if rk < 8:
                res["no D-flat" if not on else "extra U(1)"] += 1
                continue
            if tuple(on) not in memo:
                memo[tuple(on)], h = heavy(on, blocks, strict, n2, strict)
                how += h
            res["hypercharge only"] += 1
            res[str(memo[tuple(on)])] += 1
        print(name, dict(res), "zeros proved:", dict(how), flush=True)
        out[name] = dict(res)
    if save:
        (DATA / "s5c_check_pairs.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    assert in_lattice
    main("--save" in sys.argv)
