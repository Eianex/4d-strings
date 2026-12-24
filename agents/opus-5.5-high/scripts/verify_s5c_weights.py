"""Second check of the weights of W in S5c (R6390), without the code of e6_dilaton_s5c.

Input: the stored charges of the 24 even fields (data/e6_v21_fields.json, through e6_v21.Table).
Weights 5p = 1, and 2 for the fields 38, 39, 40.
1. p = R_1 + (gauge charge), in exact fractions, R_1 = -r_1/6. So p counts R_1 on every term of W.
2. The integer combinations n (signs free) that keep the gauge charges, both H-momenta modulo
   picture changes and all the labels form a lattice; 5 p.n on it is a multiple of 15. So every
   term of W, at any order, has the weight of any other one modulo 3.
3. All the terms of order 3 to 8, by a plain meet in the middle on the charge vectors: number and
   weight. The mirror symmetry removes some of the terms listed here.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (one minute)
"""

import itertools
from collections import Counter, defaultdict

import numpy as np
import sympy as sp
from e6_v21 import GOAL, MOD, Table

E24 = [3, 5, 6, 7, 8, 9, 10, 11, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 33, 35, 38, 39, 40]
P5 = np.array([2 if i in (38, 39, 40) else 1 for i in E24])


def exact_solution(q, r):
    """(coefficient of R_1, exact?) with p = a R_1 + q.x over the rationals."""
    a = sp.Matrix(np.c_[-r[:, :1], q].tolist())
    a[:, 0] /= 6
    b = sp.Matrix([sp.Rational(int(x), 5) for x in P5])
    x = sp.Matrix(sp.symbols(f"x:{a.cols}"))
    s = sp.linsolve((a, b), *x)
    s = list(s)[0]
    return s[0], not s[0].free_symbols and a * sp.Matrix(s) == b


def step(q, r, lab):
    """gcd of 5 p.n over the integer n with q.n = 0, r.n = 0 mod 6, labels.n = 0."""
    from strings4d.front_a3 import _int_row_reduce
    mod = np.r_[6, 6, MOD[:6], 3]
    m = np.c_[q, r, lab]
    k, c = m.shape
    rows = np.c_[np.eye(k, dtype=int), P5, m]
    extra = np.zeros((len(mod), k + 1 + c), int)
    extra[:, k + 1 + q.shape[1]:] = np.diag(mod)
    # kernel of (n, l) -> n.m + l.mod: eliminate the columns of m first
    full = np.vstack([rows, extra])[:, ::-1]
    h, _, rank = _int_row_reduce(full.tolist())
    h = [x for x in h[:rank] if not any(x[:c])]
    return len(h), int(np.gcd.reduce([abs(int(x[c])) for x in h]))


def census(q, r, lab, a, top):
    out = {}
    v = np.c_[q, r % 6, lab % np.r_[MOD[:6], 3]]
    big = np.r_[np.zeros(q.shape[1], int), 6, 6, MOD[:6], 3]
    goal = np.r_[np.zeros(q.shape[1], int), 0, 0, GOAL % np.r_[MOD[:6], 3]]

    def norm(x):
        return tuple(int(t) % int(b) if b else int(t) for t, b in zip(x, big, strict=True))
    half = {k: defaultdict(list) for k in range(top - top // 2 + 1)}
    for k, table in half.items():
        for c in itertools.combinations_with_replacement(range(len(q)), k):
            table[norm(v[list(c)].sum(0))].append(c)
    for n in range(3, top + 1):
        found = set()
        for key, cs in half[n // 2].items():
            for d in half[n - n // 2].get(norm(goal - np.array(key)), ()):
                found |= {tuple(sorted(c + d)) for c in cs}
        ok = [c for c in found if (r[list(c)].sum(0) <= -6).all() and (
            1 in a[list(c)] or (3 in a[list(c)] and {2, 4} & set(a[list(c)].tolist())))]
        out[n] = [len(ok), dict(Counter(int(P5[list(c)].sum()) for c in ok))]
    return out


def main():
    t = Table()
    f = np.array(t.sing)[E24]
    q, r, a = t.q[f], t.r[f][:, :2], t.a[f]
    lab = t.disc[f].copy()
    one = exact_solution(q, r)
    assert one == (1, True), one
    two = step(q, r, lab)
    assert two[1] % 15 == 0, two
    three = census(q, r, lab, a, 8)
    assert all(w % 15 == 5 for _, c in three.values() for w in c)
    print("coefficient of R_1, exact:", one)
    print("rank of the lattice, step of 5 p.n:", two)
    print("order: terms, {5 p.n: number}:", three)
    return one, two, three


if __name__ == "__main__":
    main()
