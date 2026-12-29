# ruff: noqa: E501, E741
r"""Complete list of the order-6 shifts V on N(A2^12) minus an A2 with an unbroken A2 (colour, put at position 0) and at least one more unbroken A1  (task sixth-lattices)

6V in L, V^2 in Z/3, up to the Weyl group, translations by L* and the monomial automorphisms of the Golay code that fix the removed letter.
The class of 6V is a code word c with c_0 = 0: letters 600, 330, 411, 222 where c = 0, letters 510, 420, 321 (orientation fixed by the class) where c is not 0.
Run: python FILE OUT.txt | python FILE test OUT.txt
"""
import itertools
import sys

import nosusy_e6_engine as E
import numpy as np
from nosusy_e6_list import moves
from sixth_lattices_engine import EXTRA, golay, monomials

LAB = E.comp("A2")[4]
NUM = {x[0]: i for i, x in enumerate(LAB)}
CLS = np.array([x[2] for x in LAB])
SQ = np.array([x[1] @ x[1] for x in LAB])
ROT, CON = moves("A2")
ROT = np.array(ROT)
COL = NUM[6, 0, 0]
A1 = {i for i, x in enumerate(LAB) if x[0].count(0) == 1}
BASE = 28 ** np.arange(9, -1, -1)


def setup():
    C = golay()
    tr = np.array([c[1:11] for c in C if c[0] == 0])                    # translations that keep colour at 600
    assert len(tr) == 243
    G = [(P[1:11] - 1, S[1:11] * S[0]) for P, S in monomials(C, [0, 11]) if S[0] == 1]
    full = [(P[1:11] - 1, S[1:11]) for P, S in monomials(C, [0, 11])]
    return C, tr, full, G


def act(x, P, S):
    """Labels (n, 10) after a monomial map."""
    y = x[:, P]
    return np.where(S == 1, y, CON[y])


def canon(x, group, tr):
    best = None
    for P, S in group:
        y = act(x, P, S)
        for t in tr:
            c = ROT[t, y] @ BASE
            best = c if best is None else np.minimum(best, c)
    return best


def enumerate_():
    C, tr, full, _ = setup()
    words = {tuple(c[1:11]) for c in C if c[0] == 0 and c[11] == 0}
    # translations change no class; check
    assert all((CLS[ROT[g]] == CLS).all() for g in range(3)) and (CLS[CON] == -CLS % 3).all()
    # cosets of the translations in F3^10
    code = {tuple(t) for t in tr}
    cos, seen = [], set()
    for v in itertools.product(range(3), repeat=10):
        if v in seen:
            continue
        cos.append(v)
        seen |= {tuple((np.array(v) + t) % 3) for t in code}
    cos = np.array(cos)
    assert len(cos) == 243
    out, left = [], set(words)
    zero = [NUM[k] for k in ((6, 0, 0), (3, 0, 3), (4, 1, 1), (2, 2, 2))]
    one = [next(i for i in range(28) if tuple(sorted(LAB[i][0])) == t and CLS[i] == 1) for t in ((0, 1, 5), (0, 2, 4), (1, 2, 3))]
    while left:
        c = np.array(max(left))
        orb = {tuple(S * c[P] % 3) for P, S in full}
        assert orb <= left | orb
        left -= orb
        stab = [(P, S) for P, S in full if tuple(S * c[P] % 3) == tuple(c)]
        x = np.array(list(itertools.product(*[zero if k == 0 else one if k == 1 else [CON[i] for i in one] for k in c])))
        # type patterns up to the stabiliser
        kind = np.array([sorted({tuple(sorted(l[0])) for l in LAB}).index(tuple(sorted(l[0]))) for l in LAB])
        b7 = 7 ** np.arange(9, -1, -1)
        k0 = kind[x]
        me = k0 @ b7
        rep = np.ones(len(x), bool)
        for P, _ in stab:
            rep &= me <= k0[:, P] @ b7
        x = x[rep]
        a1 = np.isin(x, list(A1)).any(1) | (x == COL).any(1)
        x = x[a1]
        print("word", c, "orbit", len(orb), "stabiliser", len(stab), "patterns", len(rep), "->", int(rep.sum()), "with A1", len(x), flush=True)
        n = 0
        for v in x:
            y = ROT[cos, v[None]]
            q = 3 * SQ[y].sum(1)
            y = y[np.abs(q - np.round(q)) < 1e-6]
            if not len(y):
                continue
            kv = kind[v]
            g = [(P, S) for P, S in stab if (kv[P] == kv).all()]
            y = np.unique(canon(y, g, tr))
            n += len(y)
            out.append(y)
        print("   shifts", n, flush=True)
    u = np.unique(np.concatenate(out))
    return np.stack([u // b % 28 for b in BASE], 1)


def test(path, n=300, seed=5):
    """Random admissible V with an unbroken A2: brought to the canonical form, is it in the list?"""
    C, tr, full, _ = setup()
    have = {tuple(map(int, l.split()[1:])) for l in open(path)}
    allc = {}
    rng, got, tot = np.random.default_rng(seed), 0, 0
    star = EXTRA["A2^11"][1]
    zero = [w for w, j in star if j == 0 and w[0] == 0]
    from nosusy_e6_list import alcove
    s = E.comp("A2")[1]
    while tot < n:
        w = zero[rng.integers(len(zero))]
        x = [np.zeros(3)]
        for g in w[1:]:
            y = rng.integers(-3, 4, 2) @ s
            if g:
                z = E.lattice("A2", g)
                y = y + z[(z * z).sum(1).argmin()]
            x.append(y / 6)
        q = 3 * sum(y @ y for y in x)
        if abs(q - round(q)) > 1e-6:
            continue
        a = np.array([alcove("A2", y) for y in x[1:]])
        if not (np.isin(a, list(A1)) | (a == COL)).any():
            continue
        tot += 1
        orb = set()
        for P, S in full:
            y = act(a[None], P, S)[0]
            orb |= set((ROT[tr, y[None]] @ BASE).tolist())
        got += any(tuple(int(c // b % 28) for b in BASE) in have for c in orb)
        allc[tot] = 1
    return got, tot


if __name__ == "__main__":
    if sys.argv[1] == "test":
        print(test(sys.argv[2]))
    else:
        V = enumerate_()
        np.savetxt(sys.argv[1], np.c_[np.full(len(V), COL), V], fmt="%d")
        print(len(V))
