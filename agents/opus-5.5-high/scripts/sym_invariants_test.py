# ruff: noqa: E501
"""Test of sym_invariants.py (task sym-coefficients). Nothing outside the repository is read.

1. The number of invariants found as a kernel, against Weyl's formula: sum over the Weyl group of det(w) times the number of monomials of weight w(rho) - rho.
   Every product of up to 4 multiplets (one or two representatives of each irrep, repeated ones included) of the hidden groups of 551D40AD725A, B565D9970A05 and C14C91A0588D.
2. Known small cases: doublets of SU(2) (2 different: 1; 2 equal: 0; 4 different: 2), triplets of SU(3) (3 3 3 different: 1; equal: 0; 3 3 3b 3b different: 2; equal in pairs: 1).
3. The frame: with the entries of the stored generators the refined basis is annihilated by them to 113 bits, and with all entries positive it is not (the frame matters).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/sym_invariants_test.py
"""

import itertools
from collections import Counter, defaultdict

import a2cubed_alist_ceiling as ce
import numpy as np
import sym_invariants as si


def weyl(cartan):
    """[(det, w(rho) - rho)] in Dynkin labels."""
    n = len(cartan)
    rho = (1,) * n
    seen, todo = {rho: 1}, [rho]
    while todo:
        x = todo.pop()
        for a in range(n):
            y = tuple(int(x[b] - x[a] * cartan[a][b]) for b in range(n))
            if y not in seen:
                seen[y] = -seen[x]
                todo.append(y)
    return [(s, tuple(a - b for a, b in zip(x, rho, strict=True))) for x, s in seen.items()]


def count(g, orbs, w):
    """Invariants of the product by Weyl's formula; equal multiplets are symmetrised (sorted monomials)."""
    part = Counter({(0,) * len(g.simple): 1})
    for o, k in Counter(orbs).items():
        new = Counter()
        one = Counter(tuple(int(x) for x in g.lam[list(m)].sum(0)) for m in itertools.combinations_with_replacement(g.members[o], k))
        for (a, x), (b, y) in itertools.product(part.items(), one.items()):
            new[tuple(p + q for p, q in zip(a, b, strict=True))] += x * y
        part = new
    return sum(s * part[x] for s, x in w)


def left(s, mons, x):
    """Largest entry of E_a x over the simple roots, 113 bits, with the entries of the frame."""
    e = defaultdict(lambda: np.zeros(x.shape[1], np.longdouble))
    for k, m in enumerate(mons):
        for a in range(len(s.g.simple)):
            for i in set(m) & set(s.g.up[a]):
                y = list(m)
                y.remove(i)
                e[a, tuple(sorted([*y, s.g.up[a][i]]))] += m.count(i) * np.sign(s.g.coef[a][i]) * np.sqrt(np.longdouble(s.g.sq[a][i])) * x[k]
    return max((float(np.abs(z).max()) for z in e.values()), default=0.0)


def main():
    for key in ("551D40AD725A", "B565D9970A05", "C14C91A0588D"):
        c, gens = ce.pr.Vac(key).ru, si.stored_generators(key)
        s = si.Sym(c, gens, [], lambda z: False)
        plain = si.Sym(c, None, [], lambda z: False)
        g = s.g
        r = np.array(g.simple)
        w = weyl(np.array([[2 * int(a @ c.g @ b) // int(b @ c.g @ b) for b in r] for a in r]))
        irr = defaultdict(list)
        for o, mem in g.members.items():
            if len(mem) > 1:
                irr[tuple(sorted(tuple(int(x) for x in g.lam[i]) for i in mem))].append(o)
        reps = sorted(o for lst in irr.values() for o in lst[:2])
        done, wrong, big, moved = 0, 0, 0.0, 0.0
        for n in (2, 3, 4):
            for orbs in itertools.combinations_with_replacement(reps, n):
                want = count(g, orbs, w)
                mons, x = s.basis(orbs)
                done += 1
                wrong += x.shape[1] != want
                if want:
                    big = max(big, left(s, mons, x))
                    moved = max(moved, left(s, mons, plain.basis(orbs)[1]))
        print(key, "simple hidden roots", len(g.simple), "Weyl group", len(w), "irreps", {len(k): len(v) for k, v in irr.items()}, "| products", done, "wrong counts", wrong, "| largest E_a x in the frame", big, "with positive entries", moved)
        assert not wrong and big < 1e-30 and moved > 0.1
        known(s)


def known(s):
    g = s.g
    n = len(g.simple)
    two, three = defaultdict(list), defaultdict(list)
    for o, mem in g.members.items():
        hot = np.flatnonzero(g.lam[mem].any(0))
        if len(mem) == 2:
            two[tuple(hot)].append(o)
        if len(mem) == 3 and len(hot) == 2:
            top = tuple(max(tuple(int(x) for x in g.lam[i]) for i in mem if (g.lam[i] >= 0).all()))
            three[tuple(hot)].append((o, top))
    size = lambda orbs: s.basis(tuple(sorted(orbs)))[1].shape[1]  # noqa: E731
    for hot, o in two.items():
        o = (o * 4)[:4] if len(o) < 4 else o[:4]
        if len(set(o)) == 4:
            assert (size(o[:2]), size([o[0]] * 2), size(o), size([o[0]] * 4)) == (1, 0, 2, 0)
            print("  SU(2)", hot, "doublets: 2 different 1, 2 equal 0, 4 different 2, 4 equal 0")
    for hot, lst in three.items():
        up = lst[0][1]
        a, b = [o for o, t in lst if t == up], [o for o, t in lst if t != up]
        if len(a) >= 3 and len(b) >= 2:
            assert (size(a[:3]), size([a[0]] * 3), size([a[0], b[0]]), size([*a[:2], *b[:2]]), size([a[0], a[0], b[0], b[0]]), size(a[:2])) == (1, 0, 1, 2, 1, 0)
            print("  SU(3)", hot, "of", n, "simple roots: 3 3 3 -> 1, equal -> 0, 3 3b -> 1, 3 3 3b 3b -> 2, equal in pairs -> 1, 3 3 -> 0")


if __name__ == "__main__":
    main()
