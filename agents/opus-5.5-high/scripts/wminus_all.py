# ruff: noqa: E501, E741
r"""Every order 3 model with at most two lines, colour and weak force in one E8 and hypercharge of the SU(5) kind, up to renaming (task w-minus).
Normal form when SU(5) is broken by a line: a_5 = 0, b_5 = 1, v_5 = 0 (change of basis of the lines and of the fixed point called zero).  When it is broken by V alone: a_5 = b_5 = 0, v_5 = 1.
For the models whose only net charged matter is N families: origin of each kind, net and gross, and the cubic top of untwisted fields.
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import wminus_census as S
import wminus_charges as C
import wminus_flags as W


def first(form):
    """Orbits of S5 on (v, a, b) with (v5, a5, b5) = form."""
    T = [x for x in itertools.product(range(3), repeat=5)]
    seen, out = set(), []
    cols = list(itertools.product(range(3), repeat=3))
    del T
    for m in itertools.combinations_with_replacement(cols, 5):
        if all((sum(c[k] for c in m) + form[k]) % 3 == 0 for k in range(3)):
            key = m
            if key not in seen:
                seen.add(key)
                out.append(tuple(tuple(c[k] for c in m) + (form[k],) for k in range(3)))
    return out


def gram_first(w1):
    g = w1 @ w1.T
    return (round(g[0, 0] / 2) % 3, round(g[1, 1] / 2) % 3, round(g[2, 2] / 2) % 3, round(g[0, 1]) % 3, round(g[0, 2]) % 3, round(g[1, 2]) % 3)


def gross(sp):
    """{kind: (untwisted copies, untwisted conjugates, twisted copies, twisted conjugates)}."""
    out = {}
    for k, h in S.NAMES.items():
        c = S.conj(h)
        out[k] = (sp["U"][h], sp["U"][c], sum(sp[o][h] for o in ("00", "0x", "x")), sum(sp[o][c] for o in ("00", "0x", "x")))
    return out


def tops(v, a, b):
    """(Q_i, u_j5, Hu = the other three indices) all untwisted: list of (i, j)."""
    ok = [all(x[i] % 3 == y for x, y in ((v, 1), (a, 0), (b, 0))) for i in range(5)]
    up = [all((x[j] + x[5]) % 3 == y for x, y in ((v, 1), (a, 0), (b, 0))) for j in range(5)]
    return [(i, j) for i in range(5) for j in range(5) if i != j and ok[i] and up[j]]


if __name__ == "__main__":
    o = W.orbits()
    by = defaultdict(list)
    for t in o["triples"]:
        by[W.gram(t[:3])].append(t[:3])
    keep = []
    for form in ((0, 0, 1), (1, 0, 0), (0, 0, 0)):
        h = first(form)
        tab, n_all = Counter(), 0
        for v, a, b in h:
            w1 = np.array([C.vec(x) for x in (v, a, b)])
            for t in by[tuple(-x % 3 for x in gram_first(w1))]:
                n_all += 1
                sp = S.spectrum(w1, W.ALL[list(t)] @ C.SIMPLE)
                n, rest = S.net(sp)
                if rest or len(set(n.values())) > 1 or not n["Q"]:
                    continue
                s = 1 if n["Q"] > 0 else -1
                g = gross(sp)
                if s < 0:
                    continue                                                  # the mirror model has the other sign
                un = {k: (x[0] - x[1]) for k, x in g.items()}
                top = bool(tops(v, a, b))
                tab[n["Q"], tuple(un[k] // 3 for k in "QudLe"), tuple(max(g[k][0], g[k][1]) // 3 for k in "Que"), "twisted Q u e:", tuple(g[k][2] // 3 for k in "Que"), "UUU top" if top else "-"] += 1
                if n["Q"] == 3 and form != (0, 0, 0):
                    keep.append({"v": v, "a": a, "b": b, "second": t, "gross U, conj U, T, conj T": g, "top": top})
        print("(v5, a5, b5) =", form, "| first E8", len(h), "| models", n_all, flush=True)
        print("   N, untwisted net/3 of Q u d L e, untwisted copies/3 of Q u e, twisted copies/3:")
        for k in sorted(tab, key=str):
            print("    ", *k, "models", tab[k], flush=True)
    json.dump(keep, open(sys.argv[1], "w"))
    print("stored", len(keep))
