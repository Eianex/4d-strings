# ruff: noqa: E501, E731, E741
r"""D = 4: words of nine letters for the right side, and flat directions that mix classes (task origin-9).

Frame: the nine orthogonal vectors sqrt3 e_j of the supercurrent.  A left-handed scalar has R = sum of three e_j / sqrt3: a triple of {1..9} (84 possible).
A term of W with n fields needs every letter covered 1 mod 3 times; a gauge invariant with every letter covered 0 mod 3 times is never in W.
Closed: no triple class alone contains p1 + p2 + p3 = 0.  Then each class has a functional with u.p = 1.
Mixed: all classes inside five letters.  One more field covers at most eight letters, so F = 0 to all orders in W; D = 0 needs positive weights with sum c_i p_i = 0.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [data key]
"""
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from origin9_frozen import fac, key, pairs_triangles
from origin9_gamma import characteristic, check, classes, short, spectrum, yukawa
from scipy.optimize import linprog

DATA = Path(__file__).resolve().parent.parent / "data" / "origin9_models.json"


def load(name):
    d = json.loads(DATA.read_text())[name]
    b = np.array(d["basis"])
    nl = d["left"]
    sig = np.r_[np.ones(nl), -np.ones(b.shape[1] - nl)]
    check(b, sig)
    return b, sig, nl


def axes(cl, k):
    a = fac("A2").b
    al = [a[0], a[1], -(a[0] + a[1])]
    ax = []
    for i in range(k):
        for sg in (1, -1):
            t = []
            for x in al:
                z = np.zeros(3 * k)
                z[2 * i:2 * i + 2], z[2 * k + i] = x, sg
                t.append(z / np.sqrt(3))
            c = np.array(list(cl)) @ np.array(t).T * np.sqrt(3)
            if np.abs(c - np.round(c)).max() < 1e-3:
                ax += t
                break
    assert len(ax) == 3 * k
    return np.array(ax)


def words(s, nl):
    """{triple of letters: charges of the left-handed scalars}."""
    cl = classes(s["sc"], nl)
    ax = axes(cl, 3)
    g0 = np.round(ax @ s["ino"][0][nl:] * 2 * np.sqrt(3)).astype(int)
    assert (np.abs(g0) == 1).all()
    out = {}
    for r, p in cl.items():
        c = np.round(ax @ np.array(r) * np.sqrt(3)).astype(int) * g0
        c, p = (c, p) if c.sum() > 0 else (-c, -p)
        assert sorted(c) == [0] * 6 + [1] * 3
        out[frozenset(np.nonzero(c)[0].tolist())] = p
    return out


def dflat(P):
    """Positive weights with sum c_i p_i = 0 (a vertex of the polytope) or None."""
    r = linprog(np.zeros(len(P)), A_eq=np.vstack([P.T, np.ones(len(P))]), b_eq=np.r_[np.zeros(P.shape[1]), 1], method="highs-ds")
    return r.x if r.status == 0 else None


def study(b, sig, nl):
    s = spectrum(b, sig, nl)
    w = words(s, nl)
    roots = {key(x) for x in s["roots"]}
    closed = all(pairs_triangles(p)[1] == 0 for p in w.values())
    graded = all(np.abs(p @ np.linalg.lstsq(p, np.ones(len(p)), rcond=None)[0] - 1).max() < 1e-6 for p in w.values())
    five = Counter()
    for T in itertools.combinations(range(9), 5):
        cs = [(t, p) for t, p in w.items() if t <= set(T)]
        if not cs:
            five["empty"] += 1
            continue
        P = np.vstack([p for _, p in cs])
        lab = [t for t, p in cs for _ in p]
        x = dflat(P)
        if x is None:
            five["no D-flat"] += 1
            continue
        on = np.nonzero(x > 1e-9)[0]
        clash = any(lab[i] == lab[j] and key(P[i] - P[j]) in roots for i, j in itertools.combinations(on, 2))
        five["flat, needs a check with the roots" if clash else "exact flat direction"] += 1
    pairs = Counter()
    for a, c in itertools.combinations(w, 2):
        pairs[dflat(np.vstack([w[a], w[c]])) is not None] += 1
    fe, g0 = s["fe"], s["ino"][0]
    L = fe[np.round(((fe - g0) ** 2) @ sig).astype(int) % 2 == 1][:, :nl]
    A = L.sum(0)
    z = np.random.default_rng(0).normal(size=nl)
    c = Counter(key(x) for x in L)
    return {"roots": len(roots), "tachyons": len(s["tach"]), "gravitini": len(s["ino"]) // 2, "left-handed": len(L), "net complex": sum(max(v - c.get(tuple(-np.array(q) + 0.0), 0), 0) for q, v in c.items()), "classes": len(w), "closed": closed, "graded": graded, "triples of the W kind": sum(yukawa(s["sc"], fe, nl).values()), "pairs of classes with D-flat": dict(pairs), "sets of five letters": dict(five), "|Tr Q|^2": round(float(A @ A), 4), "t3 / (t1 z^2)": round(float(((L @ z) ** 3).sum() / ((A @ z) * (z @ z))), 6)}


if __name__ == "__main__":
    for n in sys.argv[1:] or ["D4_closed_a"]:
        for k, v in study(*load(n)).items():
            print(f"{k}: {v}")
