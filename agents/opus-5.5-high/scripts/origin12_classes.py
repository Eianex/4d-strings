# ruff: noqa: E501, E731, E741
r"""Class by class: which right parts R still have a flat direction once the exchange is imposed (task origin-12, step 3).

For a class R kept by S the surviving fields form a representation of the unbroken group; a flat direction inside the class exists if and only if the origin is in the convex hull of
their weights (Hilbert-Mumford), the weights being (p + S p) / 2.  eps(0; R) = sign of sigma on the plane of R: +1 a plane that does not feel the exchange, -1 a plane turned by a half turn.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
from collections import Counter, defaultdict

import numpy as np
from origin9_frozen import key as k9
from origin12_chain import Stage, bulk, triangles
from origin12_open import exchange_signs, fit, kernel
from origin12_parent import fields, m1
from origin12_signs import compare, root_signs, stored
from scipy.optimize import linprog


def hull(W):
    """Is the origin a convex combination of the rows of W?"""
    r = linprog(np.zeros(len(W)), A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1], method="highs")
    return r.status == 0


def table(st):
    _, X, im, sg = st.read()
    nl = st.nl
    by = defaultdict(list)
    for i, x in enumerate(X):
        by[k9(x[nl:])].append(i)
    tr = defaultdict(int)
    for c in triangles(X, nl):
        tr[k9(X[c[0], nl:])] += 1
    out = Counter()
    ex = {}
    for r, idx in by.items():
        R = X[idx[0], nl:]
        P = X[idx][:, :nl]
        if np.abs(R @ st.S[nl:, nl:] - R).max() > 1e-4:
            k = ("moved by the exchange", None, bool(tr[r]), hull((P + P @ st.S[:nl, :nl]) / 2))
        else:
            on = [i for i in idx if sg[i] == 1 or (im[i] != i and i < im[i])]
            W = X[on][:, :nl]
            # sign of (0; R): from one triangle, or from 3 R
            try:
                e = st.eps(np.r_[np.zeros(nl), R], 3)
            except AssertionError:
                e = 0
            k = ("kept", e, bool(tr[r]), bool(len(on)) and hull((W + W @ st.S[:nl, :nl]) / 2))
        out[k] += 1
        ex.setdefault(k, []).append((len(idx), len(on) if k[0] == "kept" else None))
    return out, ex


def stages():
    b, S = m1(2)
    sp, P, R, lab, image, _ = fields(b, S)
    st0 = compare(P, R, lab, image, S, stored()[0], 1, False)[1]
    fix = [i for i in range(len(P)) if image[i] == i]
    F, X = kernel(b, S - np.eye(31)), np.hstack([P, R])
    rt, on = root_signs(sp["roots"], S)
    more, q = exchange_signs(b, S, 22)
    rows = np.vstack([X[fix], np.hstack([rt, np.zeros((len(rt), 9))]), more])
    e, free = fit((F, rows), [0 if st0[i] else 1 for i in fix] + [0 if x else 1 for x in on] + q)
    print("signs fitted:", len(fix), "fields and", len(rt), "roots; left free", free)
    st = Stage(b, 22, S, F, e)
    out, seen = [("M1", st)], set()
    _, X, im, sg = st.read()
    for c in triangles(X, 22):
        if all(im[i] == i and sg[i] == 1 for i in c):
            new, _ = bulk(st, X, c)
            n = int((new.read()[3] == 1).sum())
            if n not in seen:
                seen.add(n)
                out.append((f"end {n}", new))
    return out


if __name__ == "__main__":
    for name, st in stages():
        t, ex = table(st)
        print(name, "D =", 26 - st.nl)
        for k, n in sorted(t.items(), key=str):
            print("   class", k[0], "| sign of (0; R)", k[1], "| triangles in the parent", k[2], "| flat direction with the exchange", k[3], ":", n, Counter(ex[k]).most_common(3))
