# ruff: noqa: E501, E741
"""Comparison of the independent M30 (m30_engine, m30_values) with the stored one (sixth_susy_*)."""

import itertools
import json
from pathlib import Path

import m30_engine as eng
import numpy as np
from m30_values import Values, hypercharge

DATA = Path(__file__).resolve().parents[1] / "data"


def match(s, M):
    """perm[old index] = own index, by (P, q, H); the isometry between the two copies of E6 is fitted and checked."""
    k6 = lambda p, h: tuple(np.round(np.r_[p, h] * 72).astype(int).tolist())  # noqa: E731
    mine, old = {}, {}
    for i in range(len(s.P)):
        mine.setdefault(k6(s.P[i], s.H[i]), []).append(i)
    for i in range(len(M.ch)):
        old.setdefault(k6(M.P[i], M.h[i]), []).append(i)
    assert mine.keys() == old.keys()
    assert all(len(mine[x]) == len(old[x]) for x in mine)
    # simple roots of the old E6: height one under the old shift x; both numberings of the diagram are tried
    from sixth_susy_engine import ST

    r = ST.Lx.R[np.abs(6 * ST.Lx.R @ ST.x - 1) < 1e-6]
    g = np.round(r @ r.T).astype(int)
    want = np.round(eng.S6 @ eng.S6.T).astype(int)
    fits = []
    for p in itertools.permutations(range(6)):
        if (g[np.ix_(p, p)] == want).all():
            R = np.linalg.solve(eng.S6, r[list(p)])
            fits.append(R)
    assert len(fits) == 2
    good = []
    for R in fits:
        new = {tuple(np.round(np.r_[s.P[i], s.q[i] @ R, s.H[i]] * 72).astype(int).tolist()): i for i in range(len(s.P))}
        perm = [new.get(tuple(np.round(np.r_[M.P[i], M.k[i], M.h[i]] * 72).astype(int).tolist()), -1) for i in range(len(M.ch))]
        if min(perm) >= 0:
            good.append(np.array(perm))
    assert good, "the spectra differ"
    assert len(set(good[0].tolist())) == len(good[0])
    return good[0], len(good)


def stored(label="S1", v=eng.M30):
    from sixth_susy_look import parities
    from sixth_susy_yukawa import Model

    D = json.loads((DATA / "sixth_susy.json").read_text())
    d = next(x for x in D["strings"] if x["label"] == label)
    M = Model("e6", list(v), d["c"], d["w"], d["Y"])
    _, X, _ = parities(M)
    return D, d, M, (X @ np.array(d["z"]) % 2).astype(bool)


if __name__ == "__main__":
    from sixth_susy_engine import cubics

    s = Values(eng.M30, hypercharge())
    D, d, M, odd = stored()
    perm, one = match(s, M)
    print("fields matched one to one:", len(perm), "of", len(s.P), "; numberings of the E6 diagram that work", one)
    c = {tuple(sorted(int(perm[i]) for i in t)) for t in cubics(M.ch)}
    print("cubic terms: own", len(s.triples), "stored engine", len(c), "equal:", c == set(s.triples))
    o = np.zeros(len(perm), bool)
    o[perm] = odd
    print("cubics that break the parity:", sum(o[list(t)].sum() % 2 for t in s.triples))
    for w in "ude":
        r, col, h, t = s.yukawa(w)
        print(w, "rows (parity)", [(i, int(o[i])) for i in r if (np.array(s.of[i], dtype=object).size and t[r.index(i)].any())],
              "odd rows, cols, even H", sum(o[r]), sum(o[col]), sum(~o[h]))
        for a, b, x in zip(*np.nonzero(t), strict=True):
            print("   ", r[a], col[b], h[x], "parity", o[[r[a], col[b], h[x]]].astype(int), "sign", t[a, b, x])
    for v in D["vacua"]:
        print(v["label"], [int(perm[i]) for i in v["fields on (index of sixth_susy_yukawa.Model)"]])
