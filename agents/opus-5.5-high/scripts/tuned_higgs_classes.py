# ruff: noqa: E501
r"""Task tuned-higgs: every order-3 character of a content, W neutral, that acts as B + L - 2Y or as baryon triality with exactly three net families; the number of
conditions needed for ONE light Higgs pair, the net number of right-handed neutrinos, D = 0, and the ceilings with every invariant vev on.

Conditions: the block that contains the light H_u is m x n; losing one rank costs (m - r + 1)(n - r + 1) complex conditions, r = min(m, n) (symbolic).
Characters and orbits as in a2cubed_37_classes.py (other pattern, smaller blocks). Run: python FILE FIELDS.json OUT.json [K = 6]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_37_check as ck
import a2cubed_37_classes as cl
import numpy as np
from a2cubed_37_model import OPS, Model, Terms, memory

PARITY = {"Q": 1, "u": 1, "d": 1, "L": 1, "e": 1}
NET = {"B+L-2Y": {"Q": 0, "u": 1, "d": 2, "L": 2, "e": 0}, "baryon triality": {"Q": 0, "u": 2, "d": 1, "L": 2, "e": 2}}
BAR = {"Q": "Qb", "u": "ub", "d": "db", "L": "H", "e": "eb"}
HU = {"B+L-2Y": 2, "baryon triality": 1, "matter parity": 0}


def scan(m, k=8):
    div, col, w = cl.characters(m)
    n = len(col)
    k = min(k, n)
    low = np.array(np.meshgrid(*[np.arange(3, dtype=np.int8)] * k, indexing="ij"), np.int8).reshape(k, -1).T
    wl = (low.astype(int) @ w[:k]) % 3
    ix = {a: np.array(m.by.get(a, []), int) for a in [*BAR, *BAR.values()]}
    use = np.unique(np.concatenate(list(ix.values())))
    pos = {a: np.searchsorted(use, i) for a, i in ix.items()}
    base = (low @ col[:k][:, use] % 3).astype(np.int8)
    out, total = [], 0
    for h in np.ndindex(*[3] * (n - k)):
        h = np.array(h, np.int8)
        ok0 = (wl + int(h.astype(int) @ w[k:])) % 3 == 0
        total += int(ok0.sum())
        v = (base[ok0] + (h.astype(int) @ col[k:][:, use] % 3).astype(np.int8)) % 3
        for kind, x in NET.items():
            ok = np.ones(len(v), bool)
            for a, b in BAR.items():
                for c in range(3):
                    if ok.any():
                        ok &= (v[:, pos[a]] == c).sum(1, dtype=np.int16) - (v[:, pos[b]] == -c % 3).sum(1, dtype=np.int16) == (3 if c == x[a] else 0)
            for i in np.flatnonzero(ok):
                g = np.r_[low[ok0][i], h].astype(int)
                out.append((kind, g @ col % 3))
        memory()
    return div, total, out


def parity(m):
    """All order-2 characters with W neutral that are odd on exactly three net families."""
    s = ck.Symmetry(m, [])
    x = np.array(s.cls, np.int64)
    gens = [j for j, d in enumerate(s.d) if d % 2 == 0]
    col, w = x[:, gens].T % 2, np.array(s.w)[gens] % 2
    out, total = [], 0
    for g in np.ndindex(*[2] * len(gens)):
        g = np.array(g)
        if g @ w % 2:
            continue
        total += 1
        v = g @ col % 2
        if all((v[m.by[a]] == 1).sum() - (v[m.by.get(b, [])] == 1).sum() == 3 and (v[m.by[a]] == 0).sum() == (v[m.by.get(b, [])] == 0).sum() for a, b in BAR.items()):
            out.append(("matter parity", v))
    return s.d, total, out


def main(path, out, kmax=6, which="3"):
    t0 = time.time()
    m = Model(path)
    div, total, chis = scan(m) if which == "3" else parity(m)
    print("==", path, "label lattice (0 = U(1)):", dict(Counter(div)), "characters with W neutral:", total, "| with a pattern:", dict(Counter(k for k, _ in chis)), f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    seen, res = set(), []
    for kind, v in chis:
        orb = {tuple(v)}
        for _ in range(len(m.hid)):
            orb |= {tuple(cl.reflect(m, np.array(x), s)) for x in list(orb) for s in range(len(m.hid))}
        if min(orb) in seen:
            continue
        seen.add(min(orb))
        one = [int((v[m.by["1"]] == c).sum()) for c in range(3)]
        z = cl.flat(m, v, seconds=20)
        a, b = int((v[m.by["H"]] == HU[kind]).sum()), int((v[m.by["L"]] == -HU[kind] % 3).sum())
        r = min(a, b)
        rec = {"kind": kind, "characters in the class": len(orb), "singlets with charge 0, 1, 2": one, "net N (charge 2 minus charge 1)": one[2] - one[1], "H_u block": [a, b], "conditions for one light Higgs pair": (a - r + 1) * (b - r + 1), "D-flat": z is not None, "chi": [int(x) for x in v]}
        if z:
            left = ck.dflat(m, z[0], [ck.Fr(x).limit_denominator(10**6) for x in z[1]])
            rec |= {"vevs of the largest set": len(z[0]), "Cartan left": left["Cartan left"], "roots left": left["roots left"]}
            inv = [k for k in m.by["1"] if v[k] == 0 and m.q[k].any()]
            f = Terms(m, inv, (int(kmax) + 1) // 2)
            miss = {}
            for o in ("Qb Q", "ub u", "db d", "eb e", "H L", "W3 W3"):
                rows = [m.by.get(n, []) for n, _ in OPS[o]]
                if not all(rows):
                    continue
                le = np.full([len(x) for x in rows], 99)
                for t in np.ndindex(*le.shape):
                    ids = [rows[i][j] for i, j in enumerate(t)]
                    if sum(int(v[k]) for k in ids) % int(which) == 0:
                        le[t] = next((k for k in range(1, int(kmax) + 1) if f.find(ids, k, [w for _, w in OPS[o]], first=True)), 99)
                rg = np.random.default_rng(3).normal(size=le.shape) * (le < 99)
                rg = rg + rg.T if o == "W3 W3" else rg
                miss[o] = {"without mass": min(le.shape) - int(np.linalg.matrix_rank(rg, tol=1e-8)), "least orders": sorted(le.min(1).tolist())}
            rec["every invariant vev on"] = miss
        res.append(rec)
        print({k: x for k, x in rec.items() if k != "chi"}, f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps({"characters": total, "with a pattern": len(chis), "classes": res}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
