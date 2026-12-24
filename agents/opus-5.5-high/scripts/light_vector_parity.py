# ruff: noqa: E501, E741
"""Discrete remnants (Z2, Z3 inside gauge charges, sectors, H-momentum and right momentum) of a model of the task light-vector.
Run: python MODEL WIDE.json P [SETS.json]

A character g with values in Z_P leaves invariant every allowed term of W. Vevs: neutral singlets only. Every light field then has a class:
the surplus of each class is what no mass term can remove. Exhaustive over all P^m characters; exact integers. A character is kept when
no exotic is forced to stay massless and the Fayet-Iliopoulos term can be cancelled by neutral vevs (linear program)."""

import itertools
import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import light_vector_lib as lv
import numpy as np
from scipy.optimize import linprog


def lift(M, c):
    m = M.f.mult[c[0]]
    p = m["PR"]
    return [int(v) for v in M.q[c]] + [int(v) for v in m["g"]] + [-int(x) for x in m["rB"]] + [int(p[0] + p[1]), int(p[2] + p[3]), int(p[4]), int(p[5])]


def basis(rows):
    """Triangular integer basis of the lattice spanned by the rows: [(pivot, row)]."""
    R, out = [r[:] for r in rows], []
    for c in range(len(rows[0])):
        while True:
            nz = [r for r in R if r[c]]
            if len(nz) <= 1:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not p:
                    k = r[c] // p[c]
                    r[:] = [a - k * b for a, b in zip(r, p, strict=True)]
        if nz:
            out.append((c, nz[0]))
            R = [r for r in R if r is not nz[0]]
        R = [r for r in R if any(r)]
    return out


class Lattice:
    """Characters of (lattice of labels) / (relations of the selection rules)."""

    def __init__(self, M):
        rows = {c: lift(M, c) for c in M.q}
        n = len(next(iter(rows.values())))
        nq = n - 9
        rel = [[0] * nq + [6, 0] + [0] * 7, [0] * nq + [0, 3] + [0] * 7, [0] * nq + [0, 0, 6, 6, 6, 0, 0, 0, 0]]
        for i in range(3):
            for a, b in ((1, 0), (0, 1), (-1, -1)):
                v = [0] * n
                v[nq + 2 + i] = -6
                if i < 2:
                    v[nq + 5 + i] = -72 * (a + b)
                else:
                    v[nq + 7], v[nq + 8] = 72 * a, 72 * b
                rel.append(v)
        self.b = basis([*rows.values(), *rel])
        self.x = {c: np.array(self.coord(r)) for c, r in rows.items()}
        self.rel = np.array([self.coord(r) for r in rel])
        self.m = len(self.b)

    def coord(self, v):
        x = []
        for c, b in self.b:
            k, z = divmod(v[c], b[c])
            assert z == 0
            x.append(k)
            v = [p - k * q for p, q in zip(v, b, strict=True)]
        assert not any(v)
        return x

    def characters(self, p, size=20000):
        """All g in Z_p^m that vanish on the relations (null space mod p), in chunks."""
        a = [[int(v) % p for v in r] for r in self.rel]
        piv, r = [], 0
        for c in range(self.m):
            k = next((i for i in range(r, len(a)) if a[i][c]), None)
            if k is None:
                continue
            a[r], a[k] = a[k], a[r]
            inv = pow(a[r][c], -1, p)
            a[r] = [v * inv % p for v in a[r]]
            for i in range(len(a)):
                if i != r and a[i][c]:
                    t = a[i][c]
                    a[i] = [(v - t * w) % p for v, w in zip(a[i], a[r], strict=True)]
            piv.append(c)
            r += 1
        free = [c for c in range(self.m) if c not in piv]
        dep = np.array([[a[i][k] for k in free] for i in range(len(piv))]).reshape(len(piv), len(free))
        self.number = p ** len(free)
        w = p ** np.arange(len(free))
        for n in range(0, self.number, size):
            g = np.zeros((min(size, self.number - n), self.m), np.float32)
            g[:, free] = (np.arange(n, n + len(g))[:, None] // w) % p
            if piv:
                g[:, piv] = -(g[:, free] @ dep.T) % p
            yield g


def fits(a, b, p):
    """Rows where every class of -b is covered by a (no exotic forced to stay massless)."""
    ok = np.ones(len(a), bool)
    for c in range(p):
        ok &= (a == c).sum(1) >= (b == (-c) % p).sum(1)
    return ok


def surplus(a, b, p):
    """Classes of the light members of a after mass terms with b; None if some b must stay massless."""
    n = Counter(int(x) for x in a)
    n.subtract(int(-x) % p for x in b)
    return None if min(n.values(), default=0) < 0 else sorted(n.elements())


def pair(a, b, c, p):
    """Number of pairs (one of a, one of b) with a + b + c = 0: the largest rank the classes allow."""
    n, m = Counter(a), Counter(b)
    return sum(min(k, m[(-c - x) % p]) for x, k in n.items())


def main(name, wide, p, *_):
    p = int(p)
    M = lv.LR(lv.load(name, wide))
    X = Lattice(M)
    st = M.st
    V = M.vevs()
    xv = np.array([X.x[v] for v in V]).T
    qv = np.array([M.q[v] for v in V], float) / M.sc
    hu, eb = M.of(lv.HU), M.of(lv.EB)
    ts = [t for t in (lv.Q, lv.U, lv.D, lv.L, lv.E, lv.UB, lv.DB, lv.EB, lv.HU, lv.bar_q)]
    xs = {t: np.array([X.x[c] for c in M.of(t)], np.float32).reshape(-1, X.m).T % p for t in ts}
    seen, stat = {}, Counter()
    for G in X.characters(p):
        val = {t: ((G @ x) % p).astype(np.int8) for t, x in xs.items()}
        base = fits(val[lv.D], val[lv.DB], p) & fits(val[lv.U], val[lv.UB], p) & fits(val[lv.Q], val[lv.bar_q], p)
        neutral = (G @ (xv % p).astype(np.float32)) % p == 0
        for t in st.top:
            h = st.H[t]
            keep = [i for i, c in enumerate(hu) if c != h]
            okh = base & fits(val[lv.L], val[lv.HU][:, keep], p)
            for chi in M.of(lv.EB, 1):
                kc = [i for i, c in enumerate(eb) if c != chi]
                ok = okh & fits(val[lv.E], val[lv.EB][:, kc], p) & neutral[:, [V.index(c) for c in NEED]].all(1)
                stat["exotic stays massless"] += int((~ok).sum())
                for n in np.flatnonzero(ok):
                    v = {k: x[n] for k, x in val.items()}
                    a = int(v[lv.HU][hu.index(h)])
                    d, u, q = surplus(v[lv.D], v[lv.DB], p), surplus(v[lv.U], v[lv.UB], p), surplus(v[lv.Q], v[lv.bar_q], p)
                    if pair(q, u, a, p) < 3:
                        stat["up rank below 3"] += 1
                        continue
                    if any((x + d[i] + d[j]) % p == 0 for x in u for i in range(len(d)) for j in range(i)):
                        stat["u d d allowed"] += 1
                        continue
                    ln, e = surplus(v[lv.L], v[lv.HU][keep], p), surplus(v[lv.E], v[lv.EB][kc], p)
                    key = (h, chi, tuple(np.flatnonzero(neutral[n])), *map(tuple, (q, u, d, ln, e)), a)
                    if key not in seen and len(seen) < 20000:
                        seen[key] = G[n].astype(int)
    print(name, "Z%d:" % p, X.number, "characters")
    out = []
    for (h, chi, s, q, u, d, ln, e, a), g in seen.items():
        udd = any((x + d[i] + d[j]) % p == 0 for x in u for i in range(len(d)) for j in range(i))
        qld = any((x + y + z) % p == 0 for x in q for y in d for z in ln)
        lle = any((x + ln[i] + ln[j]) % p == 0 for x in e for i in range(len(ln)) for j in range(i))
        q3l = any((x + y + z + w) % p == 0 for x in q for y in q for z in q for w in ln)
        uude = any((x + y + z + w) % p == 0 for x in u for y in u for z in d for w in e)
        mu = sum((a + x) % p == 0 for x in ln)
        if udd:
            continue
        up = pair(q, u, a, p)
        best = max(((pair(q, d, x, p), pair(ln[:i] + ln[i + 1 :], e, x, p)) for i, x in enumerate(ln)), key=lambda t: sum(min(v, 3) for v in t))
        if up < 3 or min(best) < 3:
            stat["Yukawa rank below 3 by classes"] += 1
            continue
        k = list(s)
        r = linprog(np.zeros(len(k) + 1), A_eq=np.c_[qv[k].T, M.t / M.sc], b_eq=np.zeros(M.n), bounds=[(0, None)] * len(k) + [(1, 1)], method="highs")
        if r.status:
            stat["FI term not cancelled"] += 1
            continue
        out.append({"H": h, "chi'": chi, "vevs": len(k), "Q": q, "u": u, "d": d, "L, H_d": ln, "e": e, "H_u": a, "QdL": qld, "LLe": lle, "QQQL": q3l, "uude": uude, "H_u L classes": mu, "N' and N doublets (neutral members)": [int(g @ X.x[M.partner(chi)]) % p, sorted({int(g @ X.x[M.partner(c)]) % p for c in M.of(lv.E, 1)})], "neutral": [list(V[i]) for i in k], "g": [int(v) for v in g]})
    print(dict(stat), "kept:", len(out))
    out.sort(key=lambda r: (r["QQQL"] + r["uude"], -(r["QdL"] + r["LLe"]), r["H_u L classes"], -r["vevs"]))
    for r in out[:40]:
        print({k: v for k, v in r.items() if k not in ("neutral", "g")})
    with open(f"local/work/par_{name.replace(':', '_')}_{p}.json", "w", encoding="utf8") as fo:
        json.dump(out, fo)
    print(round(cm.memory()), "MB")


NEED = ()
lv.bar_q = tuple([1, 0, 1, -1])
if __name__ == "__main__":
    lv.guard()
    main(*sys.argv[1:])
