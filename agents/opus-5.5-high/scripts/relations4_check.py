# ruff: noqa: E501
r"""Second look at M15 = 3D9BBDB6B447 with new code (task relations-4): spectrum, anomalies, the class of order 3, the five proton operators, V of the stored zero, phases of the cubic terms, alignment of the hidden vectors.

Only the raw labels of the massless fields (allorders_labels.py) and the stored zero are read; the lattice arithmetic, the term list, F and D are written again here.  The coefficients of the stored W are random draws, so
they are read from m13_zero.Zero once and compared with the terms listed here.
Run: python FILE LABELS.pkl ZERO.json OUT.json [DEGREE of the term list, 8]
"""

import itertools
import json
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np

NAME = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Q~", (1, 0, 0, -4): "u", (0, 1, 0, 4): "u~", (1, 0, 0, 2): "d", (0, 1, 0, -2): "d~", (0, 0, 1, -3): "L", (0, 0, 1, 3): "H", (0, 0, 0, 6): "e", (0, 0, 0, -6): "e~", (0, 0, 2, 0): "W", (1, 1, 0, 0): "8", (0, 0, 0, 0): "1"}
BAR = {"Q": "Q~", "u": "u~", "d": "d~", "L": "H", "e": "e~"}


class Raw:
    def __init__(self, path):
        d = self.d = pickle.load(open(path, "rb"))
        self.G, self.U = np.rint(d["gram"]).astype(int), d["U"]
        assert np.abs(self.G - d["gram"]).max() < 1e-9
        self.sm, self.roots = np.array(d["sm"], int), np.array(d["roots"], int)
        self.y = np.array(d["y"], float)
        self.f = []                                                        # one entry per highest weight of colour x weak: name, label, multiplet, component, charge
        for i, m in enumerate(d["mult"]):
            for h, t in enumerate(m["types"]):
                q = np.array(m["high"][h], int)
                lab = tuple(int(2 * (q @ self.G @ s) // (s @ self.G @ s)) for s in self.sm)
                assert lab == tuple(t[:3]), (lab, t)
                self.f.append((NAME[tuple(t)], tuple(t), i, h, q))
        self.all = np.array([w for f in self.f for w in self.weights(f)], int)   # every weight of every left-handed field

    def weights(self, f):
        """All weights of a colour x weak multiplet from its highest one (labels up to 1; octet with its two zero weights)."""
        a, b, c = self.sm
        (p, q, t), w = f[1][:3], f[4]
        col = {(0, 0): [0 * a], (1, 0): [0 * a, a, a + b], (0, 1): [0 * a, b, a + b], (1, 1): [0 * a, a, b, a + b, a + b, 2 * a + b, a + 2 * b, 2 * a + 2 * b]}[p, q]
        return [w - x - k * c for x in col for k in range(t + 1)]

    def anomalies(self):
        """Cubic traces over all weights against one universal axion; levels; index of every simple factor."""
        g, q = self.G, self.all
        basis, rk = [], 0
        for r in q:
            if np.linalg.matrix_rank(np.array([*basis, r], float)) > rk:
                basis.append(r)
                rk += 1
        b = np.array(basis, dtype=object)
        x = q.astype(object) @ g.astype(object) @ b.T
        gg = b @ g.astype(object) @ b.T
        t = x.sum(0)
        ratio, zero = set(), True
        for i, j, k in itertools.combinations_with_replacement(range(rk), 3):
            a, r = (x[:, i] * x[:, j] * x[:, k]).sum(), t[i] * gg[j, k] + t[j] * gg[i, k] + t[k] * gg[i, j]
            if r:
                ratio.add(Fr(int(a), int(r)) / self.U**2)
            else:
                zero &= a == 0
        return {"rank of the charges": rk, "one ratio cubic / (trace x metric)": [str(z) for z in ratio], "no anomaly without its trace": bool(zero)}


def smith(rows):
    """Smith form of an integer matrix by plain elimination: (divisors, V) with rows . V diagonal; python integers."""
    a = [[int(x) for x in r] for r in rows]
    m, n = len(a), len(a[0])
    v = [[int(i == j) for j in range(n)] for i in range(n)]
    k = 0
    while k < min(m, n):
        piv = min(((abs(a[i][j]), i, j) for i in range(k, m) for j in range(k, n) if a[i][j]), default=None)
        if piv is None:
            break
        _, i, j = piv
        a[k], a[i] = a[i], a[k]
        for r in (*a, *v):
            r[k], r[j] = r[j], r[k]
        done = True
        for i in range(k + 1, m):
            f = a[i][k] // a[k][k]
            if f:
                a[i] = [x - f * y for x, y in zip(a[i], a[k], strict=True)]
            done &= a[i][k] == 0
        for j in range(k + 1, n):
            f = a[k][j] // a[k][k]
            if f:
                for r in (*a, *v):
                    r[j] -= f * r[k]
            done &= a[k][j] == 0
        if done:
            bad = next((i for i in range(k + 1, m) for j in range(k + 1, n) if a[i][j] % a[k][k]), None)
            if bad is None:
                k += 1
            else:
                a[k] = [x + y for x, y in zip(a[k], a[bad], strict=True)]
    return [abs(a[i][i]) for i in range(k)], v


class Rules:
    """Labels as whole numbers: 22 charges without the part along colour and weak isospin (times 6), sector (mod 6, mod 3), three rotations (sum -6 mod 6), right momenta."""

    def __init__(self, r):
        self.r, d = r, r.d
        ur, rows, self.rot = d["UR"], [], []
        for _, _, i, _, q in r.f:
            m = d["mult"][i]
            a, b, c = (int(2 * (q @ r.G @ s) // (s @ r.G @ s)) for s in r.sm)
            p = 6 * q - 2 * (2 * a + b) * r.sm[0] - 2 * (a + 2 * b) * r.sm[1] - 3 * c * r.sm[2]
            x, rb = m["PR"], m["rB"]
            rows.append([*p, *m["g"], *rb, x[4], x[5], x[0] + x[1], x[2] + x[3], ur * rb[0] + 6 * (x[0] + x[1]), ur * rb[1] + 6 * (x[2] + x[3]), 6 * (x[4] + x[5]) - ur * rb[2]])
            self.rot.append(rb)
        self.x, self.rot = np.array(rows, dtype=np.int64), np.array(self.rot, dtype=np.int64)
        self.mod = [0] * 22 + [6, 3, 6, 6, 6, ur, ur, ur, ur, 18 * ur, 18 * ur, 18 * ur]
        self.t = np.array([0] * 31 + [-6 * ur, -6 * ur, 6 * ur], dtype=np.int64)

    def quotient(self, on):
        """Group of the labels of all fields and W modulo the vevs: coordinates (free part, cyclic parts of order > 1) of every field and of W."""
        k = [[m if i == j else 0 for i in range(len(self.mod))] for j, m in enumerate(self.mod) if m]
        gen = np.vstack([self.x, self.t[None]]).astype(object)
        # relations among the generators: integer combinations of fields and W that fall in the lattice of vevs and moduli
        big = np.vstack([gen, np.array(k, dtype=object)])
        rel = kernel(big)
        rel = [r[: len(gen)] for r in rel] + [[int(i == j) for i in range(len(gen))] for j in on]
        div, v = smith(rel)
        n = len(gen)
        keep = [(j, div[j] if j < len(div) else 0) for j in range(n) if j >= len(div) or div[j] > 1]
        return keep, [[v[i][j] % dv if dv else v[i][j] for j, dv in keep] for i in range(n)]


def kernel(a):
    """Integer relations c with c . a = 0 (a: rows), by elimination on the rows with the identity attached."""
    m, n = len(a), len(a[0])
    b = [[int(x) for x in a[i]] + [int(i == j) for j in range(m)] for i in range(m)]
    k = 0
    for c in range(n):
        while True:
            live = [i for i in range(k, m) if b[i][c]]
            if len(live) < 2:
                break
            p = min(live, key=lambda i: abs(b[i][c]))
            for i in live:
                if i != p:
                    f = b[i][c] // b[p][c]
                    b[i] = [x - f * y for x, y in zip(b[i], b[p], strict=True)]
        if live:
            b[k], b[live[0]] = b[live[0]], b[k]
            k += 1
    return [r[n:] for r in b[k:]]


def products(rl, on, field, top):
    """Exponent tuples of the products of the vevs ON with up to TOP - 1 factors that go with FIELD in W: charges, sectors, rotations and right momenta (no hidden tensors, no half-turn rule)."""
    key = np.random.default_rng(3).integers(-(2**61), 2**61, 22)
    x, rot, n, out = rl.x[on], rl.rot[on], len(on), []
    with np.errstate(over="ignore"):
        h, goal = x[:, :22] @ key, -(rl.x[field, :22] @ key)
        half = {0: (np.zeros((1, 0), np.int8), np.zeros(1, np.int64))}
        for k in range(1, top // 2 + 1):
            t = np.array(list(itertools.combinations_with_replacement(range(n), k)), np.int8)
            half[k] = t, h[t].sum(1)
        need = (rl.t - rl.x[field])[22:]
        md = np.array(rl.mod[22:])
        for k in range(2, top):
            a, b = half[k // 2], half[k - k // 2]
            o = np.argsort(b[1])
            hb, tb = b[1][o], b[0][o]
            lo, hi = np.searchsorted(hb, goal - a[1]), np.searchsorted(hb, goal - a[1], "right")
            cnt = hi - lo
            i = np.repeat(np.arange(len(cnt)), cnt)
            j = np.arange(len(i)) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(lo, cnt)
            t = np.unique(np.sort(np.c_[a[0][i], tb[j]], axis=1), axis=0)
            if not len(t):
                continue
            s = x[t].sum(1)
            ok = (s[:, :22] == -rl.x[field, :22]).all(1) & ((s[:, 22:] - need) % md == 0).all(1)
            r = -6 - rl.rot[field] - rot[t].sum(1)
            out += [tuple(np.bincount(z, minlength=n).tolist()) for z in t[ok & (r >= 0).all(1)]]
    return set(out)


def main(labels, zero, out, top="8"):
    import m13_zero

    r, z = Raw(labels), json.load(open(zero))
    rl, res = Rules(r), {"key": r.d["key"]}
    cnt = Counter(f[0] for f in r.f)
    res["content"] = dict(cnt)
    res["net"] = {k: cnt[k] - cnt[b] for k, b in BAR.items()}
    res["anomalies"] = r.anomalies()
    y = r.y
    res["levels: 2/(root^2) of colour and weak, 2 Y^2"] = [round(2 * r.U**2 / float(s @ r.d["gram"] @ s), 6) if float(s @ r.d["gram"] @ s) > 100 else round(2 / float(s @ r.d["gram"] @ s), 6) for s in (r.sm[0], r.sm[2])] + [round(2 * float(y @ r.d["gram"] @ y), 6)]
    assert res["net"] == dict.fromkeys(BAR, 3)
    names = [f"{f[2]}.{f[3]}" for f in r.f]
    on = [names.index(v) for v in z["on"]]
    keep, cl = rl.quotient(on)
    res["quotient by the vevs: orders (0 = free)"] = [d for _, d in keep]
    tab = defaultdict(Counter)
    for f, c in zip(r.f, cl, strict=False):
        tab[f[0]][tuple(c)] += 1
    res["class of W"] = cl[-1]
    res["classes"] = {k: {str(a): b for a, b in v.items()} for k, v in tab.items()}
    print(json.dumps(res, indent=0), flush=True)
    # ---- terms and V
    p = m13_zero.Zero(labels, z["on"], int(top), 1, use=False)
    cn = p.t.c.name
    own = {}
    neu = [j for j, f in enumerate(r.f) if f[0] == "1"]
    for j in neu:
        s = products(rl, on, j, int(top))
        if s:
            own[names[j]] = s
    theirs = defaultdict(set)
    for f, e in zip(p.f, p.e, strict=True):
        theirs[cn[f]].add(tuple(int(v) for v in e))
    res["terms to degree " + top] = {"in the stored W": sum(map(len, theirs.values())), "listed here by charges": sum(map(len, own.values())), "stored but not listed here": sum(len(v - own.get(k, set())) for k, v in theirs.items()),
                                      "equations here only": {k: len(v) for k, v in own.items() if k not in theirs}}
    print(res["terms to degree " + top], flush=True)
    res["draws"] = []
    for d in z["draws"]:
        last = d["then"][-1]
        p = m13_zero.Zero(labels, z["on"], last["degree"], 1 + d["seed"], use=False)
        v = np.array(last["vevs"])
        x = np.exp(v[:, 0] + 1j * v[:, 1])
        f = defaultdict(complex)
        for k, e, a in zip(p.f, p.e, p.val, strict=True):
            f[cn[k]] += a * np.prod(x ** e.astype(int))
        q = np.array([r.f[j][4] for j in on]) / r.U
        dd = np.abs(x) ** 2 @ q
        tr = r.all.sum(0) / r.U
        fi = float(dd @ r.d["gram"] @ tr / (tr @ r.d["gram"] @ tr))
        off = max((abs(np.conj(x) @ e @ x) for e in hidden(p.t.c, on)), default=0.0)
        res["draws"].append({"degree": last["degree"], "largest |F|": max(map(abs, f.values())), "D: sum |v|^2 q = c Tr q, c times 48 pi^2": fi * 48 * np.pi**2, "largest rest of D": float(np.abs(dd - fi * tr).max()), "largest non-abelian D": float(off), "largest vev": float(np.abs(x).max()),
                              "alignment of the SU(3) vectors": align(r, on, x)})
        print(res["draws"][-1], flush=True)
    json.dump(res, open(out, "w"), indent=0, default=float)


def hidden(c, on):
    """Raising operators of every positive hidden root on the vevs ON: simple ones and their commutators."""
    n, out = len(c.comp), []
    for r in range(len(c.raising(0))):
        e = np.zeros((n, n))
        for i in range(len(c.d["mult"])):
            for a, b in zip(*np.nonzero(c.raising(i)[r]), strict=True):
                e[c.at[i, int(a)], c.at[i, int(b)]] = c.raising(i)[r][a, b]
        out.append(e)
    k = 0
    while k < len(out):
        for q in list(out[: k + 1]):
            w = q @ out[k] - out[k] @ q
            if np.abs(w).max() > 1e-9 and not any(np.linalg.matrix_rank(np.stack([w.ravel(), o.ravel()])) < 2 for o in out):
                out.append(w)
        k += 1
    return [e[np.ix_(on, on)] for e in out]


def align(r, on, x):
    """Modulus and phase of the ratio (component .2 / component .0) of every multiplet with both on."""
    at = {(r.f[j][2], r.f[j][3]): v for j, v in zip(on, x, strict=True)}
    return {str(i): [round(abs(at[i, 2] / at[i, 0]), 6), round(float(np.angle(at[i, 2] / at[i, 0])), 5)] for i, h in at if h == 0 and (i, 2) in at}


if __name__ == "__main__":
    main(*sys.argv[1:])
