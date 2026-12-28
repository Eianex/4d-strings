# ruff: noqa: E402, E501, I001
r"""1968DD53FF16 at its limit points without neutral products: F = D = 0 with the CALCULATED cubics and quartics, and what J does (task relations-10).

Problem of relations8_zero.py (one number per hidden invariant, the same in F and in the masses; exact zeros of the ordering rule to degree 8; the rest drawn with the law (g_st Lambda)^(k-3)) for this content.
Sets: S = 42 fields of data/relations9_isolated.json; HID = 46.0, 86.2, moved only by hidden gauge steps (needed for D of the hidden roots); T = the two off fields that nothing holds.
S = sum of w ln m over the heavy pairs (w = -1 Q, d; +1 L, e; 0 u), canonical fields: the heavy part of ln J.
"""

import json
import pickle

import relations8_zero as r8
import m1_m4_vacuum as mv
import numpy as np

DATA = r8.DATA
KEY = "1968DD53FF16"
W = r8.W
RANK = {"Q": 1, "u": 1, "d": 7, "L": 5, "e": 2}                             # heavy pairs with a mass from W
r8.KEY, r8.HIGH = KEY, DATA / f"relations10_{KEY}_coefficients.json"
mv.QUARTIC[KEY] = f"relations4_{KEY}_quartic.json"
r8.RANK = RANK
LABELS, FIELDS, CACHE = f"/tmp/relations-7/lab/L_{KEY}.pkl", "/tmp/relations-10/fields.pkl", "/tmp/relations-10/rule.json"
HID = ["46.0", "86.2"]


def sets():
    """[(names of the 42 fields, names of the two free off fields)]"""
    d = json.loads((DATA / "relations9_isolated.json").read_text())[KEY]
    c = mv.Model(LABELS).c
    z = pickle.load(open("/tmp/relations-10/zero.pkl", "rb"))               # names of the class-0 fields, in the order of relations9_lib.Case
    assert set(z) <= set(c.name)
    return [[z[k] for k in s["set"]] for s in d["42 fields, dimension 0 inside the set"]]


class Any(list):
    """A length that is not known before (relations8_zero asks for the number of equations)."""

    def __len__(self):
        return self.n


def problem(names, top, seed):
    old = r8.ez.problem

    def go(*a):
        p = old(*a)
        r8.INDEX["equations"].n = p.ne
        return p

    r8.INDEX, r8.ez.problem = {"vevs": names, "equations": Any()}, go
    try:
        return r8.Problem(LABELS, FIELDS, CACHE, top, seed)
    finally:
        r8.ez.problem = old


CLASS = {"Q": ["30.0", "36.0", "61.0"], "u": ["8.0", "33.0", "79.0"], "d": ["18.1", "27.1", "58.0", "89.0"], "L": ["28.0", "73.1", "77.2"], "e": ["10.0", "34.0", "80.0", "88.1"],
         "Hd": ["73.0", "77.0", "77.1"], "Hu": ["21.0", "74.0", "74.1", "101.0"]}
YUK = {"up": ("Q", "u", "Hu"), "down": ("Q", "d", "Hd"), "lepton": ("L", "e", "Hd")}
HEAVY = {"d": ("d", True), "e": ("e", True), "Hd": ("L", True), "Hu": ("L", False), "u": None, "Q": None, "L": None}    # block that gives mass to one combination of the class, and on which side it sits


class J:
    """ln J = S + ln det Y_e - ln det Y_d (weights at k_Y = 5/3), canonical light fields = null vectors of the mass blocks."""

    def __init__(self, P, most=5):
        self.P, self.n, t, c = P, P.n, P.p.t, P.p.t.c
        at, self.y = c.name.index, {}
        for k, f in YUK.items():
            ix, ex, co = [], [], []
            for i in np.ndindex(*(len(CLASS[z]) for z in f)):
                fl = [at(CLASS[z][j]) for z, j in zip(f, i, strict=True)]
                for d in range(most + 1):
                    for r in t.rows(fl, d):
                        v = P.P.coef([*fl, *(t.on[a] for a in r)], 3)
                        if abs(v) > 1e-12:
                            ix.append(i)
                            ex.append(np.bincount(r.astype(int), minlength=P.n))
                            co.append(v)
            self.y[k] = np.array(ix), np.array(ex, float), np.array(co)
        self.blocks = P.p.ct.blocks

    def null(self, z, y):
        """Light combinations (columns) of the fields of a class."""
        if HEAVY[z] is None:
            return np.eye(len(CLASS[z]))
        k, side = HEAVY[z]
        m, _ = self.P.matrix(k, y)
        a = self.blocks[k]
        name = self.P.p.t.c.name
        # which side of the block holds this class
        for s, m_ in ((0, m.T), (1, m)):
            if set(CLASS[z]) <= {name[j] for j in a[s]}:
                q = m_[:, [[name[j] for j in a[s]].index(w) for w in CLASS[z]]]
                _, v, w = np.linalg.svd(q)
                r = int((v > 1e-11 * v[0]).sum())
                return w[r:].conj().T
        raise KeyError(z)

    def __call__(self, y):
        """(ln J, S, {Yukawa: singular values}, masses)"""
        s, m, _ = self.P.heavy(y)
        out = {}
        for k, f in YUK.items():
            ix, ex, co = self.y[k]
            t = np.zeros([len(CLASS[z]) for z in f], complex)
            np.add.at(t, tuple(ix.T), co * np.exp(ex @ (y[: self.n] + 1j * y[self.n :])))
            a, b, h = (self.null(z, y) for z in f)
            assert h.shape[1] == 1 and a.shape[1] == b.shape[1] == 3, (k, a.shape, b.shape, h.shape)
            out[k] = np.linalg.svd(np.einsum("ijk,ia,jb,k->ab", t, a, b, h[:, 0]), compute_uv=False)
        return s + float(np.log(out["lepton"]).sum() - np.log(out["down"]).sum()), s, out, m


def grad(f, y, e=1e-5):
    return np.array([(f(y + e * u) - f(y - e * u)) / 2 / e for u in np.eye(len(y))])


def flat(p, y):
    _, s, w = np.linalg.svd(p.every(y)[1])
    return w[int((s > 1e-8 * s[0]).sum()) :]


def sharp(p, y):
    """(V, y) in 70 digits.  Zero.sharp wants the matrix with the D of the hidden roots not rescaled (m15_exact_zero.scaled rescales them: then V stops near 1e-38)."""
    old, p.every = p.every, lambda z: type(p).every(p, z)
    try:
        return p.sharp(y, steps=12)
    finally:
        p.every = old


def walk(P, y, sign, steps=120, width=0.25, floor=1e-6, roof=0.6):
    """Along the zeros of F and D towards larger (sign 1) or smaller S: [(S, lightest heavy pair, largest vev)]."""
    p, n = P.p, P.n
    f = lambda z: P.heavy(z)[0]  # noqa: E731
    least = lambda z: min(float(v.min()) for v in P.heavy(z)[1].values())  # noqa: E731
    out = [(f(y), least(y), float(np.exp(y[:n].max())))]
    for _ in range(steps):
        N = flat(p, y)
        d = N.T @ (N @ grad(f, y)) * sign
        if np.abs(d).max() < 1e-3:
            break
        z = p.newton(y + d * min(width / np.abs(d).max(), 1.0))
        if z is None or (f(z) - out[-1][0]) * sign <= 0 or np.exp(z[:n].max()) > roof:
            width /= 2
            if width < 1e-3:
                break
            continue
        if least(z) < floor:
            break
        y = z
        out.append((f(y), least(y), float(np.exp(y[:n].max()))))
    return out


def report(top, seeds, starts, walks, out="relations10_point.json", names=None):
    """S and ln J at zeros on S + HID + (35.1, 48.1); how S changes along the flat directions and with the coefficients that are not calculated; walks.  -> data/relations10_point.json"""
    path = DATA / out
    res = {"note": report.__doc__, "degree": int(top), "rows": []}
    on = json.load(open(names)) if names else sets()[0] + HID + ["35.1", "48.1"]
    res["fields"] = on
    for seed in map(int, seeds.split(",")):
        P = problem(on, int(top), seed)
        p, j, k = P.p, J(P, 6), 0
        for _, y in p.solve(int(starts), 7, up=0.5, low=1e-9, log=False):
            y = p.newton(y)
            if y is None:
                continue
            try:
                yuk = j(y)[2]
            except (AssertionError, KeyError, ValueError):                       # no light Higgs or too few light fields in this set
                yuk = {}
            s, m, _ = P.heavy(y)
            g = grad(lambda z, P=P: P.heavy(z)[0], y)
            N = flat(p, y)
            t = []
            for i in (P.n - 2, P.n - 1):                                         # derivative along the flat motion closest to ln|35.1|, ln|48.1|, per unit of that logarithm
                u = N.T @ N[:, i]
                t.append(float(g @ u / u[i]))
            q = P.pull(y)[0]
            pull = np.array(list(q.values()))
            r = {"draw": seed, "S": s, "|dS| on the flat directions": float(np.linalg.norm(N @ g)), "dS/dln|v| of the last two fields": t, "real flat directions": p.flat(y)[0], "change of S for a factor e in every drawn coefficient": float(np.sqrt((pull**2).sum())),
                 "the same by degree": {k: round(float(np.sqrt(sum(b**2 for a, b in q.items() if len(a) == k))), 2) for k in sorted({len(a) for a in q})}, "terms of F by degree": r8.ez.series(p, y), "yukawas to 6 vevs": {a: b.tolist() for a, b in yuk.items()}, "lightest heavy pair": min(float(v.min()) for v in m.values()), "vevs least, largest": [float(np.exp(y[: P.n].min())), float(np.exp(y[: P.n].max()))]}
            if k < int(walks):
                V, z = sharp(p, y)
                r["V in 70 digits"] = mv.mp.nstr(V, 3)
                for name, sg in (("up", 1), ("down", -1)):
                    w = walk(P, y, sg)
                    r["walk " + name + ": S, lightest pair, largest vev"] = [w[0], w[len(w) // 2], w[-1]]
            k += 1
            res["rows"].append(r)
            path.write_text(json.dumps(res) + "\n")
            print({a: b for a, b in r.items() if a not in ("yukawas to 6 vevs",)}, flush=True)


if __name__ == "__main__":
    import sys

    globals()[sys.argv[1]](*sys.argv[2:])
