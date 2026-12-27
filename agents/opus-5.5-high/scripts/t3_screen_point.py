# ruff: noqa: E501, E741
"""Proton couplings of the families at a point of T3, colour signs and eaten pairs included (task t3-screen).

As t3_proton_family.py (exact cubic W; terms with more vevs = largest product of the actual vevs, modulus one, random phase; K masses = one chosen number times vevs), with three corrections:
1. the states of the colours 2 and 3 of d are listed in a different order and carry different signs; here one mass matrix (colour 3) and the exact signs that take colour 3 to colour 2 (linear system modulo 2);
2. the pairs u and e eaten by the gauge bosons of the broken Pati-Salam group are the exact directions (vevs of the neutrinos of the same multiplets), not a random one;
3. the light Higgs pair is the lightest pair of the doublets without mass from W, not an arbitrary one.
Run: python FILE LIGHT.json OUT.json NAME [NAME ...]        LIGHT: {NAME: {S, points: [{size, median vev, z}]}}
"""

import json
import sys
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_cubic import Cubic, gf2
from t3_proton_dim5 import MSTRING
from t3_proton_family import ALLOWED5, kdeg
from t3_proton_light import D2, D3, DB, HD, LD, U1, U3, E, Q
from t3_proton_s1 import bound
from t3_proton_size import Size

DRAWS, KS = 20, (1e8, 1e10, 1e12, 1e13, 1e14, 1e15, 1e16)
FC = [(258, 226, 290, 250), (227, 267, 263, 279), (376, 379, 411, 396), (77, 0, 161, 193), (55, 144, 136, 75)]  # (u, d, e, neutrino) of the five (4bar, 1, 2)
FB = [(170, 11, 3, 129), (462, 414, 311, 455)]  # the two mirrors
neg = lambda a: tuple(-x for x in a)  # noqa: E731
norm = lambda x: float(np.linalg.norm(x))  # noqa: E731


def colour_signs(c, sign):
    """{d: sign} that takes the colour 3 states of the d to the colour 2 states, from every cubic d D n and u d d of the exact W; unique up to the common sign of each connected part (none seen in u d d)."""
    H = lambda a: [c.head[i] for i in c.states(a)]  # noqa: E731
    zero, eq = (0, 0, 0, 0), []
    t = {a: c.tensor(sign, a, neg(a), zero) for a in (D2, D3)}
    p, q = ([H(b).index(x) for x in H(a)] for a, b in ((D3, D2), (neg(D3), neg(D2))))
    a, b = t[D3], t[D2][np.ix_(p, q)]
    assert ((np.abs(a) > 0.5) == (np.abs(b) > 0.5)).all()
    for i, j, n in zip(*np.nonzero(np.abs(a) > 0.5), strict=True):
        eq.append(({H(D3)[i], 1000 + H(neg(D3))[j]}, int(a[i, j, n] * b[i, j, n] < 0)))
    u = c.tensor(sign, U1, D2, D3)[:, p]
    for x, i, j in zip(*np.nonzero(np.abs(u) > 0.5), strict=True):
        eq.append(({H(D3)[i], H(D3)[j]}, int(u[x, i, j] * u[x, j, i] > 0)))
    s = gf2(eq)
    assert s is not None, "no choice of colour signs"
    eta = np.array([(-1) ** s.get(i, 0) for i in H(D3)])
    T = u * eta[None, :, None]
    assert np.abs(T + T.transpose(0, 2, 1)).max() < 1e-9
    return T


def isospin_signs(c, sign):
    """The same for the two states of every L: L L e as an antisymmetric tensor in the basis of the lower states."""
    H = lambda a: [c.head[i] for i in c.states(a)]  # noqa: E731
    LU, zero, eq = (0, 0, 1, -3), (0, 0, 0, 0), []
    t = {a: c.tensor(sign, a, neg(a), zero) for a in (LD, LU)}
    p, q = ([H(b).index(x) for x in H(a)] for a, b in ((LD, LU), (neg(LD), neg(LU))))
    a, b = t[LD], t[LU][np.ix_(p, q)]
    assert ((np.abs(a) > 0.5) == (np.abs(b) > 0.5)).all()
    for i, j, n in zip(*np.nonzero(np.abs(a) > 0.5), strict=True):
        eq.append(({H(LD)[i], 1000 + H(neg(LD))[j]}, int(a[i, j, n] * b[i, j, n] < 0)))
    u = c.tensor(sign, LU, LD, E)[p]
    for i, j, x in zip(*np.nonzero(np.abs(u) > 0.5), strict=True):
        eq.append(({H(LD)[i], H(LD)[j]}, int(u[i, j, x] * u[j, i, x] > 0)))
    s = gf2(eq)
    assert s is not None, "no choice of isospin signs"
    T = u * np.array([(-1) ** s.get(i, 0) for i in H(LD)])[:, None, None]
    assert np.abs(T + T.transpose(1, 0, 2)).max() < 1e-9
    return T


def split(a):
    """Exact left null space of the mass matrix a (families, columns of conjugate vectors)."""
    a = a / np.maximum(np.linalg.norm(a, axis=0), 1e-300)
    u, s, _ = np.linalg.svd(a)
    assert s[-1] > 1e-14, s
    return u[:, a.shape[1] :].conj()


class Point:
    def __init__(self, m, c, sign, T, S, z, v):
        self.c, self.v = c, v
        g = Size(m, S, z)
        H = self.H = lambda a: [c.head[i] for i in c.states(a)]
        self.cub = {"QuH": c.tensor(sign, Q, U3, HD), "QdL": c.tensor(sign, Q, D3, LD), "udd": T, "LLe": None, "ueD": c.tensor(sign, U3, E, DB)}
        self.cub["LLe"] = isospin_signs(c, sign)
        self.big = {}
        for op, w in (("QuH", (Q, U3, HD)), ("QdL", (Q, D3, LD)), ("udd", (U1, D3, D3)), ("ueD", (U3, E, DB))):
            h = [H(a) for a in w]
            x = np.array([[[0 if op == "udd" and j >= k else g(op, i, j, k) for k in h[2]] for j in h[1]] for i in h[0]])
            self.big[op] = x * (np.abs(self.cub[op]) == 0)
        self.mass = {}
        for a, op in ((D3, "uu"), (U3, "uu"), (E, "ee"), (LD, "LL")):
            i0, j0 = H(a), H(neg(a))
            w0 = c.mass(sign, z, a)[0]
            hi = np.array([[g(op, i, j) for j in j0] for i in i0]) * (np.abs(w0) < 1e-12)
            kd = [[kdeg(m, S, g.lo.ph, i, j, op) for j in j0] for i in i0]
            self.mass[a] = w0, hi, np.array([[0 if x is None else v**x for x in r] for r in kd])
        self.gold = {}
        for a, n in ((U3, 0), (E, 2)):
            x, y = np.zeros(len(H(a)), complex), np.zeros(len(H(neg(a))), complex)
            for r in FC:
                x[H(a).index(r[n])] = z.get(r[3], 0)
            for r in FB:
                y[H(neg(a)).index(r[n])] = z.get(r[3], 0)
            self.gold[a] = np.outer(x, y) / norm(x) / norm(y)  # eaten pair: string-scale mass, up to the signs of the cubic frame, which only rotate it

    def draw(self, mk, n):
        r = np.random.default_rng([n, 5])
        ph = lambda s: np.exp(2j * np.pi * r.random(s))  # noqa: E731
        full, fam = {}, {Q: np.eye(3)}
        for a, (w0, hi, k) in self.mass.items():
            full[a] = w0 + hi * ph(hi.shape) + k * mk / MSTRING * ph(k.shape)
            if a in self.gold:
                full[a] = full[a] + self.gold[a]
            if a != LD:
                fam[a] = split(full[a])
        t = {}
        for op, x in self.big.items():
            y = x * ph(x.shape)
            t[op] = self.cub[op] + (y - y.transpose(0, 2, 1) if op == "udd" else y)
        # doublets: 8 L x 5 H.  Lightest pair = light Higgs; the other four H take four L away
        M = full[LD]
        u, s, vh = np.linalg.svd(M)
        hu, hd = vh[-1].conj(), u[:, 4].conj()
        fam[LD] = u[:, 5:].conj()
        # tensor "QuH" lists H by the states of HD; the partners in the mass matrix are those of -LD: same multiplets
        o = [self.H(neg(LD)).index(i) for i in self.H(HD)]
        out = {"Higgs pair in the string scale": float(s[4]), "H extra": float(s[3])}
        up = np.einsum("quh,h,um->qm", t["QuH"], hu[o], fam[U3])
        down = np.einsum("qdl,l,dm->qm", t["QdL"], hd, fam[D3])
        out["up"], out["down"] = np.linalg.svd(up, compute_uv=False), np.linalg.svd(down, compute_uv=False)
        V = np.linalg.svd(up)[0].conj().T @ np.linalg.svd(down)[0]
        out["V_tb"] = abs(V[0, 0])
        out["L283 in Hd"], out["d379 in the families"] = abs(hd[self.H(LD).index(283)]), norm(fam[D3][self.H(D3).index(379)])
        ll = self.cub["LLe"]
        out["lepton"] = np.linalg.svd(np.einsum("ble,b,lm,en->mn", ll, hd, fam[LD], fam[E]), compute_uv=False)
        out["LLe, cubic part"] = norm(np.einsum("ble,bk,lm,en->kmn", ll, fam[LD], fam[LD], fam[E]))
        a = np.einsum("uab,um,an->mnb", t["udd"], fam[U3], fam[D3])
        b = np.einsum("qdl,ln->qdn", t["QdL"], fam[LD])
        e = np.einsum("ueD,um,en->mnD", t["ueD"], fam[U3], fam[E])
        N = full[D3]
        sc = np.linalg.norm(N, axis=0)
        u, s, vh = np.linalg.svd(N / sc)
        pin = (vh.conj().T / s) @ u[:, : len(s)].conj().T / sc[:, None]
        a4, b4 = a @ fam[D3], np.einsum("qdn,dm->qnm", b, fam[D3])
        out["udd"], out["QdL"] = norm(a4), norm(b4)
        out["4"] = norm(np.einsum("mnx,qlx->mnql", a4, b4.conj()))
        out["6"] = norm(np.einsum("mnb,Db,Dd,qdl->mnql", a, pin, pin.conj(), b.conj(), optimize=True)) / MSTRING**2
        y = np.einsum("mnb,Db,opD->mnop", a, pin, e, optimize=True)
        out["5"] = norm(y - y.transpose(2, 1, 0, 3)) / MSTRING
        out["d pairs, GeV"] = np.linalg.svd(N, compute_uv=False)[-3:] * MSTRING
        return out


def table(p):
    rows = []
    for mk in KS:
        r = [p.draw(mk, n) for n in range(DRAWS)]
        x = {"K mass": mk} | {k: np.median([y[k] for y in r], axis=0).tolist() for k in r[0]}
        x["partners above, from 4"], x["6 / bound"], x["5 / bound, partners 3 TeV"] = (x["4"] / bound(1.0)) ** 0.5, x["6"] / bound(1.0), x["5"] / ALLOWED5
        rows.append(x)
        f = lambda y: float(f"{y:.1e}") if np.isscalar(y) else [float(f"{a:.1e}") for a in y]  # noqa: E731
        print({k: f(y) for k, y in x.items()}, flush=True)
    return rows


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    c = Cubic(m)
    sign = c.signs()
    T, out = colour_signs(c, sign), {}
    for name in sys.argv[3:]:
        r = json.loads(Path(sys.argv[1]).read_text())[name]
        p = r["points"][0]
        z = {i: complex(*x) for i, x in zip(r["S"], p["z"], strict=True) if abs(complex(*x)) > 1e-7}
        print("==", name, len(z), "fields on, median vev", p["median vev"], flush=True)
        out[name] = table(Point(m, c, sign, T, sorted(z), z, p["median vev"]))
        Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
