# ruff: noqa: E501
"""What sets 1 and 2 of su3_7_nine.py say about our world.

ops SET      proton and lepton operators allowed by the lattice on the set, to every degree, with the lowest degree (no coefficient enters)
top SET      top matrix at the stored point: light Q, light u^c, light H_u (Goldstone out), couplings up to degree 7; canonical kinetic terms assumed
forces SET   one loop with the masses of the stored point: least miss of the three forces over the string coupling and the partner scale;
             the pairs without mass in the example are taken (a) at the partner scale, (b) anywhere up to 1e-10 of the string scale unless massless to every degree
Run: python FILE ops|top|forces|window|classes|higgs SET
"""

import itertools
import json
import sys
from collections import Counter
from math import log, pi

import mpmath as mp
import numpy as np
import su3_7_hidden_forces as hf
import su3_7_lattice as la
import su3_7_nine as nn
import su3_7_nine_mass as nm
import su3_7_nine_w as nw
import su3_7_pairs as sp
from scipy.optimize import linprog


def ops(n):
    s, p = la.Search(), sp.Pairs()
    on = nn.sets()[n - 1]
    b, _ = s.violations(np.array(on))
    vevs = [sp.row(s.w.tag[i], s.w.q[i]) for i in on]
    q3 = [((-1, 0), 1, 1), ((1, -1), -1, 1), ((0, 1), 1, 1)]
    lst = {"Q u Hu": [q3[0], ((1, 0), 0, -4), ((0, 0), -1, 3)], "Q d L/Hd": [q3[0], ((1, 0), 0, 2), ((0, 0), -1, -3)], "L e L/Hd": [((0, 0), 1, -3), ((0, 0), -1, -3), ((0, 0), 0, 6)],
           "u d d": [((1, 0), 0, -4), ((-1, 1), 0, 2), ((0, -1), 0, 2)], "Q Q Q L": [*q3, ((0, 0), -1, -3)], "u u d e": [((1, 0), 0, -4), ((-1, 1), 0, -4), ((0, -1), 0, 2), ((0, 0), 0, 6)]}
    for name, keys in lst.items():
        best, cnt = {}, 0
        for c in itertools.product(*[list(p.types(k)) for k in keys]):
            r = [sp.row(*x) for x in c]
            if la.coords(b, s.t - sum(r)) is None:
                continue
            cnt += 1
            bl = " ".join(sorted(x[0] for x in c))
            if bl not in best:
                z = p.lowest(vevs, r)
                best[bl] = z[0] if z else None
        good = sorted((v, k) for k, v in best.items() if v)
        print(name, "allowed combinations", cnt, "| lowest degree", good[0][0] if good else None, "| first:", good[:6], flush=True)


def vectors(w, idx):
    """Charged weight components as vectors of su3_7_flat.Model."""
    md, p = w.md, sp.Pairs()
    out = []
    for i in idx:
        nm_, ix = p.comp[i][:2]
        at, _, dims = md.blocks[nm_]
        x = np.zeros((3, 3) if nm_[0] == "P" else dims, complex)
        x[ix[0] if nm_[0] == "P" else ix] = 1
        v = np.zeros(md.dim, complex)
        v[at : at + int(np.prod(dims))] = [2**0.5 * np.trace(g @ x) for g in nn.po.sf.GM] if nm_[0] == "P" else x.ravel()
        out.append(v)
    return np.array(out).T


def null(m, extra=None):
    """Fields x (columns) with x^T m = 0, orthogonal to the columns of extra (Goldstones); 50-digit SVD."""
    n = m.rows
    a = mp.zeros(max(n, m.cols), n)
    for i in range(n):
        for j in range(m.cols):
            a[j, i] = m[i, j]
    _, s, v = mp.svd_c(a)
    r = sum(1 for x in s if x > 1e-14 * max(max(s), mp.mpf("1e-30")))
    n = np.array([[complex(v[i, j]) for j in range(n)] for i in range(r, n)]).conj().T
    if extra is not None and extra.size:
        q = np.linalg.svd(extra, full_matrices=False)
        q = q[0][:, q[1] > 1e-9 * q[1][0]]
        c = q.conj().T @ n
        k = np.linalg.svd(c, full_matrices=True)
        rk = int((k[1] > 1e-8).sum())
        n = n @ k[2].conj().T[:, rk:]
    return n


def top(n):
    d, z = nm.point(n)
    w = nw.build(n, d["top"], d["seed"])
    ss = nn.ss.Weights()
    p = sp.Pairs()
    phi = sum(complex(z[i]) * ss.vec[i] for i in w["on"])
    gen = ss.md.gen.reshape(-1, ss.md.dim, ss.md.dim)
    light = {}
    for k, part in (("Q", 0), ("u", 0), ("L", 1)):
        m = nm.matrix(w, k, z)[2]
        m = m if part == 0 else m.T
        e = vectors(ss, p.by[(sp.KEYS[k], sp.anti(sp.KEYS[k]))[part]])
        light[k] = null(m, e.conj().T @ (gen @ phi).T)
        print(k, "light fields", light[k].shape[1], [dict(sorted({t: round(float(np.sum(np.abs(light[k][[j for j, i in enumerate(w['charged'][k][part]) if w['names'][i] == t], c]) ** 2)), 3) for t in {w["names"][i] for i in w["charged"][k][part]}}.items(), key=lambda x: -x[1])[:4]) for c in range(light[k].shape[1])])
    q, u, h = w["charged"]["Q"][0], w["charged"]["u"][0], w["charged"]["L"][1]
    t = np.zeros((len(q), len(u), len(h)), complex)
    deg = Counter()
    for mono, v in w["poly"].items():
        c = [x for x in mono if x >= 64]
        if len(c) == 3:
            a, b, e = (next(x for x in c if x in s) for s in (q, u, h))
            t[q.index(a), u.index(b), h.index(e)] += v * np.prod([complex(z[x]) for x in mono if x < 64])
            deg[len(mono), " ".join(sorted(w["names"][x] for x in c))] += 1
    print("terms by degree", sorted(deg.items()))
    y = np.einsum("abc,ai,bj,ck->ijk", t, light["Q"], light["u"], light["L"])
    for k in range(y.shape[2]):
        print("light H_u", k, "singular values", np.linalg.svd(y[:, :, k])[1])
    # largest top over the light H_u (one direction chosen by hand)
    rng, best = np.random.default_rng(0), (0, None)
    for _ in range(4000):
        c = rng.normal(size=y.shape[2]) + 1j * rng.normal(size=y.shape[2])
        s = np.linalg.svd(y @ (c / np.linalg.norm(c)))[1]
        if s[0] > best[0]:
            best = s[0], s
    print("largest y_top over the light H_u directions, with charm and up there:", best[1])
    v = np.linalg.svd(t)[1].max()
    print("largest coupling before projecting on light fields:", v)


def classes(n):
    """Discrete charge left on the set (no coefficient): classes of every kind of field, pairs that can weigh, the net number that must stay light in each class,
    and whether the light Q, u^c and H_u of these classes can couple at any degree."""
    s, p = la.Search(), sp.Pairs()
    b, _ = s.violations(np.array(nn.sets()[n - 1]))
    inside = lambda v: la.coords(b, v) is not None  # noqa: E731
    must = {}
    eaten = {"e": 2, "L": 1, "8": 1}
    for k in "QudeL8W":
        cl = []  # [representative row, copies in part 0, copies in part 1 with the opposite charge that can pair with it]
        for part, key in enumerate((sp.KEYS[k], sp.anti(sp.KEYS[k]))):
            for x, c in p.types(key).items():
                r = sp.row(*x) if part == 0 else s.t - sp.row(*x)
                for y in cl:
                    if inside(r - y[0]):
                        y[1 + part][x[0]] += c
                        break
                else:
                    cl.append([r, Counter(), Counter()])
                    cl[-1][1 + part][x[0]] += c
        # Goldstones: class of the W charge zero, i.e. x + y = 0 instead of t
        print(k, "eaten pairs", eaten.get(k, 0))
        for r, a, c in cl:
            print("     class", "| fields", dict(a), "| partners", dict(c), "| net", sum(a.values()) - sum(c.values()))
        must[k] = cl
    print("top couplings between classes (Q, u, H_u numbers in the class):")
    for q in must["Q"]:
        for u in must["u"]:
            for h in must["L"]:
                if h[2] and q[1] and u[1] and inside(q[0] + u[0] - h[0]):  # H_u row = t - h[0]
                    print("     ", dict(q[1]), dict(q[2]), "|", dict(u[1]), dict(u[2]), "| H_u", dict(h[2]), "against L", dict(h[1]))


def higgs(n):
    """Top couplings between Q and u^c that stay light and every kind of H_u, with the number of L fields that can give that H_u a mass.
    A light H_u in a class with a H_u and b >= a fields L costs b - a + 1 complex conditions."""
    s, p = la.Search(), sp.Pairs()
    on = nn.sets()[n - 1]
    b, _ = s.violations(np.array(on))
    inside = lambda v: la.coords(b, v) is not None  # noqa: E731
    vevs = [sp.row(s.w.tag[i], s.w.q[i]) for i in on]
    f = lambda k: [(x[0], sp.row(*x)) for x, c in p.types(k).items() for _ in range(c)]  # noqa: E731
    lu, lq = ([x for x in f(sp.KEYS[k]) if not any(inside(s.t - x[1] - y[1]) for y in f(sp.anti(sp.KEYS[k])))] for k in "uQ")
    hu, ld, res = f(sp.anti(sp.KEYS["L"])), f(sp.KEYS["L"]), {}
    for h in hu:
        a, c = sum(inside(h[1] - x[1]) for x in hu), sum(inside(s.t - h[1] - y[1]) for y in ld)
        for q in lq:
            for u in lu:
                if inside(s.t - h[1] - q[1] - u[1]):
                    r = p.lowest(vevs, [h[1], q[1], u[1]])
                    key = (a, c, q[0], u[0])
                    res[key] = min(res.get(key, 99), int(r[0]) if r else 99)
    for (a, c, q, u), r in sorted(res.items(), key=lambda t: t[1]):
        print(f"  {a} H_u against {c} L: {q} {u}, lowest degree {r}, conditions for a light H_u: {max(0, c - a + 1)}")
    if n == 3:
        import su3_7_exact as ex
        rows = np.round(s.w.m.T).astype(int)
        rest = [x for x in on if x not in (14, 20)]
        print("set 3 without B2[202], B3[202]: stable", la.stable(s.rows[rest][:, :7].astype(float)), "| F of B2[122], B3[122] there:", [ex.prove(rows, rest, [x])[0] for x in (10, 16)])


def window(n):
    """No coefficient used: only the pairs massless to every degree sit at the partner scale, all other extra pairs anywhere between it and M."""
    exact = {1: {"8": 2, "W": 1, "L": 1}, 2: {"8": 1, "W": 1, "e": 1}}[n]
    tot = {"Q": 1, "u": 1, "d": 6, "e": 6, "L": 20, "8": 2, "W": 1}
    for ms in (1e3, 1e4, 1e6, 1e8, 1e10, 1e12):
        res = []
        for x in np.arange(1, 40, 0.25):
            big = hf.scale(x)
            r = hf.base(x, ms) - x - sum(c * np.array(hf.B[k]) for k, c in exact.items()) * log(big / ms) / 2 / pi
            m = np.array([(c - exact.get(k, 0)) * np.array(hf.B[k]) for k, c in tot.items()]).T / 2 / pi
            o = linprog(np.r_[np.zeros(len(tot)), 1], A_ub=np.block([[-m, -np.ones((3, 1))], [m, -np.ones((3, 1))]]), b_ub=np.r_[-r, r], bounds=[*[(0, log(big / ms))] * len(tot), (0, None)])
            res.append((round(float(o.fun), 2), float(x)))
        ok = [x for f, x in res if f <= 0.5]
        print(f"set {n} partners {ms:.0e}: least miss, 1/alpha", min(res), "| window with miss <= 0.5", (min(ok), max(ok)) if ok else None, flush=True)


def forces(n):
    d = json.loads((nn.ss.DATA / f"su3_7_nine_mass_{n}.json").read_text())["sectors"]
    eaten = {"e": 2, "L": 1, "8": 1}
    exact = {1: {"8": 2, "W": 1, "L": 1}, 2: {"8": 1, "W": 1, "e": 1}}[n]
    heavy = [(k, float(x)) for k, r in d.items() for x in r["masses"]]
    light = {k: r["zero"] - eaten.get(k, 0) - (k == "L") for k, r in d.items()}  # one doublet pair is the Higgs
    print("heavy", Counter(k for k, _ in heavy), "light beside the Higgs pair", light)
    for free in (False, True):
        best = None
        for ms in 10.0 ** np.arange(3, 16.1, 0.5):
            for x in np.arange(1, 40, 0.25):
                big = hf.scale(x)
                r = hf.base(x, ms) - x
                for k, m in heavy:
                    r = r - np.array(hf.B[k]) * log(big / max(ms, m * big)) / 2 / pi
                cols, room = [], []
                for k, c in light.items():
                    r = r - c * np.array(hf.B[k]) * log(big / ms) / 2 / pi
                    if free and c - exact.get(k, 0) > 0 and 1e-10 * big > ms:
                        cols.append((c - exact.get(k, 0)) * np.array(hf.B[k]) / 2 / pi)
                        room.append(log(1e-10 * big / ms))
                if cols:
                    m = np.array(cols).T
                    a = np.block([[m, -np.ones((3, 1))], [-m, -np.ones((3, 1))]])
                    o = linprog(np.r_[np.zeros(len(cols)), 1], A_ub=a, b_ub=np.r_[-r, r], bounds=[*((0, q) for q in room), (0, None)])
                    miss, r = o.fun, r + m @ o.x[:-1]
                else:
                    miss = np.abs(r).max()
                if best is None or miss < best[0]:
                    best = float(miss), float(ms), float(x), np.round(r, 2).tolist()
        print("light pairs free up to 1e-10 M" if free else "light pairs at the partner scale", "| least miss in 1/alpha, partner scale, 1/alpha at M, r3 r2 r1:", best, flush=True)
    for ms in (1e3, 1e4, 1e6, 1e8, 1e10, 1e12):
        print(f"{ms:.0e}", min((round(float(np.abs(hf.base(x, ms) - x - sum(np.array(hf.B[k]) * log(hf.scale(x) / max(ms, m * hf.scale(x))) for k, m in heavy) / 2 / pi - sum(c * np.array(hf.B[k]) for k, c in light.items()) * log(hf.scale(x) / ms) / 2 / pi).max()), 2), float(x)) for x in np.arange(1, 40, 0.25)))


if __name__ == "__main__":
    {"ops": ops, "top": top, "forces": forces, "window": window, "classes": classes, "higgs": higgs}[sys.argv[1]](int(sys.argv[2]))
