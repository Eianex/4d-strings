# ruff: noqa: E501
"""Walk along the vacua (F = D = 0) of any content of a2cubed inside an exact Z3 (task a2cubed-alist-walk).

The method and most of the code are those of a2cubed_b8_walk.py; new here: any content and any character of a2cubed_alist_ceiling.py, hidden groups larger than
SU(2) (D terms and invariance of W for all neutral hidden roots), pairs eaten by broken gauge bosons with the charges of e (their directions are removed from the mass
matrix, the massive vector enters the forces), triplets W3, and baryon triality: H_d is the partner of H_u in mu, the invariant fields play N, and Q L d, L L e are measured.
`table`: every term of W (degree <= KW), of the pair masses (<= KM vevs), N Nbar and L H_u N (<= KN), Yukawas (<= KM). Coefficients random of modulus 0.5 to 1.5, hidden invariance
imposed only among neutral fields; cubic ones have the modulus of a2cubed_couplings.py. Units 1/sqrt(alpha').
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE table CEILING.jsonl LINE OUT.pkl [KW KM KN]
     ... python FILE walk OUT.pkl SEED SECONDS OUT.json [K] [SCAN SECONDS]
     ... python FILE higher OUT.json NAME TABLE_K1.pkl K1 DRAWS
     ... python FILE summary OUT.json
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter
from math import pi
from pathlib import Path

import a2cubed_28_joint as jt
import a2cubed_28_joint_walk as wk
import a2cubed_51_check_rules as ru
import a2cubed_alist_ceiling as ce
import a2cubed_alist_flat as fl
import a2cubed_b8_walk as bw
import a2cubed_filters_all as al
import a2cubed_solve as so
import goldstone as gs
import mpmath as mp
import networkx as nx
import numpy as np

MS, VH, U = bw.MS, bw.VH, 432
TINY = 1e-9                                                         # a U(1) broken by 1e-9 is broken at 1e9 GeV
wk.GOOD = 1e-29                                                     # a residual V gives false masses of size sqrt(V)
TYPE = {"Q": "Q", "u": "u", "d": "d", "e": "e", "L": "L", "W3": "T", "octet": "8", "six": "6"}


def roots(c):
    """[(root, 6Y, raising operator)] of the hidden positive roots on the components without colour and weak charge; keys of these components."""
    keys = sorted(c.by["1"] + c.by["e"] + c.by["eb"])
    q = [c.q[c.top[k]] for k in keys]
    at = {(k[0], tuple(v)): i for i, (k, v) in enumerate(zip(keys, q, strict=True))}
    pos = [np.array(r) for r in c.hroots]
    known = {tuple(r) for r in pos}
    simple = [r for r in pos if not any(tuple(r - s) in known for s in pos)]
    op = {}
    for r in simple:
        m = np.zeros((len(keys), len(keys)))
        for i, k in enumerate(keys):
            j = at.get((k[0], tuple(q[i] + r)))
            if j is not None:
                m[j, i] = 1
        op[tuple(r)] = m
    for a, b in itertools.permutations(simple, 2):                       # all weights have multiplicity one, so entries 1 are a representation
        assert np.abs(op[tuple(a)] @ op[tuple(b)].T - op[tuple(b)].T @ op[tuple(a)]).max() < 1e-9
    while len(op) < len(pos):
        for r in pos:
            for s in simple:
                if tuple(r) not in op and tuple(r - s) in op:
                    x, y = op[tuple(s)], op[tuple(r - s)]
                    z = x @ y - y @ x
                    if z.any():
                        op[tuple(r)] = z / np.abs(z).max()
    y6 = c.g @ c.y36 / 6 / U * (-1 if c.flip else 1)
    return [(r, int(round(float(r @ y6))), op[tuple(r)]) for r in pos], keys


def table(source, line, out, kw=8, km=8, kn=8):
    t0, kw, km, kn = time.time(), int(kw), int(km), int(kn)
    with open(source, encoding="utf8") as h:
        r = json.loads(h.read().splitlines()[int(line)])
    key, chi = r["key"], np.array(r["chi"])
    v = ce.pr.Vac(key)
    val, even = al.even(v.c, chi, 3)
    c, x = v.ru, {k: int(val[i]) for k, i in v.c.top.items()}
    keys = sorted((a for a, _ in even), key=lambda k: c.neutral[k])
    ids = np.array([c.neutral[k] for k in keys])
    n, pos = len(ids), {int(i): a for a, i in enumerate(ids)}
    f, size = ru.Finder(c, ids, (max(kw, km) + 1) // 2), bw.Size(c)
    ph = ce.phases(v.c, val)
    trial = ph["L"] == ph["Hd"]
    names, shape, ten, ent, row, mod = [], {}, [], [], [], []

    def put(t, e, q, z):
        ten.append(names.index(t))
        ent.append(e)
        row.append([*(pos[i] for i in q), *[n] * (10 - len(q))])
        mod.append(z)

    def fill(t, legs, k0, k1, skip=lambda z: False):
        names.append(t)
        shape[t] = tuple(len(a) for a in legs)
        for e, z in enumerate(itertools.product(*legs)):
            if sum(x[k] for k, _ in z) % 3 or skip(z):
                continue
            for k in range(k0, k1 + 1):
                for q in f.terms([i for _, i in z], k):
                    put(t, e, q, size([*(i for _, i in z), *q]) if len(z) + k == 3 else 0.0)
        print(t, shape[t], sum(a == names.index(t) for a in ten), round(time.time() - t0), "s", flush=True)

    names.append("W")
    shape["W"] = (1,)
    for d in range(3, kw + 1):
        w = f.terms([], d)
        for q in w:
            put("W", 0, q, size(q) if d == 3 else 0.0)
        print("W of degree", d, len(w), round(time.time() - t0), "s", flush=True)
    kinds = [t for t, (a, b, _) in ce.PAIR.items() if c.by.get(a) and c.by.get(b)]
    assert "X" not in kinds
    for t in kinds:
        fill("M" + t, ru.legs(c, ce.PAIR[t][2]), 1, km, (lambda z: z[0][0] > z[1][0]) if ce.PAIR[t][0] == ce.PAIR[t][1] else (lambda z: False))
    q, uu, h = ru.legs(c, "Q u H")
    hu = [z for z in h if x[z[0]] == ph["Hu"]]
    fill("yu", (q, uu, hu), 0, km)
    q, dd, el = ru.legs(c, "Q d L")
    fill("yd", (q, dd, [z for z in el if x[z[0]] == ph["Hd"]]), 0, km)
    l1, l2, ee = ru.legs(c, "L L e")
    fill("ye", ([z for z in l1 if x[z[0]] == ph["L"]], ee, [z for z in l2 if x[z[0]] == ph["Hd"]]), 0, km, (lambda z: z[0][0] >= z[2][0]) if trial else (lambda z: False))
    if not trial:
        nu, nb = ([(k, c.neutral[k]) for k in c.by["1"] if x[k] == s * ph_n % 3] for ph_n in [-(ph["L"] + ph["Hu"]) % 3] for s in (1, -1))
        fill("MN", (nb, nu), 1, kn)
        h, el = ru.legs(c, "H L")
        fill("yn", ([z for z in el if x[z[0]] == ph["L"]], [z for z in h if x[z[0]] == ph["Hu"]], nu), 0, kn)
    ops = []
    rt, comps = roots(c)
    at = {k: i for i, k in enumerate(comps)}
    inv = [at[k] for k in keys]
    neutral = [(tuple(z), m) for z, y, m in rt if not y]
    for z, m in neutral:
        s = m[np.ix_(inv, inv)]
        whole = np.abs(m[:, inv]).sum() == np.abs(s).sum() and np.abs(m[inv]).sum() == np.abs(s).sum()   # the root commutes with the symmetry
        simple = not any(tuple(np.subtract(z, w)) in dict(neutral) for w, _ in neutral)
        if s.any():
            ops.append((s, bool(whole and simple)))
    vec = []
    for _, y, m in rt:
        if y:
            assert abs(y) == 6
            up = m if y == 6 else m.T
            vec.append((up[np.ix_([at[k] for k, _ in ee], inv)], up.T[np.ix_([at[k] for k, _ in ru.legs(c, "eb e")[0]], inv)]))
    chol = np.linalg.cholesky(c.g.astype(float))
    a = c.q / U @ chol
    b = np.linalg.svd(a[[c.neutral[k] for k in c.by["1"]]], full_matrices=False)
    w = b[2][: int((b[1] > 1e-8).sum())].T
    rows = {t: [x[k] for k in c.by[ce.PAIR[t][0]]] for t in kinds}
    cols = {t: [x[k] for k in c.by[ce.PAIR[t][1]]] for t in kinds}
    d = {"key": key, "line": int(line), "symmetry": r["symmetry"], "net N": r["net N"], "chi": r["chi"], "n": n, "keys": keys, "ids": ids, "names": names, "shape": shape, "ten": np.array(ten), "ent": np.array(ent), "pos": np.array(row),
         "size": np.array(mod), "phase": ph, "trial": trial, "rows": rows, "cols": cols, "Q": a[ids] @ w, "xi": -(a.sum(0) @ w) / 48 / pi**2, "ops": ops, "vec": vec, "kinds": kinds,
         "kw": kw, "km": km, "kn": kn, "set": list(range(n))}
    d["cubic"] = one_top(d)
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print(key, r["symmetry"], "net", r["net N"], "invariant", n, "terms", len(ten), "phases", ph, "cubic H_u", d["cubic"], "hidden roots that act", len(ops), "for W", sum(o[1] for o in ops), "eaten pairs", len(vec), "rank", w.shape[1], round(time.time() - t0), "s", flush=True)


def invariant(rows, ops):
    """[(monomials, orthonormal invariants on them)]: kernel of the simple raising operators, one connected set at a time."""
    g, ent, where = nx.Graph(), {}, {r: k for k, r in enumerate(rows)}
    g.add_nodes_from(range(len(rows)))
    for a, m in enumerate(ops):
        for k, r in enumerate(rows):
            for i in set(r):
                for j in np.flatnonzero(m[:, i]):
                    y = list(r)
                    y.remove(i)
                    im = a, tuple(sorted([*y, int(j)]))
                    ent.setdefault(im, {}).setdefault(k, 0.0)
                    ent[im][k] += r.count(i) * m[j, i]
                    g.add_edge(k, im)
    out = []
    for s in nx.connected_components(g):
        k, im = [z for z in s if isinstance(z, int)], [z for z in s if not isinstance(z, int)]
        if not k:
            continue
        ix = {z: i for i, z in enumerate(k)}
        m = np.zeros((len(im), len(k)))
        for i, z in enumerate(im):
            for q, y in ent[z].items():
                m[i, ix[q]] = y
        if not im:
            out.append((k, np.eye(len(k))))
            continue
        _, sv, vh = np.linalg.svd(m)
        vh = vh[int((sv > 1e-9).sum()):]
        if len(vh):
            out.append((k, vh))
    assert len(where) == len(rows)
    return out


class Pot(bw.Pot):
    def __init__(self, d, k):
        self.n, self.k, self.Q, self.xi = d["n"], k, d["Q"], d["xi"]
        self.op = [m for m, _ in d["ops"]]
        dg, self.part = (d["pos"] < d["n"]).sum(1), []
        for j in range(3, k + 1):
            t = np.flatnonzero((d["ten"] == d["names"].index("W")) & (dg == j))
            if len(t):
                rows = [tuple(r[:j]) for r in d["pos"][t].tolist()]
                self.part.append((np.array([np.bincount(r, minlength=self.n) for r in rows]), invariant(rows, [m for m, s in d["ops"] if s]), d["size"][t]))

    def draw(self, rng):
        x, c = [], []
        for m, blocks, z in self.part:
            a, b = so.zs.coefficient(rng, len(m)), np.zeros(len(m), complex)
            for k, s in blocks:
                b[k] = s.T @ (s @ a[k])
            if m[0].sum() == 3:
                k = np.abs(b) > 1e-12
                b[k] *= z[k] / np.abs(b[k])
            x.append(m)
            c.append(b)
        x, c = np.vstack(x), np.concatenate(c)
        ok = np.abs(c) > 1e-12
        self.x, self.c = x[ok], c[ok]
        return self.x, self.c

    def residual(self, z, k):
        n = self.n
        v = z[:n] + 1j * z[n:]
        f, w = self.f(v, k)
        s, d = np.sqrt(0.5), (np.abs(v) ** 2) @ self.Q - self.xi
        dd = 2 * s * self.Q.T
        r, j = [f.real, f.imag, s * d], [np.block([[w.real, -w.imag], [w.imag, w.real]]), np.c_[dd * v.real, dd * v.imag]]
        for m in self.op:
            a, b = m @ v, v.conj() @ m                                   # o = v* m v
            o, do = v.conj() @ a, np.r_[a + b, 1j * (b - a)]
            r.append(np.array([o.real, o.imag]))
            j += [do.real[None], do.imag[None]]
        return np.concatenate(r), np.vstack(j)

    def broken(self, v):
        """(independent directions T v, generators) of the neutral hidden group that act on the invariant fields."""
        t = np.array([*(self.Q.T * v), *(m @ v for m in self.op), *(m.T @ v for m in self.op)])
        t = t / np.maximum(np.abs(t).max(0), 1e-30) * (np.abs(t).max(0) > TINY)   # each field in units of its own vev
        return int(np.linalg.matrix_rank(t, 1e-7)), len(t)


def basis(g):
    """Orthonormal directions of a list of vectors."""
    if not g:
        return []
    _, s, w = np.linalg.svd(np.array([a / np.linalg.norm(a) for a in g]), full_matrices=False)
    return list(w[s > 1e-6])


def perp(cols, n, r):
    """Orthonormal basis (columns) orthogonal to the r largest directions of the given vectors."""
    return np.linalg.svd(np.array(cols).T)[0][:, r:] if r else np.eye(n, dtype=complex)


def null(a, low=1e-14):
    """Null space (orthonormal columns) by elimination with complete pivoting, exact to rounding for matrices whose entries span many decades, where an SVD mixes
    in 1e-17 / (least mass); pivots below LOW count as zero. Also the pivots."""
    a = np.array(a)
    m, n = a.shape
    col, piv = np.arange(n), []
    for r in range(min(m, n)):
        i, j = np.unravel_index(np.abs(a[r:, r:]).astype(float).argmax(), (m - r, n - r))
        a[[r, r + i]] = a[[r + i, r]]
        a[:, [r, r + j]] = a[:, [r + j, r]]
        col[[r, r + j]] = col[[r + j, r]]
        if abs(a[r, r]) < low:
            break
        piv.append(float(abs(a[r, r])))
        a[r] = a[r] / a[r, r]
        k = [i for i in range(m) if i != r]
        a[k, r + 1:] = a[k, r + 1:] - a[k, r][:, None] * a[r, r + 1:][None]
        a[k, r] = a[k, r] * 0
    r = len(piv)
    z = np.zeros((n, n - r), a.dtype)
    z[col[:r]] = -a[:r, r:]
    z[col[r:], np.arange(n - r)] = 1
    if a.dtype != object:
        return np.linalg.qr(z)[0], piv
    for k in range(n - r):                                               # Gram and Schmidt, twice, for numbers with more digits
        for _ in range(2):
            for i in range(k):
                z[:, k] = z[:, k] - z[:, i] * (z[:, i].conj() @ z[:, k])
        z[:, k] = z[:, k] / mp.sqrt((z[:, k].conj() @ z[:, k]).real)
    return z, piv


def light_n(m, g1, g2):
    """N left by W and by the hidden vectors that carry Z3 charge (Goldstone N along g1, Nbar along g2)."""
    a, b = (np.array(g).T if len(g) else np.zeros((k, 0), m.dtype) for g, k in ((g1, m.shape[1]), (g2, m.shape[0])))
    z = np.vstack([np.hstack([m, b.conj()]), np.hstack([a.conj().T, np.zeros((a.shape[1], b.shape[1]), m.dtype)])])
    z, piv = null(z)
    return np.linalg.qr(z[: m.shape[1]])[0] if m.dtype != object else z[: m.shape[1]], piv, z.shape[1] - (m.shape[1] - m.shape[0])


# products of couplings below the bound (m / 100 GeV)^2 of table II of hep-ph/9906209; a = lambda_ijk, b = lambda'_ijk, indices from 1
def bounds(a, b):
    A, B = (lambda i, j, k: abs(a[i - 1, j - 1, k - 1])), (lambda i, j, k: abs(b[i - 1, j - 1, k - 1]))
    t, one, two = (1, 2, 3), (1, 2), (2, 3)
    q = [(max(A(1, j, 1) * A(1, j, 2) for j in t), 7e-7), (A(2, 3, 1) * A(1, 3, 1), 7e-7), (A(2, 3, 1) * A(2, 3, 2), 5.3e-6), (A(2, 3, 2) * A(1, 3, 2), 8.4e-6), (A(2, 3, 3) * A(1, 3, 3), 1.7e-5), (A(1, 2, 2) * B(2, 1, 1), 4e-8), (A(1, 3, 2) * B(3, 1, 1), 4e-8),
         (A(1, 2, 1) * B(1, 1, 1), 4e-8), (A(2, 3, 1) * B(3, 1, 1), 4e-8), (max(B(i, 1, k) * B(i, 2, k) for i in t for k in t), 2.2e-5), (max(B(i, 1, 1) * B(i, 2, 1) for i in t), 1e-6), (max(B(i, 1, 2) * B(i, 2, 1) for i in t), 8e-12),
         (B(1, 1, 3) * B(1, 3, 1), 3e-8), (max(B(i, 1, 3) * B(i, 3, 1) for i in t), 8e-8), (max(B(1, k, 1) * B(2, k, 2) for k in t), 8e-7), (max(B(1, k, 1) * B(2, k, 1) for k in t), 8e-8), (max(B(1, 1, j) * B(2, 1, j) for j in t), 8.5e-8),
         (max(B(2, 2, k) * B(1, 1, k) for k in t), 4e-7), (max(B(2, 1, k) * B(1, 2, k) for k in t), 4.3e-7), (max(B(2, 2, k) * B(1, 2, k) for k in two), 2.1e-6), (B(2, 2, 1) * B(1, 3, 1), 2e-6), (max(B(2, 3, k) * B(1, 1, k) for k in t), 2.1e-6),
         (max(B(i, j, 1) * B(i, j, 2) for i in t for j in one), 6.1e-6)]
    return 100 * max(np.sqrt(x / y) for x, y in q)                       # m in GeV that all products need


class Phys:
    def __init__(self, d, m):
        self.d, self.m, self.f = d, m, bw.Loops()
        self.kinds = d["kinds"]

    draw, tensors = bw.Phys.draw, bw.Phys.tensors

    def dl(self, v, l3, hu):
        """Derivative of l3^T . M_L^T . hu with respect to every invariant field (baryon triality: the coupling L H_u N)."""
        d = self.d
        k = np.flatnonzero(d["ten"] == d["names"].index("ML"))
        nr, nc = d["shape"]["ML"]
        i, j = np.divmod(d["ent"][k], nc)
        w = np.append(np.where(np.abs(v) < 1e-30, 1e-30, v), 1)
        t = self.c[k] * w[d["pos"][k]].prod(1) * hu[i]
        out = np.zeros((l3.shape[1], d["n"]), complex)
        t = l3[j] * t[:, None]
        for col in d["pos"][k].T:
            ok = col < d["n"]
            for a in range(l3.shape[1]):
                z = t[ok, a] / w[col[ok]]
                out[a] += np.bincount(col[ok], z.real, d["n"]) + 1j * np.bincount(col[ok], z.imag, d["n"])
        return out

    def numbers(self, v):
        d, t = self.d, self.tensors(v)
        ph, out, light = d["phase"], {}, {}
        for k in self.kinds:
            if k in ("L", "e"):
                continue
            m = t["M" + k]
            m = m + m.T if ce.PAIR[k][0] == ce.PAIR[k][1] else m
            out[k] = np.sort(np.linalg.svd(m, compute_uv=False))
            light[k] = bw.null(m, m.shape[1] - m.shape[0])
        if "Q" not in light:
            light["Q"] = np.eye(d["shape"]["yu"][0])
        if "u" not in light:
            light["u"] = np.eye(d["shape"]["yu"][1])
        g1, g2 = [a @ v for a, _ in d["vec"]], [b @ v for _, b in d["vec"]]
        me = t["Me"]
        eaten = min((int((np.linalg.svd(np.array(g), compute_uv=False) > 1e-6).sum()) for g in (g1, g2)), default=0) if g1 else 0
        p2, p1 = perp(g1, me.shape[1], eaten), perp(g2, me.shape[0], eaten)
        me = p1.T @ me @ p2
        out["e"] = np.sort(np.linalg.svd(me, compute_uv=False))
        light["e"] = p2 @ bw.null(me, me.shape[1] - me.shape[0])
        out["vector"] = np.array([np.sqrt((np.linalg.norm(a) ** 2 + np.linalg.norm(b) ** 2) / 2) for a, b in zip(g1, g2, strict=True)])
        r, c = np.array(d["rows"]["L"]), np.array(d["cols"]["L"])
        ih, il = np.flatnonzero(r == ph["Hu"]), np.flatnonzero(c == ph["Hd"])
        a = t["ML"][np.ix_(ih, il)]
        z = np.random.default_rng(6).normal(size=a.shape)
        z[d["cubic"]] = 0                                                # picks the H_u of the top if several pairs are massless
        ua, sa, va = np.linalg.svd(a + 1e-15 * z)
        q = min(a.shape)
        rest = [np.linalg.svd(t["ML"][np.ix_(r == p, c == -p % 3)], compute_uv=False) for p in range(3) if p != ph["Hu"]]
        out["L"] = np.sort(np.concatenate([sa[:q - 1], *rest]))
        hu, hd = ua[:, q - 1].conj(), va[q - 1].conj()
        if d["trial"]:
            ll = va[q:].conj().T
        else:
            ml = t["ML"][np.ix_(r == -ph["L"] % 3, c == ph["L"])]
            ll = null(ml)[0]
            if ll.shape[1] != 3:
                ll = bw.null(ml, ml.shape[1] - ml.shape[0])
        yu = np.einsum("abc,ai,bj,c->ij", t["yu"], light["Q"], light["u"], hu)
        td = np.einsum("abc,ai,bj->ijc", t["yd"], light["Q"], light["d"])
        te = t["ye"] - t["ye"].transpose(2, 1, 0) if d["trial"] else t["ye"]
        yd, ye = td @ hd, np.einsum("abc,ai,bj,c->ij", te, ll, light["e"], hd)
        s = lambda m: np.sort(np.linalg.svd(m, compute_uv=False))        # noqa: E731
        out |= {"mu": float(sa[q - 1]), "top weight": float((np.abs(hu[d["cubic"]]) ** 2).sum()), "yu": s(yu)[-3:], "yd": s(yd)[-3:], "ye": s(ye)[-3:]}
        pairs = {TYPE[k]: MS * np.maximum(out[k], 1e-15) for k in self.kinds}
        f = self.f.f0 - sum(self.f.shift(k, np.log(m)) for k, m in pairs.items())
        if len(out["vector"]):
            f = f + 2 * self.f.shift("e", np.log(MS * np.maximum(out["vector"], 1e-15)))   # b_Y = 2 for a chiral pair, 2 - 6 for the massive vector
        out["forces"] = np.abs(f).max(2).min(0)
        ms = float(jt.FMS[int(out["forces"].argmin())]) / MS
        if d["trial"]:
            full = np.zeros(len(r), complex)
            full[ih] = hu
            l3 = np.zeros((len(c), 3), complex)
            l3[il] = ll
            k = self.dl(v, l3, full)
            w = self.m.f(v, self.m.k)[1]
            un, sn, vn = np.linalg.svd(w)
            kn, big = k @ vn.conj().T, np.maximum(sn, ms)
            # Takagi phases do not matter for the size of a sum over random phases: |K_i K_j / M| is kept as a matrix with the two singular bases
            mat = kn @ np.diag(1 / big) @ (k @ un.conj()).T
            out["neutrinos, eV"] = (s(mat) * VH**2 / MS * 1e9)[-3:].tolist()
            out["L H_u N"] = s(k)[-3:]
            uq, _, vq = np.linalg.svd(yd)
            ue, _, vk = np.linalg.svd(ye)
            i = [2, 1, 0]                                                # light first; Q_1: rows by the down Yukawa
            lp = np.einsum("abc,ai,bj,cl,lk->kij", td, uq[:, i].conj(), vq[i].conj().T, ll, ue[:, i].conj())
            lm = np.einsum("abc,ai,cj,bk,kl->ijl", te, ll @ ue[:, i].conj(), ll @ ue[:, i].conj(), light["e"], vk[i].conj().T)
            out["lambda', lambda, largest"] = [float(np.abs(lp).max()), float(np.abs(lm).max())]
            out["m needed for QLd, LLe, GeV"] = float(bounds(lm, lp))
            full4 = np.c_[ll, hd]
            out["mu along the down Yukawa"] = float(np.linalg.norm(yd) ** 2 / np.linalg.norm(td @ full4) ** 2)
            out["N pairs without mass"] = int((sn < 1e-13).sum())
            out["lightest N pair"] = float(sn[sn >= 1e-13].min(initial=1))
        else:
            g = [[y for a in z if np.linalg.norm(y := a @ v) > 1e-9] for z in d["vec N"]]
            ln, mn, bad = light_n(t["MN"], *(basis(z) for z in g))
            mn = np.array(mn)
            out["N pairs eaten"] = len(basis(g[0]))
            yn = np.einsum("abc,ai,b,cj->ij", t["yn"], ll, hu, ln)
            out |= {"N pairs without mass": bad, "lightest N pair": float(mn.min(initial=1)), "neutrinos, eV": (s(yn)[-3:] * VH * 1e9).tolist(), "L H_u N": s(yn)[-3:]}
        return out


def exact_neutrinos(p, v, digits=40):
    """Neutrino masses in eV for net N = 3 with DIGITS digits: Gram matrices and eigenvectors of mpmath; the light H_u is the left singular vector of least mass."""
    d, ph, mp.mp.dps = p.d, p.d["phase"], digits
    big = lambda a: np.vectorize(lambda z: mp.mpc(complex(z)), otypes=[object])(a)  # noqa: E731
    w = np.append(big(v), mp.mpc(1))
    t = {}
    for q in ("ML", "MN", "yn"):
        k = np.flatnonzero(d["ten"] == d["names"].index(q))
        x = big(p.c[k]) * np.multiply.reduce(w[d["pos"][k]], axis=1)
        a = np.full(int(np.prod(d["shape"][q])), mp.mpc(0), object)
        np.add.at(a, d["ent"][k], x)
        t[q] = a.reshape(d["shape"][q])
    r, c = np.array(d["rows"]["L"]), np.array(d["cols"]["L"])
    a = t["ML"][np.ix_(np.flatnonzero(r == ph["Hu"]), np.flatnonzero(c == ph["Hd"]))]
    u = mp.svd_c(mp.matrix(a.tolist()), full_matrices=True, compute_uv=True)
    j = min(a.shape) - 1
    hu = np.array([mp.conj(u[0][i, j]) for i in range(a.shape[0])], object)
    ll = null(t["ML"][np.ix_(r == -ph["L"] % 3, c == ph["L"])])[0]
    g = [[big(y) for y in basis([b for b in (a @ v for a in z) if np.linalg.norm(b) > 1e-9])] for z in d["vec N"]]
    ln, piv, bad = light_n(t["MN"], *g)
    y = np.einsum("abc,b->ac", t["yn"], hu, optimize=False)
    y = ll.T @ y @ ln
    s = mp.svd_c(mp.matrix(y.tolist()), compute_uv=False)
    return sorted(float(z) * VH * 1e9 for z in s)[-3:], bad, min(piv)


def points(r):
    """2 passes, 1 nearly, 0 fails: points 2 to 13 of the report, and 14 for baryon triality; 8 and 9 hold by symmetry."""
    up, dn, le, nu = r["yu"], r["yd"], r["ye"], r["neutrinos, eV"]
    rk = lambda y: y[0] > 1e-12  # noqa: E731
    low = lambda *t: sum(int((np.array(r[k]) < 1e-12).sum()) for k in t if k in r)  # noqa: E731
    f = float(np.min(r["forces"]))
    ok = [(r["mu"] * MS <= 1e10, r["mu"] * MS <= 1e12), (r["top weight"] >= .9, r["top weight"] >= .3), *((low(*t) == 0, low(*t) <= 1) for t in (("Q", "u", "d", "octet", "six"), ("e",), ("L", "W3"))), (f <= .5, f <= 1.5), (True, True), (True, True),
          (rk(up) and up[1] <= .03 * up[2] and up[0] <= 1e-3 * up[2], rk(up)), (rk(dn) and 1e-3 <= dn[2] / up[2] <= .1, rk(dn)), (rk(le) and .1 <= le[2] / max(dn[2], 1e-30) <= 10, rk(le)), (.03 <= nu[2] <= .5, nu[2] <= 50)]
    if "m needed for QLd, LLe, GeV" in r:
        m = r["m needed for QLd, LLe, GeV"]
        ok.append((m <= 1e10, m <= 2e11))
    return [2 if a else int(b) for a, b in ok]


def judge(r):
    lg = lambda x: float(np.log10(x + 1e-30))  # noqa: E731
    kinds = [k for k in TYPE if k in r]
    nu = lg(r["neutrinos, eV"][2])
    c = {"massless": 0.25 * sum(min(max(0, -11 - lg(x)), 10) for k in kinds for x in r[k]), "forces": 0.5 * min(float(np.min(r["forces"])), 25), "mu": 0.6 * max(0, lg(r["mu"] * MS) - 10), "top": 7 * max(0, 0.9 - r["top weight"]),
         "margin": 0.3 * min(max(0, -4.5 - lg(r["L"].min())), 6), "neutrinos": 0.4 * max(0, nu + 0.3) + 0.2 * min(max(0, -1.5 - nu), 5)}
    top, fl = max(r["yu"][2], 1e-3), 0.0
    for t, s in jt.WANT.items():
        for x, (g, h) in zip(r[t], s, strict=True):
            fl += min(max(0, abs(lg(max(x, 1e-30) / top) - g) - h), 7)
    c["flavour"] = 0.4 * fl
    return c


def snap(m, v, k, steps=12, cut=wk.CUT, goal=1e-31, plain=wk.project):
    """a2cubed_28_joint_walk.project; vevs below TINY are noise of the solver if F = D = 0 holds without them, and are set to zero."""
    try:
        v, V = plain(m, v, k, steps + 4, cut, 1e-31)
    except np.linalg.LinAlgError:
        return v, 1.0
    if V < wk.GOOD:
        x = np.where(np.abs(v) > TINY, v, 0)
        w = float((m.residual(wk.real(x), k)[0] ** 2).sum())
        if w < wk.GOOD:
            return x, w
    return v, V


def cost(p, v, seeds, plain=bw.cost):
    """As in a2cubed_b8_walk.py, plus 4 for every direction of the neutral hidden group left unbroken."""
    c, num = plain(p, v, seeds)
    a, b = p.m.broken(np.where(np.abs(v) > TINY, v, 0))
    return c + 4 * (b - a), num


def scan(m, p, rng, seconds, masses=6):
    """Vacua near supports with F = 0 term by term and every pair massive (a2cubed_alist_flat.py), some from random D-flat points; the hidden generators each
    breaks. Every support is solved on its own fields first and then with all of them. Sorted by cost."""
    t0, out, n, tab, cuts, k = time.time(), [], 0, Counter(), [], min(m.k, 6)
    left = Counter()
    while time.time() - t0 < seconds:
        n += 1
        if n % 5:
            s, on, y, cuts = fl.whole(p.d, k, True, 60, cuts=cuts, rng=rng, big=0.12, low=1e-3, single=False, masses=masses, late={"Q": int(rng.choice([1, 2, 3, 3]))}, nu=0 if p.d["trial"] else 3)
            if y is None:
                tab[f"no support with F = 0 term by term to degree {k}" if s == 2 else "programme stopped by time"] += 1
                if s == 2 and k > 4:
                    k -= 1
                continue
            left[str({t: round(z) for t, z in p.d["last"][0].items() if z > 0.5})] += 1
        else:
            on, y = None, bw.flat_point(m.Q, m.xi, 0.01 * np.exp(rng.choice([1, 2, 3]) * rng.normal(size=m.n)))
            if y is None or y.max() > 0.25:
                continue
        for only in ((on, None, on, None) if on else (None,)):
            try:
                j = k if only else m.k                                   # first at the degree of the programme, then one degree more at a time
                v = m.solve(np.sqrt(y) * np.exp(2j * pi * rng.random(m.n)), j, only, 200)[0]
                v, V = wk.project(m, np.where(np.abs(v) > 1e-7, v, 0) if only else v, j, 60, wk.CUT / 100)
                while V < wk.GOOD and j < m.k:
                    j += 1
                    v, V = wk.project(m, v, j, 80, wk.CUT / 100)
                    if V > wk.GOOD:
                        tab[f"lost at degree {j}"] += 1
            except np.linalg.LinAlgError:
                continue
            if V > wk.GOOD or np.abs(v).max() > 0.6:
                tab["F or D not zero"] += 1
                continue
            a, b = m.broken(np.where(np.abs(v) > TINY, v, 0))
            rank = int(np.linalg.matrix_rank(m.Q[np.abs(v) > TINY], 1e-6))
            tab[f"{a} of {b} generators, U(1) rank {rank}"] += 1
            if rank == m.Q.shape[1]:
                c, r = cost(p, v, (0,))
                out.append((c, v, r[0]))
    out.sort(key=lambda z: z[0])
    count = lambda f: {str(k): z for k, z in Counter(f(r) for _, _, r in out).most_common(6)}  # noqa: E731
    stat = {"starts": n, "outcomes": dict(tab.most_common()), "pairs that the supports leave": dict(left), "degree of F = 0 term by term": k, "with every U(1) broken": len(out),
            "massless by type": count(lambda r: str({k: int((r[k] < 1e-12).sum()) for k in p.kinds if (r[k] < 1e-12).any()})),
            "all pairs massive": sum(all((r[k] > 1e-12).all() for k in p.kinds) for _, _, r in out), "least miss of the forces": min((float(np.min(r["forces"])) for _, _, r in out), default=None)}
    print("  scan", stat, flush=True)
    return out, stat


def walk(m, p, v, seconds, rng, seeds=(0, 1), show=True, hot=0.7):
    """a2cubed_b8_walk.walk with step lengths over three decades (some vevs are tiny and fix the scale of the steps near them)."""
    t0, n, ok, k = time.time(), 0, 0, m.k
    last, bad = t0, Counter()
    c, num = cost(p, v, seeds)
    best, step, base = (c, v, num), 0.05, wk.flat(m, v, k)
    print("  start cost", round(c, 2), "flat directions", len(base), points(num[0]), flush=True)
    while (t := time.time() - t0) < seconds:
        temp = hot * (1 - t / seconds) ** 2 + 0.02
        n += 1
        if c > best[0] + 4:
            v, c, step = best[1], best[0], 0.05
            base = wk.flat(m, v, k)
        far, s = rng.random() < 0.05, step * 10 ** rng.uniform(-1.5, 0.5)
        if far:
            x = bw.jump(m, v, rng)
            if x is None:
                bad["jump"] += 1
                continue
        else:
            r = rng.normal(size=2 * m.n) if rng.random() < 0.7 else rng.normal(size=2 * m.n) * np.tile(rng.random(m.n) < 0.15, 2)
            z = wk.real(v) + s * (base.T @ (base @ (np.tile(np.abs(v) + 1e-3, 2) * r)))
            x, V = wk.project(m, z[: m.n] + 1j * z[m.n:], k)
            if V > wk.GOOD or np.abs(x).max() > 0.6 or np.linalg.matrix_rank(m.Q[np.abs(x) > TINY], 1e-6) < m.Q.shape[1]:
                bad["F or D" if V > wk.GOOD else "U(1)"] += 1
                step = max(step * 0.97, 1e-3)
                continue
        cx, nx = cost(p, x, seeds)
        if cx < c - temp * np.log(rng.random() + 1e-300):
            v, c, ok = x, cx, ok + 1
            step = step if far else min(max(step, 2 * s) * 1.05, 0.5)
            base = wk.flat(m, v, k)
            if c < best[0]:
                best = c, v, nx
        elif not far:
            bad["cost"] += 1
            step = max(step * 0.99, 1e-3)
        if show and time.time() - last > 60:
            last = time.time()
            print("  ", round(t), "s", n, ok, dict(bad), "step", round(step, 4), "cost", round(c, 2), "best", round(best[0], 2), points(best[2][0]), brief(best[2][0]), "|v|", round(np.abs(best[1]).max(), 2), flush=True)
    return best


def one_top(d):
    """The H_u whose cubic coupling Q u H_u has rank 1: with rank 2 as light Higgs two up families would be heavy (local-wide-check)."""
    m = np.zeros(d["shape"]["yu"])
    k = (d["ten"] == d["names"].index("yu")) & (d["pos"][:, 0] == d["n"])
    m[np.unravel_index(d["ent"][k], m.shape)] = np.random.default_rng(0).normal(size=k.sum())
    return [i for i in range(m.shape[2]) if np.linalg.matrix_rank(m[:, :, i]) == 1]


def eaten_n(d):
    """Maps from the invariant fields to the N and to the Nbar, one per neutral hidden root that carries Z3 charge."""
    v = ce.pr.Vac(d["key"])
    val = al.even(v.c, np.array(d["chi"]), 3)[0]
    c, ph = v.ru, d["phase"]
    x, p = {k: int(val[i]) for k, i in v.c.top.items()}, -(ph["L"] + ph["Hu"]) % 3
    rt, comps = roots(c)
    at = {k: i for i, k in enumerate(comps)}
    inv, out = [at[k] for k in d["keys"]], []
    for s in (p, -p % 3):
        to = [at[k] for k in c.by["1"] if x[k] == s]
        z = [m[np.ix_(to, inv)] for _, y, r in rt if not y for m in (r, r.T)]
        out.append([m for m in z if m.any()])
    return out


def setup(path, k=0):
    with open(path, "rb") as h:
        d = pickle.load(h)
    if not d["trial"] and "vec N" not in d:
        d["vec N"] = eaten_n(d)
        with open(path, "wb") as h:
            pickle.dump(d, h)
    d["cubic"] = one_top(gs.signs(d))
    m = Pot(d, int(k) or d["kw"])
    p = Phys(d, m)
    bw.PAIRS = {q: None for q in d["kinds"]}
    bw.points, bw.judge, bw.cost, wk.project = points, judge, cost, snap
    bw.brief = brief
    return d, m, p


def brief(r):
    g = lambda x: [float(f"{t:.1e}") for t in np.atleast_1d(x)]  # noqa: E731
    return {"mu GeV": g(r["mu"] * MS)[0], "top w": round(r["top weight"], 2), "forces": round(float(np.min(r["forces"])), 1), "m_S": float(f"{jt.FMS[int(np.argmin(r['forces']))]:.0e}"), **{k: g(r[k]) for k in (*(q for q in TYPE if q in r), "vector", "yu", "yd", "ye")},
            "nu eV": g(r["neutrinos, eV"]), "LHN": g(r["L H_u N"]), "N light": r["N pairs without mass"], **({"m RPV": g(r["m needed for QLd, LLe, GeV"])[0]} if "m needed for QLd, LLe, GeV" in r else {})}


def finish(d, m, p, c, v, out, name, more):
    x, V = wk.project(m, v, m.k, 60, wk.CUT / 100, 1e-32)
    if np.abs(np.abs(x) - np.abs(v)).max() < 1e-3 and V < (m.residual(wk.real(v), m.k)[0] ** 2).sum():
        v = x
    a = np.abs(v)
    deg = m.x[(m.x @ (a <= 1e-9)) == 0].sum(1)
    rec = {"key": d["key"], "symmetry": d["symmetry"], "net N": d["net N"], "chi": d["chi"], "degree of W": m.k, "V": float((m.residual(wk.real(v), m.k)[0] ** 2).sum()), "cost": c, "largest vev": float(a.max()), "median vev": float(np.median(a[a > 1e-3])),
           "fields on": np.flatnonzero(a > 1e-9).tolist(), "invariant": d["n"], "rank": int(np.linalg.matrix_rank(m.Q[a > TINY], 1e-6)), "of rank": m.Q.shape[1], "broken generators": m.broken(v), "terms of W made of the vevs": len(deg),
           "first degree": int(deg.min()) if len(deg) else None, "v": [[float(z.real), float(z.imag)] for z in v], "draws of masses": bw.record(p, v, range(100, 112)), **more}
    f = Path(out)
    old = json.loads(f.read_text()) if f.exists() else {}
    old[name] = rec
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
    show(name, rec)
    return v


def run(path, seed, seconds, out, k=0, starts=0):
    d, m, p = setup(path, k)
    rng = np.random.default_rng(int(seed))
    m.draw(rng)
    seconds = float(seconds)
    vac, stat = scan(m, p, rng, float(starts) or seconds / 4)
    name = f"{d['key']} {d['line']}, seed {seed}, degree {m.k}"
    print(name, "best starts", [round(z[0], 1) for z in vac[:5]], flush=True)
    if vac:
        ends = [walk(m, p, z[1], seconds / 6, rng) for z in vac[:3]]
        c, v, _ = walk(m, p, min(ends, key=lambda z: z[0])[1], seconds / 2, rng)
        finish(d, m, p, c, v, out, name, {"seed": int(seed), "scan": stat})


def higher(out, name, path, k1, draws=3):
    """Shift of a stored vacuum when the terms of degree K + 1 to K1 are added (drawn), solved again from the same point."""
    q = json.loads(Path(out).read_text())
    rec = q[name]
    d, m, p = setup(path, k1)
    small = setup(path, rec["degree of W"])[1]
    small.draw(np.random.default_rng(rec["seed"]))
    old = {tuple(a): b for a, b in zip(small.x.tolist(), small.c, strict=True)}
    v0 = np.array([complex(*z) for z in rec["v"]])
    rec["higher degree"] = []
    for s in range(int(draws)):
        m.draw(np.random.default_rng(1000 + s))
        m.c = np.array([old.get(tuple(a), b) for a, b in zip(m.x.tolist(), m.c, strict=True)])
        m.seen = None
        assert np.abs(m.f(v0, small.k)[0]).max() < 1e-9
        v = m.solve(v0, m.k, None, 300)[0]
        v, V = wk.project(m, v, m.k, 40, wk.CUT / 100, 1e-28)
        rows = bw.record(p, v, range(100, 106))
        rec["higher degree"].append({"degree": m.k, "V": V, "largest shift": float(np.abs(np.abs(v) - np.abs(v0)).max()), "largest vev": float(np.abs(v).max()), "points": [r["points"] for r in rows], "forces": [float(np.min(r["forces"])) for r in rows]})
        print(name, "to degree", m.k, rec["higher degree"][-1], flush=True)
    Path(out).write_text(json.dumps(q, separators=(",", ":"), default=float) + "\n")


def show(name, q):
    rows = q["draws of masses"]
    p = np.array([r["points"] for r in rows])
    f = {"mu GeV": lambda r: r["mu"] * MS, "top weight": lambda r: r["top weight"], "forces": lambda r: np.min(r["forces"]), "m_S": lambda r: jt.FMS[int(np.argmin(r["forces"]))], "y_t": lambda r: r["yu"][2], "charm/top": lambda r: r["yu"][1] / r["yu"][2], "up/top": lambda r: r["yu"][0] / r["yu"][2],
         "bottom/top": lambda r: r["yd"][2] / r["yu"][2], "strange/bottom": lambda r: r["yd"][1] / r["yd"][2], "tau/bottom": lambda r: r["ye"][2] / r["yd"][2], "nu3 eV": lambda r: r["neutrinos, eV"][2], "nu2 eV": lambda r: r["neutrinos, eV"][1],
         "N light": lambda r: r["N pairs without mass"], **{f"lightest {k}": lambda r, k=k: min(r[k]) for k in TYPE if k in rows[0]}}
    if "m needed for QLd, LLe, GeV" in rows[0]:
        f |= {"m for QLd, LLe": lambda r: r["m needed for QLd, LLe, GeV"], "lambda'": lambda r: r["lambda', lambda, largest"][0], "lambda": lambda r: r["lambda', lambda, largest"][1], "mu along Y_d": lambda r: r["mu along the down Yukawa"]}
    print(name, q["symmetry"], "| cost", round(q["cost"], 2), "V", f"{q['V']:.0e}", "largest vev", round(q["largest vev"], 2), "median", round(q["median vev"], 3), "on", len(q["fields on"]), "of", q["invariant"], "rank", q["rank"], "of", q["of rank"], "generators", q["broken generators"],
          "W of vevs", q["terms of W made of the vevs"], "first degree", q["first degree"])
    print("   pass (2-13, 14)", (p == 2).mean(0).round(2).tolist(), "\n   or nearly      ", (p > 0).mean(0).round(2).tolist())
    with np.errstate(all="ignore"):
        print("  ", {k: float(f"{np.median([g(r) for r in rows]):.2g}") for k, g in f.items()}, flush=True)


def summary(out):
    for n, q in sorted(json.loads(Path(out).read_text()).items(), key=lambda z: z[1]["cost"]):
        show(n, q)


if __name__ == "__main__":
    {"table": table, "walk": run, "higher": higher, "summary": summary}[sys.argv[1]](*sys.argv[2:])
