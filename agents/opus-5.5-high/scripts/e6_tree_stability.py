"""Tree-level stability of the non-supersymmetric models of e6_no_susy.py under the torus moduli.

Setting. theta = -1 on a block B of 8 left and 2 right directions; the 16 neutral moduli are the
boosts eps of B. A scalar of the sectors h and theta^2 h has alpha' m^2 = 2 (p_R^2 - top), top = 1
and 1/3, p^2 = p_L^2 - p_R^2 = 1 and 5/3. Along a boost, with x, y the block parts of p_L, p_R,
    p_R^2(eps) = p_R^2 + 2 x.eps.y + |eps^T x|^2 + |eps y|^2 + O(eps^3).
No other sector can have a tachyon: the h-even sectors are those of the supersymmetric model, and
theta h and theta^3 h have no momentum in B and no scalar below zero.

`local`      surviving massless vectors with x, y != 0 at the rational point (theta^2 projects out
             vectors with p_R inside B and 2 p.h_theta not integer), their tensors t = x (x) y,
             the exact rank of t and whether the set is symmetric under t -> -t.
`inner`      (1, theta_R) is an automorphism of the Narain lattice (exact). It fixes p_L, commutes
             with theta and h, and sends y -> -y, so t -> -t. Then the safe directions are exactly
             {eps : t.eps = 0 for all t}, of dimension 16 - rank.
`Region`     f(point) = min (p_R^2 - top) over all vectors with p_R^2 < top + margin at any point of
             SO(8,2)/SO(8)xSO(2), from a table of the glue classes of B; `run` raises f by linear
             programs (p_R^2 is convex along boosts, so each step is safe for the listed vectors).
`moved`      the same orbifold at another rational point, for the exact engine.
`trilinears` cubic scalar couplings of model 610 allowed by e6_no_susy_yukawa.py, by sectors.
`second`     control of the second-order formula against an exact boost.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python \
agents/opus-5.5-high/scripts/e6_tree_stability.py CACHE [--region N] [--exact] [--checks]
CACHE: directory for the orbifolds of orbits 0 and 5 (the first run takes some minutes).
--checks: only `inner` in the orbits 0, 2, 3, 4, 5, 6, `trilinears` and `second`.
"""

import argparse
import json
import pickle
from collections import Counter
from pathlib import Path

import e6_no_susy as ns
import e6_no_susy_orbits as no
import e6_thresholds as thresholds
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import linprog

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_tree_stability.json"
FIVE = (42, 44, 607, 610, 611, 614, 629, 632, 656, 678, 3039, 3076, 3099)
ZERO = (109, 685, 1325, 194, 898, 1091, 258, 408, 429, 211, 915, 1342)
SAFE = [[-16, -14, -3, 7, -24, 6, -8, -15, -8, -12], [4, 2, -1, -4, 10, -3, 1, 5, 1, 3]]


def num(m):
    return np.array(m.tolist(), float)


def null(rows):
    """Integer basis (rows) of {n : n.M = 0}."""
    den = sp.ilcm(*(sp.Rational(x).q for x in rows))
    _, u, r = fa._int_row_reduce((den * rows).tolist())
    return sp.Matrix(u[r:])


def enum(q, c, bound):
    """All n + c, n integer, with (n + c) q (n + c)^T <= bound."""
    n, low = len(q), np.linalg.cholesky(q)
    x, p = np.zeros((1, n)), np.zeros(1)
    for j in range(n - 1, -1, -1):
        rest, d = x[:, j + 1:] @ low[j + 1:, j], low[j, j]
        rad = np.sqrt(np.maximum(bound - p, 0)) / d + 1e-9
        lo, hi = np.ceil(-rest / d - c[j] - rad), np.floor(-rest / d - c[j] + rad)
        k = (hi - lo + 1).astype(int).clip(0)
        i = np.repeat(np.arange(len(x)), k)
        v = lo[i] + np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k) + c[j]
        x = x[i]
        x[:, j] = v
        p = p[i] + (v * d + rest[i]) ** 2
    return x


def sq(v, g):
    return np.einsum("ni,ij,nj->n", v, g, v)


class Geo:
    """Block B (theta = -1) and its left and right sublattices at the point of orb."""

    def __init__(self, orb):
        self.orb, self.L, self.R = orb, orb.gram_l, orb.gram_r
        self.F, one = self.L - self.R, sp.eye(28)
        self.B = null(orb.A + one)
        self.EL = null(self.B * self.R * self.B.T) * self.B
        self.ER = null(self.B * self.L * self.B.T) * self.B
        self.h = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in orb.h]])
        self.proj = sum(((-1) ** k * orb.A ** k for k in range(6)), sp.zeros(28)) / 6


# ------------------------------------------------------------------ local test

def inner(g):
    right, left = -g.R * g.F.inv(), g.L * g.F.inv()
    m, a = left + right * g.orb.A, g.orb.A
    return right + left == sp.eye(28) and all(x.is_integer for x in m) \
        and m * g.F * m.T == g.F and m * a == a * m


def local(g, d):
    orb, form, out, info = g.orb, num(g.F), [], Counter()
    for a, lat, level, top in ((0, orb.lats[6], 1., 1.), (2, orb.lats[2], 5 / 3, 1 / 3)):
        shift = np.array(d) / 2 @ num(orb.I.basis) + a * num(g.h)[0]
        c = shift @ form @ num(lat.basis).T @ lat.dual_u_inv
        p = enum(lat.dual_maj, c - np.floor(c), level + 2 * top + 1e-6)
        p = p @ lat.dual_u @ num(lat.Ginv) @ num(lat.basis)
        pr = sq(p, num(g.R))
        ok = abs(sq(p, num(g.L)) - pr - level) < 1e-6
        p, pr = p[ok], pr[ok]
        if a == 0:                                    # theta^2 fixes p when p_R lies in B
            ph = 2 * p @ form @ num(g.h)[0]
            ok = (pr - sq(p @ num(g.proj), num(g.R)) > 1e-6) | (abs(ph - np.round(ph)) < 1e-6)
            info["projected out"] = int((~ok).sum())
            p, pr = p[ok], pr[ok]
        info["below"] += int((pr < top - 1e-5).sum())
        t = np.einsum("ni,nj->nij", p @ form @ num(g.EL).T, p @ form @ num(g.ER).T)
        t = t.reshape(-1, 16)[pr > top - 1e-5]
        k = np.round(36 * t).astype(int)
        assert not len(t) or abs(36 * t - k).max() < 1e-4
        move = np.abs(k).max(1, initial=0) > 0
        info["h" if a == 0 else "theta^2 h"] = int(move.sum())
        out += list(map(tuple, k[move]))
    ones = Counter(out)
    rank = sp.Matrix(sorted(ones)).rank() if ones else 0
    return {**info, "tensors": len(ones), "rank": rank, "safe dimension": 16 - rank,
            "t -> -t": all(ones[tuple(-x for x in t)] == n for t, n in ones.items())}


# ------------------------------------------------------------------ whole moduli space

class Region:
    def __init__(self, g, d):
        self.g, form = g, g.F
        gram = g.B * form * g.B.T
        self.gram, inv = num(gram), gram.inv()
        self.inv, self.den = num(inv), int(sp.ilcm(*(sp.Rational(x).q for x in inv)))
        self.inv_int = np.array((inv * self.den).tolist(), dtype=np.int64)
        self.d, tab = np.array(d), {}
        delta = sp.Matrix([[sp.Rational(int(x), 2) for x in d]]) * g.orb.I.basis
        # sector h: p = x + y, y in the dual of C = B^perp shifted by delta
        c = null(form * g.B.T)
        for lat_b, shift, level, top in ((None, delta, 1., 1.),
                                         (g.orb.lats[2].basis, 2 * g.h + delta, 5 / 3, 1 / 3)):
            if lat_b is None:
                rows, lift = c, form * c.T            # integer p with p.c_j prescribed
                to_b, glue = np.array((form * g.B.T).tolist(), dtype=np.int64), [0]
            else:
                rows = g.orb.I.basis
                s = form * lat_b.T * (lat_b * form * lat_b.T).inv()
                lift = (rows * s).T
                to_b = np.array((g.B * s).T.tolist(), dtype=np.int64)
                glue = self.span(np.array(null(lift).tolist(), dtype=np.int64) @ to_b)
            n = rows.rows
            u, v, _ = fa._int_row_reduce(lift.tolist())
            lift = sp.Matrix(u)[:n, :n].inv() * sp.Matrix(v)[:n, :]
            assert all(x.is_integer for x in lift)
            to_b = np.array(lift.tolist(), dtype=np.int64) @ to_b
            gi = np.linalg.inv(num(rows * form * rows.T))
            ql, qr = (gi @ num(rows * m * rows.T) @ gi for m in (g.L, g.R))
            red = fa._lll(ql + qr).astype(float)
            s0 = num(shift * form * rows.T)[0]
            s1 = s0 @ np.linalg.inv(red)
            k = enum(red @ (ql + qr) @ red.T, s1 - np.floor(s1), level + 1 + top + 1e-7) @ red
            left, right = sq(k, ql), sq(k, qr)
            ph = 2 * k @ gi @ num(g.h * form * rows.T)[0]
            ok = (right < top - 1e-6) & (left < 2 + 1e-6)
            if lat_b is None:
                ok &= (right > 1e-6) | (abs(ph - np.round(ph)) < 1e-6)
            for z in glue:
                cls = self.key(np.round(k - s0).astype(np.int64)[ok] @ to_b + z,
                               np.round(36 * (level - left + right)[ok]).astype(int))
                for a, t in zip(cls, (top - right)[ok], strict=True):
                    tab[a] = max(t, tab.get(a, 0.))
        self.cls = np.array(sorted(tab))
        self.top = np.array([tab[a] for a in self.cls])
        frame = [self.orth(num(g.B * m * g.B.T)) for m in (g.L, g.R)]
        self.start, self.keep = self.inv @ np.hstack(frame), np.eye(16)

    @staticmethod
    def orth(m):
        w, u = np.linalg.eigh(m)
        return u[:, w > 1e-9 * w.max()] * np.sqrt(w[w > 1e-9 * w.max()])

    def span(self, gens):
        """Representatives modulo B of the group generated by the rows (dual coordinates).

        They are the x with (x, 0) in the dual of the theta^2-fixed lattice, which is not
        unimodular: the class of x is not fixed by y."""
        seen, todo = {}, [np.zeros(10, dtype=np.int64)]
        while todo:
            k = todo.pop()
            c = tuple(k @ self.inv_int % self.den)
            if c not in seen:
                seen[c] = k
                todo += [k + a for a in gens]
        return list(seen.values())

    def key(self, k, norm):
        return (k @ self.inv_int % self.den) @ 7 ** np.arange(10) * 1000 + norm + 300

    def near(self, v, margin=.6):
        """(dual coordinates of x, p_R^2 - top) of all the vectors within the margin."""
        q = v @ np.diag([.5] * 8 + [1.] * 2) @ v.T
        red = fa._lll(q).astype(float)
        x = np.round(enum(red @ q @ red.T, np.zeros(10), 2 + 1.5 * margin + 1e-6) @ red)
        k = self.key(x.astype(np.int64), np.round(36 * sq(x, self.inv)).astype(int))
        i = np.searchsorted(self.cls, k).clip(max=len(self.cls) - 1)
        hit = self.cls[i] == k
        f = ((x[hit] @ v[:, 8:]) ** 2).sum(1) - self.top[i[hit]]
        return x[hit][f < margin], f[f < margin]

    def value(self, v):
        return self.near(v)[1].min(initial=.6)

    def boost(self, e):
        m = np.zeros((10, 10))
        m[:8, 8:] = (e @ self.keep).reshape(8, 2)
        return expm(m + m.T)

    def preserve(self, roots=None):
        """Keep the untwisted level-2 roots left by h (or only those with charges in roots)."""
        g = self.g
        lat = g.orb.lats[6]
        p = enum(lat.dual_maj, np.zeros(28), 2 + 1e-6) @ lat.dual_u @ num(lat.Ginv @ lat.basis)
        p = p[(sq(p, num(g.R)) < 1e-6) & (abs(p).sum(1) > 1e-6)] @ num(g.F)
        q, x = p @ num(g.orb.I.basis).T, p @ num(g.B).T
        ph = 2 * q @ np.array([float(t) for t in g.orb.I.coords(g.orb.h)])
        ok = (np.round(q @ self.d) % 2 == 0) & (abs(ph - np.round(ph)) < 1e-6)
        if roots is not None:
            ok &= (abs(q[:, None] - np.array(roots, float)[None]).max(2) < 1e-6).any(1)
        a = (x[ok] @ self.start)[:, :8]
        u = np.linalg.svd(a)[2][np.linalg.matrix_rank(a, 1e-6):]
        self.keep = np.array([np.outer(s, t).ravel() for s in u for t in np.eye(2)]).reshape(-1, 16)
        return len(self.keep)

    def run(self, v, steps=60):
        """Local maximum of f from the point v (or .6, the margin)."""
        size, best = .15, self.value(v)
        for _ in range(steps):
            x, f = self.near(v)
            if not len(f) or size < 1e-3 or abs(v).max() > 40:   # far cusp
                break
            y = x @ v
            grad = 2 * np.einsum("ni,nj->nij", y[:, :8], y[:, 8:]).reshape(len(f), 16) @ self.keep.T
            n = grad.shape[1]
            lp = linprog(np.r_[np.zeros(n), -1.], A_ub=np.hstack([-grad, np.ones((len(f), 1))]),
                         b_ub=f, bounds=[(-size, size)] * n + [(None, None)], method="highs")
            w = v @ self.boost(lp.x[:n])
            new = self.value(w)
            if new > best + 1e-7:
                v, best = w, new
            else:
                size /= 2
        return best, v

    def plane(self, w):
        """Frame of the point whose right plane in B is spanned by the integer rows w."""
        w = np.array(w, float)
        r = w.T @ np.linalg.cholesky(np.linalg.inv(-w @ self.gram @ w.T))
        return np.hstack([self.orth(self.inv + r @ r.T), r])


def moved(g, w):
    """The orbifold at the rational point whose right plane in B is spanned by the rows w."""
    orb, w = g.orb, sp.Matrix(w) * g.B
    r = g.R - g.proj * g.R * g.proj.T - g.F * w.T * (w * g.F * w.T).inv() * w * g.F
    new = fa.Orbifold(6, g.F + r, r, orb.A, [0] * 28, orb.phiL, orb.phiR, orb.v)
    new.h = orb.h
    return new


def exact(g, d, w):
    """Spectrum of the eight sectors at the point w: (tachyons, scalars, fermions)."""
    split, massless, tach = ns.Split(moved(g, w), d), {}, 0
    for k in ((0, 1), (2, 1), (0, 0), (1, 1), (3, 1), (1, 0), (2, 0), (3, 0)):
        tach += sum(ns.sector(split, *k, below=True).values())
        massless[k] = ns.sector(split, *k)
        split.vecs.clear()
    scal = {f"{k}": sum(n for (_, _, r), n in v.items() if r[0] == 0) * (1 + (k[0] in (1, 2)))
            for k, v in massless.items()}
    return tach, scal, massless


def content(massless, raw):
    from e6_no_susy_yukawa import Y6
    gi = np.array(raw["ginv"], float)
    q, n = no.fermions(massless)
    colour = [np.array(x, float) for x in raw["simple"][2]]
    weak = sum(np.array(x, float) for x in raw["simple"][1])
    out = Counter()
    for r, j, _, m, x in no.multiplets(q, n, gi, colour, weak):
        out[f"({ns.DIM[r]}{'b' if r == (0, 1) else ''},{j + 1})_{round(float(x @ Y6))}"] += m
    return {"weyl": int(n.sum()), "anomaly violation": no.anomaly(q, n, gi)[1],
            "content": dict(sorted(out.items()))}


def trilinears():
    """{sectors (a, al) of the three scalars: number of allowed cubic terms}, rational point."""
    import e6_no_susy_yukawa as ym
    m = ym.load()[1]
    return Counter(tuple(sorted(m.S[i]["k"] for i in t)) for t in m.trilinears())


def second(reg, seed=0):
    """{s: largest error of the second-order p_R^2 / s^3} in one random direction, and the range
    over 20000 directions of the fastest first-order fall of alpha' m^2 per unit of boost."""
    x, f = reg.near(reg.start)
    y = x[abs(f) < 1e-6] @ reg.start
    a, b, rng = y[:, :8], y[:, 8:], np.random.default_rng(seed)
    e = rng.normal(size=16)
    e = (e / np.linalg.norm(e)).reshape(8, 2)
    out = {}
    for s in (.02, .01):
        z = y @ reg.boost(s * e.ravel())
        want = 2 * s * np.einsum("ni,ij,nj->n", a, e, b) \
            + s * s * (((a @ e) ** 2).sum(1) + ((b @ e.T) ** 2).sum(1))
        out[s] = float(abs((z[:, 8:] ** 2).sum(1) - (b ** 2).sum(1) - want).max() / s**3)
    d = rng.normal(size=(20000, 16))
    d /= np.linalg.norm(d, axis=1)[:, None]
    low = 4 * (d @ np.einsum("ni,nj->nij", a, b).reshape(len(a), -1).T).min(1)
    return out, (float(low.max()), float(low.min()))


def checks(path):
    for i in (0, 2, 3, 4, 5, 6):
        orb = thresholds.setup(path / "thresholds.pkl")["orb"] if i == 0 else \
            no.setup(i, path)["orb"]
        g = Geo(orb)
        print("orbit", i, "(1, theta_R) is an automorphism:", inner(g), flush=True)
        if i == 5:
            print("second order:", second(Region(g, ns.admissible(orb)[610])), flush=True)
    tri = trilinears()
    print("trilinears of 610:", sum(tri.values()), dict(tri))
    print("without a scalar of (0,1), (2,1), (4,1):",
          sum(n for k, n in tri.items() if not {(0, 1), (2, 1), (4, 1)} & set(k)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cache")
    ap.add_argument("--region", type=int, default=0)
    ap.add_argument("--exact", action="store_true")
    ap.add_argument("--checks", action="store_true")
    args = ap.parse_args()
    path = Path(args.cache)
    path.mkdir(exist_ok=True)
    if args.checks:
        checks(path)
        return
    if not (path / "tree5.pkl").exists():
        (path / "tree5.pkl").write_bytes(pickle.dumps(no.setup(5, path)["orb"]))
    geo = {5: Geo(pickle.loads((path / "tree5.pkl").read_bytes())),
           0: Geo(thresholds.setup(path / "thresholds.pkl")["orb"])}
    shifts = {i: ns.admissible(g.orb) for i, g in geo.items()}
    out = {"local": {}, "region": {}}
    for i, g in geo.items():
        print("orbit", i, "(1, theta_R) is an automorphism:", inner(g))
        for j in (ZERO if i == 0 else FIVE):
            out["local"][f"{i}/{j}"] = x = local(g, shifts[i][j])
            print(i, j, x, flush=True)
    raw = json.loads(no.DATA.read_text())
    rng = np.random.default_rng(7)
    for i, j in ((5, 610), (5, 629), (5, 3099), (5, 607), (5, 42), (0, 109), (0, 211), (0, 1605)):
        if not args.region:
            break
        reg = Region(geo[i], shifts[i][j])
        x, f = reg.near(reg.start)                    # control: same tensors as `local`
        y = x[abs(f) < 1e-6] @ reg.start
        t = np.round(np.einsum("ni,nj->nij", y[:, :8], y[:, 8:]).reshape(-1, 16), 4) + 0.
        assert len({tuple(a) for a in t if abs(a).max() > 1e-3}) \
            == local(geo[i], shifts[i][j])["tensors"]
        for n in (16, reg.preserve()):
            reg.keep = reg.keep if n < 16 else np.eye(16)
            got = []
            for _ in range(args.region if n else 0):
                e = rng.normal(size=n)
                e *= rng.uniform(.8, 3.) / np.linalg.norm(e)
                got.append(round(float(reg.run(reg.start @ reg.boost(e))[0]), 4))
            out["region"][f"{i}/{j}/{n} moduli"] = sorted(got)
            print("region", i, j, "moduli", n, sorted(got), flush=True)
            reg.preserve()
    reg = Region(geo[5], shifts[5][610])
    print("610 at the point SAFE: min(p_R^2 - top) =", reg.value(reg.plane(SAFE)))
    if args.exact:
        tach, scal, massless = exact(geo[5], shifts[5][610], SAFE)
        out["safe point"] = {"plane": SAFE, "tachyons": tach, "scalars": scal,
                             **content(massless, raw)}
        print(out["safe point"])
        if args.region:
            DATA.write_text(json.dumps(out, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main()
