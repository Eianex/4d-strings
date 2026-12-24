"""Full spectrum and selection rules of a three-family sibling of the census (e6_siblings.py).

A sibling is a pair (I, h) without explicit Narain lattice. `lattices` reaches a lattice Gamma for
each class by 3-neighbours from orbit 5 (theta and its action do not change, only the gluing), and
`Sibling` sets h on it. An automorphism of I is looked for that puts colour and weak SU(2) on
massless roots. Two methods give the fermions: the Hamiltonian count (e6_susy_shifts.Susy) and the
modular engine with the labels of the fixed points (e6_model_s5.fields); they must agree state by
state. `point` then moves the plane-3 torus away from the enhanced point keeping colour and weak,
and, with `also`, one more doublet of theta^2 (its Higgs, without the triplet, is massless there).
Rules, characters and vacua are those of e6_model_s5 and e6_s5_vacua.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE DIR [LATTICE,MODEL ...]
     DIR has orb5.pkl and keeps the lattices found (lattices.pkl). ~3 min per model.
"""

import json
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_model_s5 as s5
import e6_no_susy_orbits as eo
import e6_orbit5_labels as lab
import e6_orbit_spectra as es
import e6_orbit_toral as et
import e6_parent_first as pf
import e6_s5_vacua as sv
import e6_siblings as sib
import e6_susy_shifts as ss
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25

R, H = sp.Rational, Fr(1, 2)
NAME = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L",
        (0, 0, 0, 6): "e", (0, 0, 1, 3): "H", (1, 0, 0, -2): "D", (0, 1, 1, -1): "Qb",
        (1, 0, 0, 4): "ub", (0, 0, 0, -6): "eb", (0, 1, 1, 5): "X", (1, 0, 1, -5): "Xb",
        (1, 1, 0, 0): "O", (0, 0, 2, 0): "T", (0, 0, 0, 0): "N"}


def frac(x):
    return Fr(int(R(x).p), int(R(x).q))


def smat(a, den=1):
    return sp.Matrix([[R(int(t), den) for t in r] for r in a])


# ------------------------------------------------------------------ explicit lattices

def lattices(orb5, grams, seconds=300, seed=3):
    """{class: (basis of I_k x den in the basis of I_0, den, Gram)} by 3-neighbours."""
    g0, rng, n = np.array(orb5.I.G.tolist(), int), np.random.default_rng(seed), 14
    thetas = [sib.theta(sib.rescaled_dual(g)) for g in grams]

    def ident(g):
        t = sib.theta(sib.rescaled_dual(g))
        return next(k for k, i in enumerate(grams) if thetas[k] == t and sib.isometric(i, g))
    out, end = {ident(g0): (np.eye(n, dtype=object), 1, g0)}, time.time() + seconds
    while len(out) < len(grams) and time.time() < end:
        b0, den, g = out[int(rng.choice(sorted(out)))]
        v = rng.integers(0, 3, n)
        w = v @ g % 3
        if not w.any() or int(v @ g @ v) % 3:
            continue
        i = int(np.flatnonzero(w)[0])
        shifts = [v + 3 * k * np.eye(n, dtype=int)[i] for k in range(6)]
        u = next((u for u in shifts if int(u @ g @ u) % 18 == 0), None)
        if u is None:
            continue
        w = u @ g % 3
        i = int(np.flatnonzero(w)[0])
        b = np.eye(n, dtype=int)
        b[:, i] = -w * pow(int(w[i]), -1, 3) % 3
        b[i, i] = 3
        rows = np.vstack([3 * b, u])
        m = sib.pari.matrix(n + 1, n, [int(x) for x in rows.ravel()]).mattranspose()
        b = sib.from_pari(sib.pari.mathnf(m), n).T.astype(object)
        new = np.array(b @ g @ b.T // 9, int)
        for _ in range(3):
            t = sib.from_pari(sib.pari.qflllgram(sib.to_pari(new)), n)
            new, b = t.T @ new @ t, t.T.astype(object) @ b
        k = ident(new)
        if k not in out:
            out[k] = b @ b0, 3 * den, new
    return out


def massless(b, orb, ik):
    """Level-2 roots 2 alpha (basis ik of I) that are gauge bosons of Gamma at this point."""
    left, right = b * orb.gram_l * b.T, b * orb.gram_r * b.T
    form, bn = np.array((left + right).tolist(), float), np.array(b.tolist(), float)
    u = np.array(fa._lll(form).tolist(), float)
    p = pf.vh.short(u @ form @ u.T, np.zeros(28), 2.) @ u @ bn
    gl, gr = (np.array(t.tolist(), float) for t in (orb.gram_l, orb.gram_r))
    p = p[(np.abs(np.einsum("ni,ij,nj->n", p, gl, p) - 2) < 1e-6)
          & (np.einsum("ni,ij,nj->n", p, gr, p) < 1e-6)]
    p = p[np.abs(p @ np.array(orb.A.tolist(), float) - p).max(1) > 1e-6]
    ibn = np.array(ik.tolist(), float)
    g = ibn @ (gl - gr) @ ibn.T
    return {tuple(np.round(2 * t @ np.linalg.inv(g)).astype(int)) for t in p @ (gl - gr) @ ibn.T}


class Start(ss.Start):
    """e6_susy_shifts.Start with colour and weak SU(2) given by an embedding (F, a, b, w)."""

    def __init__(self, orb, gi, emb):
        self.orb, self.gi, self.model = orb, np.array(gi.tolist(), float), None
        self.g = np.linalg.inv(self.gi)
        self.h = np.array([float(x) for x in orb.I.coords(orb.h)])
        f, a, b, w = (np.array(t, float) for t in emb)
        self.simple = [[a @ self.g / 2, b @ self.g / 2], [w @ self.g / 2]]
        self.roots, self.f = [eo.root_system(s, self.gi) for s in self.simple], [f]
        self.rule = f, 0, 1, self.simple[1][0]

    def rules(self, d=None):
        return [self.rule]


class Sibling:
    def __init__(self, orb5, lattice, census, model, seconds=8):
        """lattice = value of `lattices`; census = the record of the class; model = one h."""
        o, a = orb5, np.array(census["gram of I"])
        self.old, form = o, o.gram_l - o.gram_r
        bk, self.den, g = lattice
        ib = smat(bk, self.den) * sp.Matrix(o.I.basis)
        # Gamma' = {v in Gamma: v.I_k integer} + I_k
        m = (self.den * form * ib.T).applyfunc(int)
        h, u, r = fa._int_row_reduce(sp.Matrix.vstack(m, self.den * sp.eye(14)).tolist())
        gens = sp.Matrix.vstack(sp.Matrix(u)[r:, :28], ib)
        d = sp.ilcm(*[R(t).q for t in gens])
        h, _, r = fa._int_row_reduce((d * gens).tolist())
        b = sp.Matrix(h)[:r, :] / d
        gram = b * form * b.T
        assert (b.rows, abs(gram.det())) == (28, 1) and all(t.is_integer for t in gram)
        assert all(gram[i, i] % 2 == 0 for i in range(28))
        for _ in range(4):
            q = b * (o.gram_l + o.gram_r) * b.T
            d = int(sp.ilcm(*[R(t).q for t in q]))
            t = sib.from_pari(sib.pari.qflllgram(sib.to_pari(np.array((d * q).tolist(), int))), 28)
            b = smat(t.T) * b
        self.b = b
        t = sib.from_pari(sib.pari.qfisom(sib.to_pari(g), sib.to_pari(a)), 14)
        t = t.T if (t.T @ g @ t == a).all() else np.round(np.linalg.inv(t)).astype(int)
        t = t if (t @ g @ t.T == a).all() else t.T
        assert (t @ g @ t.T == a).all()
        x, y = np.array(model["x"]), np.array(model["y"])
        emb = [np.array(e) for e in model["contents"][0]["embedding"]]
        self.ik = smat(self.place(a, smat(t) * ib, emb, 2 * x + 3 * y, seconds) @ t) * ib
        self.h = (smat([x]) / 3 + smat([y]) / 2) * self.ik
        self.orb = fa.Orbifold(6, b * o.gram_l * b.T, b * o.gram_r * b.T, b * o.A * b.inv(),
                               [0] * 28, o.phiL, o.phiR, o.v)
        self.orb.h = [frac(t) for t in self.h * b.inv()]
        gi = sp.Matrix(self.orb.I.G.tolist()).inv()
        spec = fa.spectrum(self.orb)
        assert fa.supersymmetries(self.orb, spec) == 1 and not fa.tachyons(self.orb)
        self.rows, gaug = self.labelled()
        ref, mine = Counter(), Counter(dict(gaug))
        for sector in spec.values():
            for (q, r, _), n in sector.items():
                if r[0] == -H:
                    ref[tuple(int(6 * t) for t in q)] += n
        for z in self.rows:
            mine[z["q"]] += z["n"]
        c = np.array((self.ik * b.inv() * sp.Matrix(self.orb.I.basis).pinv()).tolist(), float)
        assert abs(c - np.round(c)).max() < 1e-6
        for sign in (1, -1):                          # orientation with Q net
            st = Start(self.orb, gi, [sign * np.round(e @ c) for e in emb])
            self.w = Plane(st)
            self.ham = self.w.states()
            ham = Counter()
            for (_, _, q, _), n in self.ham.items():
                ham[q] += n
            if s5.good(st, ham, st.rule):
                break
        self.st, self.agree = st, ref == mine == ham

    def place(self, a, ik, emb, h2, seconds):
        """Automorphism of I that puts the embedding on massless roots (most unbroken roots)."""
        there, gens = massless(self.b, self.old, ik), sib.generators(a)
        gens += [np.round(np.linalg.inv(t)).astype(int) for t in gens]
        roots = [r for r in pf.level_two_roots(a) if r @ (h2 @ a) % 6 == 0]
        rng, cur = np.random.default_rng(0), np.eye(14, dtype=int)
        best, t0 = (-1, None), time.time()
        while time.time() - t0 < seconds or best[0] < 0:
            cur = cur @ gens[rng.integers(len(gens))]
            if all(tuple(e @ cur) in there for e in emb[1:]):
                n = sum(tuple(np.array(r) @ cur) in there for r in roots)
                best = max(best, (n, cur.copy()), key=lambda t: t[0])
            assert time.time() - t0 < 90
        return best[1]

    def labelled(self):
        """Left-handed fermions with the labels of the fixed points, as e6_model_s5.fields."""
        m = es.model(json.loads(es.DATA.read_text())[5])
        rest, shift, ang = et.toralise(m)
        old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
        new, h = lab.toralise_right(m, rest, shift)
        assert rest == self.old.A
        amb = (sp.Matrix([old.h]) + h - sp.Matrix([[R(t.numerator, t.denominator)
                                                    for t in self.old.h]])) * m.coords
        left = amb[:, :]
        left[:, 24:] = sp.zeros(1, 6)
        conv = m.form * m.coords.T * m.gram.inv()
        left, right = left * conv, (amb - left) * conv
        assert all((2 * t).is_integer for t in left * m.gram)
        b = self.b
        act = b * new * b.inv()
        assert all(t.is_integer for t in act)
        orb = fa.Orbifold(6, b * old.gram_l * b.T, b * old.gram_r * b.T, act, [0] * 28, ang, [],
                          old.v)
        orb.h = [frac(t) for t in (self.h + left * self.den + right) * b.inv()]
        frames = []
        for kind, at, _ in lab.BLOCKS:
            s = lab.coxeter(m, kind, at)[0]
            frames.append((at, s, m.gn[at, at], lab.rho_vector(kind, s)))
        up = sp.Matrix(orb.I.G.tolist()).inv() * orb.I.basis * b * m.coords
        down = up * m.form * (self.orb.I.basis * b * m.coords).T
        rows, gaug = [], []
        for k in range(6):
            for (q, r, _), n in orb.sector(k).items():
                if r[0] != -H:
                    continue
                q = sp.Matrix([[R(t.numerator, t.denominator) for t in q]])
                q6, p = tuple(int(6 * t) for t in q * down), (q * up)[:, 24:]
                if r[1:] == (-H,) * 3:
                    gaug.append((q6, n))
                    continue
                rows.append({
                    "a": k, "b": 0, "q": q6, "r": tuple(t - H for t in r[1:]), "n": n,
                    "p": tuple(frac((p[:, at] * g * t.T)[0]) for at, s, g, _ in frames for t in s),
                    "h": tuple(frac((p[:, at] * g * t.T)[0]) for at, _, g, t in frames)})
        return rows, gaug

    def point(self, generic=None):
        s5.CASES["sibling"] = [0] * 14, 1
        return s5.Point(self.st, "sibling", {"rows": [dict(y) for y in self.rows],
                                             "ham": self.ham}, generic)


class Plane(ss.Wilson):
    """Moduli of plane 3 that keep colour, weak SU(2) and the vectors `also`."""

    def __init__(self, st, also=()):
        self.st, self.orb, self.rule = st, st.orb, st.rule
        self.m = st.model = ss.Susy(self.orb, [0] * 14, 1)
        self.m.seen, o = Counter(), self.orb
        self.form = o.gram_l - o.gram_r
        self.neg = sum(((-1) ** k * o.A**k for k in range(6)), sp.zeros(28)) / 6
        p, l2, _ = self.m.momenta(0, 0, 2., 0.)
        p = p[abs(l2 - 2) < 1e-6]
        q = np.round(p @ self.m.g @ self.m.ib.T)
        need = [p[(q == np.round(r)).all(1)][0] for s in st.simple for r in s]
        self.x = ss.independent(sp.Matrix.vstack(ss.rational(need) * self.neg, *also))
        self.w0 = ss.independent(self.neg * -o.gram_r * self.form.inv())
        n = ss.independent(self.neg)
        c = n * self.form * sp.Matrix.vstack(self.x, self.w0).T
        d = sp.Matrix.hstack(*c.T.nullspace()).T * n
        self.free = sp.Matrix.vstack(*[d.row(i) * sp.ilcm(*[x.q for x in d.row(i)])
                                       for i in range(d.rows)])

    def states(self):
        out = Counter()
        for a in range(4):
            for (q, r), n in self.m.states(a, 0).items():
                if abs(r[0]) == 3 and (a in (1, 2) or r[0] > 0):
                    e = 1 if r[0] > 0 else -1
                    out[a, 0, tuple(e * int(x) for x in q), tuple(e * int(x) for x in r[1:])] += n
        return out

    def generic(self, tries=5, seed=1, den=40):
        """States at the random point with the fewest of `tries`."""
        rng, best = np.random.default_rng(seed), None
        for _ in range(tries):
            try:
                gr = self.right(self.plane(rng.integers(-2, 3, (2, self.free.rows)).tolist(), den))
            except AssertionError:
                continue
            self.m.gr = np.array(gr.tolist(), float)
            self.m.gl = np.array((self.form + gr).tolist(), float)
            h = self.states()
            best = h if best is None or h.total() < best.total() else best
        return best

    def with_doublet(self, q):
        """States where the theta^2 doublet of charge q/6 stays massless; None if impossible."""
        self.m.gr = np.array(self.orb.gram_r.tolist(), float)          # back to the rational point
        self.m.gl = np.array(self.orb.gram_l.tolist(), float)
        p, *_ = self.m.momenta(2, 0, -2 * self.m.el[2], 0.)
        z = np.round(6 * p @ self.m.g @ self.m.ib.T)
        p = p[(z == np.array(q)).all(1) | (z == -np.array(q)).all(1)]
        return Plane(self.st, [ss.rational(p[:1]) * self.neg]).generic() if len(p) else None


def factors(point):
    """[(type, level, role, index T, b = 3 C - T)] of the non-abelian gauge group."""
    gi, out = point.st.gi, []
    role = [[np.array(x) for x in point.st.roots[0]], [point.rule[3]]]
    for t, k, rs in sib.components([np.array(q) / 6 for q in point.gauginos if any(q)], gi):
        r = max(rs, key=lambda r: r @ gi @ r)
        index = sum(x.n * (2 * np.array(x.q) / 6 @ gi @ r / (r @ gi @ r)) ** 2
                    for x in point.fields) / 4
        has = [any(np.abs(a - b).max() < 1e-6 for a in rs for b in s) for s in role]
        cox = {"A": int(t[1:]) + 1, "D": 2 * int(t[1:]) - 2}[t[0]]
        out.append((t, k, "+".join(n for n, x in zip(("colour", "weak"), has, strict=True) if x)
                    or "hidden", round(float(index), 3), round(3 * cox - float(index), 3)))
    return sorted(out)


def names(content):
    return {NAME.get(k, str(k)): n for k, n in sorted(content.items())}


def doublets(point):
    """Charges of the theta^2, theta^4 doublets with hypercharge 1/2."""
    return sorted({x.q for x in point.fields if x.a in (2, 4) and x.colour == (0, 0)
                   and (x.t3, x.y) == (1, 3)})


def report(s):
    out, pts = {"two methods agree": s.agree}, {"rational": s.point()}
    pts["generic"] = s.point(s.w.generic())
    for q in doublets(pts["rational"]):
        h = s.w.with_doublet(q)
        if h is not None:
            try:
                pts[f"doublet {q}"] = s.point(h)
            except AssertionError:                    # a field without label at this point
                continue
    for name, p in pts.items():
        t = np.array(p.T) / 6
        out[name] = {"fermions": sum(x.n for x in p.fields) + p.gauginos.total(),
                     "vectors": p.gauginos.total(), "content": names(p.content()),
                     "factors": factors(p), "Tr q squared": round(float(t @ s.st.gi @ t), 3)}
        if name != "rational":
            cnt, good = sv.Model(p, name).characters(2)
            out[name]["matter parities"] = cnt
            out[name]["fields on"] = sorted(map(len, good))
    c = s5.certificate(pts["generic"])
    out["generic"]["certificate"] = {k: c[k] for k in ("charged neutral fields", "rank")} | {
        "all on": c["with FI term"]["all on"]}
    return s5.plain(out)


def load(folder, keys=()):
    """{(lattice, model): Sibling}, default: the models with the fewest extra d and L pairs."""
    folder, census = Path(folder), json.loads(sib.DATA.read_text())
    orb5 = pickle.loads((folder / "orb5.pkl").read_bytes())["orb"]
    cache = folder / "lattices.pkl"
    if not cache.exists():
        cache.write_bytes(pickle.dumps(lattices(orb5, [np.array(c["gram of I"]) for c in census])))
    ls = pickle.loads(cache.read_bytes())

    def extra(m):
        c = m["contents"][0]["twisted"]
        return sib.pairs(c, "d") + sib.pairs(c, "L")
    every = {(k, i): m for k, c in enumerate(census) for i, m in enumerate(c["three families"])}
    least = min(map(extra, every.values()))
    for k in keys or [k for k, m in every.items() if extra(m) == least]:
        file = folder / f"sibling_{k[0]}_{k[1]}.pkl"
        if not file.exists():
            file.write_bytes(pickle.dumps(Sibling(orb5, ls[k[0]], census[k[0]], every[k])))
        yield k, pickle.loads(file.read_bytes())


def main():
    keys = [tuple(map(int, a.split(","))) for a in sys.argv[2:]]
    for key, s in load(sys.argv[1], keys):
        print(key, json.dumps(report(s)), flush=True)


if __name__ == "__main__":
    main()
